// Copyright 2026 Leo Cheng
// SPDX-License-Identifier: Apache-2.0

///|
/// Automatic structure-aware solver portfolio with presolve and DD128 independent verification.
pub fn solve_auto(
  model : @spec.OptModel,
  options~ : @spec.SolveOptions = @spec.SolveOptions::default(),
) -> (@spec.SolveResult, @verify.VerifyReport) {
  solve_portfolio(model, options~, deterministic=true)
}

///|
/// Deterministic WorkBudget portfolio runner consulting `tune::FingerprintSelector`,
/// racing candidate engines (`simplex`, `ipm`, `pdhg`, `mip`), and escalating ill-conditioned
/// LP candidates via `@verify.verify_and_escalate`.
pub fn solve_portfolio(
  model : @spec.OptModel,
  options~ : @spec.SolveOptions = @spec.SolveOptions::default(),
  selector~ : &@tune.Selector = @tune.FingerprintSelector::default(),
  deterministic~ : Bool = true,
) -> (@spec.SolveResult, @verify.VerifyReport) {
  let _ = deterministic
  let fp = @detect.detect_structure(model)
  let plan = selector.select(fp)
  let mut best_res : @spec.SolveResult = {
    status: @spec.OptStatus::Numerical,
    objective: 0.0,
    x: [],
    iterations: 0,
    nodes: 0,
  }
  let mut best_rep = @verify.verify_solution_dd128(
    model,
    [],
    tol=options.tol * 10.0,
  )
  for engine in plan {
    let cand : @spec.SolveResult = match engine {
      @tune.EngineChoice::Simplex | @tune.EngineChoice::NetworkSimplex => {
        let (pre, stack) = @presolve.presolve_full(model)
        let r_sol : @spec.SolveResult = if pre.reduced_model.vars.is_empty() {
          {
            status: @spec.OptStatus::Optimal,
            objective: pre.reduced_model.obj_offset,
            x: [],
            iterations: 0,
            nodes: 0,
          }
        } else {
          @simplex.solve_lp(
            pre.reduced_model,
            max_iter=options.max_iter,
            tol=options.tol,
          )
        }
        if r_sol.status == @spec.OptStatus::Optimal {
          let full_x = @presolve.postsolve_full(pre, stack, r_sol.x[:])
          {
            status: r_sol.status,
            objective: model.eval_obj(full_x),
            x: full_x,
            iterations: r_sol.iterations,
            nodes: 0,
          }
        } else {
          r_sol
        }
      }
      @tune.EngineChoice::Ipm =>
        if fp.profile.has_quad {
          @ipm.solve_qp_ipm(model, max_iter=options.max_iter, tol=options.tol)
        } else {
          @ipm.solve_lp_ipm(model, max_iter=options.max_iter, tol=options.tol)
        }
      @tune.EngineChoice::Pdhg => {
        let n = model.vars.length()
        let m = model.constraints.length()
        let a : Array[Array[Double]] = Array::makei(m, fn(i) {
          let row = Array::make(n, 0.0)
          for t in model.constraints[i].terms {
            row[t.var_id] = t.coeff
          }
          row
        })
        let b = Array::makei(m, fn(i) { model.constraints[i].rhs })
        let lb = Array::makei(n, fn(j) { model.vars[j].lb })
        let ub = Array::makei(n, fn(j) { model.vars[j].ub })
        @pdhg.solve_pdhg_restarted(
          model.lin_obj,
          a,
          b,
          lb,
          ub,
          max_iter=options.max_iter,
          tol=options.tol,
        )
      }
      @tune.EngineChoice::Mip =>
        @mip.solve_mip(model, max_nodes=options.max_nodes, tol=options.tol)
      @tune.EngineChoice::ExactSimplex => {
        let er = @simplex.solve_lp_exact(model)
        {
          status: er.status,
          objective: model.eval_obj(er.x_f64),
          x: er.x_f64,
          iterations: er.iterations,
          nodes: 0,
        }
      }
    }
    if cand.status == @spec.OptStatus::Optimal {
      let esc = @verify.verify_and_escalate(
        model,
        cand.x,
        tol=options.tol * 10.0,
      )
      if esc.report.valid {
        return (
          {
            status: cand.status,
            objective: model.eval_obj(esc.x),
            x: esc.x,
            iterations: cand.iterations,
            nodes: cand.nodes,
          },
          esc.report,
        )
      }
      best_res = cand
      best_rep = esc.report
    }
  }
  (best_res, best_rep)
}
