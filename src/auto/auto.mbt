///|
/// Automatic structure-aware solver portfolio with presolve and DD128 independent verification.
pub fn solve_auto(
  model : @spec.OptModel,
  options~ : @spec.SolveOptions = @spec.SolveOptions::default(),
) -> (@spec.SolveResult, @verify.VerifyReport) {
  let profile = @detect.detect_problem(model)
  let raw_res = match profile.problem_class {
    @detect.ProblemClass::LP => {
      let pre = @presolve.presolve_lp(model)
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
        let full_x = @presolve.postsolve_lp(pre, r_sol.x[:])
        @spec.SolveResult::{
          status: r_sol.status,
          objective: model.eval_obj(full_x),
          x: full_x,
          iterations: r_sol.iterations,
          nodes: 0,
        }
      } else {
        @ipm.solve_lp_ipm(model, max_iter=options.max_iter, tol=options.tol)
      }
    }
    @detect.ProblemClass::QP =>
      @ipm.solve_qp_ipm(model, max_iter=options.max_iter, tol=options.tol)
    @detect.ProblemClass::MILP | @detect.ProblemClass::MIQP =>
      @mip.solve_mip(model, max_nodes=options.max_nodes, tol=options.tol)
  }
  let report = @verify.verify_solution_dd128(
    model,
    raw_res.x,
    tol=options.tol * 10.0,
  )
  (raw_res, report)
}
