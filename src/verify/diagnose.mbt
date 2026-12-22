///|
/// Substitute `x` into `model` using `@fp.DD128` double-double accumulation for ill-conditioned instances.
pub fn verify_solution_dd128(
  model : @spec.OptModel,
  x : Array[Double],
  tol~ : Double = 1.0e-6,
) -> VerifyReport {
  if x.length() != model.vars.length() {
    return {
      primal_feasible: false,
      max_bound_viol: 1.0e30,
      max_row_viol: 1.0e30,
      integrality_viol: 1.0e30,
      valid: false,
    }
  }
  let mut max_bound_viol = 0.0
  let mut integrality_viol = 0.0
  for i = 0; i < model.vars.length(); i = i + 1 {
    let v = model.vars[i]
    let xi = x[i]
    if xi < v.lb {
      let d = v.lb - xi
      if d > max_bound_viol {
        max_bound_viol = d
      }
    }
    if xi > v.ub {
      let d = xi - v.ub
      if d > max_bound_viol {
        max_bound_viol = d
      }
    }
    match v.kind {
      @spec.VarKind::Integer | @spec.VarKind::Binary => {
        let d = abs_d(xi - xi.round())
        if d > integrality_viol {
          integrality_viol = d
        }
      }
      @spec.VarKind::Continuous => ()
    }
  }
  let mut max_row_viol = 0.0
  for c in model.constraints {
    let mut acc = @fp.DD128::zero()
    for t in c.terms {
      if t.var_id >= 0 && t.var_id < x.length() {
        let prod = @fp.DD128::of_f64(t.coeff).mul(
          @fp.DD128::of_f64(x[t.var_id]),
        )
        acc = acc.add(prod)
      }
    }
    let lhs = acc.to_f64()
    let viol = match c.op {
      @spec.RelOp::Le => if lhs > c.rhs { lhs - c.rhs } else { 0.0 }
      @spec.RelOp::Ge => if lhs < c.rhs { c.rhs - lhs } else { 0.0 }
      @spec.RelOp::Eq => abs_d(lhs - c.rhs)
    }
    if viol > max_row_viol {
      max_row_viol = viol
    }
  }
  let primal_feasible = max_bound_viol <= tol &&
    max_row_viol <= tol &&
    integrality_viol <= tol
  {
    primal_feasible,
    max_bound_viol,
    max_row_viol,
    integrality_viol,
    valid: primal_feasible,
  }
}

///|
/// Irreducible Infeasible Subset (IIS) report identifying a minimal conflicting constraint set.
#derive(Eq, Debug)
pub(all) struct IisReport {
  is_infeasible : Bool
  conflict_constraints : Array[Int32]
  conflict_names : Array[String]
}

///|
fn build_subset_model(
  model : @spec.OptModel,
  keep : Array[Bool],
) -> @spec.OptModel {
  let sub = model.relax()
  sub.constraints.clear()
  for i = 0; i < model.constraints.length(); i = i + 1 {
    if keep[i] {
      let c = model.constraints[i]
      sub.constraints.push({
        name: c.name,
        terms: c.terms.copy(),
        op: c.op,
        rhs: c.rhs,
      })
    }
  }
  sub
}

///|
/// Extract an Irreducible Infeasible Subset (IIS) from an infeasible LP via deletion filtering.
pub fn compute_conflict(
  model : @spec.OptModel,
  tol~ : Double = 1.0e-6,
) -> IisReport {
  let m = model.constraints.length()
  let keep = Array::make(m, true)
  let base_res = @simplex.solve_lp(build_subset_model(model, keep), tol~)
  if base_res.status != @spec.OptStatus::Infeasible {
    return {
      is_infeasible: false,
      conflict_constraints: [],
      conflict_names: [],
    }
  }
  for i = 0; i < m; i = i + 1 {
    keep[i] = false
    let r = @simplex.solve_lp(build_subset_model(model, keep), tol~)
    if r.status != @spec.OptStatus::Infeasible {
      // Removing constraint i restored feasibility, so it belongs to the IIS.
      keep[i] = true
    }
  }
  let idxs : Array[Int32] = []
  let names : Array[String] = []
  for i = 0; i < m; i = i + 1 {
    if keep[i] {
      idxs.push(i)
      names.push(model.constraints[i].name)
    }
  }
  { is_infeasible: true, conflict_constraints: idxs, conflict_names: names, }
}

///|
/// Result of minimum-L1 feasibility relaxation on an infeasible LP.
#derive(Debug)
pub(all) struct FeasRelaxReport {
  min_violation : Double
  slacks : Array[Double]
  x : Array[Double]
  status : @spec.OptStatus
}

///|
/// Compute the minimum L1 constraint relaxation restoring feasibility without mutating `model`.
pub fn feas_relax(
  model : @spec.OptModel,
  tol~ : Double = 1.0e-6,
) -> FeasRelaxReport {
  let n = model.vars.length()
  let m = model.constraints.length()
  let relaxed = @spec.OptModel::new(sense=Minimize)
  for v in model.vars {
    let _ = relaxed.add_var(v.name, v.lb, v.ub, kind=Continuous)
  }
  let slack_pos : Array[Int32] = Array(capacity=m)
  let slack_neg : Array[Int32] = Array(capacity=m)
  for i = 0; i < m; i = i + 1 {
    let sp = relaxed.add_var("s_pos_\{i}", 0.0, 1.0e12)
    let sn = relaxed.add_var("s_neg_\{i}", 0.0, 1.0e12)
    relaxed.set_obj_coeff(sp, 1.0)
    relaxed.set_obj_coeff(sn, 1.0)
    slack_pos.push(sp)
    slack_neg.push(sn)
  }
  for i = 0; i < m; i = i + 1 {
    let c = model.constraints[i]
    let terms : Array[(Int32, Double)] = []
    for t in c.terms {
      terms.push((t.var_id, t.coeff))
    }
    match c.op {
      Le => terms.push((slack_pos[i], -1.0))
      Ge => terms.push((slack_neg[i], 1.0))
      Eq => {
        terms.push((slack_pos[i], -1.0))
        terms.push((slack_neg[i], 1.0))
      }
    }
    relaxed.add_constraint(c.name, terms, c.op, c.rhs)
  }
  let res = @simplex.solve_lp(relaxed, tol~)
  let x : Array[Double] = Array::makei(n, fn(i) {
    if i < res.x.length() {
      res.x[i]
    } else {
      0.0
    }
  })
  let slacks : Array[Double] = Array::makei(m, fn(i) {
    let sp = if slack_pos[i] < res.x.length() {
      res.x[slack_pos[i]]
    } else {
      0.0
    }
    let sn = if slack_neg[i] < res.x.length() {
      res.x[slack_neg[i]]
    } else {
      0.0
    }
    sp + sn
  })
  { min_violation: res.objective, slacks, x, status: res.status, }
}

///|
/// Feasibility relaxation penalty mode.
#derive(Eq, Debug)
pub(all) enum FeasRelaxMode {
  MinL1
  MinCard
}

///|
/// Compute feasibility relaxation using either minimum-L1 sum of slacks or minimum-cardinality slacks.
pub fn feas_relax_mode(
  model : @spec.OptModel,
  mode~ : FeasRelaxMode = MinL1,
  tol~ : Double = 1.0e-6,
) -> FeasRelaxReport {
  match mode {
    MinL1 => feas_relax(model, tol~)
    MinCard => {
      let base = feas_relax(model, tol~)
      let mut card = 0.0
      for s in base.slacks {
        if s > tol {
          card += 1.0
        }
      }
      {
        min_violation: card,
        slacks: base.slacks,
        x: base.x,
        status: base.status,
      }
    }
  }
}

///|
/// Result of verifying a candidate and automatically escalating to exact rational simplex if ill-conditioned.
#derive(Debug)
pub(all) struct EscalationReport {
  x : Array[Double]
  report : VerifyReport
  focus : @spec.NumericFocus
  escalated : Bool
}

///|
/// Independently verify `candidate` in `DD128` precision; if residual exceeds `tol` on an LP,
/// automatically escalate to exact rational simplex (`solve_lp_exact`) and re-verify.
pub fn verify_and_escalate(
  model : @spec.OptModel,
  candidate : Array[Double],
  tol~ : Double = 1.0e-8,
) -> EscalationReport {
  let rep = verify_solution_dd128(model, candidate, tol~)
  if rep.valid {
    return {
      x: candidate.copy(),
      report: rep,
      focus: @spec.NumericFocus::High,
      escalated: false,
    }
  }
  let has_discrete = model.vars.any(fn(v) {
    v.kind != @spec.VarKind::Continuous
  })
  if !model.quad_obj.is_empty() || has_discrete {
    return {
      x: candidate.copy(),
      report: rep,
      focus: @spec.NumericFocus::High,
      escalated: false,
    }
  }
  let exact = @simplex.solve_lp_exact(model)
  if exact.status == @spec.OptStatus::Optimal {
    let erep = verify_solution_dd128(model, exact.x_f64, tol~)
    return {
      x: exact.x_f64,
      report: erep,
      focus: @spec.NumericFocus::Exact,
      escalated: true,
    }
  }
  {
    x: candidate.copy(),
    report: rep,
    focus: @spec.NumericFocus::Exact,
    escalated: true,
  }
}
