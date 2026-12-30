///|
/// Relaxation-free diving heuristic (`NoRel` work budget) seeking an initial integer-feasible point.
pub fn no_rel_dive(
  model : @spec.OptModel,
  max_steps~ : Int32 = 100,
  tol~ : Double = 1.0e-6,
) -> @spec.SolveResult? {
  let n = model.vars.length()
  let x = Array::makei(n, fn(i) {
    let v = model.vars[i]
    let mid = 0.5 * (v.lb + v.ub)
    match v.kind {
      @spec.VarKind::Integer | @spec.VarKind::Binary => mid.round()
      @spec.VarKind::Continuous => mid
    }
  })
  let mut best_x = x.copy()
  let mut best_viol = 1.0e300
  for step = 0; step < max_steps; step = step + 1 {
    ignore(step)
    let mut max_viol = 0.0
    for c in model.constraints {
      let mut lhs = 0.0
      for t in c.terms {
        lhs += t.coeff * x[t.var_id]
      }
      let viol = match c.op {
        @spec.RelOp::Le => if lhs > c.rhs { lhs - c.rhs } else { 0.0 }
        @spec.RelOp::Ge => if lhs < c.rhs { c.rhs - lhs } else { 0.0 }
        @spec.RelOp::Eq => abs_d(lhs - c.rhs)
      }
      if viol > max_viol {
        max_viol = viol
      }
    }
    if max_viol < best_viol {
      best_viol = max_viol
      best_x = x.copy()
    }
    if max_viol <= tol {
      return Some({
        status: @spec.OptStatus::Optimal,
        objective: model.eval_obj(best_x),
        x: best_x,
        iterations: max_steps,
        nodes: 1,
      })
    }
    for c in model.constraints {
      let mut lhs = 0.0
      for t in c.terms {
        lhs += t.coeff * x[t.var_id]
      }
      let diff = match c.op {
        @spec.RelOp::Le => if lhs > c.rhs { c.rhs - lhs } else { 0.0 }
        @spec.RelOp::Ge => if lhs < c.rhs { c.rhs - lhs } else { 0.0 }
        @spec.RelOp::Eq => c.rhs - lhs
      }
      if abs_d(diff) > tol && !c.terms.is_empty() {
        let t0 = c.terms[0]
        if abs_d(t0.coeff) > 1.0e-12 {
          let v = model.vars[t0.var_id]
          let mut nv = x[t0.var_id] + diff / t0.coeff
          if v.kind != @spec.VarKind::Continuous {
            nv = nv.round()
          }
          if nv < v.lb {
            nv = v.lb
          }
          if nv > v.ub {
            nv = v.ub
          }
          x[t0.var_id] = nv
        }
      }
    }
  }
  if best_viol <= tol {
    Some({
      status: @spec.OptStatus::Optimal,
      objective: model.eval_obj(best_x),
      x: best_x,
      iterations: max_steps,
      nodes: 1,
    })
  } else {
    None
  }
}

///|
/// Feasibility Pump heuristic alternating LP projection and integer rounding.
pub fn feasibility_pump(
  model : @spec.OptModel,
  max_iters~ : Int32 = 20,
  tol~ : Double = 1.0e-6,
) -> @spec.SolveResult? {
  let n = model.vars.length()
  let lp_res = @simplex.solve_lp(model.relax(), tol~)
  if lp_res.status != @spec.OptStatus::Optimal {
    return None
  }
  let mut x_tilde = Array::makei(n, fn(i) {
    match model.vars[i].kind {
      @spec.VarKind::Integer | @spec.VarKind::Binary => lp_res.x[i].round()
      @spec.VarKind::Continuous => lp_res.x[i]
    }
  })
  for it = 0; it < max_iters; it = it + 1 {
    let mut feas = true
    for c in model.constraints {
      let mut lhs = 0.0
      for t in c.terms {
        lhs += t.coeff * x_tilde[t.var_id]
      }
      let viol = match c.op {
        @spec.RelOp::Le => if lhs > c.rhs { lhs - c.rhs } else { 0.0 }
        @spec.RelOp::Ge => if lhs < c.rhs { c.rhs - lhs } else { 0.0 }
        @spec.RelOp::Eq => abs_d(lhs - c.rhs)
      }
      if viol > tol {
        feas = false
        break
      }
    }
    if feas {
      return Some({
        status: @spec.OptStatus::Optimal,
        objective: model.eval_obj(x_tilde),
        x: x_tilde,
        iterations: it + 1,
        nodes: 1,
      })
    }
    let proj = model.relax().reset_obj()
    for i = 0; i < n; i = i + 1 {
      if model.vars[i].kind == @spec.VarKind::Binary {
        let coeff = if x_tilde[i] >= 0.5 { -1.0 } else { 1.0 }
        proj.set_obj_coeff(i, coeff)
      }
    }
    let pr = @simplex.solve_lp(proj, tol~)
    if pr.status != @spec.OptStatus::Optimal {
      return None
    }
    let next_tilde = Array::makei(n, fn(i) {
      match model.vars[i].kind {
        @spec.VarKind::Integer | @spec.VarKind::Binary => pr.x[i].round()
        @spec.VarKind::Continuous => pr.x[i]
      }
    })
    let mut changed = false
    for i = 0; i < n; i = i + 1 {
      if abs_d(next_tilde[i] - x_tilde[i]) > 0.5 {
        changed = true
      }
    }
    x_tilde = next_tilde
    if !changed {
      break
    }
  }
  None
}

///|
/// Relaxation Induced Neighborhood Search (RINS): fix integer variables matching both
/// the incumbent and the LP relaxation, then solve the reduced sub-MIP.
pub fn rins_search(
  model : @spec.OptModel,
  incumbent : ArrayView[Double],
  lp_relax : ArrayView[Double],
  max_nodes~ : Int32 = 200,
  tol~ : Double = 1.0e-6,
) -> @spec.SolveResult {
  let sub = model.copy()
  for i = 0; i < sub.vars.length(); i = i + 1 {
    let v = sub.vars[i]
    if v.kind != @spec.VarKind::Continuous &&
      i < incumbent.length() &&
      i < lp_relax.length() &&
      abs_d(incumbent[i] - lp_relax[i]) <= tol {
      let fx = incumbent[i].round()
      sub.vars[i] = { id: v.id, name: v.name, lb: fx, ub: fx, kind: v.kind, }
    }
  }
  solve_mip(sub, max_nodes~, tol~)
}
