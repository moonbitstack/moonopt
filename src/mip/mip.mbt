///|
fn abs_d(x : Double) -> Double {
  if x < 0.0 {
    -x
  } else {
    x
  }
}

///|
fn clone_with_bounds(
  model : @spec.OptModel,
  lbs : Array[Double],
  ubs : Array[Double],
) -> @spec.OptModel {
  let vars : Array[@spec.Var] = []
  for i = 0; i < model.vars.length(); i = i + 1 {
    let v = model.vars[i]
    vars.push({
      id: v.id,
      name: v.name,
      lb: lbs[i],
      ub: ubs[i],
      kind: @spec.VarKind::Continuous,
    })
  }
  {
    sense: model.sense,
    vars,
    lin_obj: model.lin_obj,
    quad_obj: model.quad_obj,
    constraints: model.constraints,
    obj_offset: model.obj_offset,
  }
}

///|
priv struct BnBState {
  mut has_incumbent : Bool
  mut best_obj : Double
  mut best_x : Array[Double]
  mut nodes : Int32
  mut total_iters : Int32
}

///|
fn is_better(
  sense : @spec.Sense,
  cand : Double,
  incumbent : Double,
  tol : Double,
) -> Bool {
  match sense {
    @spec.Sense::Minimize => cand < incumbent - tol
    @spec.Sense::Maximize => cand > incumbent + tol
  }
}

///|
fn can_prune(
  sense : @spec.Sense,
  relax_obj : Double,
  incumbent : Double,
  tol : Double,
) -> Bool {
  match sense {
    @spec.Sense::Minimize => relax_obj >= incumbent - tol
    @spec.Sense::Maximize => relax_obj <= incumbent + tol
  }
}

///|
fn bnb_dfs(
  model : @spec.OptModel,
  lbs : Array[Double],
  ubs : Array[Double],
  state : BnBState,
  max_nodes : Int32,
  tol : Double,
) -> Unit {
  if state.nodes >= max_nodes {
    return
  }
  state.nodes += 1
  let lp = clone_with_bounds(model, lbs, ubs)
  let res = @simplex.solve_lp(lp, tol~)
  state.total_iters += res.iterations
  match res.status {
    @spec.OptStatus::Optimal => ()
    _ => return
  }
  if state.has_incumbent &&
    can_prune(model.sense, res.objective, state.best_obj, tol) {
    return
  }

  // Find most fractional integer/binary variable
  let mut branch_var = -1
  let mut max_frac = tol
  for i = 0; i < model.vars.length(); i = i + 1 {
    match model.vars[i].kind {
      @spec.VarKind::Integer | @spec.VarKind::Binary => {
        let xi = res.x[i]
        let frac = abs_d(xi - xi.round())
        if frac > max_frac {
          max_frac = frac
          branch_var = i
        }
      }
      @spec.VarKind::Continuous => ()
    }
  }

  if branch_var == -1 {
    // Integer-feasible!
    let rounded = res.x.copy()
    for i = 0; i < model.vars.length(); i = i + 1 {
      match model.vars[i].kind {
        @spec.VarKind::Integer | @spec.VarKind::Binary =>
          rounded[i] = rounded[i].round()
        @spec.VarKind::Continuous => ()
      }
    }
    let obj = model.eval_obj(rounded)
    if !state.has_incumbent ||
      is_better(model.sense, obj, state.best_obj, 1.0e-9) {
      state.has_incumbent = true
      state.best_obj = obj
      state.best_x = rounded
    }
    return
  }

  let xv = res.x[branch_var]
  let fl = xv.floor()
  let ce = xv.ceil()

  // Branch left: x_j <= floor(x_j)
  if fl >= lbs[branch_var] - 1.0e-9 {
    let lbs_l = lbs.copy()
    let ubs_l = ubs.copy()
    ubs_l[branch_var] = if fl < ubs_l[branch_var] {
      fl
    } else {
      ubs_l[branch_var]
    }
    bnb_dfs(model, lbs_l, ubs_l, state, max_nodes, tol)
  }

  // Branch right: x_j >= ceil(x_j)
  if ce <= ubs[branch_var] + 1.0e-9 {
    let lbs_r = lbs.copy()
    let ubs_r = ubs.copy()
    lbs_r[branch_var] = if ce > lbs_r[branch_var] {
      ce
    } else {
      lbs_r[branch_var]
    }
    bnb_dfs(model, lbs_r, ubs_r, state, max_nodes, tol)
  }
}

///|
/// Solve a mixed-integer linear program with depth-first branch-and-bound.
pub fn solve_mip(
  model : @spec.OptModel,
  max_nodes~ : Int32 = 2000,
  tol~ : Double = 1.0e-6,
) -> @spec.SolveResult {
  let n = model.vars.length()
  let lbs : Array[Double] = []
  let ubs : Array[Double] = []
  for v in model.vars {
    lbs.push(v.lb)
    ubs.push(v.ub)
  }
  let state : BnBState = {
    has_incumbent: false,
    best_obj: 0.0,
    best_x: Array::make(n, 0.0),
    nodes: 0,
    total_iters: 0,
  }
  bnb_dfs(model, lbs, ubs, state, max_nodes, tol)
  if state.has_incumbent {
    {
      status: @spec.OptStatus::Optimal,
      objective: state.best_obj,
      x: state.best_x,
      iterations: state.total_iters,
      nodes: state.nodes,
    }
  } else {
    {
      status: @spec.OptStatus::Infeasible,
      objective: 0.0,
      x: Array::make(n, 0.0),
      iterations: state.total_iters,
      nodes: state.nodes,
    }
  }
}

///|
/// Reliability pseudocost table tracking average objective degradation per unit fractional step.
pub struct PseudocostTable {
  up_sum : Array[Double]
  up_cnt : Array[Int32]
  down_sum : Array[Double]
  down_cnt : Array[Int32]
}

///|
/// Create an empty `PseudocostTable` for `n_vars` variables.
pub fn PseudocostTable::new(n_vars : Int32) -> PseudocostTable {
  {
    up_sum: Array::make(n_vars, 0.0),
    up_cnt: Array::make(n_vars, 0),
    down_sum: Array::make(n_vars, 0.0),
    down_cnt: Array::make(n_vars, 0),
  }
}

///|
/// Record an observed objective change `gain >= 0` after branching variable `var_id`.
pub fn PseudocostTable::record(
  self : PseudocostTable,
  var_id : Int32,
  is_up : Bool,
  frac_step : Double,
  gain : Double,
) -> Unit {
  if var_id < 0 || var_id >= self.up_sum.length() || frac_step <= 1.0e-9 {
    return
  }
  let g = if gain < 0.0 { 0.0 } else { gain / frac_step }
  if is_up {
    self.up_sum[var_id] += g
    self.up_cnt[var_id] += 1
  } else {
    self.down_sum[var_id] += g
    self.down_cnt[var_id] += 1
  }
}

///|
/// Compute product score `max(down, eps) * max(up, eps)` for branching variable selection.
pub fn PseudocostTable::score(
  self : PseudocostTable,
  var_id : Int32,
  frac : Double,
) -> Double {
  let avg_d = if self.down_cnt[var_id] > 0 {
    self.down_sum[var_id] / self.down_cnt[var_id].to_double()
  } else {
    1.0
  }
  let avg_u = if self.up_cnt[var_id] > 0 {
    self.up_sum[var_id] / self.up_cnt[var_id].to_double()
  } else {
    1.0
  }
  let sd = if avg_d * frac > 1.0e-6 { avg_d * frac } else { 1.0e-6 }
  let su = if avg_u * (1.0 - frac) > 1.0e-6 {
    avg_u * (1.0 - frac)
  } else {
    1.0e-6
  }
  sd * su
}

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
