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
