///|
/// Cutting-plane family generated during branch-and-cut MIP solving.
#derive(Eq, Debug)
pub(all) enum CutKind {
  Gomory
  Mir
  Cover
  Clique
  FlowCover
}

///|
/// Valid linear inequality `sum(coeff * x[var_id]) <= rhs` produced by a cut generator.
#derive(Debug)
pub(all) struct LinearCut {
  kind : CutKind
  terms : Array[(Int32, Double)]
  rhs : Double
}

///|
fn frac_part(v : Double) -> Double {
  v - v.floor()
}

///|
/// Derive a Gomory mixed-integer cut from a fractional tableau row `sum a_j x_j = b`.
pub fn gomory_cut(
  row : ArrayView[Double],
  rhs : Double,
  is_int : ArrayView[Bool],
  tol~ : Double = 1.0e-7,
) -> LinearCut? {
  let f0 = frac_part(rhs)
  if f0 <= tol || f0 >= 1.0 - tol {
    return None
  }
  let terms : Array[(Int32, Double)] = []
  let inv_f0 = 1.0 / f0
  let inv_1mf0 = 1.0 / (1.0 - f0)
  for j = 0; j < row.length(); j = j + 1 {
    let aj = row[j]
    if aj.abs() <= 1.0e-12 {
      continue
    }
    let integer_j = j < is_int.length() && is_int[j]
    let coeff = if integer_j {
      let fj = frac_part(aj)
      if fj <= f0 {
        fj * inv_f0
      } else {
        (1.0 - fj) * inv_1mf0
      }
    } else if aj >= 0.0 {
      aj * inv_f0
    } else {
      -aj * inv_1mf0
    }
    if coeff.abs() > 1.0e-12 {
      terms.push((j, -coeff))
    }
  }
  if terms.is_empty() {
    None
  } else {
    Some({ kind: Gomory, terms, rhs: -1.0, })
  }
}

///|
/// Derive a Mixed-Integer Rounding (MIR) cut from `sum a_j x_j <= b` with continuous `x >= 0`.
pub fn mir_cut(
  row : ArrayView[Double],
  rhs : Double,
  is_int : ArrayView[Bool],
  tol~ : Double = 1.0e-7,
) -> LinearCut? {
  let f0 = frac_part(rhs)
  if f0 <= tol || f0 >= 1.0 - tol {
    return None
  }
  let denom = 1.0 - f0
  let terms : Array[(Int32, Double)] = []
  for j = 0; j < row.length(); j = j + 1 {
    let aj = row[j]
    if aj.abs() <= 1.0e-12 {
      continue
    }
    let integer_j = j < is_int.length() && is_int[j]
    let c = if integer_j {
      let fj = frac_part(aj)
      let fl = aj.floor()
      if fj <= f0 {
        fl
      } else {
        fl + (fj - f0) / denom
      }
    } else if aj < 0.0 {
      aj / denom
    } else {
      0.0
    }
    if c.abs() > 1.0e-12 {
      terms.push((j, c))
    }
  }
  if terms.is_empty() {
    None
  } else {
    Some({ kind: Mir, terms, rhs: rhs.floor(), })
  }
}

///|
/// Derive a minimal knapsack cover cut `sum_{j in C} x_j <= |C| - 1` from `sum w_j x_j <= cap`.
pub fn cover_cut(
  var_ids : ArrayView[Int32],
  weights : ArrayView[Double],
  cap : Double,
  lp_x : ArrayView[Double],
  tol~ : Double = 1.0e-6,
) -> LinearCut? {
  let n = if var_ids.length() < weights.length() {
    var_ids.length()
  } else {
    weights.length()
  }
  let order : Array[Int32] = Array::makei(n, fn(i) { i })
  order.sort_by(fn(a, b) {
    let xa = if var_ids[a] >= 0 && var_ids[a] < lp_x.length() {
      lp_x[var_ids[a]]
    } else {
      0.0
    }
    let xb = if var_ids[b] >= 0 && var_ids[b] < lp_x.length() {
      lp_x[var_ids[b]]
    } else {
      0.0
    }
    if xb > xa {
      1
    } else if xb < xa {
      -1
    } else if weights[b] > weights[a] {
      1
    } else if weights[b] < weights[a] {
      -1
    } else {
      0
    }
  })
  let cover : Array[Int32] = []
  let mut sum_w = 0.0
  let mut sum_x = 0.0
  for idx in order {
    if weights[idx] <= 0.0 {
      continue
    }
    cover.push(idx)
    sum_w += weights[idx]
    let vid = var_ids[idx]
    if vid >= 0 && vid < lp_x.length() {
      sum_x += lp_x[vid]
    }
    if sum_w > cap + tol {
      break
    }
  }
  if sum_w <= cap + tol || cover.length() < 2 {
    return None
  }
  // Shrink to a minimal cover
  let min_cover : Array[Int32] = []
  let mut kept_w = sum_w
  for idx in cover {
    if kept_w - weights[idx] > cap + tol {
      kept_w -= weights[idx]
    } else {
      min_cover.push(idx)
    }
  }
  let rhs = (min_cover.length() - 1).to_double()
  let mut lhs_val = 0.0
  let terms : Array[(Int32, Double)] = []
  for idx in min_cover {
    let vid = var_ids[idx]
    terms.push((vid, 1.0))
    if vid >= 0 && vid < lp_x.length() {
      lhs_val += lp_x[vid]
    }
  }
  ignore(sum_x)
  if lhs_val > rhs + tol {
    Some({ kind: Cover, terms, rhs, })
  } else {
    None
  }
}

///|
/// Derive a clique cut `sum_{j in K} x_j <= 1` for mutually conflicting binary variables
/// given an adjacency list of conflict edges.
pub fn clique_cut(
  var_ids : ArrayView[Int32],
  conflicts : Array[Array[Bool]],
  lp_x : ArrayView[Double],
  tol~ : Double = 1.0e-6,
) -> LinearCut? {
  let n = var_ids.length()
  if n < 2 || conflicts.length() < n {
    return None
  }
  let order : Array[Int32] = Array::makei(n, fn(i) { i })
  order.sort_by(fn(a, b) {
    let xa = if var_ids[a] >= 0 && var_ids[a] < lp_x.length() {
      lp_x[var_ids[a]]
    } else {
      0.0
    }
    let xb = if var_ids[b] >= 0 && var_ids[b] < lp_x.length() {
      lp_x[var_ids[b]]
    } else {
      0.0
    }
    if xb > xa {
      1
    } else if xb < xa {
      -1
    } else {
      0
    }
  })
  let clique : Array[Int32] = []
  let mut sum_x = 0.0
  for idx in order {
    let mut adj_all = true
    for prev in clique {
      if idx >= conflicts[prev].length() || !conflicts[prev][idx] {
        adj_all = false
        break
      }
    }
    if adj_all {
      clique.push(idx)
      let vid = var_ids[idx]
      if vid >= 0 && vid < lp_x.length() {
        sum_x += lp_x[vid]
      }
    }
  }
  if clique.length() >= 2 && sum_x > 1.0 + tol {
    let terms = Array::makei(clique.length(), fn(i) {
      (var_ids[clique[i]], 1.0)
    })
    Some({ kind: Clique, terms, rhs: 1.0, })
  } else {
    None
  }
}

///|
/// Derive a simple flow-cover cut from a single-node inflow constraint
/// `sum_j x_j <= cap` with `0 <= x_j <= u_j * y_j`, `y_j in {0, 1}`.
pub fn flow_cover_cut(
  x_ids : ArrayView[Int32],
  y_ids : ArrayView[Int32],
  caps : ArrayView[Double],
  demand : Double,
  lp_x : ArrayView[Double],
  tol~ : Double = 1.0e-6,
) -> LinearCut? {
  let n = x_ids.length()
  if n == 0 || y_ids.length() < n || caps.length() < n {
    return None
  }
  // Select a flow cover C whose total capacity strictly exceeds demand.
  let cover : Array[Int32] = []
  let mut cap_sum = 0.0
  for i = 0; i < n; i = i + 1 {
    if caps[i] > 0.0 {
      cover.push(i)
      cap_sum += caps[i]
      if cap_sum > demand + tol {
        break
      }
    }
  }
  let excess = cap_sum - demand
  if excess <= tol || cover.is_empty() {
    return None
  }
  // Valid simple generalized flow cover inequality:
  // sum_{j in C} x_j + sum_{j in C} max(0, u_j - excess) * (1 - y_j) <= demand
  let terms : Array[(Int32, Double)] = []
  let mut rhs = demand
  let mut lhs = 0.0
  for idx in cover {
    let xid = x_ids[idx]
    let yid = y_ids[idx]
    terms.push((xid, 1.0))
    if xid >= 0 && xid < lp_x.length() {
      lhs += lp_x[xid]
    }
    let coef = caps[idx] - excess
    if coef > 0.0 {
      terms.push((yid, -coef))
      rhs -= coef
      if yid >= 0 && yid < lp_x.length() {
        lhs -= coef * lp_x[yid]
      }
    }
  }
  if lhs > rhs + tol {
    Some({ kind: FlowCover, terms, rhs, })
  } else {
    None
  }
}

///|
/// Outer Approximation (OA) cutting-plane driver for separable convex MINLP:
/// alternates evaluating linearized cuts at candidate integer points and solving the MILP master.
pub fn solve_minlp_oa(
  master : @spec.OptModel,
  nlp_eval : (Array[Double]) -> (Double, Array[Double], Array[Double]),
  max_iters~ : Int32 = 20,
  max_nodes~ : Int32 = 1000,
  tol~ : Double = 1.0e-5,
) -> @spec.SolveResult {
  let work = master.copy()
  let n = work.vars.length()
  let epi = work.add_var("_oa_eta", -1.0e9, 1.0e9, kind=Continuous)
  work.set_obj_coeff(epi, 1.0)
  let mut best_ub = 1.0e300
  let mut best_x = Array::make(n, 0.0)
  let mut lb = -1.0e300
  let mut iters = 0
  let mut status = @spec.OptStatus::MaxIter
  for it = 1; it <= max_iters; it = it + 1 {
    iters = it
    let mres = solve_mip(work, max_nodes~, tol~)
    if mres.status != @spec.OptStatus::Optimal {
      if best_ub < 1.0e299 {
        status = @spec.OptStatus::Optimal
      } else {
        status = mres.status
      }
      break
    }
    lb = mres.objective
    let cand = Array::makei(n, fn(i) { mres.x[i] })
    let (fval, grad, viols) = nlp_eval(cand)
    let mut max_v = 0.0
    for v in viols {
      if v > max_v {
        max_v = v
      }
    }
    if max_v <= tol && fval < best_ub {
      best_ub = fval
      best_x = cand.copy()
    }
    if best_ub - lb <= tol * (1.0 + best_ub.abs()) {
      status = @spec.OptStatus::Optimal
      break
    }
    let terms : Array[(Int32, Double)] = [(epi, -1.0)]
    let mut rhs = -fval
    for i = 0; i < n && i < grad.length(); i = i + 1 {
      terms.push((i, grad[i]))
      rhs += grad[i] * cand[i]
    }
    work.add_constraint("oa_cut_\{it}", terms, Le, rhs)
  }
  {
    status,
    objective: if best_ub < 1.0e299 {
      best_ub
    } else {
      lb
    },
    x: best_x,
    iterations: iters,
    nodes: iters,
  }
}
