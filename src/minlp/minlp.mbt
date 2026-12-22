// Copyright 2026 Leo Cheng
// SPDX-License-Identifier: Apache-2.0

///|
/// Bilinear term `coeff * x_i * x_j` tracked for McCormick convex envelope relaxation.
#derive(Eq, Debug)
pub(all) struct BilinearTerm {
  var_i : Int32
  var_j : Int32
  coeff : Double
}

///|
/// Exact McCormick convex and concave envelope bounds for auxiliary variable `w = x * y`
/// over `[x_lo, x_hi] x [y_lo, y_hi]`: returns 4 linear `<=` constraints on `(x, y, w)`.
pub fn mccormick_relax(
  x_lo : Double,
  x_hi : Double,
  y_lo : Double,
  y_hi : Double,
) -> (Array[(Double, Double, Double, Double)], @iv.Iv) {
  let xi = @iv.Iv::new(x_lo, x_hi)
  let yi = @iv.Iv::new(y_lo, y_hi)
  let wi = xi.mul(yi)
  // w >= y_lo*x + x_lo*y - x_lo*y_lo  <=>  y_lo*x + x_lo*y - w <= x_lo*y_lo
  // w >= y_hi*x + x_hi*y - x_hi*y_hi  <=>  y_hi*x + x_hi*y - w <= x_hi*y_hi
  // w <= y_hi*x + x_lo*y - x_lo*y_hi  <=> -y_hi*x - x_lo*y + w <= -x_lo*y_hi
  // w <= y_lo*x + x_hi*y - x_hi*y_lo  <=> -y_lo*x - x_hi*y + w <= -x_hi*y_lo
  let cuts : Array[(Double, Double, Double, Double)] = [
    (y_lo, x_lo, -1.0, x_lo * y_lo),
    (y_hi, x_hi, -1.0, x_hi * y_hi),
    (-y_hi, -x_lo, 1.0, -x_lo * y_hi),
    (-y_lo, -x_hi, 1.0, -x_hi * y_lo),
  ]
  (cuts, wi)
}

///|
/// Nonconvex bilinear/linear optimization problem solved by deterministic spatial branch-and-bound.
pub struct BilinearProblem {
  lin_obj : Array[Double]
  obj_terms : Array[BilinearTerm]
  lb : Array[Double]
  ub : Array[Double]
  lin_constraints : Array[(Array[(Int32, Double)], @spec.RelOp, Double)]
  bilin_constraints : Array[
    (Array[(Int32, Double)], Array[BilinearTerm], @spec.RelOp, Double),
  ]
}

///|
/// Construct a `BilinearProblem` over box `[lb, ub]`.
pub fn BilinearProblem::new(
  lin_obj : Array[Double],
  obj_terms : Array[BilinearTerm],
  lb : Array[Double],
  ub : Array[Double],
  lin_constraints~ : Array[(Array[(Int32, Double)], @spec.RelOp, Double)] = [],
  bilin_constraints~ : Array[
    (Array[(Int32, Double)], Array[BilinearTerm], @spec.RelOp, Double),
  ] = [],
) -> BilinearProblem {
  { lin_obj, obj_terms, lb, ub, lin_constraints, bilin_constraints, }
}

///|
/// Evaluate the true objective value at point `x`.
pub fn BilinearProblem::eval_obj(
  self : BilinearProblem,
  x : ArrayView[Double],
) -> Double {
  let mut val = 0.0
  for i = 0; i < self.lin_obj.length() && i < x.length(); i = i + 1 {
    val += self.lin_obj[i] * x[i]
  }
  for t in self.obj_terms {
    val += t.coeff * x[t.var_i] * x[t.var_j]
  }
  val
}

///|
fn BilinearProblem::is_feasible(
  self : BilinearProblem,
  x : ArrayView[Double],
  tol : Double,
) -> Bool {
  for i = 0; i < self.lb.length(); i = i + 1 {
    if x[i] < self.lb[i] - tol || x[i] > self.ub[i] + tol {
      return false
    }
  }
  for c in self.lin_constraints {
    let mut lhs = 0.0
    for term in c.0 {
      lhs += term.1 * x[term.0]
    }
    let ok = match c.1 {
      @spec.RelOp::Le => lhs <= c.2 + tol
      @spec.RelOp::Ge => lhs >= c.2 - tol
      @spec.RelOp::Eq => (lhs - c.2).abs() <= tol
    }
    if !ok {
      return false
    }
  }
  for c in self.bilin_constraints {
    let mut lhs = 0.0
    for term in c.0 {
      lhs += term.1 * x[term.0]
    }
    for term in c.1 {
      lhs += term.coeff * x[term.var_i] * x[term.var_j]
    }
    let ok = match c.2 {
      @spec.RelOp::Le => lhs <= c.3 + tol
      @spec.RelOp::Ge => lhs >= c.3 - tol
      @spec.RelOp::Eq => (lhs - c.3).abs() <= tol
    }
    if !ok {
      return false
    }
  }
  true
}

///|
/// Result of global spatial branch-and-bound containing certified lower/upper bounds and gap.
#derive(Debug)
pub(all) struct GlobalResult {
  status : @spec.OptStatus
  lower_bound : Double
  upper_bound : Double
  gap : Double
  x : Array[Double]
  nodes : Int32
}

///|
priv struct BoxNode {
  lb : Array[Double]
  ub : Array[Double]
  lower : Double
}

///|
fn solve_mccormick_relax(
  prob : BilinearProblem,
  lb : Array[Double],
  ub : Array[Double],
  tol : Double,
) -> (Double, Array[Double])? {
  let n = prob.lin_obj.length()
  let m = @spec.OptModel::new(sense=Minimize)
  for i = 0; i < n; i = i + 1 {
    let id = m.add_var("x_\{i}", lb[i], ub[i])
    m.set_obj_coeff(id, prob.lin_obj[i])
  }
  // Collect all unique bilinear pairs (i <= j).
  let pair_map : Map[(Int32, Int32), Int32] = Map([])
  let add_pair = fn(vi : Int32, vj : Int32) -> Int32 {
    let key = if vi <= vj { (vi, vj) } else { (vj, vi) }
    match pair_map.get(key) {
      Some(wid) => wid
      None => {
        let (cuts, wi) = mccormick_relax(
          lb[key.0],
          ub[key.0],
          lb[key.1],
          ub[key.1],
        )
        let wid = m.add_var("w_\{key.0}_\{key.1}", wi.lo, wi.hi)
        for cut_idx = 0; cut_idx < cuts.length(); cut_idx = cut_idx + 1 {
          let (cx, cy, cw, rhs) = cuts[cut_idx]
          let terms : Array[(Int32, Double)] = if key.0 == key.1 {
            [(key.0, cx + cy), (wid, cw)]
          } else {
            [(key.0, cx), (key.1, cy), (wid, cw)]
          }
          m.add_constraint("mc_\{wid}_\{cut_idx}", terms, Le, rhs)
        }
        pair_map[key] = wid
        wid
      }
    }
  }
  for t in prob.obj_terms {
    let wid = add_pair(t.var_i, t.var_j)
    m.set_obj_coeff(wid, m.lin_obj[wid] + t.coeff)
  }
  for ri = 0; ri < prob.lin_constraints.length(); ri = ri + 1 {
    let c = prob.lin_constraints[ri]
    m.add_constraint("lc_\{ri}", c.0, c.1, c.2)
  }
  for ri = 0; ri < prob.bilin_constraints.length(); ri = ri + 1 {
    let c = prob.bilin_constraints[ri]
    let terms = c.0.copy()
    for t in c.1 {
      let wid = add_pair(t.var_i, t.var_j)
      terms.push((wid, t.coeff))
    }
    m.add_constraint("bc_\{ri}", terms, c.2, c.3)
  }
  let res = @simplex.solve_lp(m, tol~)
  if res.status == @spec.OptStatus::Optimal {
    Some((res.objective, Array::makei(n, fn(i) { res.x[i] })))
  } else {
    None
  }
}

///|
/// Solve a nonconvex bilinear problem to certified global optimality using McCormick envelopes
/// and interval-guided spatial branch-and-bound.
pub fn solve_global_minlp(
  prob : BilinearProblem,
  max_nodes~ : Int32 = 300,
  tol~ : Double = 1.0e-3,
) -> GlobalResult {
  let n = prob.lin_obj.length()
  let queue : Array[BoxNode] = []
  let mut best_ub = 1.0e300
  let mut best_x = Array::makei(n, fn(i) { 0.5 * (prob.lb[i] + prob.ub[i]) })
  let mut nodes = 0

  match solve_mccormick_relax(prob, prob.lb, prob.ub, tol * 0.1) {
    Some((rlb, rx)) => {
      if prob.is_feasible(rx[:], tol) {
        let fv = prob.eval_obj(rx[:])
        if fv < best_ub {
          best_ub = fv
          best_x = rx
        }
      }
      queue.push({ lb: prob.lb.copy(), ub: prob.ub.copy(), lower: rlb, })
    }
    None =>
      return {
        status: @spec.OptStatus::Infeasible,
        lower_bound: 0.0,
        upper_bound: 0.0,
        gap: 0.0,
        x: best_x,
        nodes: 1,
      }
  }

  let mut global_lb = queue[0].lower
  let mut min_pruned_lb = 1.0e300
  while !queue.is_empty() && nodes < max_nodes {
    // Best-first selection: pick node with smallest lower bound.
    let mut best_i = 0
    for i = 1; i < queue.length(); i = i + 1 {
      if queue[i].lower < queue[best_i].lower {
        best_i = i
      }
    }
    let node = queue.remove(best_i)
    nodes += 1
    global_lb = node.lower
    if best_ub - global_lb <= tol * (1.0 + best_ub.abs()) {
      break
    }
    // Check midpoint incumbent.
    let mid = Array::makei(n, fn(i) { 0.5 * (node.lb[i] + node.ub[i]) })
    if prob.is_feasible(mid[:], tol) {
      let mv = prob.eval_obj(mid[:])
      if mv < best_ub {
        best_ub = mv
        best_x = mid
      }
    }
    if best_ub - node.lower <= tol * (1.0 + best_ub.abs()) {
      if node.lower < min_pruned_lb {
        min_pruned_lb = node.lower
      }
      continue
    }
    // Branch on widest variable involved in any bilinear term.
    let mut bvar = -1
    let mut max_w = -1.0
    for t in prob.obj_terms {
      let wi = node.ub[t.var_i] - node.lb[t.var_i]
      if wi > max_w {
        max_w = wi
        bvar = t.var_i
      }
      let wj = node.ub[t.var_j] - node.lb[t.var_j]
      if wj > max_w {
        max_w = wj
        bvar = t.var_j
      }
    }
    for c in prob.bilin_constraints {
      for t in c.1 {
        let wi = node.ub[t.var_i] - node.lb[t.var_i]
        if wi > max_w {
          max_w = wi
          bvar = t.var_i
        }
        let wj = node.ub[t.var_j] - node.lb[t.var_j]
        if wj > max_w {
          max_w = wj
          bvar = t.var_j
        }
      }
    }
    if bvar < 0 || max_w <= tol * 1.0e-2 {
      continue
    }
    let split = 0.5 * (node.lb[bvar] + node.ub[bvar])
    for side = 0; side < 2; side = side + 1 {
      let clb = node.lb.copy()
      let cub = node.ub.copy()
      if side == 0 {
        cub[bvar] = split
      } else {
        clb[bvar] = split
      }
      match solve_mccormick_relax(prob, clb, cub, tol * 0.1) {
        Some((clow, rx)) => {
          if prob.is_feasible(rx[:], tol) {
            let fv = prob.eval_obj(rx[:])
            if fv < best_ub {
              best_ub = fv
              best_x = rx
            }
          }
          if clow < best_ub - tol {
            queue.push({ lb: clb, ub: cub, lower: clow, })
          } else if clow < min_pruned_lb {
            min_pruned_lb = clow
          }
        }
        None => ()
      }
    }
  }
  if queue.is_empty() && best_ub < 1.0e299 {
    global_lb = if min_pruned_lb < best_ub { min_pruned_lb } else { best_ub }
  } else {
    for node in queue {
      if node.lower < global_lb {
        global_lb = node.lower
      }
    }
    if min_pruned_lb < global_lb {
      global_lb = min_pruned_lb
    }
  }
  let gap = if best_ub < 1.0e299 {
    if best_ub - global_lb > 0.0 {
      best_ub - global_lb
    } else {
      0.0
    }
  } else {
    1.0e300
  }
  {
    status: if best_ub < 1.0e299 && gap <= tol * (1.0 + best_ub.abs()) {
      @spec.OptStatus::Optimal
    } else {
      @spec.OptStatus::MaxIter
    },
    lower_bound: global_lb,
    upper_bound: best_ub,
    gap,
    x: best_x,
    nodes,
  }
}
