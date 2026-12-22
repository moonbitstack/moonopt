// Copyright 2026 Leo Cheng
// SPDX-License-Identifier: Apache-2.0

///|
/// Decomposition solver summary containing optimal objective, primal vector, and iteration count.
#derive(Debug)
pub(all) struct DecompResult {
  status : @spec.OptStatus
  objective : Double
  x : Array[Double]
  y : Array[Double]
  cuts : Int32
  iterations : Int32
}

///|
/// Solve a two-block linear program `min c^T x + d^T y` s.t. `T x + W y >= h`, `A x <= b`,
/// `y >= 0` using classical Benders decomposition with optimality and feasibility cuts.
pub fn solve_benders(
  c : Array[Double],
  d : Array[Double],
  a : Array[Array[Double]],
  b : Array[Double],
  t_mat : Array[Array[Double]],
  w_mat : Array[Array[Double]],
  h : Array[Double],
  x_lb : Array[Double],
  x_ub : Array[Double],
  is_int~ : Array[Bool] = [],
  max_iter~ : Int32 = 40,
  tol~ : Double = 1.0e-5,
) -> DecompResult {
  let nx = c.length()
  let ny = d.length()
  let m = h.length()
  let master = @spec.OptModel::new(sense=Minimize)
  for i = 0; i < nx; i = i + 1 {
    let kind = if i < is_int.length() && is_int[i] {
      @spec.VarKind::Integer
    } else {
      @spec.VarKind::Continuous
    }
    let id = master.add_var("x_\{i}", x_lb[i], x_ub[i], kind~)
    master.set_obj_coeff(id, c[i])
  }
  let theta = master.add_var("_theta", -1.0e6, 1.0e9, kind=Continuous)
  master.set_obj_coeff(theta, 1.0)
  for ri = 0; ri < a.length(); ri = ri + 1 {
    let terms : Array[(Int32, Double)] = []
    for j = 0; j < nx && j < a[ri].length(); j = j + 1 {
      if a[ri][j] != 0.0 {
        terms.push((j, a[ri][j]))
      }
    }
    master.add_constraint("m_\{ri}", terms, Le, b[ri])
  }

  let mut best_ub = 1.0e300
  let mut best_x = Array::make(nx, 0.0)
  let mut best_y = Array::make(ny, 0.0)
  let mut cuts = 0
  let mut iters = 0
  let mut status = @spec.OptStatus::MaxIter

  for it = 1; it <= max_iter; it = it + 1 {
    iters = it
    let mres = if is_int.any(fn(flag) { flag }) {
      solve_mip(master, max_nodes=1000, tol~)
    } else {
      @simplex.solve_lp(master, tol~)
    }
    if mres.status != @spec.OptStatus::Optimal {
      status = mres.status
      break
    }
    let x = Array::makei(nx, fn(i) { mres.x[i] })
    let theta_val = mres.x[theta]
    let lb = mres.objective

    // Compute rhs_sub = h - T * x
    let rhs_sub = Array::makei(m, fn(i) {
      let mut s = h[i]
      for j = 0; j < nx && j < t_mat[i].length(); j = j + 1 {
        s -= t_mat[i][j] * x[j]
      }
      s
    })

    // Solve dual subproblem directly: max u^T rhs_sub s.t. W^T u <= d, u >= 0
    // (gives both optimal objective and exact dual multipliers u for Benders cut).
    let dual_m = @spec.OptModel::new(sense=Maximize)
    for i = 0; i < m; i = i + 1 {
      let uid = dual_m.add_var("u_\{i}", 0.0, 1.0e6)
      dual_m.set_obj_coeff(uid, rhs_sub[i])
    }
    for j = 0; j < ny; j = j + 1 {
      let terms : Array[(Int32, Double)] = []
      for i = 0; i < m; i = i + 1 {
        if j < w_mat[i].length() && w_mat[i][j] != 0.0 {
          terms.push((i, w_mat[i][j]))
        }
      }
      dual_m.add_constraint("d_\{j}", terms, Le, d[j])
    }
    let dres = @simplex.solve_lp(dual_m, tol~)
    if dres.status == @spec.OptStatus::Unbounded {
      // Feasibility cut from ray proxy on bounded dual box.
      let u = Array::makei(m, fn(i) { dres.x[i] })
      let cut_terms : Array[(Int32, Double)] = []
      let mut uh = 0.0
      for i = 0; i < m; i = i + 1 {
        uh += u[i] * h[i]
        for j = 0; j < nx && j < t_mat[i].length(); j = j + 1 {
          if u[i] * t_mat[i][j] != 0.0 {
            cut_terms.push((j, u[i] * t_mat[i][j]))
          }
        }
      }
      master.add_constraint("bfeas_\{it}", cut_terms, Ge, uh)
      cuts += 1
      continue
    }
    if dres.status != @spec.OptStatus::Optimal {
      status = @spec.OptStatus::Infeasible
      break
    }
    let u = Array::makei(m, fn(i) { dres.x[i] })
    let sub_obj = dres.objective
    // Also recover primal y for reporting
    let prim_m = @spec.OptModel::new(sense=Minimize)
    for j = 0; j < ny; j = j + 1 {
      let yid = prim_m.add_var("y_\{j}", 0.0, 1.0e9)
      prim_m.set_obj_coeff(yid, d[j])
    }
    for i = 0; i < m; i = i + 1 {
      let terms : Array[(Int32, Double)] = []
      for j = 0; j < ny && j < w_mat[i].length(); j = j + 1 {
        if w_mat[i][j] != 0.0 {
          terms.push((j, w_mat[i][j]))
        }
      }
      prim_m.add_constraint("p_\{i}", terms, Ge, rhs_sub[i])
    }
    let pres = @simplex.solve_lp(prim_m, tol~)
    let mut cx = 0.0
    for j = 0; j < nx; j = j + 1 {
      cx += c[j] * x[j]
    }
    let total = cx + sub_obj
    if total < best_ub {
      best_ub = total
      best_x = x
      if pres.status == @spec.OptStatus::Optimal {
        best_y = Array::makei(ny, fn(j) { pres.x[j] })
      }
    }
    if best_ub - lb <= tol * (1.0 + best_ub.abs()) || sub_obj <= theta_val + tol {
      status = @spec.OptStatus::Optimal
      break
    }
    // Optimality cut: theta >= u^T (h - T x)  <=>  theta + (u^T T) x >= u^T h
    let cut_terms : Array[(Int32, Double)] = [(theta, 1.0)]
    let mut uh = 0.0
    for i = 0; i < m; i = i + 1 {
      uh += u[i] * h[i]
      for j = 0; j < nx && j < t_mat[i].length(); j = j + 1 {
        let coeff = u[i] * t_mat[i][j]
        if coeff != 0.0 {
          cut_terms.push((j, coeff))
        }
      }
    }
    master.add_constraint("bopt_\{it}", cut_terms, Ge, uh)
    cuts += 1
  }
  {
    status,
    objective: if best_ub < 1.0e299 {
      best_ub
    } else {
      0.0
    },
    x: best_x,
    y: best_y,
    cuts,
    iterations: iters,
  }
}

///|
/// Logic-based Benders decomposition loop alternating a combinatorial master MILP
/// with a user-supplied subproblem checker returning `Ok(cost)` or `Err(no_good_cut)`.
pub fn solve_logic_benders(
  master : @spec.OptModel,
  check_sub : (Array[Double]) -> Result[
    Double,
    (Array[(Int32, Double)], @spec.RelOp, Double),
  ],
  max_iter~ : Int32 = 30,
  tol~ : Double = 1.0e-5,
) -> @spec.SolveResult {
  let work = master.copy()
  let mut iters = 0
  for it = 1; it <= max_iter; it = it + 1 {
    iters = it
    let res = solve_mip(work, max_nodes=1000, tol~)
    if res.status != @spec.OptStatus::Optimal {
      return res
    }
    match check_sub(res.x) {
      Ok(_cost) =>
        return {
          status: @spec.OptStatus::Optimal,
          objective: res.objective,
          x: res.x,
          iterations: iters,
          nodes: res.nodes,
        }
      Err((terms, op, rhs)) => work.add_constraint("lbbd_\{it}", terms, op, rhs)
    }
  }
  {
    status: @spec.OptStatus::MaxIter,
    objective: 0.0,
    x: [],
    iterations: iters,
    nodes: 0,
  }
}

///|
/// Dantzig-Wolfe column-generation master/pricing loop for linear programs with linking rows.
/// `initial_cols` supplies feasible columns `(cost, link_col_vec)`; `pricing` receives the
/// linking dual vector `pi` and returns `Some((col_cost, col_vec))` with negative reduced cost.
pub fn solve_dantzig_wolfe(
  rhs : Array[Double],
  initial_cols : Array[(Double, Array[Double])],
  pricing : (Array[Double]) -> (Double, Array[Double])?,
  max_iter~ : Int32 = 50,
  tol~ : Double = 1.0e-6,
) -> @spec.SolveResult {
  let m = rhs.length()
  let cols = initial_cols.copy()
  if cols.is_empty() {
    return {
      status: @spec.OptStatus::Infeasible,
      objective: 0.0,
      x: [],
      iterations: 0,
      nodes: 0,
    }
  }
  let mut last_obj = 0.0
  let mut last_x : Array[Double] = []
  let mut iters = 0
  for it = 1; it <= max_iter; it = it + 1 {
    iters = it
    let rmp = @spec.OptModel::new(sense=Minimize)
    for j = 0; j < cols.length(); j = j + 1 {
      let id = rmp.add_var("lam_\{j}", 0.0, 1.0e9)
      rmp.set_obj_coeff(id, cols[j].0)
    }
    for i = 0; i < m; i = i + 1 {
      let terms : Array[(Int32, Double)] = []
      for j = 0; j < cols.length(); j = j + 1 {
        if i < cols[j].1.length() && cols[j].1[i] != 0.0 {
          terms.push((j, cols[j].1[i]))
        }
      }
      rmp.add_constraint("link_\{i}", terms, Ge, rhs[i])
    }
    let res = @simplex.solve_lp(rmp, tol~)
    if res.status != @spec.OptStatus::Optimal {
      return res
    }
    last_obj = res.objective
    last_x = res.x
    // Solve RMP dual to extract exact simplex multipliers pi >= 0 for pricing.
    let dual = @spec.OptModel::new(sense=Maximize)
    for i = 0; i < m; i = i + 1 {
      let pid = dual.add_var("pi_\{i}", 0.0, 1.0e6)
      dual.set_obj_coeff(pid, rhs[i])
    }
    for j = 0; j < cols.length(); j = j + 1 {
      let terms : Array[(Int32, Double)] = []
      for i = 0; i < m; i = i + 1 {
        if i < cols[j].1.length() && cols[j].1[i] != 0.0 {
          terms.push((i, cols[j].1[i]))
        }
      }
      dual.add_constraint("dc_\{j}", terms, Le, cols[j].0)
    }
    let dres = @simplex.solve_lp(dual, tol~)
    if dres.status != @spec.OptStatus::Optimal {
      break
    }
    let pi = Array::makei(m, fn(i) { dres.x[i] })
    match pricing(pi) {
      Some((col_cost, col_vec)) => {
        let mut rc = col_cost
        for i = 0; i < m && i < col_vec.length(); i = i + 1 {
          rc -= pi[i] * col_vec[i]
        }
        if rc >= -tol {
          return {
            status: @spec.OptStatus::Optimal,
            objective: last_obj,
            x: last_x,
            iterations: iters,
            nodes: cols.length(),
          }
        }
        cols.push((col_cost, col_vec))
      }
      None =>
        return {
          status: @spec.OptStatus::Optimal,
          objective: last_obj,
          x: last_x,
          iterations: iters,
          nodes: cols.length(),
        }
    }
  }
  {
    status: @spec.OptStatus::Optimal,
    objective: last_obj,
    x: last_x,
    iterations: iters,
    nodes: cols.length(),
  }
}
