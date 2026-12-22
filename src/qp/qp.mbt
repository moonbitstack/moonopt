///|
/// Proximal augmented-Lagrangian dense QP solver suited for repeated warm-started MPC solves.
pub fn solve_qp_prox(
  q : Array[Array[Double]],
  c : Array[Double],
  a : Array[Array[Double]],
  l : Array[Double],
  u : Array[Double],
  rho~ : Double = 1.0,
  max_iter~ : Int32 = 400,
  tol~ : Double = 1.0e-6,
  warm_x? : Array[Double],
) -> @spec.SolveResult {
  let res = @admm.solve_qp_admm(
    q,
    c,
    a,
    l,
    u,
    rho~,
    sigma=1.0e-6,
    max_iter~,
    tol~,
    warm_x?,
  )
  {
    status: res.status,
    objective: res.objective,
    x: res.x,
    iterations: res.iterations,
    nodes: 0,
  }
}

///|
/// Solve an inequality-constrained convex QP `min 0.5 x^T Q x + c^T x s.t. A x <= b`.
pub fn solve_qp_ineq(
  q : Array[Array[Double]],
  c : Array[Double],
  a : Array[Array[Double]],
  b : Array[Double],
  max_iter~ : Int32 = 600,
  tol~ : Double = 1.0e-6,
) -> @spec.SolveResult {
  let l = Array::make(b.length(), -1.0e15)
  solve_qp_prox(q, c, a, l, b, max_iter~, tol~)
}

///|
/// Solution returned by the dense dual active-set QP solver (`DAQP` route) with reusable working set.
#derive(Debug)
pub(all) struct DaqpResult {
  status : @spec.OptStatus
  objective : Double
  x : Array[Double]
  active_set : Array[Int32]
  iterations : Int32
}

///|
/// Solve strictly convex QP `min 0.5 x^T Q x + c^T x  s.t.  l <= A x <= u` via dense dual active-set.
/// Signed active-set entries: `+(i + 1)` denotes upper bound `a_i^T x = u_i`, `-(i + 1)` denotes lower bound `-a_i^T x = -l_i`.
pub fn solve_qp_daqp(
  q : Array[Array[Double]],
  c : Array[Double],
  a : Array[Array[Double]],
  l : Array[Double],
  u : Array[Double],
  warm_active~ : Array[Int32] = [],
  max_iter~ : Int32 = 200,
  tol~ : Double = 1.0e-7,
) -> DaqpResult {
  let n = c.length()
  let m = a.length()
  let chol = @kkt.cholesky(q) catch {
    _ =>
      return {
        status: @spec.OptStatus::Numerical,
        objective: 0.0,
        x: Array::make(n, 0.0),
        active_set: [],
        iterations: 0,
      }
  }
  let neg_c = Array::makei(n, fn(j) { -c[j] })
  let x_u = @kkt.cholesky_solve(chol, neg_c[:])
  let active : Array[Int32] = []
  for sid in warm_active {
    let idx = if sid > 0 { sid - 1 } else { -sid - 1 }
    if idx >= 0 && idx < m {
      active.push(sid)
    }
  }
  let row_vec = fn(sid : Int32) -> (Array[Double], Double) {
    let idx = if sid > 0 { sid - 1 } else { -sid - 1 }
    if sid > 0 {
      (a[idx], u[idx])
    } else {
      (Array::makei(n, fn(j) { -a[idx][j] }), -l[idx])
    }
  }
  let mut x = x_u.copy()
  let mut iters = 0
  let mut status = @spec.OptStatus::MaxIter
  for it = 1; it <= max_iter; it = it + 1 {
    iters = it
    let k = active.length()
    let lam : Array[Double] = []
    if k == 0 {
      x = x_u.copy()
    } else {
      let w_rows : Array[Array[Double]] = []
      let w_rhs : Array[Double] = []
      let qinv_at : Array[Array[Double]] = []
      for sid in active {
        let (rvec, brhs) = row_vec(sid)
        w_rows.push(rvec)
        w_rhs.push(brhs)
        qinv_at.push(@kkt.cholesky_solve(chol, rvec[:]))
      }
      let gram : Array[Array[Double]] = Array::makei(k, fn(p) {
        Array::makei(k, fn(qq) {
          let mut s = 0.0
          for j = 0; j < n; j = j + 1 {
            s += w_rows[p][j] * qinv_at[qq][j]
          }
          if p == qq {
            s + 1.0e-12
          } else {
            s
          }
        })
      })
      let d_rhs = Array::makei(k, fn(p) {
        let mut ax = 0.0
        for j = 0; j < n; j = j + 1 {
          ax += w_rows[p][j] * x_u[j]
        }
        ax - w_rhs[p]
      })
      let solved_lam = @kkt.solve_dense(gram, d_rhs[:]) catch {
        _ => {
          let _ = active.pop()
          continue
        }
      }
      for v in solved_lam {
        lam.push(v)
      }
      x = x_u.copy()
      for p = 0; p < k; p = p + 1 {
        for j = 0; j < n; j = j + 1 {
          x[j] -= qinv_at[p][j] * lam[p]
        }
      }
    }
    // Check dual feasibility first (drop most negative multiplier).
    let mut worst_lam = -tol
    let mut drop_pos = -1
    for p = 0; p < lam.length(); p = p + 1 {
      if lam[p] < worst_lam {
        worst_lam = lam[p]
        drop_pos = p
      }
    }
    if drop_pos >= 0 {
      let _ = active.remove(drop_pos)
      continue
    }
    // Check primal feasibility across all constraints (add most violated bound).
    let mut max_viol = tol
    let mut add_sid = 0
    for i = 0; i < m; i = i + 1 {
      let mut ax = 0.0
      for j = 0; j < n; j = j + 1 {
        ax += a[i][j] * x[j]
      }
      let vu = ax - u[i]
      let vl = l[i] - ax
      if vu > max_viol {
        max_viol = vu
        add_sid = i + 1
      }
      if vl > max_viol {
        max_viol = vl
        add_sid = -(i + 1)
      }
    }
    if add_sid == 0 {
      status = @spec.OptStatus::Optimal
      break
    }
    // Remove opposite bound of the same row if present.
    let target_idx = if add_sid > 0 { add_sid - 1 } else { -add_sid - 1 }
    let mut replaced = false
    for p = 0; p < active.length(); p = p + 1 {
      let cur_idx = if active[p] > 0 { active[p] - 1 } else { -active[p] - 1 }
      if cur_idx == target_idx {
        active[p] = add_sid
        replaced = true
        break
      }
    }
    if !replaced {
      active.push(add_sid)
    }
  }
  let mut obj = 0.0
  for i = 0; i < n; i = i + 1 {
    obj += c[i] * x[i]
    for j = 0; j < n; j = j + 1 {
      obj += 0.5 * q[i][j] * x[i] * x[j]
    }
  }
  { status, objective: obj, x, active_set: active, iterations: iters, }
}
