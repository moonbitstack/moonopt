///|
/// Warm-start state returned by ADMM operator-splitting QP solver.
#derive(Debug)
pub(all) struct AdmmResult {
  status : @spec.OptStatus
  objective : Double
  x : Array[Double]
  y : Array[Double]
  z : Array[Double]
  iterations : Int32
  primal_res : Double
  dual_res : Double
}

///|
/// Solve `min 0.5 x^T Q x + c^T x  s.t.  l <= A x <= u` via ADMM operator splitting with warm start.
pub fn solve_qp_admm(
  q : Array[Array[Double]],
  c : Array[Double],
  a : Array[Array[Double]],
  l : Array[Double],
  u : Array[Double],
  rho~ : Double = 0.5,
  sigma~ : Double = 1.0e-6,
  max_iter~ : Int32 = 1000,
  tol~ : Double = 1.0e-5,
  warm_x? : Array[Double],
  warm_y? : Array[Double],
) -> AdmmResult {
  let n = c.length()
  let m = a.length()
  let x = match warm_x {
    Some(wx) => wx.copy()
    None => Array::make(n, 0.0)
  }
  let y = match warm_y {
    Some(wy) => wy.copy()
    None => Array::make(m, 0.0)
  }
  let z = Array::makei(m, fn(i) {
    let mut ax = 0.0
    for j = 0; j < n; j = j + 1 {
      ax += a[i][j] * x[j]
    }
    if ax < l[i] {
      l[i]
    } else if ax > u[i] {
      u[i]
    } else {
      ax
    }
  })
  // Factor (Q + sigma*I + rho * A^T A) once for constant rho
  let mat : Array[Array[Double]] = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) {
      let mut val = q[i][j]
      if i == j {
        val += sigma
      }
      for r = 0; r < m; r = r + 1 {
        val += rho * a[r][i] * a[r][j]
      }
      val
    })
  })
  let mut status = @spec.OptStatus::MaxIter
  let mut iters = 0
  let mut p_res = 0.0
  let mut d_res = 0.0
  let chol = @kkt.cholesky(mat) catch {
    _ =>
      return {
        status: @spec.OptStatus::Numerical,
        objective: 0.0,
        x,
        y,
        z,
        iterations: 0,
        primal_res: 1.0e30,
        dual_res: 1.0e30,
      }
  }
  for it = 1; it <= max_iter; it = it + 1 {
    iters = it
    let rhs = Array::makei(n, fn(j) {
      let mut v = sigma * x[j] - c[j]
      for r = 0; r < m; r = r + 1 {
        v += a[r][j] * (rho * z[r] - y[r])
      }
      v
    })
    let x_next = @kkt.cholesky_solve(chol, rhs[:])
    let ax = Array::makei(m, fn(r) {
      let mut s = 0.0
      for j = 0; j < n; j = j + 1 {
        s += a[r][j] * x_next[j]
      }
      s
    })
    let z_prev = z.copy()
    p_res = 0.0
    for r = 0; r < m; r = r + 1 {
      let v = ax[r] + y[r] / rho
      let zn = if v < l[r] { l[r] } else if v > u[r] { u[r] } else { v }
      z[r] = zn
      let pr = (ax[r] - zn).abs()
      if pr > p_res {
        p_res = pr
      }
      y[r] += rho * (ax[r] - zn)
    }
    d_res = 0.0
    for j = 0; j < n; j = j + 1 {
      let mut dr = 0.0
      for r = 0; r < m; r = r + 1 {
        dr += rho * a[r][j] * (z[r] - z_prev[r])
      }
      if dr.abs() > d_res {
        d_res = dr.abs()
      }
    }
    for j = 0; j < n; j = j + 1 {
      x[j] = x_next[j]
    }
    if p_res <= tol && d_res <= tol {
      status = @spec.OptStatus::Optimal
      break
    }
  }
  let mut obj = 0.0
  for i = 0; i < n; i = i + 1 {
    obj += c[i] * x[i]
    for j = 0; j < n; j = j + 1 {
      obj += 0.5 * q[i][j] * x[i] * x[j]
    }
  }
  {
    status,
    objective: obj,
    x,
    y,
    z,
    iterations: iters,
    primal_res: p_res,
    dual_res: d_res,
  }
}

///|
fn build_admm_kkt_csr(
  q : Array[Array[Double]],
  a : Array[Array[Double]],
  sigma : Double,
  rho : Double,
) -> @sparse.Csr {
  let n = q.length()
  let m = a.length()
  let coo = @sparse.Coo::new(n, n)
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < n; j = j + 1 {
      let mut val = q[i][j]
      if i == j {
        val += sigma
      }
      for r = 0; r < m; r = r + 1 {
        val += rho * a[r][i] * a[r][j]
      }
      if val.abs() > 1.0e-15 || i == j {
        coo.push(i, j, val)
      }
    }
  }
  coo.to_csr()
}

///|
/// ADMM convex QP solver with adaptive penalty `rho` updates and `SparseKktSolver` symbolic reuse.
pub fn solve_qp_admm_adaptive(
  q : Array[Array[Double]],
  c : Array[Double],
  a : Array[Array[Double]],
  l : Array[Double],
  u : Array[Double],
  rho_init~ : Double = 0.5,
  sigma~ : Double = 1.0e-6,
  max_iter~ : Int32 = 1000,
  tol~ : Double = 1.0e-5,
  adapt_period~ : Int32 = 25,
  warm_x? : Array[Double],
  warm_y? : Array[Double],
) -> AdmmResult {
  let n = c.length()
  let m = a.length()
  let x = match warm_x {
    Some(wx) => wx.copy()
    None => Array::make(n, 0.0)
  }
  let y = match warm_y {
    Some(wy) => wy.copy()
    None => Array::make(m, 0.0)
  }
  let z = Array::makei(m, fn(i) {
    let mut ax = 0.0
    for j = 0; j < n; j = j + 1 {
      ax += a[i][j] * x[j]
    }
    if ax < l[i] {
      l[i]
    } else if ax > u[i] {
      u[i]
    } else {
      ax
    }
  })
  let mut rho = if rho_init > 1.0e-6 { rho_init } else { 0.5 }
  let solver = @kkt.SparseKktSolver::analyze(
    build_admm_kkt_csr(q, a, sigma, rho),
    kind=Spd,
    dense_crossover=8,
  ) catch {
    _ =>
      return {
        status: @spec.OptStatus::Numerical,
        objective: 0.0,
        x,
        y,
        z,
        iterations: 0,
        primal_res: 1.0e30,
        dual_res: 1.0e30,
      }
  }
  let mut status = @spec.OptStatus::MaxIter
  let mut iters = 0
  let mut p_res = 0.0
  let mut d_res = 0.0
  for it = 1; it <= max_iter; it = it + 1 {
    iters = it
    let rhs = Array::makei(n, fn(j) {
      let mut v = sigma * x[j] - c[j]
      for r = 0; r < m; r = r + 1 {
        v += a[r][j] * (rho * z[r] - y[r])
      }
      v
    })
    let x_next = solver.solve(rhs[:]) catch {
      _ => {
        status = @spec.OptStatus::Numerical
        break
      }
    }
    let ax = Array::makei(m, fn(r) {
      let mut s = 0.0
      for j = 0; j < n; j = j + 1 {
        s += a[r][j] * x_next[j]
      }
      s
    })
    let z_prev = z.copy()
    p_res = 0.0
    for r = 0; r < m; r = r + 1 {
      let v = ax[r] + y[r] / rho
      let zn = if v < l[r] { l[r] } else if v > u[r] { u[r] } else { v }
      z[r] = zn
      let pr = (ax[r] - zn).abs()
      if pr > p_res {
        p_res = pr
      }
      y[r] += rho * (ax[r] - zn)
    }
    d_res = 0.0
    for j = 0; j < n; j = j + 1 {
      let mut dr = 0.0
      for r = 0; r < m; r = r + 1 {
        dr += rho * a[r][j] * (z[r] - z_prev[r])
      }
      if dr.abs() > d_res {
        d_res = dr.abs()
      }
    }
    for j = 0; j < n; j = j + 1 {
      x[j] = x_next[j]
    }
    if p_res <= tol && d_res <= tol {
      status = @spec.OptStatus::Optimal
      break
    }
    if adapt_period > 0 &&
      it % adapt_period == 0 &&
      d_res > 1.0e-12 &&
      p_res > 1.0e-12 {
      let ratio = (p_res / d_res).sqrt()
      let next_rho = if ratio > 2.0 {
        (rho * 2.0).min(1.0e6)
      } else if ratio < 0.5 {
        (rho * 0.5).max(1.0e-4)
      } else {
        rho
      }
      if (next_rho - rho).abs() > 1.0e-12 * rho {
        rho = next_rho
        solver.refactor(build_admm_kkt_csr(q, a, sigma, rho)) catch {
          _ => ()
        }
      }
    }
  }
  let mut obj = 0.0
  for i = 0; i < n; i = i + 1 {
    obj += c[i] * x[i]
    for j = 0; j < n; j = j + 1 {
      obj += 0.5 * q[i][j] * x[i] * x[j]
    }
  }
  {
    status,
    objective: obj,
    x,
    y,
    z,
    iterations: iters,
    primal_res: p_res,
    dual_res: d_res,
  }
}
