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
