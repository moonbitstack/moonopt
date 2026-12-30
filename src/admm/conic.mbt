///|
/// Cone specification for homogeneous conic ADMM (`SCS`-style operator splitting).
#derive(Eq, Debug)
pub(all) enum ConicAdmmCone {
  Zero(Int32)
  NonNeg(Int32)
  Soc(Int32)
  Exp
  Power(Double)
}

///|
fn admm_cone_dim(c : ConicAdmmCone) -> Int32 {
  match c {
    Zero(k) | NonNeg(k) | Soc(k) => k
    Exp | Power(_) => 3
  }
}

///|
/// Project vector `v` onto the dual cone block `K*` via Moreau decomposition
/// `proj_{K*}(v) = v + proj_K(-v)`.
fn project_dual_block(
  c : ConicAdmmCone,
  v : ArrayView[Double],
) -> Array[Double] {
  let neg = Array::makei(v.length(), fn(i) { -v[i] })
  let pk = match c {
    Zero(k) => @cone.Cone::project(@cone.ZeroCone::new(k), neg[:])
    NonNeg(k) => @cone.Cone::project(@cone.NonNegCone::new(k), neg[:])
    Soc(k) => @cone.Cone::project(@cone.SecondOrderCone::new(k), neg[:])
    Exp => @cone.Cone::project(@cone.ExpCone::new(), neg[:])
    Power(a) => @cone.Cone::project(@cone.PowerCone::new(a), neg[:])
  }
  Array::makei(v.length(), fn(i) { v[i] + pk[i] })
}

///|
/// Result returned by homogeneous conic ADMM (`solve_conic_admm`).
#derive(Debug)
pub(all) struct ConicAdmmResult {
  status : @spec.OptStatus
  objective : Double
  x : Array[Double]
  y : Array[Double]
  s : Array[Double]
  iterations : Int32
  primal_res : Double
  dual_res : Double
  gap : Double
}

///|
/// SCS-style homogeneous self-dual conic ADMM solver for:
/// `min c^T x  s.t.  A x + s = b,  s in K`
/// where `K` is a Cartesian product of `Zero`, `NonNeg`, `Soc`, `Exp`, and `Power` cones.
/// Uses a single pre-factored sparse/dense KKT system with optional over-relaxation `alpha`.
pub fn solve_conic_admm(
  c : Array[Double],
  a : Array[Array[Double]],
  b : Array[Double],
  cones : Array[ConicAdmmCone],
  rho~ : Double = 1.0,
  alpha~ : Double = 1.5,
  max_iter~ : Int32 = 2000,
  tol~ : Double = 1.0e-5,
) -> ConicAdmmResult {
  let n = c.length()
  let m = b.length()
  let mut total_k = 0
  for blk in cones {
    total_k += admm_cone_dim(blk)
  }
  if total_k != m || a.length() != m {
    return {
      status: @spec.OptStatus::Numerical,
      objective: 0.0,
      x: Array::make(n, 0.0),
      y: Array::make(m, 0.0),
      s: Array::make(m, 0.0),
      iterations: 0,
      primal_res: 1.0e30,
      dual_res: 1.0e30,
      gap: 1.0e30,
    }
  }
  let dim = n + m + 1
  // Homogeneous embedding state u = (x, y, tau), dual slack v = (0, s, kappa)
  let u = Array::make(dim, 0.0)
  u[n + m] = 1.0
  let v = Array::make(dim, 0.0)
  v[n + m] = 0.0
  // Assemble symmetric regularized projection matrix M = [I_n, A^T; -A, I_m] reduced to
  // (I_n + A^T A) via block elimination, factored once.
  let mat = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) {
      let mut val = if i == j { 1.0 + 1.0e-9 } else { 0.0 }
      for r = 0; r < m; r = r + 1 {
        val += a[r][i] * a[r][j]
      }
      val
    })
  })
  let chol = @kkt.cholesky(mat) catch {
    _ =>
      return {
        status: @spec.OptStatus::Numerical,
        objective: 0.0,
        x: Array::make(n, 0.0),
        y: Array::make(m, 0.0),
        s: Array::make(m, 0.0),
        iterations: 0,
        primal_res: 1.0e30,
        dual_res: 1.0e30,
        gap: 1.0e30,
      }
  }
  let solve_lin = fn(
    rx : Array[Double],
    ry : Array[Double],
  ) -> (Array[Double], Array[Double]) {
    let rhs = Array::makei(n, fn(j) {
      let mut s = rx[j]
      for r = 0; r < m; r = r + 1 {
        s -= a[r][j] * ry[r]
      }
      s
    })
    let wx = @kkt.cholesky_solve(chol, rhs[:])
    let wy = Array::makei(m, fn(r) {
      let mut ax = 0.0
      for j = 0; j < n; j = j + 1 {
        ax += a[r][j] * wx[j]
      }
      ry[r] + ax
    })
    (wx, wy)
  }
  let h_x = c.copy()
  let h_y = Array::makei(m, fn(r) { -b[r] })
  let (gx, gy) = solve_lin(h_x, h_y)
  let mut htg = 0.0
  for j = 0; j < n; j = j + 1 {
    htg += c[j] * gx[j]
  }
  for r = 0; r < m; r = r + 1 {
    htg -= b[r] * gy[r]
  }
  let denom = 1.0 + htg
  let _ = rho
  let mut status = @spec.OptStatus::MaxIter
  let mut iters = 0
  let mut p_res = 0.0
  let mut d_res = 0.0
  let mut gap = 0.0
  let mut b_norm = 0.0
  for r = 0; r < m; r = r + 1 {
    b_norm += b[r] * b[r]
  }
  b_norm = b_norm.sqrt()
  let mut c_norm = 0.0
  for j = 0; j < n; j = j + 1 {
    c_norm += c[j] * c[j]
  }
  c_norm = c_norm.sqrt()
  for it = 1; it <= max_iter; it = it + 1 {
    iters = it
    let rx = Array::makei(n, fn(j) { u[j] + v[j] })
    let ry = Array::makei(m, fn(r) { u[n + r] + v[n + r] })
    let rt = u[n + m] + v[n + m]
    let (qx, qy) = solve_lin(rx, ry)
    // Apply Sherman-Morrison update for homogeneous row/column (-c^T, b^T)
    let mut num = 0.0
    for j = 0; j < n; j = j + 1 {
      num += c[j] * qx[j]
    }
    for r = 0; r < m; r = r + 1 {
      num -= b[r] * qy[r]
    }
    num -= rt
    let scale = if denom.abs() > 1.0e-15 { num / denom } else { 0.0 }
    let ut_x = Array::makei(n, fn(j) { qx[j] - gx[j] * scale })
    let ut_y = Array::makei(m, fn(r) { qy[r] - gy[r] * scale })
    let ut_t = rt + (num - scale * htg)
    let mut tau_raw = ut_t
    if tau_raw.abs() < 1.0e-30 {
      tau_raw = 0.0
    }
    let ut_t_proj = {
      let mut hdot = 0.0
      for j = 0; j < n; j = j + 1 {
        hdot -= c[j] * ut_x[j]
      }
      for r = 0; r < m; r = r + 1 {
        hdot += b[r] * ut_y[r]
      }
      rt + hdot
    }
    let _ = tau_raw
    // Over-relaxation
    let uh_x = Array::makei(n, fn(j) { alpha * ut_x[j] + (1.0 - alpha) * u[j] })
    let uh_y = Array::makei(m, fn(r) {
      alpha * ut_y[r] + (1.0 - alpha) * u[n + r]
    })
    let uh_t = alpha * ut_t_proj + (1.0 - alpha) * u[n + m]
    // Dual cone projection per block
    let u_next_y = Array::make(m, 0.0)
    let mut off = 0
    for blk in cones {
      let k = admm_cone_dim(blk)
      let tmp = Array::makei(k, fn(i) { uh_y[off + i] - v[n + off + i] })
      let py = project_dual_block(blk, tmp[:])
      for i = 0; i < k; i = i + 1 {
        u_next_y[off + i] = py[i]
      }
      off += k
    }
    let u_next_t = if uh_t - v[n + m] > 0.0 { uh_t - v[n + m] } else { 0.0 }
    for j = 0; j < n; j = j + 1 {
      u[j] = uh_x[j] - v[j]
      v[j] += u[j] - uh_x[j]
    }
    for r = 0; r < m; r = r + 1 {
      u[n + r] = u_next_y[r]
      v[n + r] += u[n + r] - uh_y[r]
    }
    u[n + m] = u_next_t
    v[n + m] += u[n + m] - uh_t
    // Convergence check every 10 iterations
    if it % 10 == 0 || it == max_iter {
      let tau = u[n + m]
      let kappa = v[n + m]
      if tau > 1.0e-12 {
        let inv_t = 1.0 / tau
        let mut pr = 0.0
        let mut dr = 0.0
        let mut cx = 0.0
        let mut by = 0.0
        for r = 0; r < m; r = r + 1 {
          let mut ax = 0.0
          for j = 0; j < n; j = j + 1 {
            ax += a[r][j] * u[j] * inv_t
          }
          let diff = ax + v[n + r] * inv_t - b[r]
          pr += diff * diff
          by += b[r] * u[n + r] * inv_t
        }
        for j = 0; j < n; j = j + 1 {
          let mut aty = 0.0
          for r = 0; r < m; r = r + 1 {
            aty += a[r][j] * u[n + r] * inv_t
          }
          let diff = aty + c[j]
          dr += diff * diff
          cx += c[j] * u[j] * inv_t
        }
        p_res = pr.sqrt() / (1.0 + b_norm)
        d_res = dr.sqrt() / (1.0 + c_norm)
        gap = (cx + by).abs() / (1.0 + cx.abs() + by.abs())
        if p_res <= tol && d_res <= tol && gap <= tol {
          status = @spec.OptStatus::Optimal
          break
        }
      } else if kappa > 1.0e-12 {
        let mut cx = 0.0
        let mut by = 0.0
        for j = 0; j < n; j = j + 1 {
          cx += c[j] * u[j]
        }
        for r = 0; r < m; r = r + 1 {
          by += b[r] * u[n + r]
        }
        if by < -tol {
          status = @spec.OptStatus::Infeasible
          break
        } else if cx < -tol {
          status = @spec.OptStatus::Unbounded
          break
        }
      }
    }
  }
  let tau = if u[n + m] > 1.0e-12 { u[n + m] } else { 1.0 }
  let x = Array::makei(n, fn(j) { u[j] / tau })
  let y = Array::makei(m, fn(r) { u[n + r] / tau })
  let s = Array::makei(m, fn(r) { v[n + r] / tau })
  let mut obj = 0.0
  for j = 0; j < n; j = j + 1 {
    obj += c[j] * x[j]
  }
  {
    status,
    objective: obj,
    x,
    y,
    s,
    iterations: iters,
    primal_res: p_res,
    dual_res: d_res,
    gap,
  }
}
