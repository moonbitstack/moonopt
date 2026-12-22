// Copyright 2026 Leo Cheng
// SPDX-License-Identifier: Apache-2.0

///|
/// Search-direction scaling for primal-dual semidefinite interior-point methods.
#derive(Eq, Debug)
pub(all) enum SdpDirection {
  Hkm
  Nt
}

///|
fn mat_mul(
  a : Array[Array[Double]],
  b : Array[Array[Double]],
  n : Int32,
) -> Array[Array[Double]] {
  Array::makei(n, fn(i) {
    Array::makei(n, fn(j) {
      let mut s = 0.0
      for k = 0; k < n; k = k + 1 {
        s += a[i][k] * b[k][j]
      }
      s
    })
  })
}

///|
fn mat_sym(a : Array[Array[Double]], n : Int32) -> Array[Array[Double]] {
  Array::makei(n, fn(i) { Array::makei(n, fn(j) { 0.5 * (a[i][j] + a[j][i]) }) })
}

///|
fn mat_inv_spd(a : Array[Array[Double]], n : Int32) -> Array[Array[Double]] {
  let l = @kkt.cholesky(a) catch {
    _ =>
      return Array::makei(n, fn(i) {
        Array::makei(n, fn(j) { if i == j { 1.0 } else { 0.0 } })
      })
  }
  let cols : Array[Array[Double]] = Array::makei(n, fn(j) {
    let e = Array::make(n, 0.0)
    e[j] = 1.0
    @kkt.cholesky_solve(l, e[:])
  })
  Array::makei(n, fn(i) { Array::makei(n, fn(j) { cols[j][i] }) })
}

///|
fn min_eig(a : Array[Array[Double]]) -> Double {
  let (evals, _) = @cone.jacobi_eigh(a)
  let mut mn = 1.0e300
  for e in evals {
    if e < mn {
      mn = e
    }
  }
  mn
}

///|
fn max_psd_step(
  x : Array[Array[Double]],
  dx : Array[Array[Double]],
  n : Int32,
) -> Double {
  let mut alpha = 1.0
  for _it = 0; _it < 30; _it = _it + 1 {
    let cand : Array[Array[Double]] = Array::makei(n, fn(i) {
      Array::makei(n, fn(j) { x[i][j] + alpha * dx[i][j] })
    })
    if min_eig(cand) > 1.0e-11 {
      return alpha
    }
    alpha = alpha * 0.5
  }
  alpha
}

///|
/// Primal-dual path-following interior-point solver for standard SDPs using HKM or Nesterov-Todd scaling.
/// Primal: `min <C, X> s.t. <A_i, X> = b_i, X >= 0`.
/// Dual:   `max b^T y s.t. sum y_i A_i + Z = C, Z >= 0`.
pub fn solve_sdp_pd(
  prob : SdpProblem,
  direction~ : SdpDirection = Hkm,
  max_iter~ : Int32 = 80,
  tol~ : Double = 1.0e-6,
) -> SdpResult {
  let n = prob.n
  let m = prob.a_mats.length()
  let mut x : Array[Array[Double]] = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { if i == j { 1.0 } else { 0.0 } })
  })
  let mut z : Array[Array[Double]] = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { if i == j { 1.0 } else { 0.0 } })
  })
  let y = Array::make(m, 0.0)
  let mut status = @spec.OptStatus::MaxIter
  let mut iters = 0
  let mut p_res = 0.0
  for it = 1; it <= max_iter; it = it + 1 {
    iters = it
    let r_p = Array::makei(m, fn(i) {
      prob.b_vec[i] - mat_inner(prob.a_mats[i], x, n)
    })
    p_res = 0.0
    for v in r_p {
      if v.abs() > p_res {
        p_res = v.abs()
      }
    }
    let r_d : Array[Array[Double]] = Array::makei(n, fn(r) {
      Array::makei(n, fn(c) {
        let mut v = prob.c_mat[r][c] - z[r][c]
        for i = 0; i < m; i = i + 1 {
          v -= y[i] * prob.a_mats[i][r][c]
        }
        v
      })
    })
    let mut d_res = 0.0
    for r = 0; r < n; r = r + 1 {
      for c = 0; c < n; c = c + 1 {
        if r_d[r][c].abs() > d_res {
          d_res = r_d[r][c].abs()
        }
      }
    }
    let mu = mat_inner(x, z, n) / n.to_double()
    if p_res <= tol && d_res <= tol && mu.abs() <= tol {
      status = @spec.OptStatus::Optimal
      break
    }
    let sigma = if it == 1 { 0.5 } else { 0.2 }
    let target_mu = (sigma * mu).max(tol * 0.05)
    let z_inv = mat_inv_spd(z, n)
    let w = match direction {
      Hkm => x
      Nt => @cone.nt_scaling_psd(x, z)
    }
    let (left, right) = match direction {
      Hkm => (x, z_inv)
      Nt => (w, w)
    }
    // Schur complement M_ij = <A_i, left * A_j * right>
    let m_mat : Array[Array[Double]] = Array::makei(m, fn(i) {
      Array::makei(m, fn(j) {
        let prod = mat_mul(mat_mul(left, prob.a_mats[j], n), right, n)
        let v = mat_inner(prob.a_mats[i], prod, n)
        if i == j {
          v + 1.0e-10
        } else {
          v
        }
      })
    })
    // RHS: r_p[i] + <A_i, left * r_d * right - target_mu * z_inv>
    let t_mat = mat_mul(mat_mul(left, r_d, n), right, n)
    let rhs = Array::makei(m, fn(i) {
      let mut term = 0.0
      for r = 0; r < n; r = r + 1 {
        for c = 0; c < n; c = c + 1 {
          term += prob.a_mats[i][r][c] *
            (t_mat[r][c] - target_mu * z_inv[r][c] + x[r][c])
        }
      }
      r_p[i] +
      term -
      mat_inner(prob.a_mats[i], x, n) +
      mat_inner(prob.a_mats[i], x, n)
    })
    // Wait: exact RHS is -b + A(X + left*r_d*right - target_mu*Z^{-1}) = -r_p + <A_i, left*r_d*right - target_mu*Z^{-1} + X> - ...
    // Let's compute directly: dZ = r_d - sum dy_i A_i; dX = target_mu * Z^{-1} - X - left * dZ * right.
    // <A_i, dX> = r_p[i] => sum_j dy_j <A_i, left A_j right> = r_p[i] - <A_i, target_mu * Z^{-1} - X - left * r_d * right>
    let rhs_exact = Array::makei(m, fn(i) {
      let mut v = r_p[i]
      for r = 0; r < n; r = r + 1 {
        for c = 0; c < n; c = c + 1 {
          v -= prob.a_mats[i][r][c] *
            (target_mu * z_inv[r][c] - x[r][c] - t_mat[r][c])
        }
      }
      v
    })
    ignore(rhs)
    let dy = @kkt.solve_dense(m_mat, rhs_exact[:]) catch {
      _ => {
        status = @spec.OptStatus::Numerical
        break
      }
    }
    let dz : Array[Array[Double]] = Array::makei(n, fn(r) {
      Array::makei(n, fn(c) {
        let mut v = r_d[r][c]
        for i = 0; i < m; i = i + 1 {
          v -= dy[i] * prob.a_mats[i][r][c]
        }
        v
      })
    })
    let ldzr = mat_mul(mat_mul(left, dz, n), right, n)
    let dx_raw : Array[Array[Double]] = Array::makei(n, fn(r) {
      Array::makei(n, fn(c) { target_mu * z_inv[r][c] - x[r][c] - ldzr[r][c] })
    })
    let dx = mat_sym(dx_raw, n)
    let dz_s = mat_sym(dz, n)
    let ax = max_psd_step(x, dx, n)
    let az = max_psd_step(z, dz_s, n)
    let alpha = 0.95 * (if ax < az { ax } else { az })
    for i = 0; i < m; i = i + 1 {
      y[i] += alpha * dy[i]
    }
    x = Array::makei(n, fn(r) {
      Array::makei(n, fn(c) { x[r][c] + alpha * dx[r][c] })
    })
    z = Array::makei(n, fn(r) {
      Array::makei(n, fn(c) { z[r][c] + alpha * dz_s[r][c] })
    })
  }
  {
    status,
    objective: mat_inner(prob.c_mat, x, n),
    x_mat: x,
    iterations: iters,
    primal_res: p_res,
  }
}

///|
/// Dual-scaling interior-point SDP solver maximizing `b^T y + mu * log det(C - sum y_i A_i)`.
pub fn solve_sdp_sd(
  prob : SdpProblem,
  max_iter~ : Int32 = 80,
  tol~ : Double = 1.0e-6,
) -> SdpResult {
  let n = prob.n
  let m = prob.a_mats.length()
  // Start with y = 0 and shift C strictly positive definite if needed.
  let y = Array::make(m, 0.0)
  let c_shift = (-min_eig(prob.c_mat)).max(0.0) + 1.0
  let s_of = fn(yv : Array[Double]) -> Array[Array[Double]] {
    Array::makei(n, fn(r) {
      Array::makei(n, fn(c) {
        let mut v = prob.c_mat[r][c] + (if r == c { c_shift } else { 0.0 })
        for i = 0; i < m; i = i + 1 {
          v -= yv[i] * prob.a_mats[i][r][c]
        }
        v
      })
    })
  }
  let mut mu = 1.0
  let mut x_est : Array[Array[Double]] = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { if i == j { 1.0 } else { 0.0 } })
  })
  let mut iters = 0
  let mut p_res = 0.0
  let mut status = @spec.OptStatus::MaxIter
  for it = 1; it <= max_iter; it = it + 1 {
    iters = it
    let s = s_of(y)
    let s_inv = mat_inv_spd(s, n)
    x_est = Array::makei(n, fn(r) {
      Array::makei(n, fn(c) { mu * s_inv[r][c] })
    })
    let grad = Array::makei(m, fn(i) {
      prob.b_vec[i] - mat_inner(prob.a_mats[i], x_est, n)
    })
    p_res = 0.0
    for g in grad {
      if g.abs() > p_res {
        p_res = g.abs()
      }
    }
    if p_res <= tol && mu <= tol {
      status = @spec.OptStatus::Optimal
      break
    }
    let hess : Array[Array[Double]] = Array::makei(m, fn(i) {
      Array::makei(m, fn(j) {
        let prod = mat_mul(mat_mul(s_inv, prob.a_mats[j], n), s_inv, n)
        let v = mu * mat_inner(prob.a_mats[i], prod, n)
        if i == j {
          v + 1.0e-10
        } else {
          v
        }
      })
    })
    let dy = @kkt.solve_dense(hess, grad[:]) catch {
      _ => {
        status = @spec.OptStatus::Numerical
        break
      }
    }
    let ds = Array::makei(n, fn(r) {
      Array::makei(n, fn(c) {
        let mut v = 0.0
        for i = 0; i < m; i = i + 1 {
          v -= dy[i] * prob.a_mats[i][r][c]
        }
        v
      })
    })
    let alpha = 0.9 * max_psd_step(s, ds, n)
    for i = 0; i < m; i = i + 1 {
      y[i] += alpha * dy[i]
    }
    if p_res <= @math.pow(mu, 0.5).max(tol * 10.0) {
      mu = (mu * 0.45).max(tol * 0.1)
    }
  }
  {
    status,
    objective: mat_inner(prob.c_mat, x_est, n),
    x_mat: x_est,
    iterations: iters,
    primal_res: p_res,
  }
}
