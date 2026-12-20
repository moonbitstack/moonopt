///|
/// Standard primal semidefinite program: `min <C, X>  s.t.  <A_i, X> = b_i, X >= 0`.
#derive(Debug)
pub(all) struct SdpProblem {
  n : Int32
  c_mat : Array[Array[Double]]
  a_mats : Array[Array[Array[Double]]]
  b_vec : Array[Double]
}

///|
/// Solution returned by SDP solvers.
#derive(Debug)
pub(all) struct SdpResult {
  status : @spec.OptStatus
  objective : Double
  x_mat : Array[Array[Double]]
  iterations : Int32
  primal_res : Double
}

///|
fn mat_inner(
  a : Array[Array[Double]],
  b : Array[Array[Double]],
  n : Int32,
) -> Double {
  let mut s = 0.0
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < n; j = j + 1 {
      s += a[i][j] * b[i][j]
    }
  }
  s
}

///|
/// Solve a primal SDP via alternating direction projection onto affine constraints and the PSD cone.
pub fn solve_sdp_als(
  prob : SdpProblem,
  rho~ : Double = 1.0,
  max_iter~ : Int32 = 400,
  tol~ : Double = 1.0e-5,
) -> SdpResult {
  let n = prob.n
  let m = prob.a_mats.length()
  let mut x = Array::make(n * n, 0.0)
  for i = 0; i < n; i = i + 1 {
    x[i * n + i] = 1.0
  }
  let mut z = x.copy()
  let u = Array::make(n * n, 0.0)
  let psd = @cone.PsdCone::new(n)
  let a_norms = Array::makei(m, fn(k) {
    let nr = mat_inner(prob.a_mats[k], prob.a_mats[k], n)
    if nr > 1.0e-18 {
      nr
    } else {
      1.0
    }
  })
  let mut status = @spec.OptStatus::MaxIter
  let mut iters = 0
  let mut p_res = 0.0
  for it = 1; it <= max_iter; it = it + 1 {
    iters = it
    // X-update: gradient step on <C, X> + affine projection
    let next_x = Array::makei(n * n, fn(idx) {
      let i = idx / n
      let j = idx % n
      z[idx] - u[idx] - prob.c_mat[i][j] / rho
    })
    for _p = 0; _p < 8; _p = _p + 1 {
      for k = 0; k < m; k = k + 1 {
        let ak = prob.a_mats[k]
        let mut dot = 0.0
        for i = 0; i < n; i = i + 1 {
          for j = 0; j < n; j = j + 1 {
            dot += ak[i][j] * next_x[i * n + j]
          }
        }
        let step = (prob.b_vec[k] - dot) / a_norms[k]
        for i = 0; i < n; i = i + 1 {
          for j = 0; j < n; j = j + 1 {
            next_x[i * n + j] += step * ak[i][j]
          }
        }
      }
    }
    // Z-update: PSD cone projection
    let arg = Array::makei(n * n, fn(idx) { next_x[idx] + u[idx] })
    let next_z = @cone.Cone::project(psd, arg[:])
    p_res = 0.0
    for idx = 0; idx < n * n; idx = idx + 1 {
      let d = next_x[idx] - next_z[idx]
      u[idx] += d
      if d.abs() > p_res {
        p_res = d.abs()
      }
    }
    for k = 0; k < m; k = k + 1 {
      let ak = prob.a_mats[k]
      let mut dot = 0.0
      for i = 0; i < n; i = i + 1 {
        for j = 0; j < n; j = j + 1 {
          dot += ak[i][j] * next_z[i * n + j]
        }
      }
      let rv = (dot - prob.b_vec[k]).abs()
      if rv > p_res {
        p_res = rv
      }
    }
    x = next_x
    z = next_z
    if p_res <= tol {
      status = @spec.OptStatus::Optimal
      break
    }
  }
  let x_mat : Array[Array[Double]] = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { z[i * n + j] })
  })
  {
    status,
    objective: mat_inner(prob.c_mat, x_mat, n),
    x_mat,
    iterations: iters,
    primal_res: p_res,
  }
}

///|
/// Low-rank Burer-Monteiro SDP solver factorizing `X = R * R^T` with `rank` columns.
pub fn solve_sdp_lrs(
  prob : SdpProblem,
  rank~ : Int32 = 2,
  max_iter~ : Int32 = 200,
  tol~ : Double = 1.0e-5,
) -> SdpResult {
  let n = prob.n
  let r = if rank < 1 { 1 } else if rank > n { n } else { rank }
  let m = prob.a_mats.length()
  let r_mat : Array[Array[Double]] = Array::makei(n, fn(i) {
    Array::makei(r, fn(j) { if i % r == j { 1.0 } else { 0.1 } })
  })
  let lam = Array::make(m, 0.0)
  let mut rho = 2.0
  let mut status = @spec.OptStatus::MaxIter
  let mut iters = 0
  let mut p_res = 0.0
  for it = 1; it <= max_iter; it = it + 1 {
    iters = it
    let x_mat : Array[Array[Double]] = Array::makei(n, fn(i) {
      Array::makei(n, fn(j) {
        let mut s = 0.0
        for k = 0; k < r; k = k + 1 {
          s += r_mat[i][k] * r_mat[j][k]
        }
        s
      })
    })
    let res = Array::makei(m, fn(c) {
      mat_inner(prob.a_mats[c], x_mat, n) - prob.b_vec[c]
    })
    p_res = 0.0
    for v in res {
      if v.abs() > p_res {
        p_res = v.abs()
      }
    }
    if p_res <= tol && it > 10 {
      status = @spec.OptStatus::Optimal
      break
    }
    // Gradient wrt R is 2 * (C + sum (lam_c + rho * res_c) A_c) * R
    let g_mat : Array[Array[Double]] = Array::makei(n, fn(i) {
      Array::makei(n, fn(j) {
        let mut v = prob.c_mat[i][j]
        for c = 0; c < m; c = c + 1 {
          v += (lam[c] + rho * res[c]) * prob.a_mats[c][i][j]
        }
        v
      })
    })
    let lr = 0.05 / (1.0 + 0.05 * it.to_double())
    for i = 0; i < n; i = i + 1 {
      for k = 0; k < r; k = k + 1 {
        let mut gik = 0.0
        for j = 0; j < n; j = j + 1 {
          gik += g_mat[i][j] * r_mat[j][k]
        }
        r_mat[i][k] -= lr * 2.0 * gik
      }
    }
    if it % 20 == 0 {
      for c = 0; c < m; c = c + 1 {
        lam[c] += rho * res[c]
      }
      if rho < 100.0 {
        rho = rho * 1.5
      }
    }
  }
  let x_mat : Array[Array[Double]] = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) {
      let mut s = 0.0
      for k = 0; k < r; k = k + 1 {
        s += r_mat[i][k] * r_mat[j][k]
      }
      s
    })
  })
  {
    status,
    objective: mat_inner(prob.c_mat, x_mat, n),
    x_mat,
    iterations: iters,
    primal_res: p_res,
  }
}
