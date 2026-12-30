///|
/// Compute the Euclidean norm of vector `v`.
fn vec_norm(v : ArrayView[Double]) -> Double {
  let mut s = 0.0
  for i = 0; i < v.length(); i = i + 1 {
    s += v[i] * v[i]
  }
  s.sqrt()
}

///|
/// Solve the trust-region subproblem `min g^T p + 0.5 p^T H p  s.t. ||p|| <= radius`
/// using Steihaug-Toint truncated conjugate gradients and Hessian-vector products `hv(v)`.
fn steihaug_toint_step(
  g : Array[Double],
  hv : (Array[Double]) -> Array[Double],
  radius : Double,
  cg_tol : Double,
  max_cg : Int32,
) -> (Array[Double], Bool) {
  let n = g.length()
  let z = Array::make(n, 0.0)
  let r = g.copy()
  let d = Array::makei(n, fn(i) { -r[i] })
  let gnorm = vec_norm(g[:])
  let stop_tol = (cg_tol * gnorm).max(1.0e-12)
  if gnorm <= 1.0e-14 {
    return (z, false)
  }
  let mut r_dot_r = vec_dot(r, r)
  for _k = 0; _k < max_cg; _k = _k + 1 {
    let hd = hv(d)
    let dhd = vec_dot(d, hd)
    if dhd <= 0.0 {
      let zz = vec_dot(z, z)
      let zd = vec_dot(z, d)
      let dd = vec_dot(d, d)
      let disc = (zd * zd + dd * (radius * radius - zz)).max(0.0).sqrt()
      let tau = if dd > 0.0 { (-zd + disc) / dd } else { 0.0 }
      for i = 0; i < n; i = i + 1 {
        z[i] += tau * d[i]
      }
      return (z, true)
    }
    let alpha = r_dot_r / dhd
    let z_next = Array::makei(n, fn(i) { z[i] + alpha * d[i] })
    if vec_norm(z_next[:]) >= radius {
      let zz = vec_dot(z, z)
      let zd = vec_dot(z, d)
      let dd = vec_dot(d, d)
      let disc = (zd * zd + dd * (radius * radius - zz)).max(0.0).sqrt()
      let tau = if dd > 0.0 { (-zd + disc) / dd } else { 0.0 }
      for i = 0; i < n; i = i + 1 {
        z[i] += tau * d[i]
      }
      return (z, true)
    }
    for i = 0; i < n; i = i + 1 {
      z[i] = z_next[i]
      r[i] += alpha * hd[i]
    }
    let r_next_sq = vec_dot(r, r)
    if r_next_sq.sqrt() <= stop_tol {
      return (z, false)
    }
    let beta = r_next_sq / r_dot_r
    r_dot_r = r_next_sq
    for i = 0; i < n; i = i + 1 {
      d[i] = -r[i] + beta * d[i]
    }
  }
  (z, false)
}

///|
/// Large-scale unconstrained Trust-Region Newton-CG (`scipy.optimize` `trust-ncg` style).
/// Uses Steihaug-Toint truncated CG with matrix-free Hessian-vector products `hvp(x, v)`
/// so memory stays `O(n)` and negative-curvature directions escape saddle points.
pub fn solve_tr_ncg(
  f : (Array[Double]) -> Double,
  grad : (Array[Double]) -> Array[Double],
  hvp : (Array[Double], Array[Double]) -> Array[Double],
  x0 : Array[Double],
  max_iter~ : Int32 = 200,
  tol~ : Double = 1.0e-7,
  init_radius~ : Double = 1.0,
  max_radius~ : Double = 100.0,
  eta~ : Double = 0.15,
) -> @spec.SolveResult {
  let n = x0.length()
  let x = x0.copy()
  let mut fx = f(x)
  let mut g = grad(x)
  let mut radius = if init_radius > 0.0 { init_radius } else { 1.0 }
  let max_r = if max_radius > radius { max_radius } else { radius }
  let mut status = @spec.OptStatus::MaxIter
  let mut iters = 0
  let max_cg = if n * 2 < 20 { 20 } else if n * 2 > 200 { 200 } else { n * 2 }
  for it = 1; it <= max_iter; it = it + 1 {
    iters = it
    let gnorm = vec_norm(g[:])
    if gnorm <= tol {
      status = @spec.OptStatus::Optimal
      break
    }
    let cg_tol = 0.5.min(gnorm.sqrt())
    let (p, hit_bound) = steihaug_toint_step(
      g,
      fn(v) { hvp(x, v) },
      radius,
      cg_tol,
      max_cg,
    )
    let x_try = Array::makei(n, fn(i) { x[i] + p[i] })
    let f_try = f(x_try)
    let hp = hvp(x, p)
    let pred = -(vec_dot(g, p) + 0.5 * vec_dot(p, hp))
    let actual = fx - f_try
    let rho = if pred > 1.0e-18 && f_try.is_finite() {
      actual / pred
    } else if actual > 0.0 && f_try.is_finite() {
      1.0
    } else {
      -1.0
    }
    if rho < 0.25 {
      radius = 0.25 * vec_norm(p[:]).max(1.0e-12)
    } else if rho > 0.75 && hit_bound {
      radius = (2.0 * radius).min(max_r)
    }
    if rho > eta && f_try.is_finite() {
      for i = 0; i < n; i = i + 1 {
        x[i] = x_try[i]
      }
      fx = f_try
      g = grad(x)
    }
    if radius < 1.0e-14 {
      status = if vec_norm(g[:]) <= tol * 10.0 {
        @spec.OptStatus::Optimal
      } else {
        @spec.OptStatus::Numerical
      }
      break
    }
  }
  if vec_norm(g[:]) <= tol {
    status = @spec.OptStatus::Optimal
  }
  { status, objective: fx, x, iterations: iters, nodes: 0, }
}

///|
/// Sparse nonlinear least-squares solver using Levenberg-Marquardt damping with
/// user-supplied sparse Jacobian triplets `(row, col, val)`.
/// Minimizes `0.5 * ||r(x)||^2` and returns the optimal point and objective value.
pub fn solve_sparse_lm(
  residual : (Array[Double]) -> Array[Double],
  sparse_jac : (Array[Double]) -> Array[(Int32, Int32, Double)],
  x0 : Array[Double],
  max_iter~ : Int32 = 100,
  tol~ : Double = 1.0e-8,
  lambda_init~ : Double = 1.0e-3,
) -> @spec.SolveResult {
  let n = x0.length()
  let x = x0.copy()
  let mut r = residual(x)
  let m = r.length()
  let mut cost = 0.5 * vec_dot(r, r)
  let mut lam = if lambda_init > 1.0e-12 { lambda_init } else { 1.0e-3 }
  let mut status = @spec.OptStatus::MaxIter
  let mut iters = 0
  for it = 1; it <= max_iter; it = it + 1 {
    iters = it
    let triplets = sparse_jac(x)
    let row_entries : Array[Array[(Int32, Double)]] = Array::makei(m, fn(_i) {
      []
    })
    for t in triplets {
      let (row, col, val) = t
      if row >= 0 && row < m && col >= 0 && col < n && val != 0.0 {
        row_entries[row].push((col, val))
      }
    }
    let jtj = Array::makei(n, fn(_i) { Array::make(n, 0.0) })
    let jtr = Array::make(n, 0.0)
    for row = 0; row < m; row = row + 1 {
      let ents = row_entries[row]
      let rv = r[row]
      for a = 0; a < ents.length(); a = a + 1 {
        let (ci, vi) = ents[a]
        jtr[ci] += vi * rv
        for b = a; b < ents.length(); b = b + 1 {
          let (cj, vj) = ents[b]
          let prod = vi * vj
          jtj[ci][cj] += prod
          if ci != cj {
            jtj[cj][ci] += prod
          }
        }
      }
    }
    let gnorm = vec_norm(jtr[:])
    if gnorm <= tol || cost <= tol * tol {
      status = @spec.OptStatus::Optimal
      break
    }
    let mut accepted = false
    for _trial = 0; _trial < 8; _trial = _trial + 1 {
      let a_mat = Array::makei(n, fn(i) {
        Array::makei(n, fn(j) {
          if i == j {
            let d = jtj[i][i].abs()
            jtj[i][j] + lam * (if d > 1.0 { d } else { 1.0 })
          } else {
            jtj[i][j]
          }
        })
      })
      let rhs = Array::makei(n, fn(i) { -jtr[i] })
      let p = @kkt.solve_dense(a_mat, rhs[:]) catch {
        _ => {
          lam = (lam * 10.0).min(1.0e12)
          continue
        }
      }
      let x_try = Array::makei(n, fn(i) { x[i] + p[i] })
      let r_try = residual(x_try)
      let cost_try = 0.5 * vec_dot(r_try, r_try)
      if cost_try < cost && cost_try.is_finite() {
        let step_norm = vec_norm(p[:])
        for i = 0; i < n; i = i + 1 {
          x[i] = x_try[i]
        }
        r = r_try
        let rel_imp = (cost - cost_try) / (cost + 1.0e-18)
        cost = cost_try
        lam = (lam * 0.3).max(1.0e-12)
        accepted = true
        if step_norm <= tol * (1.0 + vec_norm(x[:])) || rel_imp <= tol * tol {
          status = @spec.OptStatus::Optimal
        }
        break
      } else {
        lam = (lam * 5.0).min(1.0e12)
      }
    }
    if status == @spec.OptStatus::Optimal {
      break
    }
    if !accepted && lam >= 1.0e11 {
      status = @spec.OptStatus::Numerical
      break
    }
  }
  { status, objective: cost, x, iterations: iters, nodes: 0, }
}
