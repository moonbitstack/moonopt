///|
fn clamp_box(
  x : Array[Double],
  lb : Array[Double],
  ub : Array[Double],
) -> Array[Double] {
  let n = x.length()
  Array::makei(n, fn(i) {
    let v = x[i]
    let lo = if i < lb.length() { lb[i] } else { -1.0e30 }
    let hi = if i < ub.length() { ub[i] } else { 1.0e30 }
    if v < lo {
      lo
    } else if v > hi {
      hi
    } else {
      v
    }
  })
}

///|
fn vec_dot(a : Array[Double], b : Array[Double]) -> Double {
  let mut s = 0.0
  for i = 0; i < a.length(); i = i + 1 {
    s += a[i] * b[i]
  }
  s
}

///|
fn proj_grad_norm(
  x : Array[Double],
  g : Array[Double],
  lb : Array[Double],
  ub : Array[Double],
) -> Double {
  let mut mx = 0.0
  for i = 0; i < x.length(); i = i + 1 {
    let lo = if i < lb.length() { lb[i] } else { -1.0e30 }
    let hi = if i < ub.length() { ub[i] } else { 1.0e30 }
    let xi = x[i] - g[i]
    let p = if xi < lo { lo } else if xi > hi { hi } else { xi }
    let d = (x[i] - p).abs()
    if d > mx {
      mx = d
    }
  }
  mx
}

///|
/// Limited-memory BFGS solver with projected box bounds `[lb, ub]` and Armijo line search.
pub fn solve_lbfgs_b(
  f : (Array[Double]) -> Double,
  grad : (Array[Double]) -> Array[Double],
  x0 : Array[Double],
  lb : Array[Double],
  ub : Array[Double],
  m~ : Int32 = 7,
  max_iter~ : Int32 = 300,
  tol~ : Double = 1.0e-7,
) -> @spec.SolveResult {
  let n = x0.length()
  let mut x = clamp_box(x0, lb, ub)
  let mut fx = f(x)
  let mut g = grad(x)
  let s_hist : Array[Array[Double]] = []
  let y_hist : Array[Array[Double]] = []
  let rho_hist : Array[Double] = []
  let mut status = @spec.OptStatus::MaxIter
  let mut iters = 0
  for it = 1; it <= max_iter; it = it + 1 {
    iters = it
    if proj_grad_norm(x, g, lb, ub) <= tol {
      status = @spec.OptStatus::Optimal
      break
    }
    // Two-loop L-BFGS recursion
    let k = s_hist.length()
    let q = g.copy()
    let alpha_buf = Array::make(k, 0.0)
    for i = k - 1; i >= 0; i = i - 1 {
      let a = rho_hist[i] * vec_dot(s_hist[i], q)
      alpha_buf[i] = a
      for j = 0; j < n; j = j + 1 {
        q[j] -= a * y_hist[i][j]
      }
    }
    let gamma = if k > 0 {
      let yy = vec_dot(y_hist[k - 1], y_hist[k - 1])
      if yy > 1.0e-18 {
        vec_dot(s_hist[k - 1], y_hist[k - 1]) / yy
      } else {
        1.0
      }
    } else {
      1.0
    }
    let r = Array::makei(n, fn(j) { gamma * q[j] })
    for i = 0; i < k; i = i + 1 {
      let beta = rho_hist[i] * vec_dot(y_hist[i], r)
      for j = 0; j < n; j = j + 1 {
        r[j] += s_hist[i][j] * (alpha_buf[i] - beta)
      }
    }
    let d = Array::makei(n, fn(j) { -r[j] })
    let mut dir_deriv = vec_dot(g, d)
    if dir_deriv >= 0.0 {
      for j = 0; j < n; j = j + 1 {
        d[j] = -g[j]
      }
      dir_deriv = vec_dot(g, d)
    }
    // Projected backtracking line search
    let mut step = 1.0
    let mut accepted = false
    let mut x_next = x
    let mut f_next = fx
    for _ls = 0; _ls < 30; _ls = _ls + 1 {
      let cand = clamp_box(
        Array::makei(n, fn(j) { x[j] + step * d[j] }),
        lb,
        ub,
      )
      let fc = f(cand)
      let step_dot = vec_dot(g, Array::makei(n, fn(j) { cand[j] - x[j] }))
      if fc <= fx + 1.0e-4 * step_dot && !fc.is_nan() && !fc.is_inf() {
        x_next = cand
        f_next = fc
        accepted = true
        break
      }
      step = step * 0.5
    }
    if !accepted {
      let _ = dir_deriv
      status = if proj_grad_norm(x, g, lb, ub) <= tol * 100.0 {
        @spec.OptStatus::Optimal
      } else {
        @spec.OptStatus::Numerical
      }
      break
    }
    let g_next = grad(x_next)
    let s = Array::makei(n, fn(j) { x_next[j] - x[j] })
    let y = Array::makei(n, fn(j) { g_next[j] - g[j] })
    let sy = vec_dot(s, y)
    if sy > 1.0e-12 {
      if s_hist.length() >= m {
        let _ = s_hist.remove(0)
        let _ = y_hist.remove(0)
        let _ = rho_hist.remove(0)
      }
      s_hist.push(s)
      y_hist.push(y)
      rho_hist.push(1.0 / sy)
    }
    x = x_next
    fx = f_next
    g = g_next
  }
  { status, objective: fx, x, iterations: iters, nodes: 0, }
}

///|
/// Augmented Lagrangian nonlinear solver for equality (`h(x) = 0`) and inequality (`c(x) <= 0`) constraints.
pub fn solve_constrained_al(
  f : (Array[Double]) -> Double,
  grad : (Array[Double]) -> Array[Double],
  eq_cons : Array[(Array[Double]) -> Double],
  eq_jacs : Array[(Array[Double]) -> Array[Double]],
  ineq_cons : Array[(Array[Double]) -> Double],
  ineq_jacs : Array[(Array[Double]) -> Array[Double]],
  x0 : Array[Double],
  lb : Array[Double],
  ub : Array[Double],
  max_outer~ : Int32 = 25,
  tol~ : Double = 1.0e-6,
) -> @spec.SolveResult {
  let n = x0.length()
  let ne = eq_cons.length()
  let ni = ineq_cons.length()
  let lam = Array::make(ne, 0.0)
  let mu = Array::make(ni, 0.0)
  let mut rho = 10.0
  let mut x = clamp_box(x0, lb, ub)
  let mut total_iters = 0
  let mut status = @spec.OptStatus::MaxIter
  for _outer = 0; _outer < max_outer; _outer = _outer + 1 {
    let cur_rho = rho
    let al_f = fn(v : Array[Double]) -> Double {
      let mut val = f(v)
      for i = 0; i < ne; i = i + 1 {
        let h = eq_cons[i](v)
        val += lam[i] * h + 0.5 * cur_rho * h * h
      }
      for i = 0; i < ni; i = i + 1 {
        let c = ineq_cons[i](v)
        let t = mu[i] + cur_rho * c
        let pos = if t > 0.0 { t } else { 0.0 }
        val += (pos * pos - mu[i] * mu[i]) / (2.0 * cur_rho)
      }
      val
    }
    let al_g = fn(v : Array[Double]) -> Array[Double] {
      let g = grad(v).copy()
      for i = 0; i < ne; i = i + 1 {
        let h = eq_cons[i](v)
        let jg = eq_jacs[i](v)
        let coeff = lam[i] + cur_rho * h
        for k = 0; k < n; k = k + 1 {
          g[k] += coeff * jg[k]
        }
      }
      for i = 0; i < ni; i = i + 1 {
        let c = ineq_cons[i](v)
        let t = mu[i] + cur_rho * c
        if t > 0.0 {
          let jg = ineq_jacs[i](v)
          for k = 0; k < n; k = k + 1 {
            g[k] += t * jg[k]
          }
        }
      }
      g
    }
    let inner_tol = if tol * 0.1 > 1.0e-8 { tol * 0.1 } else { 1.0e-8 }
    let sub = solve_lbfgs_b(al_f, al_g, x, lb, ub, max_iter=200, tol=inner_tol)
    x = sub.x
    total_iters += sub.iterations
    let mut max_viol = 0.0
    for i = 0; i < ne; i = i + 1 {
      let h = eq_cons[i](x)
      lam[i] += rho * h
      if h.abs() > max_viol {
        max_viol = h.abs()
      }
    }
    for i = 0; i < ni; i = i + 1 {
      let c = ineq_cons[i](x)
      let next_mu = mu[i] + rho * c
      mu[i] = if next_mu > 0.0 { next_mu } else { 0.0 }
      let viol = if c > 0.0 { c } else { 0.0 }
      if viol > max_viol {
        max_viol = viol
      }
    }
    if max_viol <= tol {
      status = @spec.OptStatus::Optimal
      break
    }
    rho = if rho * 3.0 < 1.0e8 { rho * 3.0 } else { 1.0e8 }
  }
  { status, objective: f(x), x, iterations: total_iters, nodes: 0, }
}

///|
/// Levenberg-Marquardt damped nonlinear least squares minimizing `0.5 * ||r(x)||^2`.
pub fn solve_lm(
  residuals : (Array[Double]) -> Array[Double],
  jacobian : (Array[Double]) -> Array[Array[Double]],
  x0 : Array[Double],
  max_iter~ : Int32 = 100,
  tol~ : Double = 1.0e-8,
) -> @spec.SolveResult {
  let n = x0.length()
  let mut x = x0.copy()
  let mut r = residuals(x)
  let m = r.length()
  let mut cost = 0.5 * vec_dot(r, r)
  let mut damp = 1.0e-3
  let mut status = @spec.OptStatus::MaxIter
  let mut iters = 0
  for it = 1; it <= max_iter; it = it + 1 {
    iters = it
    let j = jacobian(x)
    let jtj : Array[Array[Double]] = Array::makei(n, fn(_a) {
      Array::make(n, 0.0)
    })
    let jtr = Array::make(n, 0.0)
    for row = 0; row < m; row = row + 1 {
      for a = 0; a < n; a = a + 1 {
        jtr[a] -= j[row][a] * r[row]
        for b = 0; b < n; b = b + 1 {
          jtj[a][b] += j[row][a] * j[row][b]
        }
      }
    }
    let mut gnorm = 0.0
    for a = 0; a < n; a = a + 1 {
      if jtr[a].abs() > gnorm {
        gnorm = jtr[a].abs()
      }
    }
    if gnorm <= tol || cost <= tol * tol {
      status = @spec.OptStatus::Optimal
      break
    }
    for a = 0; a < n; a = a + 1 {
      jtj[a][a] += damp * (if jtj[a][a] > 1.0 { jtj[a][a] } else { 1.0 })
    }
    let step = @kkt.solve_dense(jtj, jtr[:]) catch {
      _ => {
        damp = damp * 10.0
        continue
      }
    }
    let cand = Array::makei(n, fn(a) { x[a] + step[a] })
    let r_cand = residuals(cand)
    let cost_cand = 0.5 * vec_dot(r_cand, r_cand)
    if cost_cand < cost {
      x = cand
      r = r_cand
      cost = cost_cand
      damp = if damp * 0.3 > 1.0e-12 { damp * 0.3 } else { 1.0e-12 }
    } else {
      damp = if damp * 5.0 < 1.0e12 { damp * 5.0 } else { 1.0e12 }
    }
  }
  { status, objective: cost, x, iterations: iters, nodes: 0, }
}
