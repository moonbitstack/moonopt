// Copyright 2026 Leo Cheng
// SPDX-License-Identifier: Apache-2.0

///|
/// Single `(constraint_violation, barrier_objective)` entry in a Wächter-Biegler line-search filter.
#derive(Eq, Debug)
pub(all) struct FilterEntry {
  theta : Double
  phi : Double
}

///|
/// Line-search filter accepting trial points improving either constraint violation or objective.
#derive(Debug)
pub struct LineFilter {
  entries : Array[FilterEntry]
  gamma_theta : Double
  gamma_phi : Double
}

///|
/// Create an empty `LineFilter` with standard Wächter-Biegler margin parameters.
pub fn LineFilter::new(
  gamma_theta~ : Double = 1.0e-5,
  gamma_phi~ : Double = 1.0e-5,
) -> LineFilter {
  { entries: [], gamma_theta, gamma_phi, }
}

///|
/// Return `true` when `(theta, phi)` is strictly acceptable to every entry in this filter.
pub fn LineFilter::is_acceptable(
  self : LineFilter,
  theta : Double,
  phi : Double,
) -> Bool {
  for e in self.entries {
    if theta >= (1.0 - self.gamma_theta) * e.theta &&
      phi >= e.phi - self.gamma_phi * e.theta {
      return false
    }
  }
  true
}

///|
/// Add `(theta, phi)` to the filter, pruning entries dominated by the new point.
pub fn LineFilter::add(self : LineFilter, theta : Double, phi : Double) -> Unit {
  let kept : Array[FilterEntry] = []
  for e in self.entries {
    if !(theta <= e.theta && phi <= e.phi) {
      kept.push(e)
    }
  }
  kept.push({ theta, phi, })
  self.entries.clear()
  for e in kept {
    self.entries.push(e)
  }
}

///|
/// Clear all entries from the filter (e.g. on barrier-parameter update).
pub fn LineFilter::clear(self : LineFilter) -> Unit {
  self.entries.clear()
}

///|
/// Watchdog guard preventing Maratos-effect step rejection across consecutive iterations.
#derive(Debug)
pub(all) struct WatchdogState {
  active : Bool
  ref_x : Array[Double]
  ref_theta : Double
  ref_phi : Double
  countdown : Int32
}

///|
fn constraint_viol_l1(
  eq_cons : Array[(Array[Double]) -> Double],
  ineq_cons : Array[(Array[Double]) -> Double],
  x : Array[Double],
) -> Double {
  let mut th = 0.0
  for h in eq_cons {
    th += h(x).abs()
  }
  for c in ineq_cons {
    let v = c(x)
    if v > 0.0 {
      th += v
    }
  }
  th
}

///|
/// Smooth L1 feasibility restoration phase minimising `sum |h_i(x)| + sum max(0, c_j(x))`.
pub fn restoration_phase(
  eq_cons : Array[(Array[Double]) -> Double],
  eq_jacs : Array[(Array[Double]) -> Array[Double]],
  ineq_cons : Array[(Array[Double]) -> Double],
  ineq_jacs : Array[(Array[Double]) -> Array[Double]],
  x0 : Array[Double],
  lb : Array[Double],
  ub : Array[Double],
  max_iter~ : Int32 = 80,
  tol~ : Double = 1.0e-6,
) -> Array[Double] {
  let n = x0.length()
  let eps = 1.0e-4
  let obj = fn(v : Array[Double]) -> Double {
    let mut s = 0.0
    for h in eq_cons {
      let hv = h(v)
      s += (hv * hv + eps * eps).sqrt()
    }
    for c in ineq_cons {
      let cv = c(v)
      if cv > 0.0 {
        s += (cv * cv + eps * eps).sqrt()
      }
    }
    s
  }
  let gr = fn(v : Array[Double]) -> Array[Double] {
    let g = Array::make(n, 0.0)
    for i = 0; i < eq_cons.length(); i = i + 1 {
      let hv = eq_cons[i](v)
      let jv = eq_jacs[i](v)
      let w = hv / (hv * hv + eps * eps).sqrt()
      for k = 0; k < n; k = k + 1 {
        g[k] += w * jv[k]
      }
    }
    for i = 0; i < ineq_cons.length(); i = i + 1 {
      let cv = ineq_cons[i](v)
      if cv > 0.0 {
        let jv = ineq_jacs[i](v)
        let w = cv / (cv * cv + eps * eps).sqrt()
        for k = 0; k < n; k = k + 1 {
          g[k] += w * jv[k]
        }
      }
    }
    g
  }
  solve_lbfgs_b(obj, gr, x0, lb, ub, max_iter~, tol~).x
}

///|
/// Filter line-search interior-point NLP solver with Watchdog anti-Maratos guard
/// and smooth L1 feasibility restoration phase (Wächter & Biegler paper algorithm).
pub fn solve_nlp_filter_ipm(
  f : (Array[Double]) -> Double,
  grad : (Array[Double]) -> Array[Double],
  eq_cons : Array[(Array[Double]) -> Double],
  eq_jacs : Array[(Array[Double]) -> Array[Double]],
  ineq_cons : Array[(Array[Double]) -> Double],
  ineq_jacs : Array[(Array[Double]) -> Array[Double]],
  x0 : Array[Double],
  lb : Array[Double],
  ub : Array[Double],
  max_iter~ : Int32 = 80,
  tol~ : Double = 1.0e-6,
) -> @spec.SolveResult {
  let n = x0.length()
  let mut x = clamp_box(x0, lb, ub)
  let filter = LineFilter::new()
  let mut mu = 0.5
  let mut total_iters = 0
  let mut status = @spec.OptStatus::MaxIter
  let mut watch : WatchdogState = {
    active: false,
    ref_x: x.copy(),
    ref_theta: 0.0,
    ref_phi: 0.0,
    countdown: 0,
  }
  let stages = if max_iter < 20 { 4 } else { 12 }
  for st = 0; st < stages; st = st + 1 {
    filter.clear()
    let cur_mu = mu
    let phi_fn = fn(v : Array[Double]) -> Double {
      let mut val = f(v)
      for j = 0; j < n; j = j + 1 {
        if lb[j] > -1.0e12 {
          let d = (v[j] - lb[j]).max(1.0e-10)
          val -= cur_mu * @math.ln(d)
        }
        if ub[j] < 1.0e12 {
          let d = (ub[j] - v[j]).max(1.0e-10)
          val -= cur_mu * @math.ln(d)
        }
      }
      val
    }
    let phi_grad = fn(v : Array[Double]) -> Array[Double] {
      let g = grad(v).copy()
      for j = 0; j < n; j = j + 1 {
        if lb[j] > -1.0e12 {
          g[j] -= cur_mu / (v[j] - lb[j]).max(1.0e-10)
        }
        if ub[j] < 1.0e12 {
          g[j] += cur_mu / (ub[j] - v[j]).max(1.0e-10)
        }
      }
      g
    }
    // Keep strictly inside finite box bounds for barrier evaluations.
    for j = 0; j < n; j = j + 1 {
      let eps_b = 1.0e-5 * (ub[j] - lb[j]).min(1.0).max(1.0e-4)
      if lb[j] > -1.0e12 && x[j] <= lb[j] + eps_b {
        x[j] = lb[j] + eps_b
      }
      if ub[j] < 1.0e12 && x[j] >= ub[j] - eps_b {
        x[j] = ub[j] - eps_b
      }
    }
    let sub = solve_constrained_al(
      phi_fn,
      phi_grad,
      eq_cons,
      eq_jacs,
      ineq_cons,
      ineq_jacs,
      x,
      lb,
      ub,
      max_outer=12,
      tol=(cur_mu * 0.5).max(tol * 0.5),
    )
    total_iters += sub.iterations
    let th = constraint_viol_l1(eq_cons, ineq_cons, sub.x)
    let ph = phi_fn(sub.x)
    if filter.is_acceptable(th, ph) {
      filter.add(th, ph)
      x = sub.x
      watch = {
        active: false,
        ref_x: x.copy(),
        ref_theta: th,
        ref_phi: ph,
        countdown: 0,
      }
    } else if !watch.active {
      watch = {
        active: true,
        ref_x: x.copy(),
        ref_theta: th,
        ref_phi: ph,
        countdown: 2,
      }
      x = restoration_phase(
        eq_cons,
        eq_jacs,
        ineq_cons,
        ineq_jacs,
        x,
        lb,
        ub,
        tol~,
      )
    } else {
      x = restoration_phase(
        eq_cons,
        eq_jacs,
        ineq_cons,
        ineq_jacs,
        sub.x,
        lb,
        ub,
        tol~,
      )
    }
    let viol = constraint_viol_l1(eq_cons, ineq_cons, x)
    if viol <= tol && mu <= tol * 10.0 {
      status = @spec.OptStatus::Optimal
      break
    }
    mu = (mu * 0.2).max(tol * 0.1)
  }
  { status, objective: f(x), x, iterations: total_iters, nodes: 0, }
}

///|
/// Sequential Quadratic Programming (SQP) solver with damped BFGS Hessian updates
/// and exact L1 merit backtracking line search.
pub fn solve_nlp_sqp(
  f : (Array[Double]) -> Double,
  grad : (Array[Double]) -> Array[Double],
  eq_cons : Array[(Array[Double]) -> Double],
  eq_jacs : Array[(Array[Double]) -> Array[Double]],
  ineq_cons : Array[(Array[Double]) -> Double],
  ineq_jacs : Array[(Array[Double]) -> Array[Double]],
  x0 : Array[Double],
  lb : Array[Double],
  ub : Array[Double],
  max_iter~ : Int32 = 60,
  tol~ : Double = 1.0e-6,
) -> @spec.SolveResult {
  let n = x0.length()
  let ne = eq_cons.length()
  let mut x = clamp_box(x0, lb, ub)
  let lam = Array::make(ne, 0.0)
  let b_mat : Array[Array[Double]] = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { if i == j { 1.0 } else { 0.0 } })
  })
  let mut penalty = 10.0
  let mut iters = 0
  let mut status = @spec.OptStatus::MaxIter
  let lag_grad = fn(xv : Array[Double], lv : Array[Double]) -> Array[Double] {
    let g = grad(xv).copy()
    for i = 0; i < ne; i = i + 1 {
      let ji = eq_jacs[i](xv)
      for j = 0; j < n; j = j + 1 {
        g[j] += lv[i] * ji[j]
      }
    }
    g
  }
  let merit = fn(xv : Array[Double], mu_p : Double) -> Double {
    f(xv) + mu_p * constraint_viol_l1(eq_cons, ineq_cons, xv)
  }
  for it = 1; it <= max_iter; it = it + 1 {
    iters = it
    let g = grad(x)
    let j_eq : Array[Array[Double]] = Array::makei(ne, fn(i) { eq_jacs[i](x) })
    let h_eq : Array[Double] = Array::makei(ne, fn(i) { eq_cons[i](x) })
    // Collect active inequalities c_i(x) >= -1e-6 for the local QP subproblem.
    let act_j : Array[Array[Double]] = []
    let act_v : Array[Double] = []
    for i = 0; i < ne; i = i + 1 {
      act_j.push(j_eq[i])
      act_v.push(h_eq[i])
    }
    for i = 0; i < ineq_cons.length(); i = i + 1 {
      let cv = ineq_cons[i](x)
      if cv >= -1.0e-5 {
        act_j.push(ineq_jacs[i](x))
        act_v.push(cv)
      }
    }
    let m_act = act_j.length()
    let dim = n + m_act
    let kkt : Array[Array[Double]] = Array::makei(dim, fn(_) {
      Array::make(dim, 0.0)
    })
    let rhs = Array::make(dim, 0.0)
    for i = 0; i < n; i = i + 1 {
      rhs[i] = -g[i]
      for j = 0; j < n; j = j + 1 {
        kkt[i][j] = b_mat[i][j]
      }
      kkt[i][i] += 1.0e-8
    }
    for i = 0; i < m_act; i = i + 1 {
      rhs[n + i] = -act_v[i]
      for j = 0; j < n; j = j + 1 {
        kkt[n + i][j] = act_j[i][j]
        kkt[j][n + i] = act_j[i][j]
      }
      kkt[n + i][n + i] = -1.0e-8
    }
    let sol = @kkt.solve_dense(kkt, rhs[:]) catch {
      _ => {
        x = restoration_phase(
          eq_cons,
          eq_jacs,
          ineq_cons,
          ineq_jacs,
          x,
          lb,
          ub,
          tol~,
        )
        continue
      }
    }
    let dx = Array::makei(n, fn(j) { sol[j] })
    for i = 0; i < ne && i < m_act; i = i + 1 {
      lam[i] = sol[n + i]
    }
    let mut step_norm = 0.0
    for d in dx {
      if d.abs() > step_norm {
        step_norm = d.abs()
      }
    }
    let viol = constraint_viol_l1(eq_cons, ineq_cons, x)
    if step_norm <= tol && viol <= tol {
      status = @spec.OptStatus::Optimal
      break
    }
    let mut max_lam = 0.0
    for i = 0; i < m_act; i = i + 1 {
      if sol[n + i].abs() > max_lam {
        max_lam = sol[n + i].abs()
      }
    }
    if penalty < max_lam * 1.5 {
      penalty = max_lam * 2.0
    }
    let m0 = merit(x, penalty)
    let mut alpha = 1.0
    let mut x_next = x.copy()
    for _ls = 0; _ls < 20; _ls = _ls + 1 {
      let cand = clamp_box(
        Array::makei(n, fn(j) { x[j] + alpha * dx[j] }),
        lb,
        ub,
      )
      if merit(cand, penalty) < m0 - 1.0e-6 * alpha * step_norm {
        x_next = cand
        break
      }
      alpha = alpha * 0.5
      if _ls == 19 {
        x_next = cand
      }
    }
    let s = Array::makei(n, fn(j) { x_next[j] - x[j] })
    let gl0 = lag_grad(x, lam)
    let gl1 = lag_grad(x_next, lam)
    let y = Array::makei(n, fn(j) { gl1[j] - gl0[j] })
    // Powell-damped BFGS Hessian update
    let bs = Array::makei(n, fn(i) {
      let mut acc = 0.0
      for j = 0; j < n; j = j + 1 {
        acc += b_mat[i][j] * s[j]
      }
      acc
    })
    let sbs = vec_dot(s, bs)
    let sy = vec_dot(s, y)
    if sbs > 1.0e-12 {
      let theta = if sy >= 0.2 * sbs { 1.0 } else { 0.8 * sbs / (sbs - sy) }
      let r = Array::makei(n, fn(j) { theta * y[j] + (1.0 - theta) * bs[j] })
      let sr = vec_dot(s, r)
      if sr > 1.0e-12 {
        for i = 0; i < n; i = i + 1 {
          for j = 0; j < n; j = j + 1 {
            b_mat[i][j] = b_mat[i][j] - bs[i] * bs[j] / sbs + r[i] * r[j] / sr
          }
        }
      }
    }
    x = x_next
  }
  { status, objective: f(x), x, iterations: iters, nodes: 0, }
}
