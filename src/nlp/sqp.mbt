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
