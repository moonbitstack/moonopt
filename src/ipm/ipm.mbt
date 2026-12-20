///|
/// Search direction strategy for primal-dual interior-point methods.
#derive(Eq, Debug)
pub(all) enum DirectionKind {
  Mehrotra
  Gondzio
  Newton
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
fn max_step(v : Array[Double], dv : Array[Double]) -> Double {
  let mut alpha = 1.0
  for i = 0; i < v.length(); i = i + 1 {
    if dv[i] < 0.0 {
      let a = -v[i] / dv[i]
      if a < alpha {
        alpha = a
      }
    }
  }
  alpha
}

///|
/// Convert an `OptModel` into standard inequality form:
/// `min 0.5 x^T Q x + c^T x  s.t.  G x <= h`.
fn to_ineq_form(
  model : @spec.OptModel,
) -> (Array[Array[Double]], Array[Double], Array[Array[Double]], Array[Double]) {
  let n = model.vars.length()
  let sign = match model.sense {
    Minimize => 1.0
    Maximize => -1.0
  }
  let c = Array::makei(n, fn(i) { sign * model.lin_obj[i] })
  let q : Array[Array[Double]] = Array::makei(n, fn(_i) { Array::make(n, 0.0) })
  for qt in model.quad_obj {
    if qt.var_i >= 0 && qt.var_i < n && qt.var_j >= 0 && qt.var_j < n {
      q[qt.var_i][qt.var_j] += sign * 0.5 * qt.coeff
      q[qt.var_j][qt.var_i] += sign * 0.5 * qt.coeff
    }
  }
  let g : Array[Array[Double]] = []
  let h : Array[Double] = []
  for con in model.constraints {
    let row = Array::make(n, 0.0)
    for t in con.terms {
      if t.var_id >= 0 && t.var_id < n {
        row[t.var_id] += t.coeff
      }
    }
    match con.op {
      Le => {
        g.push(row)
        h.push(con.rhs)
      }
      Ge => {
        g.push(Array::makei(n, fn(i) { -row[i] }))
        h.push(-con.rhs)
      }
      Eq => {
        g.push(row)
        h.push(con.rhs)
        g.push(Array::makei(n, fn(i) { -row[i] }))
        h.push(-con.rhs)
      }
    }
  }
  for i = 0; i < n; i = i + 1 {
    let v = model.vars[i]
    if v.lb > -1.0e15 {
      let row = Array::make(n, 0.0)
      row[i] = -1.0
      g.push(row)
      h.push(-v.lb)
    }
    if v.ub < 1.0e15 {
      let row = Array::make(n, 0.0)
      row[i] = 1.0
      g.push(row)
      h.push(v.ub)
    }
  }
  (q, c, g, h)
}

///|
/// Primal-dual interior-point solver for convex QP and LP:
/// `min 0.5 x^T Q x + c^T x  s.t.  G x <= h`.
pub fn solve_qp_ipm(
  model : @spec.OptModel,
  direction~ : DirectionKind = Mehrotra,
  max_iter~ : Int32 = 80,
  tol~ : Double = 1.0e-8,
) -> @spec.SolveResult {
  let (q, c, g, h) = to_ineq_form(model)
  let n = c.length()
  let m = g.length()
  let x = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let v = model.vars[i]
    if v.lb > -1.0e12 && v.ub < 1.0e12 {
      x[i] = 0.5 * (v.lb + v.ub)
    } else if v.lb > -1.0e12 {
      x[i] = v.lb + 1.0
    } else if v.ub < 1.0e12 {
      x[i] = v.ub - 1.0
    }
  }
  let s = Array::make(m, 1.0)
  let z = Array::make(m, 1.0)
  let mut status = @spec.OptStatus::MaxIter
  let mut iters = 0
  let use_corr = match direction {
    Mehrotra | Gondzio => true
    Newton => false
  }
  for it = 1; it <= max_iter; it = it + 1 {
    iters = it
    // Residuals:
    // r_d = Q x + c + G^T z
    // r_p = G x + s - h
    // r_c = s * z
    let r_d = Array::makei(n, fn(j) {
      let mut val = c[j]
      for k = 0; k < n; k = k + 1 {
        val += q[j][k] * x[k]
      }
      for i = 0; i < m; i = i + 1 {
        val += g[i][j] * z[i]
      }
      val
    })
    let r_p = Array::makei(m, fn(i) {
      let mut gx = s[i] - h[i]
      for j = 0; j < n; j = j + 1 {
        gx += g[i][j] * x[j]
      }
      gx
    })
    let mut rd_norm = 0.0
    for v in r_d {
      if v.abs() > rd_norm {
        rd_norm = v.abs()
      }
    }
    let mut rp_norm = 0.0
    for v in r_p {
      if v.abs() > rp_norm {
        rp_norm = v.abs()
      }
    }
    let mu = if m > 0 { vec_dot(s, z) / m.to_double() } else { 0.0 }
    if rd_norm <= tol && rp_norm <= tol && mu <= tol {
      status = @spec.OptStatus::Optimal
      break
    }
    // Normal / condensed matrix: H_eff = Q + G^T diag(z/s) G + reg*I
    let h_eff : Array[Array[Double]] = Array::makei(n, fn(a) {
      Array::makei(n, fn(b) {
        let mut val = q[a][b]
        if a == b {
          val += 1.0e-10
        }
        for i = 0; i < m; i = i + 1 {
          val += g[i][a] * (z[i] / s[i]) * g[i][b]
        }
        val
      })
    })
    // Affine scaling rhs: r_c_aff = s * z
    let rhs_aff = Array::makei(n, fn(j) {
      let mut val = -r_d[j]
      for i = 0; i < m; i = i + 1 {
        val -= g[i][j] * ((z[i] * r_p[i] - s[i] * z[i]) / s[i])
      }
      val
    })
    let dx_aff = @kkt.solve_dense(h_eff, rhs_aff[:]) catch {
      _ => {
        status = @spec.OptStatus::Numerical
        break
      }
    }
    let ds_aff = Array::makei(m, fn(i) {
      let mut gdx = r_p[i]
      for j = 0; j < n; j = j + 1 {
        gdx += g[i][j] * dx_aff[j]
      }
      -gdx
    })
    let dz_aff = Array::makei(m, fn(i) {
      -(s[i] * z[i] + z[i] * ds_aff[i]) / s[i]
    })
    let (dx, ds, dz) = if use_corr && m > 0 {
      let a_aff = max_step(s, ds_aff)
      let b_aff = max_step(z, dz_aff)
      let alpha_aff = if a_aff < b_aff { a_aff } else { b_aff }
      let mut mu_aff = 0.0
      for i = 0; i < m; i = i + 1 {
        mu_aff += (s[i] + alpha_aff * ds_aff[i]) *
          (z[i] + alpha_aff * dz_aff[i])
      }
      mu_aff = mu_aff / m.to_double()
      let ratio = if mu > 1.0e-18 { mu_aff / mu } else { 0.0 }
      let sigma_raw = ratio * ratio * ratio
      let sigma = if sigma_raw < 1.0e-4 {
        1.0e-4
      } else if sigma_raw > 0.9 {
        0.9
      } else {
        sigma_raw
      }
      let target = sigma * mu
      let rhs = Array::makei(n, fn(j) {
        let mut val = -r_d[j]
        for i = 0; i < m; i = i + 1 {
          let rci = s[i] * z[i] + ds_aff[i] * dz_aff[i] - target
          val -= g[i][j] * ((z[i] * r_p[i] - rci) / s[i])
        }
        val
      })
      let dx_c = @kkt.solve_dense(h_eff, rhs[:]) catch { _ => dx_aff }
      let ds_c = Array::makei(m, fn(i) {
        let mut gdx = r_p[i]
        for j = 0; j < n; j = j + 1 {
          gdx += g[i][j] * dx_c[j]
        }
        -gdx
      })
      let dz_c = Array::makei(m, fn(i) {
        let rci = s[i] * z[i] + ds_aff[i] * dz_aff[i] - target
        -(rci + z[i] * ds_c[i]) / s[i]
      })
      (dx_c, ds_c, dz_c)
    } else {
      (dx_aff, ds_aff, dz_aff)
    }
    let a_s = max_step(s, ds)
    let a_z = max_step(z, dz)
    let alpha = 0.99 * (if a_s < a_z { a_s } else { a_z })
    for j = 0; j < n; j = j + 1 {
      x[j] += alpha * dx[j]
    }
    for i = 0; i < m; i = i + 1 {
      s[i] += alpha * ds[i]
      z[i] += alpha * dz[i]
      if s[i] < 1.0e-12 {
        s[i] = 1.0e-12
      }
      if z[i] < 1.0e-12 {
        z[i] = 1.0e-12
      }
    }
  }
  { status, objective: model.eval_obj(x), x, iterations: iters, nodes: 0, }
}

///|
/// Solve a linear program using the primal-dual interior-point method.
pub fn solve_lp_ipm(
  model : @spec.OptModel,
  direction~ : DirectionKind = Mehrotra,
  max_iter~ : Int32 = 80,
  tol~ : Double = 1.0e-8,
) -> @spec.SolveResult {
  solve_qp_ipm(model, direction~, max_iter~, tol~)
}
