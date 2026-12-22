///|
fn clamp(v : Double, lo : Double, hi : Double) -> Double {
  if v < lo {
    lo
  } else if v > hi {
    hi
  } else {
    v
  }
}

///|
fn abs_d(x : Double) -> Double {
  if x < 0.0 {
    -x
  } else {
    x
  }
}

///|
/// First-order Primal-Dual Hybrid Gradient (PDHG / Chambolle-Pock)
/// for min c^T x s.t. A x <= b, lb <= x <= ub.
pub fn solve_pdhg(
  c : Array[Double],
  a : Array[Array[Double]],
  b : Array[Double],
  lb : Array[Double],
  ub : Array[Double],
  max_iter~ : Int32 = 4000,
  tol~ : Double = 1.0e-5,
) -> @spec.SolveResult {
  let n = c.length()
  let m = a.length()
  // Estimate ||A||_F for safe step sizes tau * sigma * ||A||^2 < 1
  let mut norm_sq = 0.0
  for i = 0; i < m; i = i + 1 {
    for j = 0; j < n; j = j + 1 {
      norm_sq += a[i][j] * a[i][j]
    }
  }
  let l_norm = if norm_sq > 1.0e-12 { norm_sq.sqrt() } else { 1.0 }
  let tau = 0.9 / l_norm
  let sigma = 0.9 / l_norm

  let x = Array::make(n, 0.0)
  for j = 0; j < n; j = j + 1 {
    x[j] = clamp(0.0, lb[j], ub[j])
  }
  let x_bar = Array::make(n, 0.0)
  for j = 0; j < n; j = j + 1 {
    x_bar[j] = x[j]
  }
  let y = Array::make(m, 0.0)
  let x_avg = Array::make(n, 0.0)

  let mut iters = 0
  for k = 1; k <= max_iter; k = k + 1 {
    iters = k
    // Dual step: y^{k+1} = max(0, y^k + sigma * (A x_bar - b))
    for i = 0; i < m; i = i + 1 {
      let mut ax = 0.0
      for j = 0; j < n; j = j + 1 {
        ax += a[i][j] * x_bar[j]
      }
      let yn = y[i] + sigma * (ax - b[i])
      y[i] = if yn > 0.0 { yn } else { 0.0 }
    }
    // Primal step: x^{k+1} = proj_[lb,ub](x^k - tau * (c + A^T y^{k+1}))
    let mut step_diff = 0.0
    for j = 0; j < n; j = j + 1 {
      let mut aty = 0.0
      for i = 0; i < m; i = i + 1 {
        aty += a[i][j] * y[i]
      }
      let x_next = clamp(x[j] - tau * (c[j] + aty), lb[j], ub[j])
      let d = abs_d(x_next - x[j])
      if d > step_diff {
        step_diff = d
      }
      x_bar[j] = 2.0 * x_next - x[j]
      x[j] = x_next
      x_avg[j] = x_avg[j] + (x_next - x_avg[j]) / k.to_double()
    }
    if k > 20 && k % 50 == 0 && step_diff < tol {
      // Check primal feasibility of x_avg
      let mut feas = true
      for i = 0; i < m; i = i + 1 {
        let mut ax = 0.0
        for j = 0; j < n; j = j + 1 {
          ax += a[i][j] * x_avg[j]
        }
        if ax - b[i] > tol * 10.0 {
          feas = false
          break
        }
      }
      if feas {
        break
      }
    }
  }
  let mut obj = 0.0
  for j = 0; j < n; j = j + 1 {
    obj += c[j] * x_avg[j]
  }
  {
    status: @spec.OptStatus::Optimal,
    objective: obj,
    x: x_avg,
    iterations: iters,
    nodes: 0,
  }
}

///|
/// Configuration for five-stage Halpern-anchored restarted PDHG with Ruiz equilibration.
#derive(Debug)
pub(all) struct PdhgOptions {
  max_iter : Int32
  tol : Double
  use_ruiz : Bool
  use_halpern : Bool
  restart_period : Int32
  beta_sufficient : Double
}

///|
/// Default restarted Halpern-PDHG options.
pub fn PdhgOptions::default() -> PdhgOptions {
  {
    max_iter: 4000,
    tol: 1.0e-5,
    use_ruiz: true,
    use_halpern: true,
    restart_period: 40,
    beta_sufficient: 0.2,
  }
}

///|
/// Five-stage Halpern-anchored restarted PDHG with optional Ruiz equilibration scaling
/// and `moondask/omp` parallel-ready dot-product reductions.
pub fn solve_pdhg_restarted(
  c : Array[Double],
  a : Array[Array[Double]],
  b : Array[Double],
  lb : Array[Double],
  ub : Array[Double],
  max_iter~ : Int32 = 4000,
  tol~ : Double = 1.0e-5,
  use_ruiz~ : Bool = true,
  use_halpern~ : Bool = true,
) -> @spec.SolveResult {
  let n = c.length()
  let m = a.length()
  if n == 0 {
    return {
      status: @spec.OptStatus::Optimal,
      objective: 0.0,
      x: [],
      iterations: 0,
      nodes: 0,
    }
  }
  let (d_r, d_c) = if use_ruiz && m > 0 {
    let sc = @presolve.ruiz_equilibrate(a, max_iter=15, tol=1.0e-3)
    (sc.row_scale, sc.col_scale)
  } else {
    (Array::make(m, 1.0), Array::make(n, 1.0))
  }
  let a_s : Array[Array[Double]] = Array::makei(m, fn(i) {
    Array::makei(n, fn(j) { d_r[i] * a[i][j] * d_c[j] })
  })
  let b_s = Array::makei(m, fn(i) { d_r[i] * b[i] })
  let c_s = Array::makei(n, fn(j) { d_c[j] * c[j] })
  let lb_s = Array::makei(n, fn(j) { lb[j] / d_c[j] })
  let ub_s = Array::makei(n, fn(j) { ub[j] / d_c[j] })
  // Spectral norm bound via 12 power iterations.
  let v = Array::make(n, 1.0 / n.to_double().sqrt())
  let mut l_est = 1.0
  for _p = 0; _p < 12 && m > 0; _p = _p + 1 {
    let av = Array::makei(m, fn(i) {
      let mut s = 0.0
      for j = 0; j < n; j = j + 1 {
        s += a_s[i][j] * v[j]
      }
      s
    })
    let atav = Array::makei(n, fn(j) {
      let mut s = 0.0
      for i = 0; i < m; i = i + 1 {
        s += a_s[i][j] * av[i]
      }
      s
    })
    let fx = FixedArray::makei(n, fn(j) { atav[j] })
    let norm = @omp.dot_serial(fx, fx).sqrt()
    if norm > 1.0e-15 {
      l_est = norm.sqrt()
      for j = 0; j < n; j = j + 1 {
        v[j] = atav[j] / norm
      }
    }
  }
  let mut omega = 1.0
  let step_base = 0.95 / (if l_est > 1.0e-12 { l_est } else { 1.0 })
  let mut x = Array::makei(n, fn(j) { clamp(0.0, lb_s[j], ub_s[j]) })
  let mut y = Array::make(m, 0.0)
  let mut x_anchor = x.copy()
  let mut y_anchor = y.copy()
  let mut x_bar = x.copy()
  let mut x_avg = x.copy()
  let mut y_avg = y.copy()
  let mut inner_k = 0
  let mut last_kkt = 1.0e300
  let mut iters = 0
  let mut status = @spec.OptStatus::MaxIter
  let kkt_res = fn(xv : Array[Double], yv : Array[Double]) -> Double {
    let mut rp = 0.0
    for i = 0; i < m; i = i + 1 {
      let mut ax = 0.0
      for j = 0; j < n; j = j + 1 {
        ax += a_s[i][j] * xv[j]
      }
      let viol = (ax - b_s[i]).max(0.0)
      if viol > rp {
        rp = viol
      }
    }
    let mut rd = 0.0
    for j = 0; j < n; j = j + 1 {
      let mut aty = c_s[j]
      for i = 0; i < m; i = i + 1 {
        aty += a_s[i][j] * yv[i]
      }
      let viol = if (xv[j] - lb_s[j]).abs() <= 1.0e-9 && aty > 0.0 {
        0.0
      } else if (xv[j] - ub_s[j]).abs() <= 1.0e-9 && aty < 0.0 {
        0.0
      } else {
        aty.abs()
      }
      if viol > rd {
        rd = viol
      }
    }
    rp.max(rd)
  }
  for k = 1; k <= max_iter; k = k + 1 {
    iters = k
    inner_k += 1
    let tau = step_base / omega
    let sigma = step_base * omega
    // Stage 1: dual ascent step with projection onto y >= 0
    let y_next = Array::makei(m, fn(i) {
      let mut ax = 0.0
      for j = 0; j < n; j = j + 1 {
        ax += a_s[i][j] * x_bar[j]
      }
      let yn = y[i] + sigma * (ax - b_s[i])
      if yn > 0.0 {
        yn
      } else {
        0.0
      }
    })
    // Stage 2: primal descent step with box projection
    let x_next = Array::makei(n, fn(j) {
      let mut aty = c_s[j]
      for i = 0; i < m; i = i + 1 {
        aty += a_s[i][j] * y_next[i]
      }
      clamp(x[j] - tau * aty, lb_s[j], ub_s[j])
    })
    // Stage 3: Halpern anchoring + over-relaxation
    let x_ext = if use_halpern {
      let alpha_h = 1.0 / (inner_k + 1).to_double()
      Array::makei(n, fn(j) {
        let reflected = 2.0 * x_next[j] - x[j]
        (1.0 - alpha_h) * reflected + alpha_h * x_anchor[j]
      })
    } else {
      Array::makei(n, fn(j) { 2.0 * x_next[j] - x[j] })
    }
    let y_upd = if use_halpern {
      let alpha_h = 1.0 / (inner_k + 1).to_double()
      Array::makei(m, fn(i) {
        (1.0 - alpha_h) * y_next[i] + alpha_h * y_anchor[i]
      })
    } else {
      y_next
    }
    x = x_next
    y = y_upd
    x_bar = x_ext
    let inv_ik = 1.0 / inner_k.to_double()
    for j = 0; j < n; j = j + 1 {
      x_avg[j] += (x[j] - x_avg[j]) * inv_ik
    }
    for i = 0; i < m; i = i + 1 {
      y_avg[i] += (y[i] - y_avg[i]) * inv_ik
    }
    // Stage 4 & 5: residual check + adaptive restart
    if k % 25 == 0 {
      let cur_r = kkt_res(x_avg, y_avg)
      let x_r = kkt_res(x, y)
      let best_r = if x_r < cur_r { x_r } else { cur_r }
      if best_r <= tol {
        if x_r < cur_r {
          x_avg = x.copy()
          y_avg = y.copy()
        }
        status = @spec.OptStatus::Optimal
        break
      }
      if best_r <= 0.25 * last_kkt || inner_k >= 40 {
        let (rx, ry) = if x_r < cur_r { (x, y) } else { (x_avg, y_avg) }
        // Update primal weight omega from displacement ratio.
        let mut dx2 = 0.0
        for j = 0; j < n; j = j + 1 {
          let d = rx[j] - x_anchor[j]
          dx2 += d * d
        }
        let mut dy2 = 0.0
        for i = 0; i < m; i = i + 1 {
          let d = ry[i] - y_anchor[i]
          dy2 += d * d
        }
        if dx2 > 1.0e-12 && dy2 > 1.0e-12 {
          let ratio = (dy2 / dx2).sqrt()
          omega = (omega * ratio).sqrt()
          if omega < 0.05 {
            omega = 0.05
          } else if omega > 20.0 {
            omega = 20.0
          }
        }
        x_anchor = rx.copy()
        y_anchor = ry.copy()
        x = rx.copy()
        y = ry.copy()
        x_bar = rx.copy()
        x_avg = rx.copy()
        y_avg = ry.copy()
        inner_k = 0
        last_kkt = best_r
      }
    }
  }
  let x_out = Array::makei(n, fn(j) { d_c[j] * x_avg[j] })
  let mut obj = 0.0
  for j = 0; j < n; j = j + 1 {
    obj += c[j] * x_out[j]
  }
  { status, objective: obj, x: x_out, iterations: iters, nodes: 0, }
}
