///|
/// Derivative-free Nelder-Mead simplex minimization.
pub fn solve_nelder_mead(
  f : (Array[Double]) -> Double,
  x0 : Array[Double],
  step~ : Double = 0.25,
  max_iter~ : Int32 = 500,
  tol~ : Double = 1.0e-7,
) -> @spec.SolveResult {
  let n = x0.length()
  let simplex : Array[Array[Double]] = Array(capacity=n + 1)
  simplex.push(x0.copy())
  for i = 0; i < n; i = i + 1 {
    let v = x0.copy()
    v[i] += if v[i].abs() > 1.0e-3 { step * v[i].abs() } else { step }
    simplex.push(v)
  }
  let vals = Array::makei(n + 1, fn(i) { f(simplex[i]) })
  let mut iters = 0
  let mut status = @spec.OptStatus::MaxIter
  for it = 1; it <= max_iter; it = it + 1 {
    iters = it
    // Sort vertices ascending by value
    let order = Array::makei(n + 1, fn(i) { i })
    order.sort_by(fn(a, b) {
      if vals[a] < vals[b] {
        -1
      } else if vals[a] > vals[b] {
        1
      } else {
        0
      }
    })
    let sorted_s = Array::makei(n + 1, fn(i) { simplex[order[i]] })
    let sorted_v = Array::makei(n + 1, fn(i) { vals[order[i]] })
    for i = 0; i <= n; i = i + 1 {
      simplex[i] = sorted_s[i]
      vals[i] = sorted_v[i]
    }
    if (vals[n] - vals[0]).abs() <= tol {
      status = @spec.OptStatus::Optimal
      break
    }
    let centroid = Array::make(n, 0.0)
    for i = 0; i < n; i = i + 1 {
      for j = 0; j < n; j = j + 1 {
        centroid[j] += simplex[i][j]
      }
    }
    for j = 0; j < n; j = j + 1 {
      centroid[j] = centroid[j] / n.to_double()
    }
    let xr = Array::makei(n, fn(j) {
      centroid[j] + 1.0 * (centroid[j] - simplex[n][j])
    })
    let fr = f(xr)
    if fr >= vals[0] && fr < vals[n - 1] {
      simplex[n] = xr
      vals[n] = fr
    } else if fr < vals[0] {
      let xe = Array::makei(n, fn(j) {
        centroid[j] + 2.0 * (xr[j] - centroid[j])
      })
      let fe = f(xe)
      if fe < fr {
        simplex[n] = xe
        vals[n] = fe
      } else {
        simplex[n] = xr
        vals[n] = fr
      }
    } else {
      let xc = Array::makei(n, fn(j) {
        centroid[j] + 0.5 * (simplex[n][j] - centroid[j])
      })
      let fc = f(xc)
      if fc < vals[n] {
        simplex[n] = xc
        vals[n] = fc
      } else {
        for i = 1; i <= n; i = i + 1 {
          for j = 0; j < n; j = j + 1 {
            simplex[i][j] = simplex[0][j] +
              0.5 * (simplex[i][j] - simplex[0][j])
          }
          vals[i] = f(simplex[i])
        }
      }
    }
  }
  {
    status,
    objective: vals[0],
    x: simplex[0].copy(),
    iterations: iters,
    nodes: 0,
  }
}

///|
/// Simulated annealing global box-constrained black-box minimizer (delegated to `moonopt/local`).
pub fn solve_simulated_annealing(
  f : (Array[Double]) -> Double,
  lb : Array[Double],
  ub : Array[Double],
  max_iter~ : Int32 = 800,
  t_init~ : Double = 1.0,
  seed~ : UInt64 = 42UL,
) -> @spec.SolveResult {
  @local.solve_simulated_annealing(f, lb, ub, max_iter~, t_init~, seed~)
}

///|
fn golden_line_search(
  f : (Array[Double]) -> Double,
  x0 : Array[Double],
  dir : Array[Double],
  lo : Double,
  hi : Double,
  iters : Int32,
) -> (Double, Double) {
  let phi = 0.6180339887498949
  let mut a = lo
  let mut b = hi
  let eval_at = fn(alpha : Double) -> Double {
    let pt = Array::makei(x0.length(), fn(i) { x0[i] + alpha * dir[i] })
    f(pt)
  }
  let mut c = b - phi * (b - a)
  let mut d = a + phi * (b - a)
  let mut fc = eval_at(c)
  let mut fd = eval_at(d)
  for it = 0; it < iters; it = it + 1 {
    ignore(it)
    if fc < fd {
      b = d
      d = c
      fd = fc
      c = b - phi * (b - a)
      fc = eval_at(c)
    } else {
      a = c
      c = d
      fc = fd
      d = a + phi * (b - a)
      fd = eval_at(d)
    }
  }
  if fc < fd {
    (c, fc)
  } else {
    (d, fd)
  }
}

///|
/// Powell's conjugate direction method for unconstrained derivative-free minimization.
pub fn solve_powell(
  f : (Array[Double]) -> Double,
  x0 : Array[Double],
  step~ : Double = 1.0,
  max_iter~ : Int32 = 80,
  tol~ : Double = 1.0e-7,
) -> @spec.SolveResult {
  let n = x0.length()
  let x = x0.copy()
  let mut fx = f(x)
  let dirs : Array[Array[Double]] = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { if i == j { 1.0 } else { 0.0 } })
  })
  let mut iters = 0
  let mut status = @spec.OptStatus::MaxIter
  for it = 1; it <= max_iter; it = it + 1 {
    iters = it
    let x_start = x.copy()
    let f_start = fx
    let mut big_dec = 0.0
    let mut big_idx = 0
    for i = 0; i < n; i = i + 1 {
      let f_prev = fx
      let (alpha, f_new) = golden_line_search(f, x, dirs[i], -step, step, 24)
      if f_new < fx {
        for j = 0; j < n; j = j + 1 {
          x[j] += alpha * dirs[i][j]
        }
        fx = f_new
      }
      if f_prev - fx > big_dec {
        big_dec = f_prev - fx
        big_idx = i
      }
    }
    if (f_start - fx).abs() <= tol * (1.0 + fx.abs()) {
      status = @spec.OptStatus::Optimal
      break
    }
    let disp = Array::makei(n, fn(j) { x[j] - x_start[j] })
    let mut dnorm = 0.0
    for j = 0; j < n; j = j + 1 {
      dnorm += disp[j] * disp[j]
    }
    dnorm = dnorm.sqrt()
    if dnorm > 1.0e-12 {
      let ndir = Array::makei(n, fn(j) { disp[j] / dnorm })
      let (alpha, f_new) = golden_line_search(f, x, ndir, -step, step, 24)
      if f_new < fx {
        for j = 0; j < n; j = j + 1 {
          x[j] += alpha * ndir[j]
        }
        fx = f_new
        dirs[big_idx] = ndir
      }
    }
  }
  { status, objective: fx, x, iterations: iters, nodes: 0, }
}

///|
/// Derivative-free constrained minimization (`COBYLA`-style trust-region penalty simplex)
/// keeping inequality constraints `c(x) <= 0` satisfied.
pub fn solve_cobyla(
  f : (Array[Double]) -> Double,
  cons : Array[(Array[Double]) -> Double],
  x0 : Array[Double],
  rhobeg~ : Double = 0.5,
  max_iter~ : Int32 = 300,
  tol~ : Double = 1.0e-5,
) -> @spec.SolveResult {
  let n = x0.length()
  let mut rho = rhobeg
  let mut x = x0.copy()
  let eval_merit = fn(pt : Array[Double], mu : Double) -> (Double, Double) {
    let fv = f(pt)
    let mut viol = 0.0
    for c in cons {
      let cv = c(pt)
      if cv > 0.0 {
        viol += cv
      }
    }
    (fv + mu * viol, viol)
  }
  let mut mu = 10.0
  let mut best_x = x.copy()
  let mut best_f = f(x)
  let mut best_viol = eval_merit(x, mu).1
  let mut iters = 0
  for it = 1; it <= max_iter; it = it + 1 {
    iters = it
    let mut improved = false
    let cur_m = eval_merit(x, mu).0
    for i = 0; i < n; i = i + 1 {
      for sgn = -1; sgn <= 1; sgn = sgn + 2 {
        let cand = x.copy()
        cand[i] += sgn.to_double() * rho
        let (cm, cv) = eval_merit(cand, mu)
        if cm < cur_m - 1.0e-12 {
          x = cand
          improved = true
          if cv <= tol && (best_viol > tol || f(cand) < best_f) {
            best_f = f(cand)
            best_viol = cv
            best_x = cand.copy()
          }
          break
        }
      }
    }
    if !improved {
      rho = rho * 0.5
      if rho < tol {
        let cv = eval_merit(x, mu).1
        if cv > tol && mu < 1.0e6 {
          mu = mu * 10.0
          rho = rhobeg * 0.5
        } else {
          break
        }
      }
    }
  }
  let final_cv = eval_merit(best_x, mu).1
  let chosen = if final_cv <= tol { best_x } else { x }
  {
    status: if eval_merit(chosen, mu).1 <= tol * 10.0 {
      @spec.OptStatus::Optimal
    } else {
      @spec.OptStatus::MaxIter
    },
    objective: f(chosen),
    x: chosen,
    iterations: iters,
    nodes: 0,
  }
}

///|
/// Box-constrained derivative-free trust-region minimization (`BOBYQA`-style quadratic model).
pub fn solve_bobyqa(
  f : (Array[Double]) -> Double,
  x0 : Array[Double],
  lb : Array[Double],
  ub : Array[Double],
  rhobeg~ : Double = 0.5,
  max_iter~ : Int32 = 200,
  tol~ : Double = 1.0e-6,
) -> @spec.SolveResult {
  let n = x0.length()
  let clamp_pt = fn(pt : Array[Double]) -> Array[Double] {
    Array::makei(n, fn(i) {
      if pt[i] < lb[i] {
        lb[i]
      } else if pt[i] > ub[i] {
        ub[i]
      } else {
        pt[i]
      }
    })
  }
  let mut x = clamp_pt(x0)
  let mut fx = f(x)
  let mut rho = rhobeg
  let mut iters = 0
  for it = 1; it <= max_iter; it = it + 1 {
    iters = it
    // Build diagonal quadratic model along each coordinate inside trust box.
    let step_pt = x.copy()
    let mut improved = false
    for i = 0; i < n; i = i + 1 {
      let xp = x.copy()
      xp[i] = if x[i] + rho > ub[i] { ub[i] } else { x[i] + rho }
      let xm = x.copy()
      xm[i] = if x[i] - rho < lb[i] { lb[i] } else { x[i] - rho }
      let fp = f(xp)
      let fm = f(xm)
      let hp = xp[i] - x[i]
      let hm = x[i] - xm[i]
      if hp > 1.0e-12 && hm > 1.0e-12 {
        let g = (fp - fm) / (hp + hm)
        let h = 2.0 *
          (fp / hp + fm / hm - fx * (1.0 / hp + 1.0 / hm)) /
          (hp + hm)
        let delta = if h > 1.0e-9 {
          let raw = -g / h
          if raw > rho {
            rho
          } else if raw < -rho {
            -rho
          } else {
            raw
          }
        } else if g < 0.0 {
          rho
        } else {
          -rho
        }
        step_pt[i] = x[i] + delta
      } else if fp < fx && fp <= fm {
        step_pt[i] = xp[i]
      } else if fm < fx {
        step_pt[i] = xm[i]
      }
    }
    let cand = clamp_pt(step_pt)
    let fc = f(cand)
    if fc < fx - 1.0e-12 {
      x = cand
      fx = fc
      improved = true
    }
    if !improved {
      rho = rho * 0.5
      if rho < tol {
        break
      }
    }
  }
  {
    status: @spec.OptStatus::Optimal,
    objective: fx,
    x,
    iterations: iters,
    nodes: 0,
  }
}

///|
priv struct DirectRect {
  center : Array[Double]
  half : Array[Double]
  val : Double
  diam : Double
}

///|
/// Jones DIRECT (DIviding RECTangles) deterministic global optimizer over `[lb, ub]`.
pub fn solve_direct(
  f : (Array[Double]) -> Double,
  lb : Array[Double],
  ub : Array[Double],
  max_evals~ : Int32 = 150,
) -> @spec.SolveResult {
  let d = lb.length()
  let c0 = Array::make(d, 0.5)
  let h0 = Array::make(d, 0.5)
  let map_pt = fn(u : Array[Double]) -> Array[Double] {
    Array::makei(d, fn(i) { lb[i] + u[i] * (ub[i] - lb[i]) })
  }
  let calc_diam = fn(h : Array[Double]) -> Double {
    let mut s = 0.0
    for hi in h {
      s += hi * hi
    }
    s.sqrt()
  }
  let v0 = f(map_pt(c0))
  let rects : Array[DirectRect] = [
    { center: c0, half: h0, val: v0, diam: calc_diam(h0), },
  ]
  let mut best_u = c0.copy()
  let mut best_v = v0
  let mut evals = 1
  while evals < max_evals && !rects.is_empty() {
    // Select potentially optimal rectangle balancing lowest value and largest diameter.
    let mut pick = 0
    let mut max_diam = -1.0
    for i = 0; i < rects.length(); i = i + 1 {
      if rects[i].val < best_v - 1.0e-12 {
        best_v = rects[i].val
        best_u = rects[i].center.copy()
      }
      if rects[i].diam > max_diam {
        max_diam = rects[i].diam
      }
    }
    let eps = 1.0e-4 * (if best_v.abs() > 1.0 { best_v.abs() } else { 1.0 })
    let mut best_score = 1.0e300
    for i = 0; i < rects.length(); i = i + 1 {
      let score = rects[i].val - eps - 0.5 * (rects[i].diam - max_diam)
      if score < best_score {
        best_score = score
        pick = i
      }
    }
    let r = rects.remove(pick)
    // Trisect along the longest side(s).
    let mut max_h = -1.0
    let mut split_dim = 0
    for j = 0; j < d; j = j + 1 {
      if r.half[j] > max_h {
        max_h = r.half[j]
        split_dim = j
      }
    }
    let third = r.half[split_dim] / 3.0
    let new_half = r.half.copy()
    new_half[split_dim] = third
    let nd = calc_diam(new_half)
    let cl = r.center.copy()
    cl[split_dim] -= 2.0 * third
    let cr = r.center.copy()
    cr[split_dim] += 2.0 * third
    let vl = f(map_pt(cl))
    evals += 1
    let vr = f(map_pt(cr))
    evals += 1
    if vl < best_v {
      best_v = vl
      best_u = cl.copy()
    }
    if vr < best_v {
      best_v = vr
      best_u = cr.copy()
    }
    rects.push({ center: r.center, half: new_half, val: r.val, diam: nd, })
    rects.push({ center: cl, half: new_half.copy(), val: vl, diam: nd, })
    rects.push({ center: cr, half: new_half.copy(), val: vr, diam: nd, })
  }
  {
    status: @spec.OptStatus::Optimal,
    objective: best_v,
    x: map_pt(best_u),
    iterations: evals,
    nodes: rects.length(),
  }
}
