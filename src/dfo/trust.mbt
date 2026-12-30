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
