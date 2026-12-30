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
