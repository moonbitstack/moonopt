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
/// Simulated annealing global box-constrained black-box minimizer.
pub fn solve_simulated_annealing(
  f : (Array[Double]) -> Double,
  lb : Array[Double],
  ub : Array[Double],
  max_iter~ : Int32 = 800,
  t_init~ : Double = 1.0,
  seed~ : UInt64 = 42UL,
) -> @spec.SolveResult {
  let d = lb.length()
  let base_k = @key.Key::new(seed)
  let mut x = Array::makei(d, fn(i) { 0.5 * (lb[i] + ub[i]) })
  let mut fx = f(x)
  let mut best_x = x.copy()
  let mut best_f = fx
  for it = 0; it < max_iter; it = it + 1 {
    let temp = t_init * (1.0 - it.to_double() / max_iter.to_double()) + 1.0e-5
    let ik = base_k.fold_in(it.to_uint64())
    let scale = 0.25 * (temp / t_init) + 0.01
    let cand = Array::makei(d, fn(j) {
      let delta = (ik.uniform_f64(j.to_uint64()) - 0.5) *
        2.0 *
        scale *
        (ub[j] - lb[j])
      let v = x[j] + delta
      if v < lb[j] {
        lb[j]
      } else if v > ub[j] {
        ub[j]
      } else {
        v
      }
    })
    let fc = f(cand)
    let df = fc - fx
    if df <= 0.0 || ik.uniform_f64(99UL) < @math.exp(-df / temp) {
      x = cand
      fx = fc
      if fc < best_f {
        best_f = fc
        best_x = cand.copy()
      }
    }
  }
  {
    status: @spec.OptStatus::Optimal,
    objective: best_f,
    x: best_x,
    iterations: max_iter,
    nodes: 0,
  }
}
