///|
/// Ant Colony Optimization (ACO) for discrete permutation/TSP minimization over distance matrix `dist`.
pub fn solve_aco(
  dist : Array[Array[Double]],
  n_ants~ : Int32 = 16,
  max_iter~ : Int32 = 60,
  evap~ : Double = 0.3,
  seed~ : UInt64 = 42UL,
) -> (Double, Array[Int32]) {
  let n = dist.length()
  if n <= 1 {
    return (0.0, Array::makei(n, fn(i) { i }))
  }
  let tau : Array[Array[Double]] = Array::makei(n, fn(_) { Array::make(n, 1.0) })
  let rng = Rng::new(seed)
  let mut best_cost = 1.0e300
  let mut best_tour : Array[Int32] = Array::makei(n, fn(i) { i })
  for it = 0; it < max_iter; it = it + 1 {
    ignore(it)
    let tours : Array[Array[Int32]] = []
    let costs : Array[Double] = []
    for a = 0; a < n_ants; a = a + 1 {
      ignore(a)
      let visited = Array::make(n, false)
      let tour : Array[Int32] = [0]
      visited[0] = true
      let mut cur = 0
      let mut cost = 0.0
      for step = 1; step < n; step = step + 1 {
        ignore(step)
        let probs : Array[Double] = []
        let cands : Array[Int32] = []
        let mut psum = 0.0
        for nxt = 0; nxt < n; nxt = nxt + 1 {
          if !visited[nxt] {
            let d = if dist[cur][nxt] > 1.0e-6 {
              dist[cur][nxt]
            } else {
              1.0e-6
            }
            let w = tau[cur][nxt] / (d * d)
            cands.push(nxt)
            probs.push(w)
            psum += w
          }
        }
        let r = rng.uniform01() * psum
        let mut acc = 0.0
        let mut picked = cands[cands.length() - 1]
        for k = 0; k < cands.length(); k = k + 1 {
          acc += probs[k]
          if acc >= r {
            picked = cands[k]
            break
          }
        }
        visited[picked] = true
        tour.push(picked)
        cost += dist[cur][picked]
        cur = picked
      }
      cost += dist[cur][0]
      tours.push(tour)
      costs.push(cost)
      if cost < best_cost {
        best_cost = cost
        best_tour = tour.copy()
      }
    }
    for i = 0; i < n; i = i + 1 {
      for j = 0; j < n; j = j + 1 {
        tau[i][j] = tau[i][j] * (1.0 - evap)
        if tau[i][j] < 0.01 {
          tau[i][j] = 0.01
        }
      }
    }
    for a = 0; a < tours.length(); a = a + 1 {
      let dep = if costs[a] > 1.0e-6 { 1.0 / costs[a] } else { 1.0 }
      let t = tours[a]
      for i = 0; i < n; i = i + 1 {
        let u = t[i]
        let v = t[(i + 1) % n]
        tau[u][v] += dep
      }
    }
  }
  (best_cost, best_tour)
}

///|
/// Artificial Bee Colony (ABC) optimizer for box-constrained black-box minimization.
pub fn solve_abc(
  f : (Array[Double]) -> Double,
  lb : Array[Double],
  ub : Array[Double],
  n_foods~ : Int32 = 16,
  max_iter~ : Int32 = 120,
  seed~ : UInt64 = 42UL,
) -> @spec.SolveResult {
  let d = lb.length()
  let rng = Rng::new(seed)
  let foods : Array[Array[Double]] = Array::makei(n_foods, fn(_) {
    Array::makei(d, fn(j) { lb[j] + rng.uniform01() * (ub[j] - lb[j]) })
  })
  let vals = Array::makei(n_foods, fn(i) { f(foods[i]) })
  let trials = Array::make(n_foods, 0)
  let mut best_i = 0
  for i = 1; i < n_foods; i = i + 1 {
    if vals[i] < vals[best_i] {
      best_i = i
    }
  }
  for it = 0; it < max_iter; it = it + 1 {
    ignore(it)
    for i = 0; i < n_foods; i = i + 1 {
      let mut k = (rng.next_u64() % n_foods.to_uint64()).to_int()
      if k == i && n_foods > 1 {
        k = (k + 1) % n_foods
      }
      let j = (rng.next_u64() % d.to_uint64()).to_int()
      let cand = foods[i].copy()
      let phi = (rng.uniform01() - 0.5) * 2.0
      cand[j] = clamp(
        foods[i][j] + phi * (foods[i][j] - foods[k][j]),
        lb[j],
        ub[j],
      )
      let fc = f(cand)
      if fc < vals[i] {
        foods[i] = cand
        vals[i] = fc
        trials[i] = 0
        if fc < vals[best_i] {
          best_i = i
        }
      } else {
        trials[i] += 1
      }
    }
    for i = 0; i < n_foods; i = i + 1 {
      if trials[i] > 20 {
        foods[i] = Array::makei(d, fn(j) {
          lb[j] + rng.uniform01() * (ub[j] - lb[j])
        })
        vals[i] = f(foods[i])
        trials[i] = 0
        if vals[i] < vals[best_i] {
          best_i = i
        }
      }
    }
  }
  {
    status: @spec.OptStatus::Optimal,
    objective: vals[best_i],
    x: foods[best_i].copy(),
    iterations: max_iter,
    nodes: 0,
  }
}

///|
/// Grey Wolf Optimizer (GWO) tracking alpha, beta, and delta leaders over box bounds.
pub fn solve_gwo(
  f : (Array[Double]) -> Double,
  lb : Array[Double],
  ub : Array[Double],
  n_wolves~ : Int32 = 20,
  max_iter~ : Int32 = 120,
  seed~ : UInt64 = 42UL,
) -> @spec.SolveResult {
  let d = lb.length()
  let rng = Rng::new(seed)
  let wolves : Array[Array[Double]] = Array::makei(n_wolves, fn(_) {
    Array::makei(d, fn(j) { lb[j] + rng.uniform01() * (ub[j] - lb[j]) })
  })
  let mut alpha = Array::make(d, 0.0)
  let mut beta = Array::make(d, 0.0)
  let mut delta = Array::make(d, 0.0)
  let mut fa = 1.0e300
  let mut fb = 1.0e300
  let mut fd = 1.0e300
  for it = 0; it < max_iter; it = it + 1 {
    for i = 0; i < n_wolves; i = i + 1 {
      let val = f(wolves[i])
      if val < fa {
        fd = fb
        delta = beta.copy()
        fb = fa
        beta = alpha.copy()
        fa = val
        alpha = wolves[i].copy()
      } else if val < fb {
        fd = fb
        delta = beta.copy()
        fb = val
        beta = wolves[i].copy()
      } else if val < fd {
        fd = val
        delta = wolves[i].copy()
      }
    }
    let a = 2.0 - 2.0 * it.to_double() / max_iter.to_double()
    for i = 0; i < n_wolves; i = i + 1 {
      for j = 0; j < d; j = j + 1 {
        let x1 = alpha[j] -
          (2.0 * a * rng.uniform01() - a) *
          (2.0 * rng.uniform01() * alpha[j] - wolves[i][j]).abs()
        let x2 = beta[j] -
          (2.0 * a * rng.uniform01() - a) *
          (2.0 * rng.uniform01() * beta[j] - wolves[i][j]).abs()
        let x3 = delta[j] -
          (2.0 * a * rng.uniform01() - a) *
          (2.0 * rng.uniform01() * delta[j] - wolves[i][j]).abs()
        wolves[i][j] = clamp((x1 + x2 + x3) / 3.0, lb[j], ub[j])
      }
    }
  }
  {
    status: @spec.OptStatus::Optimal,
    objective: fa,
    x: alpha,
    iterations: max_iter,
    nodes: 0,
  }
}
