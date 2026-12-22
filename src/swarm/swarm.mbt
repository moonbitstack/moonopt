// Copyright 2026 Leo Cheng
// SPDX-License-Identifier: Apache-2.0

///|
priv struct Rng {
  mut state : UInt64
}

///|
fn Rng::new(seed : UInt64) -> Rng {
  { state: seed + 0x9E3779B97F4A7C15UL, }
}

///|
fn Rng::next_u64(self : Rng) -> UInt64 {
  self.state = self.state + 0x9E3779B97F4A7C15UL
  let mut z = self.state
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9UL
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBUL
  z ^ (z >> 31)
}

///|
fn Rng::uniform01(self : Rng) -> Double {
  let u = self.next_u64() >> 11
  u.to_double() / 9007199254740992.0
}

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
fn decode_unit(
  space : @spec.SearchSpace,
  u : Array[Double],
) -> Map[String, Double] {
  let m : Map[String, Double] = Map([])
  for i = 0; i < space.params.length(); i = i + 1 {
    let sp = space.params[i]
    if space.is_active(sp, m) {
      let ui = if i < u.length() { u[i] } else { 0.5 }
      m[sp.name] = sp.from_unit(ui)
    }
  }
  m
}

///|
fn encode_unit(
  space : @spec.SearchSpace,
  params : Map[String, Double],
) -> Array[Double] {
  let d = space.params.length()
  Array::makei(d, fn(i) {
    let sp = space.params[i]
    let v = params.get(sp.name).unwrap_or(sp.from_unit(0.5))
    sp.to_unit(v)
  })
}

///|
/// Particle Swarm Optimisation (PSO) for black-box box-constrained minimisation.
pub fn solve_pso(
  f : (Array[Double]) -> Double,
  lb : Array[Double],
  ub : Array[Double],
  n_particles~ : Int32 = 24,
  max_iter~ : Int32 = 120,
  seed~ : UInt64 = 42UL,
) -> @spec.SolveResult {
  let d = lb.length()
  let rng = Rng::new(seed)
  let pos : Array[Array[Double]] = []
  let vel : Array[Array[Double]] = []
  let pbest : Array[Array[Double]] = []
  let pbest_val : Array[Double] = []
  let gbest = Array::make(d, 0.0)
  let mut gbest_val = 1.0e300
  for i = 0; i < n_particles; i = i + 1 {
    let x = Array::make(d, 0.0)
    let v = Array::make(d, 0.0)
    for j = 0; j < d; j = j + 1 {
      let span = ub[j] - lb[j]
      x[j] = lb[j] + rng.uniform01() * span
      v[j] = (rng.uniform01() - 0.5) * 0.2 * span
    }
    let val = f(x)
    pos.push(x.copy())
    vel.push(v)
    pbest.push(x)
    pbest_val.push(val)
    if val < gbest_val {
      gbest_val = val
      for j = 0; j < d; j = j + 1 {
        gbest[j] = pos[i][j]
      }
    }
  }
  let w = 0.72
  let c1 = 1.49
  let c2 = 1.49
  for it = 0; it < max_iter; it = it + 1 {
    ignore(it)
    for i = 0; i < n_particles; i = i + 1 {
      for j = 0; j < d; j = j + 1 {
        let r1 = rng.uniform01()
        let r2 = rng.uniform01()
        vel[i][j] = w * vel[i][j] +
          c1 * r1 * (pbest[i][j] - pos[i][j]) +
          c2 * r2 * (gbest[j] - pos[i][j])
        pos[i][j] = clamp(pos[i][j] + vel[i][j], lb[j], ub[j])
      }
      let val = f(pos[i])
      if val < pbest_val[i] {
        pbest_val[i] = val
        for j = 0; j < d; j = j + 1 {
          pbest[i][j] = pos[i][j]
        }
        if val < gbest_val {
          gbest_val = val
          for j = 0; j < d; j = j + 1 {
            gbest[j] = pos[i][j]
          }
        }
      }
    }
  }
  {
    status: @spec.OptStatus::Optimal,
    objective: gbest_val,
    x: gbest,
    iterations: max_iter,
    nodes: 0,
  }
}

///|
/// Ask-Tell Particle Swarm Optimizer over a `@spec.SearchSpace`.
pub struct PsoOptimizer {
  space : @spec.SearchSpace
  n_particles : Int32
  pos : Array[Array[Double]]
  vel : Array[Array[Double]]
  pbest : Array[Array[Double]]
  pbest_val : Array[Double]
  gbest : Array[Double]
  mut gbest_val : Double
  mut best : @spec.Trial?
  mut cursor : Int32
  mut pending_idx : Int32
  rng_seed : UInt64
}

///|
/// Create an Ask-Tell `PsoOptimizer` over `space`.
pub fn PsoOptimizer::new(
  space : @spec.SearchSpace,
  n_particles~ : Int32 = 16,
  seed~ : UInt64 = 42UL,
) -> PsoOptimizer {
  let d = space.params.length()
  let np = if n_particles < 4 { 4 } else { n_particles }
  let rng = Rng::new(seed)
  let pos : Array[Array[Double]] = Array::makei(np, fn(_) {
    Array::makei(d, fn(_) { rng.uniform01() })
  })
  let vel : Array[Array[Double]] = Array::makei(np, fn(_) {
    Array::makei(d, fn(_) { (rng.uniform01() - 0.5) * 0.2 })
  })
  let pbest = Array::makei(np, fn(i) { pos[i].copy() })
  {
    space,
    n_particles: np,
    pos,
    vel,
    pbest,
    pbest_val: Array::make(np, 1.0e300),
    gbest: Array::make(d, 0.5),
    gbest_val: 1.0e300,
    best: None,
    cursor: 0,
    pending_idx: 0,
    rng_seed: seed,
  }
}

///|
pub impl @spec.AskTellOptimizer for PsoOptimizer with fn ask(self) {
  let idx = self.cursor % self.n_particles
  self.pending_idx = idx
  let k = @key.Key::new(self.rng_seed).fold_in(self.cursor.to_uint64())
  self.cursor += 1
  if self.cursor > self.n_particles {
    let d = self.space.params.length()
    for j = 0; j < d; j = j + 1 {
      let r1 = k.uniform_f64((j * 2).to_uint64())
      let r2 = k.uniform_f64((j * 2 + 1).to_uint64())
      self.vel[idx][j] = 0.72 * self.vel[idx][j] +
        1.49 * r1 * (self.pbest[idx][j] - self.pos[idx][j]) +
        1.49 * r2 * (self.gbest[j] - self.pos[idx][j])
      self.pos[idx][j] = clamp(self.pos[idx][j] + self.vel[idx][j], 0.0, 1.0)
    }
  }
  decode_unit(self.space, self.pos[idx])
}

///|
pub impl @spec.AskTellOptimizer for PsoOptimizer with fn tell(self, trial) {
  if trial.state != Complete || !trial.is_feasible() {
    return
  }
  let v = trial.primary_value()
  let idx = self.pending_idx
  let u = encode_unit(self.space, trial.params)
  if v < self.pbest_val[idx] {
    self.pbest_val[idx] = v
    self.pbest[idx] = u.copy()
  }
  if v < self.gbest_val {
    self.gbest_val = v
    for j = 0; j < self.gbest.length() && j < u.length(); j = j + 1 {
      self.gbest[j] = u[j]
    }
    self.best = Some(trial)
  }
}

///|
pub impl @spec.AskTellOptimizer for PsoOptimizer with fn best_trial(self) {
  self.best
}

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
