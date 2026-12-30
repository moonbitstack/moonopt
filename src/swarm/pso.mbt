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
