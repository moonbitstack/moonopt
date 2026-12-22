// Copyright 2026 Leo Cheng
// SPDX-License-Identifier: Apache-2.0

///|
fn clamp_d(v : Double, lo : Double, hi : Double) -> Double {
  if v < lo {
    lo
  } else if v > hi {
    hi
  } else {
    v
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
      clamp_d(x[j] + delta, lb[j], ub[j])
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

///|
/// Ask-Tell simulated annealing optimizer over a `@spec.SearchSpace`.
pub struct SimulatedAnnealing {
  space : @spec.SearchSpace
  t_init : Double
  max_steps : Int32
  seed : UInt64
  mut cur_u : Array[Double]
  mut cur_f : Double
  mut best : @spec.Trial?
  mut step : Int32
  mut last_u : Array[Double]
}

///|
/// Create an Ask-Tell `SimulatedAnnealing` optimizer over `space`.
pub fn SimulatedAnnealing::new(
  space : @spec.SearchSpace,
  t_init~ : Double = 1.0,
  max_steps~ : Int32 = 200,
  seed~ : UInt64 = 42UL,
) -> SimulatedAnnealing {
  let d = space.params.length()
  {
    space,
    t_init,
    max_steps,
    seed,
    cur_u: Array::make(d, 0.5),
    cur_f: 1.0e300,
    best: None,
    step: 0,
    last_u: Array::make(d, 0.5),
  }
}

///|
pub impl @spec.AskTellOptimizer for SimulatedAnnealing with fn ask(self) {
  let d = self.space.params.length()
  let k = @key.Key::new(self.seed).fold_in(self.step.to_uint64())
  let progress = if self.max_steps > 0 {
    self.step.to_double() / self.max_steps.to_double()
  } else {
    1.0
  }
  let temp = if progress < 1.0 { 1.0 - progress } else { 0.01 }
  let scale = 0.25 * temp + 0.01
  let cand = if self.step == 0 {
    self.cur_u.copy()
  } else {
    Array::makei(d, fn(j) {
      clamp_d(
        self.cur_u[j] + (k.uniform_f64(j.to_uint64()) - 0.5) * 2.0 * scale,
        0.0,
        1.0,
      )
    })
  }
  self.last_u = cand
  self.step += 1
  let m : Map[String, Double] = Map([])
  for i = 0; i < d; i = i + 1 {
    let sp = self.space.params[i]
    if self.space.is_active(sp, m) {
      m[sp.name] = sp.from_unit(cand[i])
    }
  }
  m
}

///|
pub impl @spec.AskTellOptimizer for SimulatedAnnealing with fn tell(self, trial) {
  if trial.state != Complete || !trial.is_feasible() {
    return
  }
  let val = trial.primary_value()
  let k = @key.Key::new(self.seed).fold_in((self.step + 1000).to_uint64())
  let temp = self.t_init *
    (if self.max_steps > 0 && self.step < self.max_steps {
      1.0 - self.step.to_double() / self.max_steps.to_double()
    } else {
      0.01
    }) +
    1.0e-5
  if val <= self.cur_f ||
    k.uniform_f64(0UL) < @math.exp(-(val - self.cur_f) / temp) {
    self.cur_f = val
    self.cur_u = self.last_u.copy()
  }
  match self.best {
    None => self.best = Some(trial)
    Some(prev) => if val < prev.primary_value() { self.best = Some(trial) }
  }
}

///|
pub impl @spec.AskTellOptimizer for SimulatedAnnealing with fn best_trial(self) {
  self.best
}

///|
/// Tabu Search for discrete binary/integer vectors minimizing `f` with FIFO tenure list.
pub fn solve_tabu(
  f : (Array[Int32]) -> Double,
  initial : Array[Int32],
  neighbors : (Array[Int32]) -> Array[(Int32, Array[Int32])],
  tenure~ : Int32 = 7,
  max_iter~ : Int32 = 100,
) -> (Double, Array[Int32]) {
  let mut cur = initial.copy()
  let mut best = initial.copy()
  let mut best_f = f(best)
  let tabu : Array[Int32] = []
  for it = 0; it < max_iter; it = it + 1 {
    ignore(it)
    let cands = neighbors(cur)
    if cands.is_empty() {
      break
    }
    let mut pick_move = -1
    let mut pick_state = cur
    let mut pick_f = 1.0e300
    for cand in cands {
      let (mv, st) = cand
      let fv = f(st)
      let is_tabu = tabu.contains(mv)
      if (!is_tabu || fv < best_f) && fv < pick_f {
        pick_f = fv
        pick_move = mv
        pick_state = st
      }
    }
    if pick_move < 0 {
      break
    }
    cur = pick_state
    tabu.push(pick_move)
    if tabu.length() > tenure {
      let _ = tabu.remove(0)
    }
    if pick_f < best_f {
      best_f = pick_f
      best = cur.copy()
    }
  }
  (best_f, best)
}

///|
/// Variable Neighborhood Search (VNS) shaking across expanding step radii and performing local descent.
pub fn solve_vns(
  f : (Array[Double]) -> Double,
  lb : Array[Double],
  ub : Array[Double],
  max_k~ : Int32 = 4,
  max_iter~ : Int32 = 120,
  seed~ : UInt64 = 42UL,
) -> @spec.SolveResult {
  let d = lb.length()
  let base_k = @key.Key::new(seed)
  let mut best = Array::makei(d, fn(j) { 0.5 * (lb[j] + ub[j]) })
  let mut best_f = f(best)
  let mut it = 0
  while it < max_iter {
    let mut k = 1
    while k <= max_k && it < max_iter {
      let rk = base_k.fold_in(it.to_uint64())
      let radius = 0.05 * k.to_double()
      // Shake
      let mut cur = Array::makei(d, fn(j) {
        let delta = (rk.uniform_f64(j.to_uint64()) - 0.5) *
          2.0 *
          radius *
          (ub[j] - lb[j])
        clamp_d(best[j] + delta, lb[j], ub[j])
      })
      let mut cur_f = f(cur)
      // Coordinate local search
      for j = 0; j < d; j = j + 1 {
        let step = 0.02 * (ub[j] - lb[j])
        let p = cur.copy()
        p[j] = clamp_d(cur[j] + step, lb[j], ub[j])
        let fp = f(p)
        if fp < cur_f {
          cur = p
          cur_f = fp
        } else {
          let m = cur.copy()
          m[j] = clamp_d(cur[j] - step, lb[j], ub[j])
          let fm = f(m)
          if fm < cur_f {
            cur = m
            cur_f = fm
          }
        }
      }
      it += 1
      if cur_f < best_f {
        best = cur
        best_f = cur_f
        k = 1
      } else {
        k += 1
      }
    }
  }
  {
    status: @spec.OptStatus::Optimal,
    objective: best_f,
    x: best,
    iterations: it,
    nodes: 0,
  }
}
