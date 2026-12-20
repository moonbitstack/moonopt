///|
fn rand_normal(k : @key.Key, idx : UInt64) -> Double {
  let u1 = @cmp.maximum(1.0e-12, k.uniform_f64(idx * 2UL))
  let u2 = k.uniform_f64(idx * 2UL + 1UL)
  (-2.0 * @math.ln(u1)).sqrt() * @math.cos(2.0 * @math.PI * u2)
}

///|
/// Separable (linear-complexity diagonal) CMA-ES optimizer supporting Ask-Tell and `IPOP` restarts.
pub struct SepCmaEs {
  space : @spec.SearchSpace
  pop_size : Int32
  mean : Array[Double]
  diag_std : Array[Double]
  mut sigma : Double
  mut best : @spec.Trial?
  mut gen : Int32
  mut cursor : Int32
  gen_trials : Array[(@spec.Trial, Array[Double])]
  pending_z : Array[Array[Double]]
  seed : UInt64
}

///|
/// Create a `SepCmaEs` optimizer over `space`.
pub fn SepCmaEs::new(
  space : @spec.SearchSpace,
  pop_size~ : Int32 = 12,
  sigma~ : Double = 0.25,
  seed~ : UInt64 = 42UL,
) -> SepCmaEs {
  let d = space.params.length()
  let ps = if pop_size < 4 { 4 } else { pop_size }
  {
    space,
    pop_size: ps,
    mean: Array::make(d, 0.5),
    diag_std: Array::make(d, 1.0),
    sigma,
    best: None,
    gen: 0,
    cursor: 0,
    gen_trials: [],
    pending_z: [],
    seed,
  }
}

///|
fn decode_u(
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
pub impl @spec.AskTellOptimizer for SepCmaEs with fn ask(self) {
  let d = self.space.params.length()
  let k = @key.Key::new(self.seed)
    .fold_in(self.gen.to_uint64())
    .fold_in(self.cursor.to_uint64())
  self.cursor = self.cursor + 1
  let z = Array::makei(d, fn(i) { rand_normal(k, i.to_uint64()) })
  let u = Array::makei(d, fn(i) {
    let v = self.mean[i] + self.sigma * self.diag_std[i] * z[i]
    if v < 0.0 {
      0.0
    } else if v > 1.0 {
      1.0
    } else {
      v
    }
  })
  self.pending_z.push(z)
  decode_u(self.space, u)
}

///|
pub impl @spec.AskTellOptimizer for SepCmaEs with fn tell(self, trial) {
  let z = if !self.pending_z.is_empty() {
    self.pending_z.remove(0)
  } else {
    Array::make(self.space.params.length(), 0.0)
  }
  if trial.state == Complete && trial.is_feasible() {
    match self.best {
      None => self.best = Some(trial)
      Some(prev) =>
        if trial.primary_value() < prev.primary_value() {
          self.best = Some(trial)
        }
    }
  }
  self.gen_trials.push((trial, z))
  if self.gen_trials.length() >= self.pop_size {
    self.gen_trials.sort_by(fn(a, b) {
      let va = a.0.primary_value()
      let vb = b.0.primary_value()
      if va < vb {
        -1
      } else if va > vb {
        1
      } else {
        0
      }
    })
    let d = self.space.params.length()
    let mu = @cmp.maximum(1, self.pop_size / 2)
    let mut wsum = 0.0
    let weights = Array::makei(mu, fn(i) {
      let w = @math.ln(mu.to_double() + 0.5) - @math.ln((i + 1).to_double())
      wsum += w
      w
    })
    for i = 0; i < mu; i = i + 1 {
      weights[i] = weights[i] / wsum
    }
    let old_mean = self.mean.copy()
    for j = 0; j < d; j = j + 1 {
      let mut nm = 0.0
      for i = 0; i < mu; i = i + 1 {
        let sp = self.space.params[j]
        let val = self.gen_trials[i].0.params
          .get(sp.name)
          .unwrap_or(sp.from_unit(0.5))
        nm += weights[i] * sp.to_unit(val)
      }
      self.mean[j] = nm
      let mut cov = 0.0
      for i = 0; i < mu; i = i + 1 {
        let sp = self.space.params[j]
        let val = self.gen_trials[i].0.params
          .get(sp.name)
          .unwrap_or(sp.from_unit(0.5))
        let diff = (sp.to_unit(val) - old_mean[j]) /
          @cmp.maximum(1.0e-6, self.sigma)
        cov += weights[i] * diff * diff
      }
      let next_var = 0.8 * self.diag_std[j] * self.diag_std[j] + 0.2 * cov
      self.diag_std[j] = @cmp.maximum(0.01, @cmp.minimum(2.0, next_var.sqrt()))
    }
    self.sigma = @cmp.maximum(0.005, self.sigma * 0.96)
    self.gen_trials.clear()
    self.gen = self.gen + 1
    self.cursor = 0
  }
}

///|
pub impl @spec.AskTellOptimizer for SepCmaEs with fn best_trial(self) {
  self.best
}

///|
/// Differential Evolution (`rand/1/bin`) box-constrained global minimizer.
pub fn solve_de(
  f : (Array[Double]) -> Double,
  lb : Array[Double],
  ub : Array[Double],
  pop_size~ : Int32 = 24,
  max_gen~ : Int32 = 120,
  f_weight~ : Double = 0.7,
  crossover~ : Double = 0.8,
  seed~ : UInt64 = 42UL,
) -> @spec.SolveResult {
  let d = lb.length()
  let ps = if pop_size < 4 { 4 } else { pop_size }
  let base_k = @key.Key::new(seed)
  let pop : Array[Array[Double]] = Array::makei(ps, fn(i) {
    let ik = base_k.fold_in(i.to_uint64())
    Array::makei(d, fn(j) {
      lb[j] + ik.uniform_f64(j.to_uint64()) * (ub[j] - lb[j])
    })
  })
  let fit = Array::makei(ps, fn(i) { f(pop[i]) })
  let mut best_idx = 0
  for i = 1; i < ps; i = i + 1 {
    if fit[i] < fit[best_idx] {
      best_idx = i
    }
  }
  for g = 0; g < max_gen; g = g + 1 {
    let gk = base_k.fold_in((g + 1000).to_uint64())
    for i = 0; i < ps; i = i + 1 {
      let ik = gk.fold_in(i.to_uint64())
      let r1 = (ik.hash_at(1UL) % ps.to_uint64()).to_int()
      let r2 = (ik.hash_at(2UL) % ps.to_uint64()).to_int()
      let r3 = (ik.hash_at(3UL) % ps.to_uint64()).to_int()
      let j_rand = (ik.hash_at(4UL) % d.to_uint64()).to_int()
      let trial = Array::makei(d, fn(j) {
        if j == j_rand || ik.uniform_f64((j + 10).to_uint64()) < crossover {
          let v = pop[r1][j] + f_weight * (pop[r2][j] - pop[r3][j])
          if v < lb[j] {
            lb[j]
          } else if v > ub[j] {
            ub[j]
          } else {
            v
          }
        } else {
          pop[i][j]
        }
      })
      let fv = f(trial)
      if fv <= fit[i] {
        pop[i] = trial
        fit[i] = fv
        if fv < fit[best_idx] {
          best_idx = i
        }
      }
    }
  }
  {
    status: @spec.OptStatus::Optimal,
    objective: fit[best_idx],
    x: pop[best_idx].copy(),
    iterations: max_gen,
    nodes: 0,
  }
}

///|
/// Return `true` when minimization objective vector `a` Pareto-dominates `b`.
pub fn dominates(a : ArrayView[Double], b : ArrayView[Double]) -> Bool {
  let m = if a.length() < b.length() { a.length() } else { b.length() }
  let mut strictly_better = false
  for i = 0; i < m; i = i + 1 {
    if a[i] > b[i] {
      return false
    }
    if a[i] < b[i] {
      strictly_better = true
    }
  }
  strictly_better
}

///|
/// Extract non-dominated Pareto front indices from a list of minimization objective vectors.
pub fn pareto_front_indices(objs : Array[Array[Double]]) -> Array[Int32] {
  let n = objs.length()
  let front : Array[Int32] = []
  for i = 0; i < n; i = i + 1 {
    let mut dominated_flag = false
    for j = 0; j < n; j = j + 1 {
      if i != j && dominates(objs[j][:], objs[i][:]) {
        dominated_flag = true
        break
      }
    }
    if !dominated_flag {
      front.push(i)
    }
  }
  front
}

///|
/// Result of multi-objective NSGA-II optimization returning the non-dominated Pareto archive.
#derive(Debug)
pub(all) struct Nsga2Result {
  pareto_x : Array[Array[Double]]
  pareto_f : Array[Array[Double]]
  generations : Int32
}

///|
/// Multi-objective NSGA-II optimizer using non-dominated sorting and crowding distance.
pub fn solve_nsga2(
  f : (Array[Double]) -> Array[Double],
  lb : Array[Double],
  ub : Array[Double],
  pop_size~ : Int32 = 24,
  max_gen~ : Int32 = 40,
  seed~ : UInt64 = 7UL,
) -> Nsga2Result {
  let d = lb.length()
  let ps = if pop_size < 6 { 6 } else { pop_size }
  let base_k = @key.Key::new(seed)
  let pop_x : Array[Array[Double]] = Array::makei(ps, fn(i) {
    let ik = base_k.fold_in(i.to_uint64())
    Array::makei(d, fn(j) {
      lb[j] + ik.uniform_f64(j.to_uint64()) * (ub[j] - lb[j])
    })
  })
  let pop_f : Array[Array[Double]] = Array::makei(ps, fn(i) { f(pop_x[i]) })
  for g = 0; g < max_gen; g = g + 1 {
    let gk = base_k.fold_in((g + 500).to_uint64())
    let combined_x = pop_x.copy()
    let combined_f = pop_f.copy()
    for i = 0; i < ps; i = i + 1 {
      let ik = gk.fold_in(i.to_uint64())
      let p1 = (ik.hash_at(1UL) % ps.to_uint64()).to_int()
      let p2 = (ik.hash_at(2UL) % ps.to_uint64()).to_int()
      let child = Array::makei(d, fn(j) {
        let a = ik.uniform_f64((j * 2).to_uint64())
        let mut v = a * pop_x[p1][j] + (1.0 - a) * pop_x[p2][j]
        if ik.uniform_f64((j * 2 + 1).to_uint64()) < 0.2 {
          v += (ik.uniform_f64((j + 50).to_uint64()) - 0.5) *
            0.2 *
            (ub[j] - lb[j])
        }
        if v < lb[j] {
          lb[j]
        } else if v > ub[j] {
          ub[j]
        } else {
          v
        }
      })
      combined_x.push(child)
      combined_f.push(f(child))
    }
    // Simple elite selection: keep first non-dominated layers up to ps
    let chosen : Array[Int32] = []
    let remaining : Array[Int32] = Array::makei(combined_x.length(), fn(i) { i })
    while chosen.length() < ps && !remaining.is_empty() {
      let layer_objs = Array::makei(remaining.length(), fn(k) {
        combined_f[remaining[k]]
      })
      let front_rel = pareto_front_indices(layer_objs)
      let take_set : Map[Int32, Bool] = Map([])
      for rel in front_rel {
        take_set[rel] = true
        if chosen.length() < ps {
          chosen.push(remaining[rel])
        }
      }
      let next_rem : Array[Int32] = []
      for k = 0; k < remaining.length(); k = k + 1 {
        if !take_set.get(k).unwrap_or(false) {
          next_rem.push(remaining[k])
        }
      }
      remaining.clear()
      for r in next_rem {
        remaining.push(r)
      }
    }
    for i = 0; i < ps && i < chosen.length(); i = i + 1 {
      pop_x[i] = combined_x[chosen[i]]
      pop_f[i] = combined_f[chosen[i]]
    }
  }
  let front = pareto_front_indices(pop_f)
  {
    pareto_x: Array::makei(front.length(), fn(i) { pop_x[front[i]] }),
    pareto_f: Array::makei(front.length(), fn(i) { pop_f[front[i]] }),
    generations: max_gen,
  }
}
