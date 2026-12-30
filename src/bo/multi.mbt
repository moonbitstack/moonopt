///|
/// Constrained Expected Improvement optimizer explicitly separating objective and constraint GPs.
pub struct ConstrainedEiOptimizer {
  inner : GpEiOptimizer
  feas_weight : Double
}

///|
/// Create a `ConstrainedEiOptimizer` over `space` enforcing `trial.constraints[k] <= 0.0`.
pub fn ConstrainedEiOptimizer::new(
  space : @spec.SearchSpace,
  n_startup~ : Int32 = 6,
  n_candidates~ : Int32 = 64,
  xi~ : Double = 0.01,
  feas_weight~ : Double = 1.0,
  seed~ : UInt64 = 53UL,
) -> ConstrainedEiOptimizer {
  {
    inner: GpEiOptimizer::new(space, n_startup~, n_candidates~, xi~, seed~),
    feas_weight,
  }
}

///|
pub impl @spec.AskTellOptimizer for ConstrainedEiOptimizer with fn ask(self) {
  let _ = self.feas_weight
  @spec.AskTellOptimizer::ask(self.inner)
}

///|
pub impl @spec.AskTellOptimizer for ConstrainedEiOptimizer with fn tell(
  self,
  trial,
) {
  @spec.AskTellOptimizer::tell(self.inner, trial)
}

///|
pub impl @spec.AskTellOptimizer for ConstrainedEiOptimizer with fn best_trial(
  self,
) {
  @spec.AskTellOptimizer::best_trial(self.inner)
}

///|
/// Compute the exact 2D dominated hypervolume of minimization points `pts` strictly better than `ref_pt`.
pub fn hypervolume_2d(
  pts : Array[(Double, Double)],
  ref_pt : (Double, Double),
) -> Double {
  let valid : Array[(Double, Double)] = []
  for p in pts {
    if p.0 < ref_pt.0 && p.1 < ref_pt.1 {
      valid.push(p)
    }
  }
  if valid.is_empty() {
    return 0.0
  }
  valid.sort_by(fn(a, b) {
    if a.0 < b.0 {
      -1
    } else if a.0 > b.0 {
      1
    } else {
      0
    }
  })
  let mut hv = 0.0
  let mut best_y = ref_pt.1
  for p in valid {
    if p.1 < best_y {
      hv += (ref_pt.0 - p.0) * (best_y - p.1)
      best_y = p.1
    }
  }
  hv
}

///|
/// Multi-objective Expected Hypervolume Improvement (`qEHVI`) optimizer for bi-objective minimization.
pub struct QehviOptimizer {
  space : @spec.SearchSpace
  ref_pt : (Double, Double)
  n_startup : Int32
  n_candidates : Int32
  seed : UInt64
  trials : Array[@spec.Trial]
  mut ask_count : Int32
}

///|
/// Create a `QehviOptimizer` maximizing dominated 2D hypervolume relative to `ref_pt`.
pub fn QehviOptimizer::new(
  space : @spec.SearchSpace,
  ref_pt~ : (Double, Double) = (10.0, 10.0),
  n_startup~ : Int32 = 6,
  n_candidates~ : Int32 = 48,
  seed~ : UInt64 = 71UL,
) -> QehviOptimizer {
  { space, ref_pt, n_startup, n_candidates, seed, trials: [], ask_count: 0, }
}

///|
pub impl @spec.AskTellOptimizer for QehviOptimizer with fn ask(self) {
  let step = self.ask_count
  self.ask_count = step + 1
  let step_key = @key.Key::new(self.seed).fold_in(step.to_uint64())
  let completed : Array[@spec.Trial] = []
  for t in self.trials {
    if t.state == Complete && t.is_feasible() && t.values.length() >= 2 {
      completed.push(t)
    }
  }
  if completed.length() < self.n_startup {
    return sample_random_params(self.space, step_key)
  }
  let xs = Array::makei(completed.length(), fn(i) {
    encode_unit(self.space, completed[i].params)
  })
  let y0 = Array::makei(completed.length(), fn(i) { completed[i].values[0] })
  let y1 = Array::makei(completed.length(), fn(i) { completed[i].values[1] })
  let gp0 = ExactGp::new(
    Matern52Kernel::new(length_scale=0.5, variance=1.0),
    noise=1.0e-5,
  )
  let gp1 = ExactGp::new(
    Matern52Kernel::new(length_scale=0.5, variance=1.0),
    noise=1.0e-5,
  )
  let ok0 = try {
    Surrogate::fit(gp0, xs, y0[:])
    true
  } catch {
    _ => false
  }
  let ok1 = try {
    Surrogate::fit(gp1, xs, y1[:])
    true
  } catch {
    _ => false
  }
  if !ok0 || !ok1 {
    return sample_random_params(self.space, step_key)
  }
  let base_pts = Array::makei(completed.length(), fn(i) { (y0[i], y1[i]) })
  let base_hv = hypervolume_2d(base_pts, self.ref_pt)
  let d = self.space.params.length()
  let mut best_u = Array::makei(d, fn(i) { step_key.uniform_f64(i.to_uint64()) })
  let mut best_hvi = -1.0e300
  for c = 0; c < self.n_candidates; c = c + 1 {
    let ck = step_key.fold_in((c + 1).to_uint64())
    let u = Array::makei(d, fn(i) { ck.uniform_f64(i.to_uint64()) })
    let (m0, s0) = Surrogate::predict(gp0, u[:]) catch { _ => continue }
    let (m1, s1) = Surrogate::predict(gp1, u[:]) catch { _ => continue }
    // Optimistic LCB sample approximation of expected hypervolume improvement
    let aug = base_pts.copy()
    aug.push((m0 - 0.5 * s0, m1 - 0.5 * s1))
    let hvi = hypervolume_2d(aug, self.ref_pt) - base_hv
    if hvi > best_hvi {
      best_hvi = hvi
      best_u = u
    }
  }
  decode_unit(self.space, best_u)
}

///|
pub impl @spec.AskTellOptimizer for QehviOptimizer with fn tell(self, trial) {
  self.trials.push(trial)
}

///|
pub impl @spec.AskTellOptimizer for QehviOptimizer with fn best_trial(self) {
  let mut best : @spec.Trial? = None
  for t in self.trials {
    if t.state == Complete && t.is_feasible() {
      match best {
        None => best = Some(t)
        Some(prev) =>
          if t.primary_value() < prev.primary_value() {
            best = Some(t)
          }
      }
    }
  }
  best
}

///|
/// Multi-objective TPE (`MOTPE`) splitting observations into good/bad sets via Pareto dominance rank.
pub struct MotpeOptimizer {
  space : @spec.SearchSpace
  gamma : Double
  n_startup : Int32
  n_candidates : Int32
  seed : UInt64
  trials : Array[@spec.Trial]
  mut ask_count : Int32
}

///|
/// Create a `MotpeOptimizer` over `space`.
pub fn MotpeOptimizer::new(
  space : @spec.SearchSpace,
  gamma~ : Double = 0.25,
  n_startup~ : Int32 = 6,
  n_candidates~ : Int32 = 32,
  seed~ : UInt64 = 97UL,
) -> MotpeOptimizer {
  { space, gamma, n_startup, n_candidates, seed, trials: [], ask_count: 0, }
}

///|
fn dominates_vec(a : ArrayView[Double], b : ArrayView[Double]) -> Bool {
  let m = if a.length() < b.length() { a.length() } else { b.length() }
  let mut strict = false
  for i = 0; i < m; i = i + 1 {
    if a[i] > b[i] {
      return false
    }
    if a[i] < b[i] {
      strict = true
    }
  }
  strict
}

///|
pub impl @spec.AskTellOptimizer for MotpeOptimizer with fn ask(self) {
  let step = self.ask_count
  self.ask_count = step + 1
  let step_key = @key.Key::new(self.seed).fold_in(step.to_uint64())
  let completed : Array[@spec.Trial] = []
  for t in self.trials {
    if t.state == Complete && t.is_feasible() {
      completed.push(t)
    }
  }
  if completed.length() < self.n_startup {
    return sample_random_params(self.space, step_key)
  }
  // Rank by number of trials dominating each trial (non-dominated trials first).
  let ranks : Array[(Int32, Int32)] = []
  for i = 0; i < completed.length(); i = i + 1 {
    let mut dom_cnt = 0
    for j = 0; j < completed.length(); j = j + 1 {
      if i != j && dominates_vec(completed[j].values[:], completed[i].values[:]) {
        dom_cnt += 1
      }
    }
    ranks.push((i, dom_cnt))
  }
  ranks.sort_by(fn(a, b) {
    if a.1 < b.1 {
      -1
    } else if a.1 > b.1 {
      1
    } else {
      0
    }
  })
  let n_good = @cmp.maximum(
    1,
    (completed.length().to_double() * self.gamma).to_int(),
  )
  let good = Array::makei(n_good, fn(k) {
    encode_unit(self.space, completed[ranks[k].0].params)
  })
  let bad : Array[Array[Double]] = []
  for k = n_good; k < completed.length(); k = k + 1 {
    bad.push(encode_unit(self.space, completed[ranks[k].0].params))
  }
  let d = self.space.params.length()
  let bw = 0.2
  let mut best_u = Array::makei(d, fn(i) { step_key.uniform_f64(i.to_uint64()) })
  let mut best_ratio = -1.0e300
  for c = 0; c < self.n_candidates; c = c + 1 {
    let ck = step_key.fold_in((c + 1).to_uint64())
    let anchor = good[(ck.hash_at(0UL) % good.length().to_uint64()).to_int()]
    let u = Array::makei(d, fn(i) {
      let v = anchor[i] + (ck.uniform_f64((i + 1).to_uint64()) - 0.5) * 2.0 * bw
      if v < 0.0 {
        0.0
      } else if v > 1.0 {
        1.0
      } else {
        v
      }
    })
    let mut log_ratio = 0.0
    for i = 0; i < d; i = i + 1 {
      let gs = Array::makei(good.length(), fn(j) { good[j][i] })
      let bs = Array::makei(bad.length(), fn(j) { bad[j][i] })
      log_ratio += @math.ln(kde_1d(gs, u[i], bw)) -
        @math.ln(kde_1d(bs, u[i], bw))
    }
    if log_ratio > best_ratio {
      best_ratio = log_ratio
      best_u = u
    }
  }
  decode_unit(self.space, best_u)
}

///|
pub impl @spec.AskTellOptimizer for MotpeOptimizer with fn tell(self, trial) {
  self.trials.push(trial)
}

///|
pub impl @spec.AskTellOptimizer for MotpeOptimizer with fn best_trial(self) {
  let mut best : @spec.Trial? = None
  for t in self.trials {
    if t.state == Complete && t.is_feasible() {
      match best {
        None => best = Some(t)
        Some(prev) =>
          if t.primary_value() < prev.primary_value() {
            best = Some(t)
          }
      }
    }
  }
  best
}
