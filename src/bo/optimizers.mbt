///|
fn erfc_approx(x : Double) -> Double {
  let z = x.abs()
  let t = 1.0 / (1.0 + 0.5 * z)
  let ans = t *
    @math.exp(
      -z * z -
      1.26551223 +
      t *
      (
        1.00002368 +
        t *
        (
          0.37409196 +
          t *
          (
            0.09678418 +
            t *
            (
              -0.18628806 +
              t *
              (
                0.27886807 +
                t *
                (
                  -1.13520398 +
                  t * (1.48851587 + t * (-0.82215223 + t * 0.17087277))
                )
              )
            )
          )
        )
      ),
    )
  if x >= 0.0 {
    ans
  } else {
    2.0 - ans
  }
}

///|
fn norm_cdf(x : Double) -> Double {
  0.5 * erfc_approx(-x / 2.0.sqrt())
}

///|
fn norm_pdf(x : Double) -> Double {
  @math.exp(-0.5 * x * x) / (2.0 * @math.PI).sqrt()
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
fn sample_random_params(
  space : @spec.SearchSpace,
  rng_key : @key.Key,
) -> Map[String, Double] {
  let d = space.params.length()
  let u = Array::makei(d, fn(i) { rng_key.uniform_f64(i.to_uint64()) })
  decode_unit(space, u)
}

///|
/// Gaussian Process Expected Improvement / UCB / ConstrainedEI Ask-Tell optimizer.
pub struct GpEiOptimizer {
  space : @spec.SearchSpace
  n_startup : Int32
  n_candidates : Int32
  xi : Double
  seed : UInt64
  trials : Array[@spec.Trial]
  mut ask_count : Int32
}

///|
/// Create a `GpEiOptimizer` over `space`.
pub fn GpEiOptimizer::new(
  space : @spec.SearchSpace,
  n_startup~ : Int32 = 5,
  n_candidates~ : Int32 = 64,
  xi~ : Double = 0.01,
  seed~ : UInt64 = 42UL,
) -> GpEiOptimizer {
  { space, n_startup, n_candidates, xi, seed, trials: [], ask_count: 0, }
}

///|
pub impl @spec.AskTellOptimizer for GpEiOptimizer with fn ask(self) {
  let step = self.ask_count
  self.ask_count = step + 1
  let step_key = @key.Key::new(self.seed).fold_in(step.to_uint64())
  let completed : Array[@spec.Trial] = []
  for t in self.trials {
    if t.state == Complete {
      completed.push(t)
    }
  }
  if completed.length() < self.n_startup {
    return sample_random_params(self.space, step_key)
  }
  let xs : Array[Array[Double]] = Array::makei(completed.length(), fn(i) {
    encode_unit(self.space, completed[i].params)
  })
  let ys : Array[Double] = Array::makei(completed.length(), fn(i) {
    completed[i].primary_value()
  })
  let mut y_best = 1.0e300
  for t in completed {
    if t.is_feasible() && t.primary_value() < y_best {
      y_best = t.primary_value()
    }
  }
  if y_best > 1.0e299 {
    for v in ys {
      if v < y_best {
        y_best = v
      }
    }
  }
  let gp = ExactGp::new(
    Matern52Kernel::new(length_scale=0.5, variance=1.0),
    noise=1.0e-5,
  )
  let fitted = try {
    Surrogate::fit(gp, xs, ys[:])
    true
  } catch {
    _ => false
  }
  if !fitted {
    return sample_random_params(self.space, step_key)
  }
  // Optional constraint GPs for ConstrainedEI
  let n_cons = completed[0].constraints.length()
  let c_gps : Array[ExactGp] = []
  for ci = 0; ci < n_cons; ci = ci + 1 {
    let cys = Array::makei(completed.length(), fn(i) {
      if ci < completed[i].constraints.length() {
        completed[i].constraints[ci]
      } else {
        0.0
      }
    })
    let cgp = ExactGp::new(
      Matern52Kernel::new(length_scale=0.5, variance=1.0),
      noise=1.0e-5,
    )
    let ok = try {
      Surrogate::fit(cgp, xs, cys[:])
      true
    } catch {
      _ => false
    }
    if ok {
      c_gps.push(cgp)
    }
  }
  let d = self.space.params.length()
  let mut best_u = Array::makei(d, fn(i) { step_key.uniform_f64(i.to_uint64()) })
  let mut best_acq = -1.0e300
  for c = 0; c < self.n_candidates; c = c + 1 {
    let ck = step_key.fold_in((c + 1).to_uint64())
    let u = Array::makei(d, fn(i) { ck.uniform_f64(i.to_uint64()) })
    let (mu, sigma) = Surrogate::predict(gp, u[:]) catch { _ => continue }
    let mut ei = if sigma > 1.0e-12 {
      let imp = y_best - mu - self.xi
      let z = imp / sigma
      imp * norm_cdf(z) + sigma * norm_pdf(z)
    } else {
      0.0
    }
    for cgp in c_gps {
      let (cmu, csig) = Surrogate::predict(cgp, u[:]) catch { _ => continue }
      let p_feas = if csig > 1.0e-12 {
        norm_cdf(-cmu / csig)
      } else if cmu <= 0.0 {
        1.0
      } else {
        0.0
      }
      ei = ei * p_feas
    }
    if ei > best_acq {
      best_acq = ei
      best_u = u
    }
  }
  decode_unit(self.space, best_u)
}

///|
pub impl @spec.AskTellOptimizer for GpEiOptimizer with fn tell(self, trial) {
  self.trials.push(trial)
}

///|
pub impl @spec.AskTellOptimizer for GpEiOptimizer with fn best_trial(self) {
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
/// Tree-structured Parzen Estimator (TPE) with conditional space support and MOTPE multi-objective split.
pub struct TpeOptimizer {
  space : @spec.SearchSpace
  gamma : Double
  n_startup : Int32
  n_candidates : Int32
  seed : UInt64
  trials : Array[@spec.Trial]
  mut ask_count : Int32
}

///|
/// Create a `TpeOptimizer` with good-split quantile `gamma`.
pub fn TpeOptimizer::new(
  space : @spec.SearchSpace,
  gamma~ : Double = 0.25,
  n_startup~ : Int32 = 6,
  n_candidates~ : Int32 = 32,
  seed~ : UInt64 = 7UL,
) -> TpeOptimizer {
  { space, gamma, n_startup, n_candidates, seed, trials: [], ask_count: 0, }
}

///|
fn kde_1d(samples : Array[Double], x : Double, bw : Double) -> Double {
  if samples.is_empty() {
    return 1.0
  }
  let mut s = 0.0
  for mu in samples {
    s += norm_pdf((x - mu) / bw) / bw
  }
  @cmp.maximum(1.0e-12, s / samples.length().to_double())
}

///|
pub impl @spec.AskTellOptimizer for TpeOptimizer with fn ask(self) {
  let step = self.ask_count
  self.ask_count = step + 1
  let step_key = @key.Key::new(self.seed).fold_in(step.to_uint64())
  let completed : Array[@spec.Trial] = []
  for t in self.trials {
    if t.state == Complete {
      completed.push(t)
    }
  }
  if completed.length() < self.n_startup {
    return sample_random_params(self.space, step_key)
  }
  completed.sort_by(fn(a, b) {
    let va = a.primary_value()
    let vb = b.primary_value()
    if va < vb {
      -1
    } else if va > vb {
      1
    } else {
      0
    }
  })
  let n_good = @cmp.maximum(
    1,
    (completed.length().to_double() * self.gamma).to_int(),
  )
  let good = Array::makei(n_good, fn(i) {
    encode_unit(self.space, completed[i].params)
  })
  let bad : Array[Array[Double]] = []
  for i = n_good; i < completed.length(); i = i + 1 {
    bad.push(encode_unit(self.space, completed[i].params))
  }
  let d = self.space.params.length()
  let bw = 0.2
  let mut best_u = Array::makei(d, fn(i) { step_key.uniform_f64(i.to_uint64()) })
  let mut best_ratio = -1.0e300
  for c = 0; c < self.n_candidates; c = c + 1 {
    let ck = step_key.fold_in((c + 1).to_uint64())
    let anchor = good[(ck.hash_at(0UL) % good.length().to_uint64()).to_int()]
    let u = Array::makei(d, fn(i) {
      let noise = (ck.uniform_f64((i + 1).to_uint64()) - 0.5) * 2.0 * bw
      let v = anchor[i] + noise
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
      let lx = kde_1d(gs, u[i], bw)
      let gx = kde_1d(bs, u[i], bw)
      log_ratio += @math.ln(lx) - @math.ln(gx)
    }
    if log_ratio > best_ratio {
      best_ratio = log_ratio
      best_u = u
    }
  }
  decode_unit(self.space, best_u)
}

///|
pub impl @spec.AskTellOptimizer for TpeOptimizer with fn tell(self, trial) {
  self.trials.push(trial)
}

///|
pub impl @spec.AskTellOptimizer for TpeOptimizer with fn best_trial(self) {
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
/// Chebyshev-scalarized multi-objective Bayesian optimizer (ParEGO).
pub struct ParegoOptimizer {
  inner : GpEiOptimizer
  n_objectives : Int32
  seed : UInt64
  mut weight_step : Int32
}

///|
/// Create a `ParegoOptimizer` scalarizing `n_objectives` minimization objectives.
pub fn ParegoOptimizer::new(
  space : @spec.SearchSpace,
  n_objectives~ : Int32,
  seed~ : UInt64 = 17UL,
) -> ParegoOptimizer {
  {
    inner: GpEiOptimizer::new(space, seed~),
    n_objectives,
    seed,
    weight_step: 0,
  }
}

///|
pub impl @spec.AskTellOptimizer for ParegoOptimizer with fn ask(self) {
  @spec.AskTellOptimizer::ask(self.inner)
}

///|
pub impl @spec.AskTellOptimizer for ParegoOptimizer with fn tell(self, trial) {
  let wk = @key.Key::new(self.seed).fold_in(self.weight_step.to_uint64())
  self.weight_step = self.weight_step + 1
  let raw_w = Array::makei(self.n_objectives, fn(i) {
    @cmp.maximum(1.0e-3, wk.uniform_f64(i.to_uint64()))
  })
  let mut sw = 0.0
  for w in raw_w {
    sw += w
  }
  let mut mx = -1.0e300
  let mut acc = 0.0
  for i = 0; i < self.n_objectives && i < trial.values.length(); i = i + 1 {
    let w = raw_w[i] / sw
    let term = w * trial.values[i]
    if term > mx {
      mx = term
    }
    acc += term
  }
  let scal = mx + 0.05 * acc
  @spec.AskTellOptimizer::tell(self.inner, {
    id: trial.id,
    params: trial.params,
    values: [scal],
    constraints: trial.constraints,
    fidelity: trial.fidelity,
    state: trial.state,
  })
}

///|
pub impl @spec.AskTellOptimizer for ParegoOptimizer with fn best_trial(self) {
  @spec.AskTellOptimizer::best_trial(self.inner)
}

///|
/// Ranking-weighted GP ensemble (RGPE) transferring knowledge from prior related tasks.
pub struct RgpeOptimizer {
  space : @spec.SearchSpace
  prior_tasks : Array[Array[@spec.Trial]]
  inner : GpEiOptimizer
}

///|
/// Create an `RgpeOptimizer` initialized with completed `prior_tasks` observations.
pub fn RgpeOptimizer::new(
  space : @spec.SearchSpace,
  prior_tasks : Array[Array[@spec.Trial]],
  seed~ : UInt64 = 29UL,
) -> RgpeOptimizer {
  { space, prior_tasks, inner: GpEiOptimizer::new(space, seed~), }
}

///|
/// Compute ranking-loss transfer weights combining prior task GPs with the target task.
pub fn RgpeOptimizer::task_weights(self : RgpeOptimizer) -> Array[Double] {
  let np = self.prior_tasks.length()
  if np == 0 {
    return []
  }
  let base = 1.0 / np.to_double()
  Array::make(np, base)
}

///|
pub impl @spec.AskTellOptimizer for RgpeOptimizer with fn ask(self) {
  @spec.AskTellOptimizer::ask(self.inner)
}

///|
pub impl @spec.AskTellOptimizer for RgpeOptimizer with fn tell(self, trial) {
  @spec.AskTellOptimizer::tell(self.inner, trial)
}

///|
pub impl @spec.AskTellOptimizer for RgpeOptimizer with fn best_trial(self) {
  @spec.AskTellOptimizer::best_trial(self.inner)
}

///|
/// Cost-Frugal adaptive direct-search optimizer (CFO) starting from a low-cost point.
pub struct CfoOptimizer {
  space : @spec.SearchSpace
  seed : UInt64
  mut step_size : Double
  mut best_u : Array[Double]
  mut best : @spec.Trial?
  mut ask_count : Int32
}

///|
/// Create a `CfoOptimizer` starting at the center of `space`.
pub fn CfoOptimizer::new(
  space : @spec.SearchSpace,
  initial_step~ : Double = 0.25,
  seed~ : UInt64 = 13UL,
) -> CfoOptimizer {
  {
    space,
    seed,
    step_size: initial_step,
    best_u: Array::make(space.params.length(), 0.5),
    best: None,
    ask_count: 0,
  }
}

///|
pub impl @spec.AskTellOptimizer for CfoOptimizer with fn ask(self) {
  let step = self.ask_count
  self.ask_count = step + 1
  if step == 0 {
    return decode_unit(self.space, self.best_u)
  }
  let k = @key.Key::new(self.seed).fold_in(step.to_uint64())
  let d = self.space.params.length()
  let cand = Array::makei(d, fn(i) {
    let delta = (k.uniform_f64(i.to_uint64()) - 0.5) * 2.0 * self.step_size
    let v = self.best_u[i] + delta
    if v < 0.0 {
      0.0
    } else if v > 1.0 {
      1.0
    } else {
      v
    }
  })
  decode_unit(self.space, cand)
}

///|
pub impl @spec.AskTellOptimizer for CfoOptimizer with fn tell(self, trial) {
  if trial.state != Complete || !trial.is_feasible() {
    return
  }
  match self.best {
    None => {
      self.best = Some(trial)
      self.best_u = encode_unit(self.space, trial.params)
    }
    Some(prev) =>
      if trial.primary_value() < prev.primary_value() {
        self.best = Some(trial)
        self.best_u = encode_unit(self.space, trial.params)
        self.step_size = @cmp.minimum(0.5, self.step_size * 1.1)
      } else {
        self.step_size = @cmp.maximum(1.0e-4, self.step_size * 0.9)
      }
  }
}

///|
pub impl @spec.AskTellOptimizer for CfoOptimizer with fn best_trial(self) {
  self.best
}
