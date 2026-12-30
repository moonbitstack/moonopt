///|
/// High-dimensional Trust-Region Bayesian Optimization (`TuRBO-1`) implementing `AskTellOptimizer`.
/// Maintains a dynamic hyperrectangular trust region centered on the incumbent best trial,
/// expanding on consecutive improvements and shrinking on stagnation.
pub struct TurboOptimizer {
  space : @spec.SearchSpace
  mut length : Double
  length_min : Double
  length_max : Double
  mut success_count : Int32
  mut fail_count : Int32
  success_tol : Int32
  fail_tol : Int32
  n_init : Int32
  mut next_id : Int32
  rng : @key.Key
  mut rng_idx : UInt64
  history : Array[@spec.Trial]
}

///|
/// Construct a `TurboOptimizer` (`TuRBO-1`) over `space`.
pub fn TurboOptimizer::new(
  space : @spec.SearchSpace,
  seed~ : UInt64 = 42UL,
  n_init~ : Int32 = 8,
  length_init~ : Double = 0.8,
  length_min~ : Double = 0.015625,
  length_max~ : Double = 1.6,
  success_tol~ : Int32 = 3,
  fail_tol~ : Int32 = 4,
) -> TurboOptimizer {
  {
    space,
    length: length_init,
    length_min,
    length_max,
    success_count: 0,
    fail_count: 0,
    success_tol: if success_tol < 1 {
      1
    } else {
      success_tol
    },
    fail_tol: if fail_tol < 1 {
      1
    } else {
      fail_tol
    },
    n_init: if n_init < 2 {
      2
    } else {
      n_init
    },
    next_id: 0,
    rng: @key.Key::new(seed),
    rng_idx: 0UL,
    history: [],
  }
}

///|
/// Return the current trust-region edge length in `[0, 1]^d`.
pub fn TurboOptimizer::trust_length(self : TurboOptimizer) -> Double {
  self.length
}

///|
fn TurboOptimizer::clamp_unit(u : Double) -> Double {
  if u < 0.0 {
    0.0
  } else if u > 1.0 {
    1.0
  } else {
    u
  }
}

///|
fn TurboOptimizer::next_u01(self : TurboOptimizer) -> Double {
  let i = self.rng_idx
  self.rng_idx += 1UL
  self.rng.uniform_f64(i)
}

///|
fn TurboOptimizer::incumbent(self : TurboOptimizer) -> @spec.Trial? {
  let mut best : @spec.Trial? = None
  for t in self.history {
    if t.state != Complete || !t.is_feasible() {
      continue
    }
    match best {
      None => best = Some(t)
      Some(b) => if t.primary_value() < b.primary_value() { best = Some(t) }
    }
  }
  best
}

///|
pub impl @spec.AskTellOptimizer for TurboOptimizer with fn ask(self) {
  let _ = self.next_id
  self.next_id += 1
  let d = self.space.params.length()
  let out : Map[String, Double] = Map([])
  let best = match self.incumbent() {
    Some(b) if self.history.length() >= self.n_init => b
    _ => {
      for i = 0; i < d; i = i + 1 {
        let spec = self.space.params[i]
        out[spec.name] = spec.from_unit(self.next_u01())
      }
      return out
    }
  }
  let center = Array::makei(d, fn(i) {
    let spec = self.space.params[i]
    match best.params.get(spec.name) {
      Some(v) => spec.to_unit(v)
      None => 0.5
    }
  })
  let xs : Array[Array[Double]] = []
  let ys : Array[Double] = []
  for t in self.history {
    if t.state != Complete {
      continue
    }
    xs.push(
      Array::makei(d, fn(i) {
        let spec = self.space.params[i]
        match t.params.get(spec.name) {
          Some(v) => spec.to_unit(v)
          None => 0.5
        }
      }),
    )
    ys.push(t.primary_value())
  }
  let gp = ExactGp::new(
    Matern52Kernel::new(length_scale=0.2, variance=1.0),
    noise=1.0e-5,
  )
  let fit_ok = try {
    Surrogate::fit(gp, xs, ys[:])
    true
  } catch {
    _ => false
  }
  let half = 0.5 * self.length
  if !fit_ok {
    for i = 0; i < d; i = i + 1 {
      let spec = self.space.params[i]
      let lo = TurboOptimizer::clamp_unit(center[i] - half)
      let hi = TurboOptimizer::clamp_unit(center[i] + half)
      out[spec.name] = spec.from_unit(lo + (hi - lo) * self.next_u01())
    }
    return out
  }
  let n_cand = if d * 12 < 64 {
    64
  } else if d * 12 > 256 {
    256
  } else {
    d * 12
  }
  let mut best_score = 1.0e300
  let mut best_u = center.copy()
  for _c = 0; _c < n_cand; _c = _c + 1 {
    let cand = Array::makei(d, fn(i) {
      let lo = TurboOptimizer::clamp_unit(center[i] - half)
      let hi = TurboOptimizer::clamp_unit(center[i] + half)
      lo + (hi - lo) * self.next_u01()
    })
    let (mu, std) = Surrogate::predict(gp, cand[:]) catch {
      _ => (1.0e300, 0.0)
    }
    let z = self.next_u01() + self.next_u01() - 1.0
    let score = mu - (1.0 + z) * std
    if score < best_score {
      best_score = score
      best_u = cand
    }
  }
  for i = 0; i < d; i = i + 1 {
    let spec = self.space.params[i]
    out[spec.name] = spec.from_unit(best_u[i])
  }
  out
}

///|
pub impl @spec.AskTellOptimizer for TurboOptimizer with fn tell(self, trial) {
  let prev_best = match self.incumbent() {
    Some(b) => b.primary_value()
    None => 1.0e300
  }
  self.history.push(trial)
  if trial.state == Complete && trial.primary_value() < prev_best - 1.0e-12 {
    self.success_count += 1
    self.fail_count = 0
  } else {
    self.fail_count += 1
    self.success_count = 0
  }
  if self.success_count >= self.success_tol {
    self.length = (self.length * 2.0).min(self.length_max)
    self.success_count = 0
  } else if self.fail_count >= self.fail_tol {
    self.length = (self.length * 0.5).max(self.length_min)
    self.fail_count = 0
    if self.length <= self.length_min + 1.0e-12 {
      self.length = 0.8
    }
  }
}

///|
pub impl @spec.AskTellOptimizer for TurboOptimizer with fn best_trial(self) {
  self.incumbent()
}
