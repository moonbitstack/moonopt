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
