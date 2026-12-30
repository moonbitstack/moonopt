///|
/// Joint multivariate Gaussian log-density of `x` under a mixture of isotropic-regularized
/// full-covariance kernels centered at `samples` (Scott's rule bandwidth).
fn mvn_kde_log_pdf(
  samples : Array[Array[Double]],
  x : Array[Double],
  d : Int32,
  ridge : Double,
) -> Double {
  let n = samples.length()
  if n == 0 || d == 0 {
    return 0.0
  }
  let nf = n.to_double()
  let df = d.to_double()
  // Bandwidth factor: Scott's rule h = n^(-1/(d+4))
  let h = @math.pow(nf, -1.0 / (df + 4.0))
  let h2 = h * h
  // Sample mean.
  let mean = Array::make(d, 0.0)
  for s in samples {
    for i = 0; i < d; i = i + 1 {
      mean[i] += s[i]
    }
  }
  for i = 0; i < d; i = i + 1 {
    mean[i] = mean[i] / nf
  }
  // Sample covariance with ridge shrinkage for positive definiteness.
  let cov = Array::makei(d, fn(_) { Array::make(d, 0.0) })
  let denom = if n > 1 { (n - 1).to_double() } else { 1.0 }
  for s in samples {
    for i = 0; i < d; i = i + 1 {
      let di = s[i] - mean[i]
      for j = i; j < d; j = j + 1 {
        let dj = s[j] - mean[j]
        cov[i][j] += di * dj
      }
    }
  }
  for i = 0; i < d; i = i + 1 {
    for j = i; j < d; j = j + 1 {
      let v = h2 * cov[i][j] / denom
      cov[i][j] = v
      cov[j][i] = v
    }
    cov[i][i] += ridge
  }
  // Cholesky factorization L L^T = cov.
  let l = Array::makei(d, fn(_) { Array::make(d, 0.0) })
  let mut log_det = 0.0
  for i = 0; i < d; i = i + 1 {
    for j = 0; j <= i; j = j + 1 {
      let mut s = cov[i][j]
      for k = 0; k < j; k = k + 1 {
        s -= l[i][k] * l[j][k]
      }
      if i == j {
        let v = if s > 1.0e-12 { s } else { 1.0e-12 }
        let root = v.sqrt()
        l[i][j] = root
        log_det += 2.0 * @math.ln(root)
      } else {
        l[i][j] = s / l[j][j]
      }
    }
  }
  let log_norm = -0.5 * (df * @math.ln(2.0 * 3.141592653589793) + log_det)
  // Log-sum-exp over mixture components centered at each sample.
  let exps : Array[Double] = []
  let mut max_e = -1.0e300
  let y = Array::make(d, 0.0)
  for s in samples {
    // Forward substitution L y = x - s.
    let mut quad = 0.0
    for i = 0; i < d; i = i + 1 {
      let mut rhs = x[i] - s[i]
      for k = 0; k < i; k = k + 1 {
        rhs -= l[i][k] * y[k]
      }
      let yi = rhs / l[i][i]
      y[i] = yi
      quad += yi * yi
    }
    let e = log_norm - 0.5 * quad
    exps.push(e)
    if e > max_e {
      max_e = e
    }
  }
  let mut sum_e = 0.0
  for e in exps {
    sum_e += @math.exp(e - max_e)
  }
  max_e + @math.ln(sum_e) - @math.ln(nf)
}

///|
/// Sample a multivariate candidate around `anchor` using empirical component covariance.
fn mvn_sample_around(
  anchor : Array[Double],
  samples : Array[Array[Double]],
  d : Int32,
  key : @key.Key,
  bw : Double,
) -> Array[Double] {
  let n = samples.length()
  if n < 2 {
    return Array::makei(d, fn(i) {
      let v = anchor[i] +
        (key.uniform_f64((i + 1).to_uint64()) - 0.5) * 2.0 * bw
      if v < 0.0 {
        0.0
      } else if v > 1.0 {
        1.0
      } else {
        v
      }
    })
  }
  // Pick a random peer to generate a correlated direction vector preserving coupling.
  let peer_idx = (key.hash_at(101UL) % n.to_uint64()).to_int()
  let peer = samples[peer_idx]
  let mix = (key.uniform_f64(202UL) - 0.5) * 2.0
  let h = @math.pow(n.to_double(), -1.0 / (d.to_double() + 4.0))
  Array::makei(d, fn(i) {
    let corr = mix * h * (peer[i] - anchor[i])
    let iso = (key.uniform_f64((i + 1).to_uint64()) - 0.5) * 2.0 * bw * h
    let v = anchor[i] + corr + iso
    if v < 0.0 {
      0.0
    } else if v > 1.0 {
      1.0
    } else {
      v
    }
  })
}

///|
/// Multivariate Tree-structured Parzen Estimator (TPE) capturing parameter interaction
/// coupling via joint multivariate Gaussian kernel density estimation, conditional group
/// decomposition (`group=true`), and constant-liar parallel batch `ask_batch`.
pub struct MultivariateTpe {
  space : @spec.SearchSpace
  gamma : Double
  n_startup : Int32
  n_candidates : Int32
  group : Bool
  seed : UInt64
  trials : Array[@spec.Trial]
  mut ask_count : Int32
}

///|
/// Create a `MultivariateTpe` optimizer over `space`.
pub fn MultivariateTpe::new(
  space : @spec.SearchSpace,
  gamma~ : Double = 0.25,
  n_startup~ : Int32 = 8,
  n_candidates~ : Int32 = 48,
  group~ : Bool = true,
  seed~ : UInt64 = 11UL,
) -> MultivariateTpe {
  {
    space,
    gamma,
    n_startup,
    n_candidates,
    group,
    seed,
    trials: [],
    ask_count: 0,
  }
}

///|
fn mtpe_suggest_with_trials(
  self : MultivariateTpe,
  trials : Array[@spec.Trial],
  step_key : @key.Key,
) -> Map[String, Double] {
  let completed : Array[@spec.Trial] = []
  for t in trials {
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
  let ridge = 0.02
  let mut best_u = Array::makei(d, fn(i) { step_key.uniform_f64(i.to_uint64()) })
  let mut best_ratio = -1.0e300
  for c = 0; c < self.n_candidates; c = c + 1 {
    let ck = step_key.fold_in((c + 1).to_uint64())
    let anchor = good[(ck.hash_at(0UL) % good.length().to_uint64()).to_int()]
    let u = mvn_sample_around(anchor, good, d, ck, bw)
    let log_ratio = if self.group && d >= 2 {
      mvn_kde_log_pdf(good, u, d, ridge) - mvn_kde_log_pdf(bad, u, d, ridge)
    } else {
      let mut s = 0.0
      for i = 0; i < d; i = i + 1 {
        let gs = Array::makei(good.length(), fn(j) { good[j][i] })
        let bs = Array::makei(bad.length(), fn(j) { bad[j][i] })
        s += @math.ln(kde_1d(gs, u[i], bw)) - @math.ln(kde_1d(bs, u[i], bw))
      }
      s
    }
    if log_ratio > best_ratio {
      best_ratio = log_ratio
      best_u = u
    }
  }
  decode_unit(self.space, best_u)
}

///|
pub impl @spec.AskTellOptimizer for MultivariateTpe with fn ask(self) {
  let step = self.ask_count
  self.ask_count = step + 1
  let step_key = @key.Key::new(self.seed).fold_in(step.to_uint64())
  mtpe_suggest_with_trials(self, self.trials, step_key)
}

///|
/// Suggest a diverse parallel batch of `batch_size` configurations using the
/// constant-liar strategy (imputing each pending suggestion with the median observed value).
pub fn MultivariateTpe::ask_batch(
  self : MultivariateTpe,
  batch_size~ : Int32,
) -> Array[Map[String, Double]] {
  let batch : Array[Map[String, Double]] = []
  let temp = self.trials.copy()
  // Compute constant liar value as the median of completed trials (or 0.0).
  let vals : Array[Double] = []
  for t in self.trials {
    if t.state == Complete {
      vals.push(t.primary_value())
    }
  }
  vals.sort()
  let liar = if vals.is_empty() { 0.0 } else { vals[vals.length() / 2] }
  for b = 0; b < batch_size; b = b + 1 {
    let step = self.ask_count
    self.ask_count = step + 1
    let step_key = @key.Key::new(self.seed).fold_in(step.to_uint64())
    let cand = mtpe_suggest_with_trials(self, temp, step_key)
    batch.push(cand)
    temp.push({
      id: -1 - b,
      params: cand,
      values: [liar],
      constraints: [],
      fidelity: 1.0,
      state: Complete,
    })
  }
  batch
}

///|
pub impl @spec.AskTellOptimizer for MultivariateTpe with fn tell(self, trial) {
  self.trials.push(trial)
}

///|
pub impl @spec.AskTellOptimizer for MultivariateTpe with fn best_trial(self) {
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
