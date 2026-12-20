///|
/// Asynchronous Successive Halving (ASHA) multi-fidelity rung scheduler.
pub struct AshaScheduler {
  min_resource : Double
  max_resource : Double
  reduction_factor : Double
  rungs : Array[Double]
  rung_scores : Map[Int32, Array[Double]]
}

///|
/// Construct an `AshaScheduler` covering `[min_resource, max_resource]`.
pub fn AshaScheduler::new(
  min_resource~ : Double,
  max_resource~ : Double,
  reduction_factor~ : Double = 3.0,
) -> AshaScheduler {
  let rungs : Array[Double] = []
  let mut r = if min_resource > 0.0 { min_resource } else { 1.0 }
  let rf = if reduction_factor >= 2.0 { reduction_factor } else { 2.0 }
  while r < max_resource {
    rungs.push(r)
    r = r * rf
  }
  rungs.push(max_resource)
  {
    min_resource,
    max_resource,
    reduction_factor: rf,
    rungs,
    rung_scores: Map([]),
  }
}

///|
fn AshaScheduler::rung_index(self : AshaScheduler, resource : Double) -> Int32 {
  let mut best = 0
  for i = 0; i < self.rungs.length(); i = i + 1 {
    if (resource - self.rungs[i]).abs() < (resource - self.rungs[best]).abs() {
      best = i
    }
  }
  best
}

///|
pub impl @spec.MultiFidelityScheduler for AshaScheduler with fn should_prune(
  self,
  _trial_id,
  resource,
  value,
) {
  let idx = self.rung_index(resource)
  let bucket = match self.rung_scores.get(idx) {
    Some(arr) => arr
    None => {
      let arr : Array[Double] = []
      self.rung_scores[idx] = arr
      arr
    }
  }
  bucket.push(value)
  if bucket.length() < 3 || resource >= self.max_resource {
    return false
  }
  let sorted = bucket.copy()
  sorted.sort()
  let keep = @cmp.maximum(
    1,
    (sorted.length().to_double() / self.reduction_factor).to_int(),
  )
  let cutoff = sorted[keep - 1]
  value > cutoff
}

///|
pub impl @spec.MultiFidelityScheduler for AshaScheduler with fn next_rung(
  self,
  current_resource,
) {
  for r in self.rungs {
    if r > current_resource + 1.0e-9 {
      return Some(r)
    }
  }
  None
}

///|
/// Variance-decomposition hyperparameter importance (`fANOVA`-style main effects summing to `1.0`).
pub fn fanova_importance(
  trials : Array[@spec.Trial],
  param_names : Array[String],
  n_bins~ : Int32 = 4,
) -> Map[String, Double] {
  let out : Map[String, Double] = Map([])
  let completed : Array[@spec.Trial] = []
  for t in trials {
    if t.state == Complete {
      completed.push(t)
    }
  }
  let n = completed.length()
  if n < 2 || param_names.is_empty() {
    for name in param_names {
      out[name] = 0.0
    }
    return out
  }
  let mut y_mean = 0.0
  for t in completed {
    y_mean += t.primary_value()
  }
  y_mean = y_mean / n.to_double()
  let mut total_var = 0.0
  for t in completed {
    let d = t.primary_value() - y_mean
    total_var += d * d
  }
  if total_var <= 1.0e-18 {
    for name in param_names {
      out[name] = 1.0 / param_names.length().to_double()
    }
    return out
  }
  let raw_scores : Array[Double] = []
  let mut raw_sum = 0.0
  let bins = if n_bins < 2 { 2 } else { n_bins }
  for name in param_names {
    let mut mn = 1.0e300
    let mut mx = -1.0e300
    for t in completed {
      match t.params.get(name) {
        Some(v) => {
          if v < mn {
            mn = v
          }
          if v > mx {
            mx = v
          }
        }
        None => ()
      }
    }
    if mx <= mn {
      raw_scores.push(0.0)
      continue
    }
    let cnt = Array::make(bins, 0.0)
    let sm = Array::make(bins, 0.0)
    for t in completed {
      match t.params.get(name) {
        Some(v) => {
          let mut b = ((v - mn) / (mx - mn) * bins.to_double()).to_int()
          if b >= bins {
            b = bins - 1
          }
          if b < 0 {
            b = 0
          }
          cnt[b] += 1.0
          sm[b] += t.primary_value()
        }
        None => ()
      }
    }
    let mut between = 0.0
    for b = 0; b < bins; b = b + 1 {
      if cnt[b] > 0.0 {
        let bm = sm[b] / cnt[b]
        let d = bm - y_mean
        between += cnt[b] * d * d
      }
    }
    let eff = between / total_var
    raw_scores.push(eff)
    raw_sum += eff
  }
  for i = 0; i < param_names.length(); i = i + 1 {
    out[param_names[i]] = if raw_sum > 0.0 {
      raw_scores[i] / raw_sum
    } else {
      0.0
    }
  }
  out
}
