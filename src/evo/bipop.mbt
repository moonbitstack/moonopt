// Copyright 2026 Leo Cheng
// SPDX-License-Identifier: Apache-2.0

///|
/// Reflect a scalar coordinate `val` back inside `[lo, hi]`.
fn reflect_bound(val : Double, lo : Double, hi : Double) -> Double {
  if hi <= lo {
    return lo
  }
  let mut v = val
  let span = hi - lo
  if v < lo - 2.0 * span || v > hi + 2.0 * span {
    return if v < lo { lo } else { hi }
  }
  while v < lo || v > hi {
    if v < lo {
      v = lo + (lo - v)
    }
    if v > hi {
      v = hi - (v - hi)
    }
  }
  v
}

///|
/// Run BIPOP-CMA-ES (Hansen 2009) alternating large doubled-population global restarts
/// and small local-search restarts with optional box-constraint reflection resampling.
pub fn CmaEs::minimize_bipop(
  self : CmaEs,
  f : (Array[Double]) -> Double,
  max_gen~ : Int32 = 80,
  tol~ : Double = 1.0e-8,
  bipop_restarts~ : Int32 = 3,
  lb? : Array[Double],
  ub? : Array[Double],
) -> @spec.SolveResult {
  let n = self.dim
  let base_lam = self.pop_size
  let init_mean = self.mean.copy()
  let init_sigma = self.sigma
  let mut large_lam = base_lam
  let mut budget_large = 0
  let mut budget_small = 0
  let mut total_iters = 0
  let wrap_f = fn(x : Array[Double]) -> Double {
    match (lb, ub) {
      (Some(lo), Some(hi)) => {
        let xr = Array::makei(x.length(), fn(i) {
          let l = if i < lo.length() { lo[i] } else { -1.0e300 }
          let u = if i < hi.length() { hi[i] } else { 1.0e300 }
          reflect_bound(x[i], l, u)
        })
        f(xr)
      }
      _ => f(x)
    }
  }
  for r = 0; r <= bipop_restarts; r = r + 1 {
    let rk = @key.Key::new(self.seed).fold_in((r + 1000).to_uint64())
    let use_large = r == 0 || budget_large <= budget_small
    let lam = if r == 0 {
      base_lam
    } else if use_large {
      large_lam = large_lam * 2
      large_lam
    } else {
      let u = rk.uniform_f64(1UL)
      let ratio = large_lam.to_double() / base_lam.to_double()
      let sl = (base_lam.to_double() * @math.pow(ratio, u * u)).to_int()
      if sl < base_lam {
        base_lam
      } else {
        sl
      }
    }
    let sigma_r = if r == 0 || use_large {
      init_sigma
    } else {
      init_sigma * @math.pow(10.0, -2.0 * rk.uniform_f64(2UL))
    }
    // Reset distribution state for restart.
    self.pop_size = lam
    self.sigma = sigma_r
    for i = 0; i < n; i = i + 1 {
      let jitter = if r == 0 {
        0.0
      } else {
        (rk.uniform_f64((i + 10).to_uint64()) - 0.5) * init_sigma
      }
      let m_raw = init_mean[i] + jitter
      self.mean[i] = match (lb, ub) {
        (Some(lo), Some(hi)) => {
          let l = if i < lo.length() { lo[i] } else { -1.0e300 }
          let u = if i < hi.length() { hi[i] } else { 1.0e300 }
          reflect_bound(m_raw, l, u)
        }
        _ => m_raw
      }
      self.p_sigma[i] = 0.0
      self.p_c[i] = 0.0
      self.d_vec[i] = 1.0
      for j = 0; j < n; j = j + 1 {
        self.cov[i][j] = if i == j { 1.0 } else { 0.0 }
        self.b_mat[i][j] = if i == j { 1.0 } else { 0.0 }
      }
    }
    let res = self.minimize(wrap_f, max_gen~, tol~, ipop_restarts=0)
    total_iters += res.iterations
    let spent = res.iterations * lam
    if use_large {
      budget_large += spent
    } else {
      budget_small += spent
    }
    if self.best_f < tol {
      break
    }
  }
  let final_x = match (lb, ub) {
    (Some(lo), Some(hi)) =>
      Array::makei(self.best_x.length(), fn(i) {
        let l = if i < lo.length() { lo[i] } else { -1.0e300 }
        let u = if i < hi.length() { hi[i] } else { 1.0e300 }
        reflect_bound(self.best_x[i], l, u)
      })
    _ => self.best_x.copy()
  }
  {
    status: @spec.OptStatus::Optimal,
    objective: self.best_f,
    x: final_x,
    iterations: total_iters,
    nodes: bipop_restarts + 1,
  }
}
