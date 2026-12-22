// Copyright 2026 Leo Cheng
// SPDX-License-Identifier: Apache-2.0

///|
fn jacobi_sym_eig(
  a : Array[Array[Double]],
) -> (Array[Double], Array[Array[Double]]) {
  let n = a.length()
  let m = Array::makei(n, fn(i) { a[i].copy() })
  let v = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { if i == j { 1.0 } else { 0.0 } })
  })
  for sweep = 0; sweep < 50; sweep = sweep + 1 {
    ignore(sweep)
    let mut max_off = 0.0
    let mut p = 0
    let mut q = 1
    for i = 0; i < n; i = i + 1 {
      for j = i + 1; j < n; j = j + 1 {
        let av = m[i][j].abs()
        if av > max_off {
          max_off = av
          p = i
          q = j
        }
      }
    }
    if max_off <= 1.0e-12 || n <= 1 {
      break
    }
    let diff = m[q][q] - m[p][p]
    let t = if diff.abs() < 1.0e-15 {
      1.0
    } else {
      let phi = diff / (2.0 * m[p][q])
      let sgn = if phi >= 0.0 { 1.0 } else { -1.0 }
      sgn / (phi.abs() + (1.0 + phi * phi).sqrt())
    }
    let c = 1.0 / (1.0 + t * t).sqrt()
    let s = t * c
    let app = m[p][p]
    let aqq = m[q][q]
    let apq = m[p][q]
    m[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq
    m[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq
    m[p][q] = 0.0
    m[q][p] = 0.0
    for k = 0; k < n; k = k + 1 {
      if k != p && k != q {
        let mkp = m[k][p]
        let mkq = m[k][q]
        m[k][p] = c * mkp - s * mkq
        m[p][k] = m[k][p]
        m[k][q] = s * mkp + c * mkq
        m[q][k] = m[k][q]
      }
      let vkp = v[k][p]
      let vkq = v[k][q]
      v[k][p] = c * vkp - s * vkq
      v[k][q] = s * vkp + c * vkq
    }
  }
  let evals = Array::makei(n, fn(i) {
    if m[i][i] > 1.0e-12 {
      m[i][i]
    } else {
      1.0e-12
    }
  })
  (evals, v)
}

///|
/// Full-covariance CMA-ES optimizer with evolution paths (`p_sigma`, `p_c`),
/// rank-1 + rank-mu covariance updates, and Ask-Tell / IPOP restart support.
pub struct CmaEs {
  dim : Int32
  mut pop_size : Int32
  mean : Array[Double]
  cov : Array[Array[Double]]
  b_mat : Array[Array[Double]]
  d_vec : Array[Double]
  p_sigma : Array[Double]
  p_c : Array[Double]
  mut sigma : Double
  mut gen : Int32
  cursor : Int32
  mut best_x : Array[Double]
  mut best_f : Double
  seed : UInt64
}

///|
/// Create a full-covariance `CmaEs` optimizer initialized at `x0` with step size `sigma`.
pub fn CmaEs::new(
  x0 : Array[Double],
  sigma~ : Double = 0.5,
  pop_size~ : Int32 = 0,
  seed~ : UInt64 = 42UL,
) -> CmaEs {
  let n = x0.length()
  let lam = if pop_size >= 4 {
    pop_size
  } else {
    4 + (3.0 * @math.ln(n.to_double() + 1.0)).to_int()
  }
  let id_mat = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { if i == j { 1.0 } else { 0.0 } })
  })
  {
    dim: n,
    pop_size: lam,
    mean: x0.copy(),
    cov: id_mat.map(fn(r) { r.copy() }),
    b_mat: id_mat,
    d_vec: Array::make(n, 1.0),
    p_sigma: Array::make(n, 0.0),
    p_c: Array::make(n, 0.0),
    sigma,
    gen: 0,
    cursor: 0,
    best_x: x0.copy(),
    best_f: 1.0e300,
    seed,
  }
}

///|
/// Run full-covariance CMA-ES with optional `ipop_restarts` population doubling.
pub fn CmaEs::minimize(
  self : CmaEs,
  f : (Array[Double]) -> Double,
  max_gen~ : Int32 = 120,
  tol~ : Double = 1.0e-8,
  ipop_restarts~ : Int32 = 0,
) -> @spec.SolveResult {
  let n = self.dim
  let nf = n.to_double()
  let init_mean = self.mean.copy()
  let init_sigma = self.sigma
  let mut total_iters = 0
  let chi_n = nf.sqrt() * (1.0 - 1.0 / (4.0 * nf) + 1.0 / (21.0 * nf * nf))
  for restart = 0; restart <= ipop_restarts; restart = restart + 1 {
    if restart > 0 {
      self.pop_size = self.pop_size * 2
      self.sigma = init_sigma
      for i = 0; i < n; i = i + 1 {
        self.mean[i] = init_mean[i]
        self.p_sigma[i] = 0.0
        self.p_c[i] = 0.0
        self.d_vec[i] = 1.0
        for j = 0; j < n; j = j + 1 {
          self.cov[i][j] = if i == j { 1.0 } else { 0.0 }
          self.b_mat[i][j] = if i == j { 1.0 } else { 0.0 }
        }
      }
    }
    let lam = self.pop_size
    let mu = @cmp.maximum(1, lam / 2)
    let mut wsum = 0.0
    let w = Array::makei(mu, fn(i) {
      let wi = @math.ln(mu.to_double() + 0.5) - @math.ln((i + 1).to_double())
      wsum += wi
      wi
    })
    let mut mu_eff_denom = 0.0
    for i = 0; i < mu; i = i + 1 {
      w[i] = w[i] / wsum
      mu_eff_denom += w[i] * w[i]
    }
    let mu_eff = 1.0 / mu_eff_denom
    let c_sigma = (mu_eff + 2.0) / (nf + mu_eff + 5.0)
    let d_sigma = 1.0 +
      2.0 * @cmp.maximum(0.0, ((mu_eff - 1.0) / (nf + 1.0)).sqrt() - 1.0) +
      c_sigma
    let c_c = (4.0 + mu_eff / nf) / (nf + 4.0 + 2.0 * mu_eff / nf)
    let c_1 = 2.0 / ((nf + 1.3) * (nf + 1.3) + mu_eff)
    let c_mu = @cmp.minimum(
      1.0 - c_1,
      2.0 * (mu_eff - 2.0 + 1.0 / mu_eff) / ((nf + 2.0) * (nf + 2.0) + mu_eff),
    )
    for g = 0; g < max_gen; g = g + 1 {
      total_iters += 1
      self.gen += 1
      let gk = @key.Key::new(self.seed)
        .fold_in(restart.to_uint64())
        .fold_in(self.gen.to_uint64())
      let zs : Array[Array[Double]] = []
      let ys : Array[Array[Double]] = []
      let xs : Array[Array[Double]] = []
      let fs : Array[Double] = []
      for k = 0; k < lam; k = k + 1 {
        let kk = gk.fold_in(k.to_uint64())
        let z = Array::makei(n, fn(i) { rand_normal(kk, i.to_uint64()) })
        let y = Array::make(n, 0.0)
        for i = 0; i < n; i = i + 1 {
          let mut s = 0.0
          for j = 0; j < n; j = j + 1 {
            s += self.b_mat[i][j] * self.d_vec[j] * z[j]
          }
          y[i] = s
        }
        let x = Array::makei(n, fn(i) { self.mean[i] + self.sigma * y[i] })
        let fx = f(x)
        zs.push(z)
        ys.push(y)
        xs.push(x)
        fs.push(fx)
        if fx < self.best_f {
          self.best_f = fx
          self.best_x = x.copy()
        }
      }
      let order = Array::makei(lam, fn(i) { i })
      order.sort_by(fn(a, b) {
        if fs[a] < fs[b] {
          -1
        } else if fs[a] > fs[b] {
          1
        } else {
          0
        }
      })
      let z_mean = Array::make(n, 0.0)
      let y_mean = Array::make(n, 0.0)
      for i = 0; i < mu; i = i + 1 {
        let idx = order[i]
        for j = 0; j < n; j = j + 1 {
          z_mean[j] += w[i] * zs[idx][j]
          y_mean[j] += w[i] * ys[idx][j]
        }
      }
      for j = 0; j < n; j = j + 1 {
        self.mean[j] += self.sigma * y_mean[j]
      }
      // Update p_sigma using B * z_mean (equals C^(-1/2) * y_mean)
      let alpha_ps = (c_sigma * (2.0 - c_sigma) * mu_eff).sqrt()
      let mut ps_norm2 = 0.0
      for i = 0; i < n; i = i + 1 {
        let mut bz = 0.0
        for j = 0; j < n; j = j + 1 {
          bz += self.b_mat[i][j] * z_mean[j]
        }
        self.p_sigma[i] = (1.0 - c_sigma) * self.p_sigma[i] + alpha_ps * bz
        ps_norm2 += self.p_sigma[i] * self.p_sigma[i]
      }
      let ps_norm = ps_norm2.sqrt()
      let h_sig = if ps_norm /
        (1.0 - @math.pow(1.0 - c_sigma, 2.0 * (g + 1).to_double())).sqrt() /
        chi_n <
        1.4 + 2.0 / (nf + 1.0) {
        1.0
      } else {
        0.0
      }
      let alpha_pc = h_sig * (c_c * (2.0 - c_c) * mu_eff).sqrt()
      for i = 0; i < n; i = i + 1 {
        self.p_c[i] = (1.0 - c_c) * self.p_c[i] + alpha_pc * y_mean[i]
      }
      // Rank-1 + rank-mu covariance update
      let decay = 1.0 - c_1 - c_mu + (1.0 - h_sig) * c_1 * c_c * (2.0 - c_c)
      for i = 0; i < n; i = i + 1 {
        for j = i; j < n; j = j + 1 {
          let mut rank_mu = 0.0
          for k = 0; k < mu; k = k + 1 {
            let idx = order[k]
            rank_mu += w[k] * ys[idx][i] * ys[idx][j]
          }
          let val = decay * self.cov[i][j] +
            c_1 * self.p_c[i] * self.p_c[j] +
            c_mu * rank_mu
          self.cov[i][j] = val
          self.cov[j][i] = val
        }
      }
      self.sigma = self.sigma *
        @math.exp(c_sigma / d_sigma * (ps_norm / chi_n - 1.0))
      let (evals, evecs) = jacobi_sym_eig(self.cov)
      for i = 0; i < n; i = i + 1 {
        self.d_vec[i] = evals[i].sqrt()
        for j = 0; j < n; j = j + 1 {
          self.b_mat[i][j] = evecs[i][j]
        }
      }
      if self.sigma < tol && self.best_f < tol {
        break
      }
    }
  }
  {
    status: @spec.OptStatus::Optimal,
    objective: self.best_f,
    x: self.best_x.copy(),
    iterations: total_iters,
    nodes: 0,
  }
}

///|
/// Generate Das-Dennis structured reference points on the `(n_obj - 1)`-simplex with `n_div` divisions.
pub fn das_dennis_points(n_obj : Int32, n_div : Int32) -> Array[Array[Double]] {
  let out : Array[Array[Double]] = []
  let cur = Array::make(n_obj, 0.0)
  fn rec(idx : Int32, rem : Int32) -> Unit {
    if idx == n_obj - 1 {
      cur[idx] = rem.to_double() / n_div.to_double()
      out.push(cur.copy())
      return
    }
    for k = 0; k <= rem; k = k + 1 {
      cur[idx] = k.to_double() / n_div.to_double()
      rec(idx + 1, rem - k)
    }
  }
  if n_obj > 0 && n_div > 0 {
    rec(0, n_div)
  }
  out
}

///|
/// Many-objective NSGA-III optimizer using Das-Dennis reference points for niching selection.
pub fn solve_nsga3(
  f : (Array[Double]) -> Array[Double],
  lb : Array[Double],
  ub : Array[Double],
  n_obj~ : Int32 = 3,
  divisions~ : Int32 = 4,
  pop_size~ : Int32 = 24,
  max_gen~ : Int32 = 40,
  seed~ : UInt64 = 7UL,
) -> Nsga2Result {
  let refs = das_dennis_points(n_obj, divisions)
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
    // Ideal point normalization
    let ideal = Array::make(n_obj, 1.0e300)
    let nadir = Array::make(n_obj, -1.0e300)
    for fv in combined_f {
      for m = 0; m < n_obj && m < fv.length(); m = m + 1 {
        if fv[m] < ideal[m] {
          ideal[m] = fv[m]
        }
        if fv[m] > nadir[m] {
          nadir[m] = fv[m]
        }
      }
    }
    // Non-dominated sorting with reference-point niching on the split front.
    let chosen : Array[Int32] = []
    let remaining : Array[Int32] = Array::makei(combined_x.length(), fn(i) { i })
    let niche_cnt = Array::make(refs.length(), 0)
    while chosen.length() < ps && !remaining.is_empty() {
      let layer_objs = Array::makei(remaining.length(), fn(k) {
        combined_f[remaining[k]]
      })
      let front_rel = pareto_front_indices(layer_objs)
      if chosen.length() + front_rel.length() <= ps {
        for rel in front_rel {
          chosen.push(remaining[rel])
        }
      } else {
        // Associate each split-front candidate with its nearest reference ray.
        let need = ps - chosen.length()
        let assoc : Array[(Int32, Int32, Double)] = []
        for rel in front_rel {
          let idx = remaining[rel]
          let fv = combined_f[idx]
          let nf = Array::makei(n_obj, fn(m) {
            let span = @cmp.maximum(1.0e-9, nadir[m] - ideal[m])
            (fv[m] - ideal[m]) / span
          })
          let mut best_r = 0
          let mut best_d = 1.0e300
          for ri = 0; ri < refs.length(); ri = ri + 1 {
            let r = refs[ri]
            let mut dot = 0.0
            let mut rnorm2 = 0.0
            for m = 0; m < n_obj; m = m + 1 {
              dot += nf[m] * r[m]
              rnorm2 += r[m] * r[m]
            }
            let proj = dot / @cmp.maximum(1.0e-12, rnorm2)
            let mut d2 = 0.0
            for m = 0; m < n_obj; m = m + 1 {
              let diff = nf[m] - proj * r[m]
              d2 += diff * diff
            }
            if d2 < best_d {
              best_d = d2
              best_r = ri
            }
          }
          assoc.push((idx, best_r, best_d))
        }
        assoc.sort_by(fn(a, b) {
          if niche_cnt[a.1] < niche_cnt[b.1] {
            -1
          } else if niche_cnt[a.1] > niche_cnt[b.1] {
            1
          } else if a.2 < b.2 {
            -1
          } else if a.2 > b.2 {
            1
          } else {
            0
          }
        })
        for k = 0; k < need && k < assoc.length(); k = k + 1 {
          chosen.push(assoc[k].0)
          niche_cnt[assoc[k].1] += 1
        }
        break
      }
      let take_set : Map[Int32, Bool] = Map([])
      for rel in front_rel {
        take_set[rel] = true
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
