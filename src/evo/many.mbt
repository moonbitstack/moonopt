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

///|
/// Exact recursive multi-objective hypervolume indicator (`M >= 1` objectives, minimization).
/// Computes the Lebesgue measure of the region dominated by `front` and bounded above by `ref_pt`.
pub fn hypervolume_nd(
  front : Array[Array[Double]],
  ref_pt : Array[Double],
) -> Double {
  let m = ref_pt.length()
  if m == 0 || front.is_empty() {
    return 0.0
  }
  // Keep only strictly inside reference point
  let pts : Array[Array[Double]] = []
  for p in front {
    if p.length() != m {
      continue
    }
    let mut inside = true
    for j = 0; j < m; j = j + 1 {
      if p[j] >= ref_pt[j] {
        inside = false
        break
      }
    }
    if inside {
      pts.push(p)
    }
  }
  if pts.is_empty() {
    return 0.0
  }
  if m == 1 {
    let mut best = ref_pt[0]
    for p in pts {
      if p[0] < best {
        best = p[0]
      }
    }
    return ref_pt[0] - best
  }
  if m == 2 {
    pts.sort_by(fn(a, b) {
      if a[0] < b[0] {
        -1
      } else if a[0] > b[0] {
        1
      } else {
        0
      }
    })
    let mut hv = 0.0
    let mut best_y = ref_pt[1]
    for p in pts {
      if p[1] < best_y {
        hv += (ref_pt[0] - p[0]) * (best_y - p[1])
        best_y = p[1]
      }
    }
    return hv
  }
  // Recursive slicing along the last objective axis (exact inclusion/slice decomposition)
  let last = m - 1
  pts.sort_by(fn(a, b) {
    if a[last] < b[last] {
      -1
    } else if a[last] > b[last] {
      1
    } else {
      0
    }
  })
  let sub_ref = Array::makei(last, fn(j) { ref_pt[j] })
  let mut hv = 0.0
  for i = 0; i < pts.length(); i = i + 1 {
    let hi = if i + 1 < pts.length() { pts[i + 1][last] } else { ref_pt[last] }
    let dz = hi - pts[i][last]
    if dz <= 1.0e-18 {
      continue
    }
    let slice : Array[Array[Double]] = []
    for k = 0; k <= i; k = k + 1 {
      slice.push(Array::makei(last, fn(j) { pts[k][j] }))
    }
    hv += dz * hypervolume_nd(slice, sub_ref)
  }
  hv
}

///|
/// MOEA/D (`Zhang & Li 2007`) multi-objective evolutionary algorithm using Tchebycheff
/// neighborhood scalarization over Das-Dennis reference weights.
pub fn solve_moead(
  objectives : (Array[Double]) -> Array[Double],
  lb : Array[Double],
  ub : Array[Double],
  n_obj~ : Int32 = 2,
  n_div~ : Int32 = 12,
  neighbors~ : Int32 = 6,
  generations~ : Int32 = 80,
  seed~ : UInt64 = 42UL,
) -> Array[(Array[Double], Array[Double])] {
  let d = lb.length()
  let weights = das_dennis_points(n_obj, n_div)
  let pop_n = weights.length()
  if pop_n == 0 || d == 0 {
    return []
  }
  let k_nb = if neighbors < 2 {
    2
  } else if neighbors > pop_n {
    pop_n
  } else {
    neighbors
  }
  // Precompute weight-space neighborhoods
  let nb_idx : Array[Array[Int32]] = Array::makei(pop_n, fn(i) {
    let dists : Array[(Int32, Double)] = Array::makei(pop_n, fn(j) {
      let mut s = 0.0
      for m = 0; m < n_obj; m = m + 1 {
        let df = weights[i][m] - weights[j][m]
        s += df * df
      }
      (j, s)
    })
    dists.sort_by(fn(a, b) {
      if a.1 < b.1 {
        -1
      } else if a.1 > b.1 {
        1
      } else {
        0
      }
    })
    Array::makei(k_nb, fn(t) { dists[t].0 })
  })
  let key = @key.Key::new(seed)
  let mut rng_idx = 0UL
  let next_u01 = fn() -> Double {
    let i = rng_idx
    rng_idx += 1UL
    key.uniform_f64(i)
  }
  let pop_x : Array[Array[Double]] = Array::makei(pop_n, fn(_i) {
    Array::makei(d, fn(j) { lb[j] + (ub[j] - lb[j]) * next_u01() })
  })
  let pop_f : Array[Array[Double]] = Array::makei(pop_n, fn(i) {
    objectives(pop_x[i])
  })
  let z_ideal = Array::make(n_obj, 1.0e300)
  for i = 0; i < pop_n; i = i + 1 {
    for m = 0; m < n_obj; m = m + 1 {
      if pop_f[i][m] < z_ideal[m] {
        z_ideal[m] = pop_f[i][m]
      }
    }
  }
  let tcheb = fn(w : Array[Double], fv : Array[Double]) -> Double {
    let mut mx = -1.0e300
    for m = 0; m < n_obj; m = m + 1 {
      let wm = if w[m] > 1.0e-6 { w[m] } else { 1.0e-6 }
      let v = wm * (fv[m] - z_ideal[m]).abs()
      if v > mx {
        mx = v
      }
    }
    mx
  }
  for _gen = 0; _gen < generations; _gen = _gen + 1 {
    for i = 0; i < pop_n; i = i + 1 {
      let nbs = nb_idx[i]
      let ia = nbs[(next_u01() * k_nb.to_double()).to_int() % k_nb]
      let ib = nbs[(next_u01() * k_nb.to_double()).to_int() % k_nb]
      let child = Array::makei(d, fn(j) {
        let base = 0.5 * (pop_x[ia][j] + pop_x[ib][j])
        let span = ub[j] - lb[j]
        let mut v = base + (next_u01() - 0.5) * 0.25 * span
        if v < lb[j] {
          v = lb[j]
        } else if v > ub[j] {
          v = ub[j]
        }
        v
      })
      let cf = objectives(child)
      for m = 0; m < n_obj; m = m + 1 {
        if cf[m] < z_ideal[m] {
          z_ideal[m] = cf[m]
        }
      }
      for j in nbs {
        if tcheb(weights[j], cf) <= tcheb(weights[j], pop_f[j]) {
          pop_x[j] = child
          pop_f[j] = cf
        }
      }
    }
  }
  Array::makei(pop_n, fn(i) { (pop_x[i], pop_f[i]) })
}
