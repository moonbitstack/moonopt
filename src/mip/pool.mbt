///|
/// Collect up to `max_solutions` distinct feasible integer solutions via iterative no-good exclusion.
pub fn solve_mip_pool(
  model : @spec.OptModel,
  max_solutions~ : Int32 = 5,
  max_nodes~ : Int32 = 2000,
  tol~ : Double = 1.0e-6,
) -> @spec.SolutionPool {
  let pool = @spec.SolutionPool::new(max_size=max_solutions, sense=model.sense)
  let work = model.copy()
  for _s = 0; _s < max_solutions; _s = _s + 1 {
    let res = solve_mip(work, max_nodes~, tol~)
    if res.status != @spec.OptStatus::Optimal {
      break
    }
    pool.push(res)
    let bin_terms : Array[(Int32, Double)] = []
    let mut ones = 0.0
    for i = 0; i < work.vars.length(); i = i + 1 {
      if work.vars[i].kind == @spec.VarKind::Binary {
        if res.x[i] >= 0.5 {
          bin_terms.push((i, 1.0))
          ones += 1.0
        } else {
          bin_terms.push((i, -1.0))
        }
      }
    }
    if bin_terms.is_empty() {
      break
    }
    work.add_constraint("nogood_\{_s}", bin_terms, Le, ones - 1.0)
  }
  pool
}

///|
/// Compute the minimum L1 distance between candidate vector `x` and existing solutions in `pool`.
pub fn pool_diversity_score(
  pool : @spec.SolutionPool,
  x : ArrayView[Double],
) -> Double {
  if pool.solutions.is_empty() {
    return 1.0e30
  }
  let mut min_dist = 1.0e300
  for sol in pool.solutions {
    let n = if x.length() < sol.x.length() {
      x.length()
    } else {
      sol.x.length()
    }
    let mut d = 0.0
    for i = 0; i < n; i = i + 1 {
      d += (x[i] - sol.x[i]).abs()
    }
    if d < min_dist {
      min_dist = d
    }
  }
  min_dist
}

///|
/// Return solutions from `pool` separated from all previously kept entries by at least `min_l1`.
pub fn filter_diverse(
  pool : @spec.SolutionPool,
  min_l1~ : Double = 0.5,
) -> Array[@spec.SolveResult] {
  let kept : Array[@spec.SolveResult] = []
  for sol in pool.solutions {
    let mut ok = true
    for prev in kept {
      let n = if sol.x.length() < prev.x.length() {
        sol.x.length()
      } else {
        prev.x.length()
      }
      let mut d = 0.0
      for i = 0; i < n; i = i + 1 {
        d += (sol.x[i] - prev.x[i]).abs()
      }
      if d < min_l1 {
        ok = false
        break
      }
    }
    if ok {
      kept.push(sol)
    }
  }
  kept
}
