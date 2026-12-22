// Copyright 2026 Leo Cheng
// SPDX-License-Identifier: Apache-2.0

///|
/// Scheduling task interval descriptor for `NoOverlap` and `Cumulative` global constraints.
#derive(Eq, Debug)
pub(all) struct IntervalTask {
  id : Int32
  duration : Int32
  earliest : Int32
  latest : Int32
  demand : Int32
}

///|
/// Solve an `AllDifferent` CSP over finite integer domains using MRV backtracking with forward checking.
pub fn solve_all_different(domains : Array[Array[Int32]]) -> Array[Int32]? {
  let n = domains.length()
  let assigned = Array::make(n, -1)
  let used : Array[Bool] = Array::make(n, false)
  let used_vals : Map[Int32, Bool] = Map([])
  fn search(depth : Int32) -> Bool {
    if depth == n {
      return true
    }
    let mut best_v = -1
    let mut best_cnt = 1000000000
    for i = 0; i < n; i = i + 1 {
      if !used[i] {
        let mut cnt = 0
        for val in domains[i] {
          if !used_vals.get(val).unwrap_or(false) {
            cnt = cnt + 1
          }
        }
        if cnt == 0 {
          return false
        }
        if cnt < best_cnt {
          best_cnt = cnt
          best_v = i
        }
      }
    }
    if best_v < 0 {
      return false
    }
    used[best_v] = true
    for val in domains[best_v] {
      if !used_vals.get(val).unwrap_or(false) {
        used_vals[val] = true
        assigned[best_v] = val
        if search(depth + 1) {
          return true
        }
        used_vals[val] = false
      }
    }
    used[best_v] = false
    false
  }
  if search(0) {
    Some(assigned)
  } else {
    None
  }
}

///|
/// Disjunctive single-machine scheduling: find start times so no two tasks overlap.
pub fn solve_no_overlap(tasks : Array[IntervalTask]) -> Array[Int32]? {
  let n = tasks.length()
  let starts = Array::make(n, 0)
  fn bt(idx : Int32) -> Bool {
    if idx == n {
      return true
    }
    let t = tasks[idx]
    let max_start = t.latest - t.duration
    for s = t.earliest; s <= max_start; s = s + 1 {
      let e = s + t.duration
      let mut ok = true
      for prev = 0; prev < idx; prev = prev + 1 {
        let ps = starts[prev]
        let pe = ps + tasks[prev].duration
        if s < pe && ps < e {
          ok = false
          break
        }
      }
      if ok {
        starts[idx] = s
        if bt(idx + 1) {
          return true
        }
      }
    }
    false
  }
  if bt(0) {
    Some(starts)
  } else {
    None
  }
}

///|
/// Resource-constrained cumulative scheduling: total concurrent demand never exceeds `capacity`.
pub fn solve_cumulative(
  tasks : Array[IntervalTask],
  capacity : Int32,
) -> Array[Int32]? {
  let n = tasks.length()
  if n == 0 {
    return Some([])
  }
  let mut min_t = tasks[0].earliest
  let mut max_t = tasks[0].latest
  for t in tasks {
    if t.earliest < min_t {
      min_t = t.earliest
    }
    if t.latest > max_t {
      max_t = t.latest
    }
  }
  let span = max_t - min_t + 1
  if span <= 0 {
    return None
  }
  let usage = Array::make(span, 0)
  let starts = Array::make(n, 0)
  fn bt(idx : Int32) -> Bool {
    if idx == n {
      return true
    }
    let t = tasks[idx]
    let max_start = t.latest - t.duration
    for s = t.earliest; s <= max_start; s = s + 1 {
      let mut ok = true
      for u = s; u < s + t.duration; u = u + 1 {
        if usage[u - min_t] + t.demand > capacity {
          ok = false
          break
        }
      }
      if ok {
        for u = s; u < s + t.duration; u = u + 1 {
          usage[u - min_t] += t.demand
        }
        starts[idx] = s
        if bt(idx + 1) {
          return true
        }
        for u = s; u < s + t.duration; u = u + 1 {
          usage[u - min_t] -= t.demand
        }
      }
    }
    false
  }
  if bt(0) {
    Some(starts)
  } else {
    None
  }
}

///|
/// Solve a Hamiltonian `Circuit` constraint over `n` nodes where `adj[i]` lists valid successors of `i`.
/// Returns `succ[i] = next_node` forming a single directed cycle visiting every node exactly once.
pub fn solve_circuit(adj : Array[Array[Int32]]) -> Array[Int32]? {
  let n = adj.length()
  if n == 0 {
    return Some([])
  }
  if n == 1 {
    return if adj[0].contains(0) { Some([0]) } else { None }
  }
  let succ = Array::make(n, -1)
  let visited = Array::make(n, false)
  visited[0] = true
  fn dfs(cur : Int32, depth : Int32) -> Bool {
    if depth == n {
      if adj[cur].contains(0) {
        succ[cur] = 0
        return true
      }
      return false
    }
    for nxt in adj[cur] {
      if nxt >= 0 && nxt < n && !visited[nxt] {
        visited[nxt] = true
        succ[cur] = nxt
        if dfs(nxt, depth + 1) {
          return true
        }
        visited[nxt] = false
        succ[cur] = -1
      }
    }
    false
  }
  if dfs(0, 1) {
    Some(succ)
  } else {
    None
  }
}

///|
/// Filter feasible `(index, value)` pairs satisfying the `Element` constraint `table[index] == value`.
pub fn solve_element(
  table : Array[Int32],
  idx_domain : Array[Int32],
  val_domain : Array[Int32],
) -> (Int32, Int32)? {
  for idx in idx_domain {
    if idx >= 0 && idx < table.length() {
      let v = table[idx]
      if val_domain.contains(v) {
        return Some((idx, v))
      }
    }
  }
  None
}

///|
/// Solve an extensional `Table` constraint selecting a tuple from `allowed` that lies in every `domains[j]`.
pub fn solve_table(
  domains : Array[Array[Int32]],
  allowed : Array[Array[Int32]],
) -> Array[Int32]? {
  let k = domains.length()
  for row in allowed {
    if row.length() != k {
      continue
    }
    let mut ok = true
    for j = 0; j < k; j = j + 1 {
      if !domains[j].contains(row[j]) {
        ok = false
        break
      }
    }
    if ok {
      return Some(row.copy())
    }
  }
  None
}

///|
/// Large Neighborhood Search (LNS) iteratively destroying and repairing a subset of integer assignments
/// to minimize `objective` while keeping `is_feasible` satisfied.
pub fn solve_lns(
  initial : Array[Int32],
  domains : Array[Array[Int32]],
  is_feasible : (Array[Int32]) -> Bool,
  objective : (Array[Int32]) -> Int32,
  max_iter~ : Int32 = 80,
  window~ : Int32 = 2,
  seed~ : UInt64 = 42UL,
) -> Array[Int32] {
  let n = initial.length()
  let best = initial.copy()
  let mut best_obj = objective(best)
  if n == 0 || !is_feasible(best) {
    return best
  }
  let mut state = seed + 0x9E3779B97F4A7C15UL
  let next_u = fn() -> UInt64 {
    state = state + 0x9E3779B97F4A7C15UL
    let mut z = state
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9UL
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBUL
    z ^ (z >> 31)
  }
  let win = if window < 1 { 1 } else if window > n { n } else { window }
  for it = 0; it < max_iter; it = it + 1 {
    ignore(it)
    let cand = best.copy()
    let idxs : Array[Int32] = []
    for k = 0; k < win; k = k + 1 {
      ignore(k)
      let i = (next_u() % n.to_uint64()).to_int()
      if !idxs.contains(i) {
        idxs.push(i)
      }
    }
    for i in idxs {
      let dom = domains[i]
      if !dom.is_empty() {
        let pick = (next_u() % dom.length().to_uint64()).to_int()
        cand[i] = dom[pick]
      }
    }
    if is_feasible(cand) {
      let val = objective(cand)
      if val < best_obj {
        best_obj = val
        for i = 0; i < n; i = i + 1 {
          best[i] = cand[i]
        }
      }
    }
  }
  best
}

///|
/// Check feasibility of an integer-linear system via Lazy Clause Generation bridging
/// `search/LcgPropagator` directly into `moonsmt/sat.CdclSolver`.
pub fn check_lcg_int_lin(
  lbs : Array[Int32],
  ubs : Array[Int32],
  constraints : Array[(Array[(Int32, Int32)], Int32)],
) -> Bool {
  let n = lbs.length()
  let prop = @search.LcgPropagator::new(lbs, ubs)
  let sat = @sat.CdclSolver::new()
  for i = 0; i < n; i = i + 1 {
    if ubs[i] < lbs[i] {
      return false
    }
    let span = ubs[i] - lbs[i]
    if span > 0 && span <= 16 {
      let prev_vars : Array[Int32] = []
      for k = lbs[i] + 1; k <= ubs[i]; k = k + 1 {
        let sv = sat.new_var()
        prop.register_ge_atom(sv, i, k)
        if !prev_vars.is_empty() {
          let p = prev_vars[prev_vars.length() - 1]
          let _ = sat.add_clause_dimacs([-sv, p])
        }
        prev_vars.push(sv)
      }
    }
  }
  for c in constraints {
    prop.add_linear_le(c.0, c.1)
  }
  match prop.propagate_linear() {
    Some(_) => return false
    None => ()
  }
  match sat.solve(propagator=prop) {
    @sat.SatResult::Sat(_) => true
    _ => false
  }
}
