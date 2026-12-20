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
    // MRV: pick unassigned variable with fewest remaining values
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
