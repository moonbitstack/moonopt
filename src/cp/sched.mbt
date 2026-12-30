// Copyright 2026 Leo Cheng
// SPDX-License-Identifier: Apache-2.0

///|
/// Minimal Hall conflict explanation `(var_indices, union_of_values)` certifying
/// that an `AllDifferent` constraint has no valid assignment when `|var_indices| > |union_of_values|`.
#derive(Eq, Debug)
pub(all) struct HallConflict {
  vars : Array[Int32]
  values : Array[Int32]
}

///|
/// Check `AllDifferent` feasibility via `@moongraph/matching.hopcroft_karp` and return
/// a Hall-violating `(vars, values)` conflict explanation when unsatisfiable.
pub fn all_different_hall_conflict(
  domains : Array[Array[Int32]],
) -> HallConflict? {
  let n = domains.length()
  if n == 0 {
    return None
  }
  let val_ids : Map[Int32, Int32] = Map([])
  let id_to_val : Array[Int32] = []
  let g : @moongraph.Graph[Int32, Unit] = @moongraph.Graph::new(directed=false)
  for i = 0; i < n; i = i + 1 {
    ignore(g.add_node(i))
  }
  for i = 0; i < n; i = i + 1 {
    for v in domains[i] {
      let vid = match val_ids.get(v) {
        Some(existing) => existing
        None => {
          let nid = g.add_node(v)
          val_ids[v] = nid
          id_to_val.push(v)
          nid
        }
      }
      ignore(g.add_edge(i, vid, ()))
    }
  }
  let m = @matching.hopcroft_karp(g) catch { _ => return None }
  if m.pairs.length() == n {
    return None
  }
  // Build matched maps to find alternating-path reachable variables from unmatched vars.
  let var_matched = Array::make(n, -1)
  let val_matched : Map[Int32, Int32] = Map([])
  for p in m.pairs {
    let (u, v) = if p.0 < n { (p.0, p.1) } else { (p.1, p.0) }
    var_matched[u] = v
    val_matched[v] = u
  }
  let seen_var = Array::make(n, false)
  let seen_val : Map[Int32, Bool] = Map([])
  let queue : Array[Int32] = []
  for i = 0; i < n; i = i + 1 {
    if var_matched[i] < 0 {
      seen_var[i] = true
      queue.push(i)
    }
  }
  let mut head = 0
  while head < queue.length() {
    let u = queue[head]
    head += 1
    for nbr in g.neighbors(u) {
      if nbr >= n && !seen_val.get(nbr).unwrap_or(false) {
        seen_val[nbr] = true
        match val_matched.get(nbr) {
          Some(mu) =>
            if !seen_var[mu] {
              seen_var[mu] = true
              queue.push(mu)
            }
          None => ()
        }
      }
    }
  }
  let conflict_vars : Array[Int32] = []
  for i = 0; i < n; i = i + 1 {
    if seen_var[i] {
      conflict_vars.push(i)
    }
  }
  let conflict_vals : Array[Int32] = []
  for k = 0; k < id_to_val.length(); k = k + 1 {
    let nid = n + k
    if seen_val.get(nid).unwrap_or(false) {
      conflict_vals.push(id_to_val[k])
    }
  }
  Some({ vars: conflict_vars, values: conflict_vals, })
}

///|
/// Return Tarjan strongly connected component partition of a directed precedence graph
/// using `@moongraph/component.scc` (used for cycle detection and Hall tightening).
pub fn precedence_sccs(
  n_nodes : Int32,
  edges : Array[(Int32, Int32)],
) -> Array[Array[Int32]] {
  let g : @moongraph.Graph[Int32, Unit] = @moongraph.Graph::new(directed=true)
  for i = 0; i < n_nodes; i = i + 1 {
    ignore(g.add_node(i))
  }
  for e in edges {
    if e.0 >= 0 && e.0 < n_nodes && e.1 >= 0 && e.1 < n_nodes {
      ignore(g.add_edge(e.0, e.1, ()))
    }
  }
  @component.scc(g)
}

///|
/// Energy-based overload check and edge-finding earliest-start tightening for `Cumulative`.
/// Returns `None` if a resource overload is proven, otherwise the tightened task array.
pub fn cumulative_edge_finding(
  tasks : Array[IntervalTask],
  capacity : Int32,
) -> Array[IntervalTask]? {
  let n = tasks.length()
  if n == 0 || capacity <= 0 {
    return Some(tasks.copy())
  }
  let out = tasks.copy()
  // Quick individual sanity check.
  for t in out {
    if t.demand > capacity || t.earliest + t.duration > t.latest {
      return None
    }
  }
  // Overload checking over every task-pair window [est_a, lct_b].
  for a = 0; a < n; a = a + 1 {
    let win_s = out[a].earliest
    for b = 0; b < n; b = b + 1 {
      let win_e = out[b].latest
      if win_e <= win_s {
        continue
      }
      let mut energy = 0
      for k = 0; k < n; k = k + 1 {
        let tk = out[k]
        if tk.earliest >= win_s && tk.latest <= win_e {
          energy += tk.duration * tk.demand
        }
      }
      if energy > capacity * (win_e - win_s) {
        return None
      }
    }
  }
  // Edge-finding propagation: if task i cannot fit before/inside Omega, push i.earliest forward.
  for i = 0; i < n; i = i + 1 {
    let ti = out[i]
    for a = 0; a < n; a = a + 1 {
      if a == i {
        continue
      }
      let est_o = out[a].earliest
      let lct_o = out[a].latest
      let mut energy_o = 0
      let mut min_ect = 1000000000
      for k = 0; k < n; k = k + 1 {
        if k == i {
          continue
        }
        let tk = out[k]
        if tk.earliest >= est_o && tk.latest <= lct_o {
          energy_o += tk.duration * tk.demand
          let ect = tk.earliest + tk.duration
          if ect < min_ect {
            min_ect = ect
          }
        }
      }
      if lct_o > est_o &&
        energy_o + ti.duration * ti.demand > capacity * (lct_o - est_o) &&
        min_ect < 1000000000 {
        let extra = energy_o - (capacity - ti.demand) * (lct_o - est_o)
        if extra > 0 && min_ect > ti.earliest {
          let new_est = min_ect
          if new_est + ti.duration > ti.latest {
            return None
          }
          out[i] = {
            id: ti.id,
            duration: ti.duration,
            earliest: new_est,
            latest: ti.latest,
            demand: ti.demand,
          }
        }
      }
      ignore(lct_o)
    }
  }
  Some(out)
}

///|
/// Unified constraint programming model supporting integer variables, `AllDifferent`,
/// `NoOverlap`, `Cumulative`, linear inequalities, and objective tightening optimization.
pub struct CpModel {
  lbs : Array[Int32]
  ubs : Array[Int32]
  all_diffs : Array[Array[Int32]]
  no_overlaps : Array[Array[IntervalTask]]
  cumulatives : Array[(Array[IntervalTask], Int32)]
  linear_le : Array[(Array[(Int32, Int32)], Int32)]
  mut obj_var : Int32
}

///|
/// Create an empty `CpModel`.
pub fn CpModel::new() -> CpModel {
  {
    lbs: [],
    ubs: [],
    all_diffs: [],
    no_overlaps: [],
    cumulatives: [],
    linear_le: [],
    obj_var: -1,
  }
}

///|
/// Add an integer decision variable bounded in `[lb, ub]` and return its ID.
pub fn CpModel::add_int_var(self : CpModel, lb : Int32, ub : Int32) -> Int32 {
  let id = self.lbs.length()
  self.lbs.push(lb)
  self.ubs.push(ub)
  id
}

///|
/// Add an `AllDifferent` constraint over variable IDs `vars`.
pub fn CpModel::add_all_different(self : CpModel, vars : Array[Int32]) -> Unit {
  self.all_diffs.push(vars.copy())
}

///|
/// Add a single-machine `NoOverlap` disjunctive scheduling constraint.
pub fn CpModel::add_no_overlap(
  self : CpModel,
  tasks : Array[IntervalTask],
) -> Unit {
  self.no_overlaps.push(tasks.copy())
}

///|
/// Add a resource-constrained `Cumulative` scheduling constraint.
pub fn CpModel::add_cumulative(
  self : CpModel,
  tasks : Array[IntervalTask],
  capacity : Int32,
) -> Unit {
  self.cumulatives.push((tasks.copy(), capacity))
}

///|
/// Add a linear inequality constraint `sum coeff_j * x_j <= rhs`.
pub fn CpModel::add_linear_le(
  self : CpModel,
  terms : Array[(Int32, Int32)],
  rhs : Int32,
) -> Unit {
  self.linear_le.push((terms.copy(), rhs))
}

///|
/// Set the integer variable to minimize via objective bound tightening.
pub fn CpModel::minimize_var(self : CpModel, var_id : Int32) -> Unit {
  self.obj_var = var_id
}

///|
/// Propagate global constraints (Hall conflict, cumulative edge-finding) and solve
/// via LCG SAT (`check_lcg_int_lin`) with iterative objective tightening.
pub fn CpModel::solve(self : CpModel, max_tighten~ : Int32 = 32) -> Bool {
  // 1. Check AllDifferent constraints via Hopcroft-Karp Hall conflict detector.
  for vars in self.all_diffs {
    let doms : Array[Array[Int32]] = []
    for vid in vars {
      let d : Array[Int32] = []
      if vid >= 0 && vid < self.lbs.length() {
        for v = self.lbs[vid]; v <= self.ubs[vid]; v = v + 1 {
          d.push(v)
        }
      }
      doms.push(d)
    }
    match all_different_hall_conflict(doms) {
      Some(_) => return false
      None => ()
    }
  }
  // 2. Check NoOverlap and Cumulative constraints via edge-finding.
  for tasks in self.no_overlaps {
    match cumulative_edge_finding(tasks, 1) {
      Some(tight) =>
        match solve_no_overlap(tight) {
          Some(_) => ()
          None => return false
        }
      None => return false
    }
  }
  for pair in self.cumulatives {
    match cumulative_edge_finding(pair.0, pair.1) {
      Some(tight) =>
        match solve_cumulative(tight, pair.1) {
          Some(_) => ()
          None => return false
        }
      None => return false
    }
  }
  // 3. Linear integer feasibility via LCG bridged to moonsmt/sat.
  if !self.lbs.is_empty() && !self.linear_le.is_empty() {
    if !check_lcg_int_lin(self.lbs, self.ubs, self.linear_le) {
      return false
    }
    // Iterative upper-bound tightening on obj_var.
    if self.obj_var >= 0 && self.obj_var < self.lbs.length() {
      let ov = self.obj_var
      let mut hi = self.ubs[ov]
      for _step = 0; _step < max_tighten && hi > self.lbs[ov]; _step = _step + 1 {
        let ubs_try = self.ubs.copy()
        ubs_try[ov] = hi - 1
        if check_lcg_int_lin(self.lbs, ubs_try, self.linear_le) {
          hi -= 1
          self.ubs[ov] = hi
        } else {
          break
        }
      }
    }
  }
  true
}
