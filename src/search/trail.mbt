// Copyright 2026 Leo Cheng
// SPDX-License-Identifier: Apache-2.0

///|
/// Reversible bound modification recorded on the search trail.
#derive(Eq, Debug)
pub(all) struct BoundChange {
  var_id : Int32
  is_lower : Bool
  old_val : Int32
  new_val : Int32
  reason_lit : Int32
}

///|
/// Rollbackable assignment and integer-interval trail with decision-level markers.
pub struct Trail {
  lbs : Array[Int32]
  ubs : Array[Int32]
  entries : Array[BoundChange]
  levels : Array[Int32]
}

///|
/// Create a new `Trail` with initial closed integer intervals `[lbs[i], ubs[i]]`.
pub fn Trail::new(lbs : Array[Int32], ubs : Array[Int32]) -> Trail {
  { lbs: lbs.copy(), ubs: ubs.copy(), entries: [], levels: [], }
}

///|
/// Return the number of tracked integer variables.
pub fn Trail::num_vars(self : Trail) -> Int32 {
  self.lbs.length()
}

///|
/// Return the current decision level depth.
pub fn Trail::level(self : Trail) -> Int32 {
  self.levels.length()
}

///|
/// Push a new decision-level checkpoint onto the trail.
pub fn Trail::push_level(self : Trail) -> Unit {
  self.levels.push(self.entries.length())
}

///|
/// Roll back all bound updates recorded since the checkpoint leaving `target_level` entries.
pub fn Trail::pop_to(self : Trail, target_level : Int32) -> Unit {
  let clamped = if target_level < 0 { 0 } else { target_level }
  if clamped >= self.levels.length() {
    return
  }
  let mark = self.levels[clamped]
  while self.levels.length() > clamped {
    let _ = self.levels.pop()
  }
  while self.entries.length() > mark {
    match self.entries.pop() {
      Some(ch) =>
        if ch.is_lower {
          self.lbs[ch.var_id] = ch.old_val
        } else {
          self.ubs[ch.var_id] = ch.old_val
        }
      None => break
    }
  }
}

///|
/// Tighten the lower bound of `var_id` to at least `new_lb`. Returns `false` on empty domain conflict.
pub fn Trail::tighten_lb(
  self : Trail,
  var_id : Int32,
  new_lb : Int32,
  reason_lit~ : Int32 = 0,
) -> Bool {
  if var_id < 0 || var_id >= self.lbs.length() {
    return false
  }
  if new_lb > self.ubs[var_id] {
    return false
  }
  if new_lb > self.lbs[var_id] {
    self.entries.push({
      var_id,
      is_lower: true,
      old_val: self.lbs[var_id],
      new_val: new_lb,
      reason_lit,
    })
    self.lbs[var_id] = new_lb
  }
  true
}

///|
/// Tighten the upper bound of `var_id` to at most `new_ub`. Returns `false` on empty domain conflict.
pub fn Trail::tighten_ub(
  self : Trail,
  var_id : Int32,
  new_ub : Int32,
  reason_lit~ : Int32 = 0,
) -> Bool {
  if var_id < 0 || var_id >= self.ubs.length() {
    return false
  }
  if new_ub < self.lbs[var_id] {
    return false
  }
  if new_ub < self.ubs[var_id] {
    self.entries.push({
      var_id,
      is_lower: false,
      old_val: self.ubs[var_id],
      new_val: new_ub,
      reason_lit,
    })
    self.ubs[var_id] = new_ub
  }
  true
}

///|
/// Return the current lower bound for `var_id`.
pub fn Trail::lb(self : Trail, var_id : Int32) -> Int32 {
  self.lbs[var_id]
}

///|
/// Return the current upper bound for `var_id`.
pub fn Trail::ub(self : Trail, var_id : Int32) -> Int32 {
  self.ubs[var_id]
}

///|
/// Check whether `var_id` is fixed to a single integer value.
pub fn Trail::is_fixed(self : Trail, var_id : Int32) -> Bool {
  self.lbs[var_id] == self.ubs[var_id]
}

///|
/// Integer linear inequality `sum(coeff * x[var_id]) <= rhs` propagated by the LCG engine.
#derive(Eq, Debug)
pub(all) struct IntLinConstraint {
  terms : Array[(Int32, Int32)]
  rhs : Int32
}

///|
/// Binding between a SAT variable ID and an integer bound literal `x[var_id] >= bound`.
#derive(Eq, Debug)
pub(all) struct BoundAtom {
  sat_var : Int32
  var_id : Int32
  bound : Int32
}

///|
/// Lazy Clause Generation (LCG) propagator bridging `Trail` integer intervals into `moonsmt/sat`.
pub struct LcgPropagator {
  trail : Trail
  constraints : Array[IntLinConstraint]
  atoms : Map[Int32, BoundAtom]
  assigned : Array[Int32]
  assigned_marks : Array[Int32]
}

///|
/// Create an `LcgPropagator` tracking integer variables with domains `[lbs[i], ubs[i]]`.
pub fn LcgPropagator::new(
  lbs : Array[Int32],
  ubs : Array[Int32],
) -> LcgPropagator {
  {
    trail: Trail::new(lbs, ubs),
    constraints: [],
    atoms: Map([]),
    assigned: [],
    assigned_marks: [],
  }
}

///|
/// Register a SAT variable representing the literal `x[var_id] >= bound`.
/// Negated literal `-sat_var` represents `x[var_id] <= bound - 1`.
pub fn LcgPropagator::register_ge_atom(
  self : LcgPropagator,
  sat_var : Int32,
  var_id : Int32,
  bound : Int32,
) -> Unit {
  self.atoms[sat_var] = { sat_var, var_id, bound, }
}

///|
/// Add an integer linear inequality constraint `sum(coeff * x[var_id]) <= rhs`.
pub fn LcgPropagator::add_linear_le(
  self : LcgPropagator,
  terms : Array[(Int32, Int32)],
  rhs : Int32,
) -> Unit {
  self.constraints.push({ terms, rhs, })
}

///|
/// Propagate all registered integer linear inequalities using interval bounds checking.
/// Returns `Some(conflict_clause)` in DIMACS format when a constraint becomes unsatisfiable.
pub fn LcgPropagator::propagate_linear(self : LcgPropagator) -> Array[Int32]? {
  let queue : Array[Int32] = Array::makei(self.constraints.length(), fn(i) { i })
  let mut qhead = 0
  while qhead < queue.length() {
    let ci = queue[qhead]
    qhead += 1
    let c = self.constraints[ci]
    let mut min_lhs = 0
    for term in c.terms {
      let (vid, coeff) = term
      min_lhs += if coeff >= 0 {
        coeff * self.trail.lbs[vid]
      } else {
        coeff * self.trail.ubs[vid]
      }
    }
    if min_lhs > c.rhs {
      // Build lazy conflict clause negating active assigned atoms on involved variables.
      let clause : Array[Int32] = []
      for lit in self.assigned {
        let v = lit.abs()
        match self.atoms.get(v) {
          Some(atom) => {
            let mut involved = false
            for term in c.terms {
              if term.0 == atom.var_id {
                involved = true
                break
              }
            }
            if involved {
              clause.push(-lit)
            }
          }
          None => ()
        }
      }
      return Some(clause)
    }
    // Bound tightening when slack allows squeezing a single variable.
    for term in c.terms {
      let (vid, coeff) = term
      if coeff == 0 {
        continue
      }
      let contrib = if coeff >= 0 {
        coeff * self.trail.lbs[vid]
      } else {
        coeff * self.trail.ubs[vid]
      }
      let rest_min = min_lhs - contrib
      let rem = c.rhs - rest_min
      if coeff > 0 {
        // coeff * x <= rem => x <= floor(rem / coeff)
        let ub_cand = if rem >= 0 {
          rem / coeff
        } else {
          (rem - coeff + 1) / coeff
        }
        if ub_cand < self.trail.ubs[vid] {
          if !self.trail.tighten_ub(vid, ub_cand) {
            return Some(self.negate_all_assigned())
          }
        }
      } else {
        // coeff * x <= rem with coeff < 0 => (-coeff) * x >= -rem => x >= ceil(-rem / -coeff)
        let ac = -coeff
        let nr = -rem
        let lb_cand = if nr >= 0 { (nr + ac - 1) / ac } else { nr / ac }
        if lb_cand > self.trail.lbs[vid] {
          if !self.trail.tighten_lb(vid, lb_cand) {
            return Some(self.negate_all_assigned())
          }
        }
      }
    }
  }
  None
}

///|
fn LcgPropagator::negate_all_assigned(self : LcgPropagator) -> Array[Int32] {
  Array::makei(self.assigned.length(), fn(i) { -self.assigned[i] })
}

///|
/// Implement `TheoryPropagator` so `moonsmt/sat.CdclSolver` drives LCG bound propagation directly.
pub impl @ir.TheoryPropagator for LcgPropagator with fn name(_self) {
  "moonopt-lcg"
}

///|
pub impl @ir.TheoryPropagator for LcgPropagator with fn push(self) {
  self.trail.push_level()
  self.assigned_marks.push(self.assigned.length())
}

///|
pub impl @ir.TheoryPropagator for LcgPropagator with fn pop(self, levels) {
  let target = self.trail.level() - levels
  self.trail.pop_to(target)
  let mark_target = if target < 0 { 0 } else { target }
  if mark_target < self.assigned_marks.length() {
    let keep = self.assigned_marks[mark_target]
    while self.assigned_marks.length() > mark_target {
      let _ = self.assigned_marks.pop()
    }
    while self.assigned.length() > keep {
      let _ = self.assigned.pop()
    }
  }
}

///|
pub impl @ir.TheoryPropagator for LcgPropagator with fn on_assign(self, lit) {
  let dlit = @sat.lit_to_dimacs(lit)
  let v = dlit.abs()
  self.assigned.push(dlit)
  match self.atoms.get(v) {
    Some(atom) => {
      let ok = if dlit > 0 {
        self.trail.tighten_lb(atom.var_id, atom.bound, reason_lit=dlit)
      } else {
        self.trail.tighten_ub(atom.var_id, atom.bound - 1, reason_lit=dlit)
      }
      if !ok {
        return [self.negate_all_assigned().map(@sat.lit_from_dimacs)]
      }
      match self.propagate_linear() {
        Some(clause) => [clause.map(@sat.lit_from_dimacs)]
        None => []
      }
    }
    None => []
  }
}

///|
pub impl @ir.TheoryPropagator for LcgPropagator with fn check_final(self) {
  match self.propagate_linear() {
    Some(clause) => Some([clause.map(@sat.lit_from_dimacs)])
    None => None
  }
}
