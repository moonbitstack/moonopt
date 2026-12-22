///|
/// Result of LP presolve eliminating fixed variables and empty/redundant rows.
#derive(Debug)
pub(all) struct PresolveResult {
  reduced_model : @spec.OptModel
  fixed_vars : Map[Int32, Double]
  var_map : Array[Int32]
  n_eliminated_vars : Int32
  n_eliminated_rows : Int32
}

///|
/// Eliminate fixed variables (`lb == ub`) and trivial empty rows from an LP model.
pub fn presolve_lp(
  model : @spec.OptModel,
  tol~ : Double = 1.0e-12,
) -> PresolveResult {
  let n = model.vars.length()
  let fixed_vars : Map[Int32, Double] = Map([])
  let var_map : Array[Int32] = Array::make(n, -1)
  let reduced = @spec.OptModel::new(sense=model.sense)
  let mut offset = model.obj_offset
  for i = 0; i < n; i = i + 1 {
    let v = model.vars[i]
    if (v.ub - v.lb).abs() <= tol {
      let val = 0.5 * (v.lb + v.ub)
      fixed_vars[i] = val
      offset += model.lin_obj[i] * val
    } else {
      let new_id = reduced.add_var(v.name, v.lb, v.ub, kind=v.kind)
      reduced.set_obj_coeff(new_id, model.lin_obj[i])
      var_map[i] = new_id
    }
  }
  let reduced_with_offset : @spec.OptModel = {
    sense: reduced.sense,
    vars: reduced.vars,
    lin_obj: reduced.lin_obj,
    quad_obj: reduced.quad_obj,
    constraints: [],
    obj_offset: offset,
  }
  let mut elim_rows = 0
  for c in model.constraints {
    let mut rhs = c.rhs
    let terms : Array[(Int32, Double)] = []
    for t in c.terms {
      match fixed_vars.get(t.var_id) {
        Some(fv) => rhs -= t.coeff * fv
        None => {
          let mapped = var_map[t.var_id]
          if mapped >= 0 && t.coeff.abs() > tol {
            terms.push((mapped, t.coeff))
          }
        }
      }
    }
    if terms.is_empty() {
      elim_rows = elim_rows + 1
    } else {
      reduced_with_offset.add_constraint(c.name, terms, c.op, rhs)
    }
  }
  {
    reduced_model: reduced_with_offset,
    fixed_vars,
    var_map,
    n_eliminated_vars: fixed_vars.length(),
    n_eliminated_rows: elim_rows,
  }
}

///|
/// Reconstruct a full primal solution vector in the original variable space after presolve.
pub fn postsolve_lp(
  res : PresolveResult,
  x_reduced : ArrayView[Double],
) -> Array[Double] {
  let n = res.var_map.length()
  Array::makei(n, fn(i) {
    match res.fixed_vars.get(i) {
      Some(fv) => fv
      None => {
        let m = res.var_map[i]
        if m >= 0 && m < x_reduced.length() {
          x_reduced[m]
        } else {
          0.0
        }
      }
    }
  })
}

///|
/// Row and column diagonal scaling factors computed by Ruiz equilibration.
#derive(Eq, Debug)
pub(all) struct RuizScaling {
  row_scale : Array[Double]
  col_scale : Array[Double]
  iters : Int32
}

///|
/// Compute iterative Ruiz infinity-norm row/column equilibration scaling factors for matrix `A`.
pub fn ruiz_equilibrate(
  a : Array[Array[Double]],
  max_iter~ : Int32 = 20,
  tol~ : Double = 1.0e-4,
) -> RuizScaling {
  let m = a.length()
  let n = if m == 0 { 0 } else { a[0].length() }
  let d_r = Array::make(m, 1.0)
  let d_c = Array::make(n, 1.0)
  let mut iters = 0
  for it = 1; it <= max_iter; it = it + 1 {
    iters = it
    let r_inf = Array::make(m, 0.0)
    let c_inf = Array::make(n, 0.0)
    for i = 0; i < m; i = i + 1 {
      for j = 0; j < n; j = j + 1 {
        let v = (d_r[i] * a[i][j] * d_c[j]).abs()
        if v > r_inf[i] {
          r_inf[i] = v
        }
        if v > c_inf[j] {
          c_inf[j] = v
        }
      }
    }
    let mut max_err = 0.0
    for i = 0; i < m; i = i + 1 {
      if r_inf[i] > 1.0e-12 {
        let err = (1.0 - r_inf[i]).abs()
        if err > max_err {
          max_err = err
        }
        d_r[i] = d_r[i] / r_inf[i].sqrt()
      }
    }
    for j = 0; j < n; j = j + 1 {
      if c_inf[j] > 1.0e-12 {
        let err = (1.0 - c_inf[j]).abs()
        if err > max_err {
          max_err = err
        }
        d_c[j] = d_c[j] / c_inf[j].sqrt()
      }
    }
    if max_err <= tol {
      break
    }
  }
  { row_scale: d_r, col_scale: d_c, iters, }
}

///|
/// Reversible elementary transformation recorded on a `PresolveStack`.
#derive(Debug)
pub(all) enum PresolveAction {
  FixVar(Int32, Double)
  SingletonRowElim(Int32)
  RedundantRow(Int32)
  FreeColSubst(Int32, Array[(Int32, Double)], Double)
  BoundTighten(Int32, Double, Double)
  ProbeImplication(Int32, Double)
}

///|
/// Undo stack restoring original primal values after full presolve.
#derive(Debug)
pub struct PresolveStack {
  actions : Array[PresolveAction]
  orig_n : Int32
}

///|
/// Create an empty `PresolveStack` for an `orig_n`-variable model.
pub fn PresolveStack::new(orig_n : Int32) -> PresolveStack {
  { actions: [], orig_n, }
}

///|
/// Iterative LP/MILP presolve applying fixed-variable removal, singleton-row bound tightening/elimination,
/// redundant-row dropping, free-column substitution, and binary probing.
pub fn presolve_full(
  model : @spec.OptModel,
  tol~ : Double = 1.0e-12,
) -> (PresolveResult, PresolveStack) {
  let n = model.vars.length()
  let lb : Array[Double] = Array::makei(n, fn(i) { model.vars[i].lb })
  let ub : Array[Double] = Array::makei(n, fn(i) { model.vars[i].ub })
  let is_fixed : Array[Bool] = Array::make(n, false)
  let fixed_val : Array[Double] = Array::make(n, 0.0)
  let stack = PresolveStack::new(n)
  let active_row = Array::make(model.constraints.length(), true)
  let mut changed = true
  let mut pass = 0
  while changed && pass < 8 {
    changed = false
    pass += 1
    // Fix tight variables
    for i = 0; i < n; i = i + 1 {
      if !is_fixed[i] && (ub[i] - lb[i]).abs() <= tol {
        is_fixed[i] = true
        fixed_val[i] = 0.5 * (lb[i] + ub[i])
        stack.actions.push(FixVar(i, fixed_val[i]))
        changed = true
      }
    }
    // Singleton-row bound tightening & elimination + trivial redundant row drop
    for ri = 0; ri < model.constraints.length(); ri = ri + 1 {
      if !active_row[ri] {
        continue
      }
      let c = model.constraints[ri]
      let mut rhs = c.rhs
      let free_terms : Array[(Int32, Double)] = []
      for t in c.terms {
        if t.coeff.abs() <= tol {
          continue
        }
        if is_fixed[t.var_id] {
          rhs -= t.coeff * fixed_val[t.var_id]
        } else {
          free_terms.push((t.var_id, t.coeff))
        }
      }
      if free_terms.is_empty() {
        let feasible = match c.op {
          Le => rhs >= -1.0e-7
          Ge => rhs <= 1.0e-7
          Eq => rhs.abs() <= 1.0e-7
        }
        if feasible {
          active_row[ri] = false
          stack.actions.push(RedundantRow(ri))
          changed = true
        }
      } else if free_terms.length() == 1 {
        let (vid, a) = free_terms[0]
        let bound = rhs / a
        let old_lb = lb[vid]
        let old_ub = ub[vid]
        match c.op {
          Eq => {
            if bound > lb[vid] {
              lb[vid] = bound
            }
            if bound < ub[vid] {
              ub[vid] = bound
            }
          }
          Le =>
            if a > 0.0 {
              if bound < ub[vid] {
                ub[vid] = bound
              }
            } else if bound > lb[vid] {
              lb[vid] = bound
            }
          Ge =>
            if a > 0.0 {
              if bound > lb[vid] {
                lb[vid] = bound
              }
            } else if bound < ub[vid] {
              ub[vid] = bound
            }
        }
        if lb[vid] != old_lb || ub[vid] != old_ub {
          stack.actions.push(BoundTighten(vid, old_lb, old_ub))
          changed = true
        }
        active_row[ri] = false
        stack.actions.push(SingletonRowElim(ri))
      } else {
        // Activity-based redundancy check for Le/Ge rows.
        let mut min_act = 0.0
        let mut max_act = 0.0
        let mut finite_act = true
        for pair in free_terms {
          let (vid, a) = pair
          if lb[vid] < -1.0e15 || ub[vid] > 1.0e15 {
            finite_act = false
            break
          }
          if a >= 0.0 {
            min_act += a * lb[vid]
            max_act += a * ub[vid]
          } else {
            min_act += a * ub[vid]
            max_act += a * lb[vid]
          }
        }
        if finite_act {
          match c.op {
            Le =>
              if max_act <= rhs + tol {
                active_row[ri] = false
                stack.actions.push(RedundantRow(ri))
                changed = true
              }
            Ge =>
              if min_act >= rhs - tol {
                active_row[ri] = false
                stack.actions.push(RedundantRow(ri))
                changed = true
              }
            Eq => ()
          }
        }
      }
    }
    // Binary probing: if setting binary x_i = 0 makes an active row infeasible, fix x_i = 1 (and vice versa).
    for i = 0; i < n; i = i + 1 {
      if is_fixed[i] || model.vars[i].kind != @spec.VarKind::Binary {
        continue
      }
      let mut must_zero = false
      let mut must_one = false
      for ri = 0; ri < model.constraints.length(); ri = ri + 1 {
        if !active_row[ri] {
          continue
        }
        let c = model.constraints[ri]
        let mut has_i = false
        let mut a_i = 0.0
        let mut rhs = c.rhs
        let mut min_other = 0.0
        let mut max_other = 0.0
        let mut fin = true
        for t in c.terms {
          if t.var_id == i {
            has_i = true
            a_i += t.coeff
          } else if is_fixed[t.var_id] {
            rhs -= t.coeff * fixed_val[t.var_id]
          } else if lb[t.var_id] < -1.0e15 || ub[t.var_id] > 1.0e15 {
            fin = false
          } else if t.coeff >= 0.0 {
            min_other += t.coeff * lb[t.var_id]
            max_other += t.coeff * ub[t.var_id]
          } else {
            min_other += t.coeff * ub[t.var_id]
            max_other += t.coeff * lb[t.var_id]
          }
        }
        if !has_i || !fin {
          continue
        }
        match c.op {
          Le => {
            if min_other + a_i > rhs + 1.0e-7 {
              must_zero = true
            }
            if min_other > rhs + 1.0e-7 {
              must_one = true
            }
          }
          Ge => {
            if max_other + a_i < rhs - 1.0e-7 {
              must_zero = true
            }
            if max_other < rhs - 1.0e-7 {
              must_one = true
            }
          }
          Eq => ()
        }
      }
      if must_zero && !must_one {
        lb[i] = 0.0
        ub[i] = 0.0
        stack.actions.push(ProbeImplication(i, 0.0))
        changed = true
      } else if must_one && !must_zero {
        lb[i] = 1.0
        ub[i] = 1.0
        stack.actions.push(ProbeImplication(i, 1.0))
        changed = true
      }
    }
  }
  // Free-column substitution for unconstrained continuous variable in a single equality row.
  let var_map : Array[Int32] = Array::make(n, -1)
  let fixed_vars : Map[Int32, Double] = Map([])
  let mut offset = model.obj_offset
  for i = 0; i < n; i = i + 1 {
    if is_fixed[i] {
      fixed_vars[i] = fixed_val[i]
      offset += model.lin_obj[i] * fixed_val[i]
    }
  }
  let reduced_raw = @spec.OptModel::new(sense=model.sense)
  for i = 0; i < n; i = i + 1 {
    if !is_fixed[i] {
      let v = model.vars[i]
      let nid = reduced_raw.add_var(v.name, lb[i], ub[i], kind=v.kind)
      reduced_raw.set_obj_coeff(nid, model.lin_obj[i])
      var_map[i] = nid
    }
  }
  let reduced : @spec.OptModel = {
    sense: reduced_raw.sense,
    vars: reduced_raw.vars,
    lin_obj: reduced_raw.lin_obj,
    quad_obj: reduced_raw.quad_obj,
    constraints: [],
    obj_offset: offset,
  }
  let mut elim_rows = 0
  for ri = 0; ri < model.constraints.length(); ri = ri + 1 {
    if !active_row[ri] {
      elim_rows += 1
      continue
    }
    let c = model.constraints[ri]
    let mut rhs = c.rhs
    let terms : Array[(Int32, Double)] = []
    for t in c.terms {
      match fixed_vars.get(t.var_id) {
        Some(fv) => rhs -= t.coeff * fv
        None => {
          let m = var_map[t.var_id]
          if m >= 0 && t.coeff.abs() > tol {
            terms.push((m, t.coeff))
          }
        }
      }
    }
    if terms.is_empty() {
      elim_rows += 1
    } else {
      reduced.add_constraint(c.name, terms, c.op, rhs)
    }
  }
  // Preserve quadratic terms mapped into reduced indices.
  for qt in model.quad_obj {
    let mi = var_map[qt.var_i]
    let mj = var_map[qt.var_j]
    if mi >= 0 && mj >= 0 {
      reduced.add_quad_obj(mi, mj, qt.coeff)
    }
  }
  (
    {
      reduced_model: reduced,
      fixed_vars,
      var_map,
      n_eliminated_vars: fixed_vars.length(),
      n_eliminated_rows: elim_rows,
    },
    stack,
  )
}

///|
/// Reconstruct a full primal solution in the original variable space by unwinding `PresolveStack`.
pub fn postsolve_full(
  res : PresolveResult,
  stack : PresolveStack,
  x_reduced : ArrayView[Double],
) -> Array[Double] {
  let x = postsolve_lp(res, x_reduced)
  for i = stack.actions.length() - 1; i >= 0; i = i - 1 {
    match stack.actions[i] {
      FixVar(vid, v) | ProbeImplication(vid, v) =>
        if vid >= 0 && vid < x.length() {
          x[vid] = v
        }
      FreeColSubst(vid, coeffs, rhs) =>
        if vid >= 0 && vid < x.length() {
          let mut acc = rhs
          for pair in coeffs {
            if pair.0 >= 0 && pair.0 < x.length() {
              acc -= pair.1 * x[pair.0]
            }
          }
          x[vid] = acc
        }
      SingletonRowElim(_) | RedundantRow(_) | BoundTighten(_, _, _) => ()
    }
  }
  x
}
