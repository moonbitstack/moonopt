// Copyright 2026 Leo Cheng
// SPDX-License-Identifier: Apache-2.0

///|
/// Exact zero-rounding rational LP solve result over `@moonnum.Fraction`.
pub(all) struct ExactSolveResult {
  status : @spec.OptStatus
  objective : @moonnum.Fraction
  x : Array[@moonnum.Fraction]
  x_f64 : Array[Double]
  iterations : Int32
}

///|
fn frac_zero() -> @moonnum.Fraction {
  @moonnum.Fraction::of_int(0N)
}

///|
fn frac_one() -> @moonnum.Fraction {
  @moonnum.Fraction::of_int(1N)
}

///|
fn frac_neg_one() -> @moonnum.Fraction {
  @moonnum.Fraction::of_int(-1N)
}

///|
fn frac_of_d(v : Double) -> @moonnum.Fraction {
  @moonnum.Fraction::of_float(v) catch {
    _ => frac_zero()
  }
}

///|
fn frac_to_d(v : @moonnum.Fraction) -> Double {
  v.to_double() catch {
    _ => 0.0
  }
}

///|
fn exact_pivot(
  tab : Array[Array[@moonnum.Fraction]],
  basis : Array[Int32],
  row : Int32,
  col : Int32,
  m : Int32,
  total_cols : Int32,
) -> Unit {
  let zero = frac_zero()
  let piv = tab[row][col]
  for j = 0; j <= total_cols; j = j + 1 {
    tab[row][j] = tab[row][j].divide(piv) catch { _ => zero }
  }
  for i = 0; i <= m; i = i + 1 {
    if i != row {
      let factor = tab[i][col]
      if !factor.equal(zero) {
        for j = 0; j <= total_cols; j = j + 1 {
          tab[i][j] = tab[i][j].sub(factor.mul(tab[row][j]))
        }
      }
    }
  }
  basis[row] = col
}

///|
fn exact_simplex_loop(
  tab : Array[Array[@moonnum.Fraction]],
  basis : Array[Int32],
  m : Int32,
  active_cols : Int32,
  total_cols : Int32,
  max_iter : Int32,
) -> (Bool, Bool, Int32) {
  let zero = frac_zero()
  let mut iters = 0
  while iters < max_iter {
    // Bland's anti-cycling rule: smallest index with negative reduced cost.
    let mut enter_col = -1
    for j = 0; j < active_cols; j = j + 1 {
      if tab[m][j].lt(zero) {
        enter_col = j
        break
      }
    }
    if enter_col == -1 {
      return (true, false, iters)
    }
    let mut leave_row = -1
    let mut min_ratio = zero
    let mut has_ratio = false
    for i = 0; i < m; i = i + 1 {
      let aij = tab[i][enter_col]
      if aij.gt(zero) {
        let ratio = tab[i][total_cols].divide(aij) catch { _ => zero }
        if !has_ratio ||
          ratio.lt(min_ratio) ||
          (ratio.equal(min_ratio) && basis[i] < basis[leave_row]) {
          min_ratio = ratio
          leave_row = i
          has_ratio = true
        }
      }
    }
    if leave_row == -1 {
      return (false, true, iters)
    }
    exact_pivot(tab, basis, leave_row, enter_col, m, total_cols)
    iters += 1
  }
  (false, false, iters)
}

///|
/// Solve an LP exactly over `@moonnum.Fraction` rationals with two-phase simplex and Bland's rule.
/// Eliminates all floating-point rounding drift on ill-conditioned instances.
pub fn solve_lp_exact(
  model : @spec.OptModel,
  max_iter~ : Int32 = 2000,
) -> ExactSolveResult {
  let zero = frac_zero()
  let one = frac_one()
  let neg_one = frac_neg_one()
  let n_orig = model.vars.length()
  let inf_bound = 1.0e20
  let shifts : Array[@moonnum.Fraction] = Array::make(n_orig, zero)
  let is_free = Array::make(n_orig, false)
  let pos_col = Array::make(n_orig, -1)
  let neg_col = Array::make(n_orig, -1)
  let mut n_dec = 0
  for j = 0; j < n_orig; j = j + 1 {
    let v = model.vars[j]
    let lb_f = frac_of_d(v.lb)
    let ub_f = frac_of_d(v.ub)
    if v.lb > -inf_bound && v.ub < inf_bound && lb_f.gt(ub_f) {
      return {
        status: @spec.OptStatus::Infeasible,
        objective: zero,
        x: Array::make(n_orig, zero),
        x_f64: Array::make(n_orig, 0.0),
        iterations: 0,
      }
    }
    if v.lb <= -inf_bound {
      is_free[j] = true
      pos_col[j] = n_dec
      neg_col[j] = n_dec + 1
      n_dec += 2
    } else {
      shifts[j] = lb_f
      pos_col[j] = n_dec
      n_dec += 1
    }
  }
  let sense_sign = match model.sense {
    Minimize => one
    Maximize => neg_one
  }
  let c_dec = Array::make(n_dec, zero)
  let mut obj_shift = frac_of_d(model.obj_offset).mul(sense_sign)
  for j = 0; j < n_orig; j = j + 1 {
    let cj = frac_of_d(model.lin_obj[j]).mul(sense_sign)
    if is_free[j] {
      c_dec[pos_col[j]] = cj
      c_dec[neg_col[j]] = cj.neg()
    } else {
      c_dec[pos_col[j]] = cj
      obj_shift = obj_shift.add(cj.mul(shifts[j]))
    }
  }
  let rows_a : Array[Array[@moonnum.Fraction]] = []
  let rows_op : Array[@spec.RelOp] = []
  let rows_b : Array[@moonnum.Fraction] = []
  for c in model.constraints {
    let row = Array::make(n_dec, zero)
    let mut rhs = frac_of_d(c.rhs)
    for t in c.terms {
      let j = t.var_id
      if j >= 0 && j < n_orig {
        let cf = frac_of_d(t.coeff)
        if is_free[j] {
          row[pos_col[j]] = row[pos_col[j]].add(cf)
          row[neg_col[j]] = row[neg_col[j]].sub(cf)
        } else {
          row[pos_col[j]] = row[pos_col[j]].add(cf)
          rhs = rhs.sub(cf.mul(shifts[j]))
        }
      }
    }
    if rhs.lt(zero) {
      for k = 0; k < n_dec; k = k + 1 {
        row[k] = row[k].neg()
      }
      rhs = rhs.neg()
      let flipped = match c.op {
        Le => @spec.RelOp::Ge
        Ge => @spec.RelOp::Le
        Eq => @spec.RelOp::Eq
      }
      rows_a.push(row)
      rows_op.push(flipped)
      rows_b.push(rhs)
    } else {
      rows_a.push(row)
      rows_op.push(c.op)
      rows_b.push(rhs)
    }
  }
  for j = 0; j < n_orig; j = j + 1 {
    let v = model.vars[j]
    if v.ub < inf_bound {
      let row = Array::make(n_dec, zero)
      let ub_f = frac_of_d(v.ub)
      if is_free[j] {
        row[pos_col[j]] = one
        row[neg_col[j]] = neg_one
        if ub_f.lt(zero) {
          row[pos_col[j]] = neg_one
          row[neg_col[j]] = one
          rows_a.push(row)
          rows_op.push(Ge)
          rows_b.push(ub_f.neg())
        } else {
          rows_a.push(row)
          rows_op.push(Le)
          rows_b.push(ub_f)
        }
      } else {
        row[pos_col[j]] = one
        let rhs = ub_f.sub(shifts[j])
        if rhs.lt(zero) {
          row[pos_col[j]] = neg_one
          rows_a.push(row)
          rows_op.push(Ge)
          rows_b.push(rhs.neg())
        } else {
          rows_a.push(row)
          rows_op.push(Le)
          rows_b.push(rhs)
        }
      }
    }
  }
  let m = rows_a.length()
  if m == 0 {
    let x_out = Array::make(n_orig, zero)
    for j = 0; j < n_orig; j = j + 1 {
      let cj = frac_of_d(model.lin_obj[j]).mul(sense_sign)
      if (is_free[j] && !cj.equal(zero)) || (!is_free[j] && cj.lt(zero)) {
        return {
          status: @spec.OptStatus::Unbounded,
          objective: zero,
          x: x_out,
          x_f64: Array::make(n_orig, 0.0),
          iterations: 0,
        }
      }
      x_out[j] = if is_free[j] { zero } else { shifts[j] }
    }
    let obj_s = obj_shift.mul(sense_sign)
    return {
      status: @spec.OptStatus::Optimal,
      objective: obj_s,
      x: x_out,
      x_f64: Array::makei(n_orig, fn(j) { frac_to_d(x_out[j]) }),
      iterations: 0,
    }
  }
  let mut n_slack = 0
  let mut n_art = 0
  for op in rows_op {
    match op {
      Le => n_slack += 1
      Ge => {
        n_slack += 1
        n_art += 1
      }
      Eq => n_art += 1
    }
  }
  let total_cols = n_dec + n_slack + n_art
  let art_start = n_dec + n_slack
  let tab : Array[Array[@moonnum.Fraction]] = Array::makei(m + 1, fn(_) {
    Array::make(total_cols + 1, zero)
  })
  let basis = Array::make(m, 0)
  let mut s_idx = n_dec
  let mut a_idx = art_start
  for i = 0; i < m; i = i + 1 {
    for j = 0; j < n_dec; j = j + 1 {
      tab[i][j] = rows_a[i][j]
    }
    tab[i][total_cols] = rows_b[i]
    match rows_op[i] {
      Le => {
        tab[i][s_idx] = one
        basis[i] = s_idx
        s_idx += 1
      }
      Ge => {
        tab[i][s_idx] = neg_one
        tab[i][a_idx] = one
        basis[i] = a_idx
        s_idx += 1
        a_idx += 1
      }
      Eq => {
        tab[i][a_idx] = one
        basis[i] = a_idx
        a_idx += 1
      }
    }
  }
  let mut total_iters = 0
  if n_art > 0 {
    for j = art_start; j < total_cols; j = j + 1 {
      tab[m][j] = one
    }
    for i = 0; i < m; i = i + 1 {
      if basis[i] >= art_start {
        for j = 0; j <= total_cols; j = j + 1 {
          tab[m][j] = tab[m][j].sub(tab[i][j])
        }
      }
    }
    let (p1_ok, _, p1_it) = exact_simplex_loop(
      tab, basis, m, total_cols, total_cols, max_iter,
    )
    total_iters += p1_it
    if !p1_ok {
      return {
        status: @spec.OptStatus::MaxIter,
        objective: zero,
        x: Array::make(n_orig, zero),
        x_f64: Array::make(n_orig, 0.0),
        iterations: total_iters,
      }
    }
    if tab[m][total_cols].neg().gt(zero) {
      return {
        status: @spec.OptStatus::Infeasible,
        objective: zero,
        x: Array::make(n_orig, zero),
        x_f64: Array::make(n_orig, 0.0),
        iterations: total_iters,
      }
    }
    for i = 0; i < m; i = i + 1 {
      if basis[i] >= art_start {
        for j = 0; j < art_start; j = j + 1 {
          if !tab[i][j].equal(zero) {
            exact_pivot(tab, basis, i, j, m, total_cols)
            break
          }
        }
      }
    }
  }
  for j = 0; j <= total_cols; j = j + 1 {
    tab[m][j] = zero
  }
  for j = 0; j < n_dec; j = j + 1 {
    tab[m][j] = c_dec[j]
  }
  for i = 0; i < m; i = i + 1 {
    let bcol = basis[i]
    let cb = if bcol < n_dec { c_dec[bcol] } else { zero }
    if !cb.equal(zero) {
      for j = 0; j <= total_cols; j = j + 1 {
        tab[m][j] = tab[m][j].sub(cb.mul(tab[i][j]))
      }
    }
  }
  let (p2_ok, p2_unb, p2_it) = exact_simplex_loop(
    tab,
    basis,
    m,
    art_start,
    total_cols,
    max_iter - total_iters,
  )
  total_iters += p2_it
  let x_dec = Array::make(n_dec, zero)
  for i = 0; i < m; i = i + 1 {
    if basis[i] < n_dec {
      x_dec[basis[i]] = tab[i][total_cols]
    }
  }
  let x_out = Array::make(n_orig, zero)
  for j = 0; j < n_orig; j = j + 1 {
    x_out[j] = if is_free[j] {
      x_dec[pos_col[j]].sub(x_dec[neg_col[j]])
    } else {
      x_dec[pos_col[j]].add(shifts[j])
    }
  }
  let mut obj = frac_of_d(model.obj_offset)
  for j = 0; j < n_orig; j = j + 1 {
    obj = obj.add(frac_of_d(model.lin_obj[j]).mul(x_out[j]))
  }
  let x_f64 = Array::makei(n_orig, fn(j) { frac_to_d(x_out[j]) })
  let status : @spec.OptStatus = if p2_unb {
    Unbounded
  } else if !p2_ok {
    MaxIter
  } else {
    Optimal
  }
  { status, objective: obj, x: x_out, x_f64, iterations: total_iters, }
}
