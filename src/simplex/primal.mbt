///|
pub fn solve_lp(
  model : @spec.OptModel,
  max_iter~ : Int32 = 2000,
  tol~ : Double = 1.0e-8,
) -> @spec.SolveResult {
  let n_orig = model.vars.length()
  let inf_bound = 1.0e20
  let shifts : Array[Double] = Array::make(n_orig, 0.0)
  let is_free : Array[Bool] = Array::make(n_orig, false)
  let pos_col : Array[Int32] = Array::make(n_orig, -1)
  let neg_col : Array[Int32] = Array::make(n_orig, -1)
  let mut n_dec = 0

  for j = 0; j < n_orig; j = j + 1 {
    let v = model.vars[j]
    if v.lb > v.ub + tol {
      return {
        status: @spec.OptStatus::Infeasible,
        objective: 0.0,
        x: Array::make(n_orig, 0.0),
        iterations: 0,
        nodes: 0,
      }
    }
    if v.lb <= -inf_bound {
      is_free[j] = true
      pos_col[j] = n_dec
      neg_col[j] = n_dec + 1
      n_dec += 2
    } else {
      shifts[j] = v.lb
      pos_col[j] = n_dec
      n_dec += 1
    }
  }

  // Build normalised rows: (coeffs, op, rhs)
  let rows_a : Array[Array[Double]] = []
  let rows_op : Array[@spec.RelOp] = []
  let rows_b : Array[Double] = []

  let sense_sign = match model.sense {
    @spec.Sense::Minimize => 1.0
    @spec.Sense::Maximize => -1.0
  }
  let mut obj_shift = model.obj_offset * sense_sign
  let c_dec : Array[Double] = Array::make(n_dec, 0.0)
  for j = 0; j < n_orig; j = j + 1 {
    let cj = model.lin_obj[j] * sense_sign
    if is_free[j] {
      c_dec[pos_col[j]] = cj
      c_dec[neg_col[j]] = -cj
    } else {
      c_dec[pos_col[j]] = cj
      obj_shift += cj * shifts[j]
    }
  }

  for c in model.constraints {
    let row = Array::make(n_dec, 0.0)
    let mut rhs = c.rhs
    for t in c.terms {
      let j = t.var_id
      if j >= 0 && j < n_orig {
        if is_free[j] {
          row[pos_col[j]] += t.coeff
          row[neg_col[j]] -= t.coeff
        } else {
          row[pos_col[j]] += t.coeff
          rhs -= t.coeff * shifts[j]
        }
      }
    }
    if rhs < 0.0 {
      for k = 0; k < n_dec; k = k + 1 {
        row[k] = -row[k]
      }
      rhs = -rhs
      let flipped_op = match c.op {
        @spec.RelOp::Le => @spec.RelOp::Ge
        @spec.RelOp::Ge => @spec.RelOp::Le
        @spec.RelOp::Eq => @spec.RelOp::Eq
      }
      rows_a.push(row)
      rows_op.push(flipped_op)
      rows_b.push(rhs)
    } else {
      rows_a.push(row)
      rows_op.push(c.op)
      rows_b.push(rhs)
    }
  }

  // Upper bound constraints
  for j = 0; j < n_orig; j = j + 1 {
    let v = model.vars[j]
    if v.ub < inf_bound {
      let row = Array::make(n_dec, 0.0)
      if is_free[j] {
        row[pos_col[j]] = 1.0
        row[neg_col[j]] = -1.0
        if v.ub < 0.0 {
          row[pos_col[j]] = -1.0
          row[neg_col[j]] = 1.0
          rows_a.push(row)
          rows_op.push(@spec.RelOp::Ge)
          rows_b.push(-v.ub)
        } else {
          rows_a.push(row)
          rows_op.push(@spec.RelOp::Le)
          rows_b.push(v.ub)
        }
      } else {
        row[pos_col[j]] = 1.0
        let rhs = v.ub - shifts[j]
        if rhs < 0.0 {
          row[pos_col[j]] = -1.0
          rows_a.push(row)
          rows_op.push(@spec.RelOp::Ge)
          rows_b.push(-rhs)
        } else {
          rows_a.push(row)
          rows_op.push(@spec.RelOp::Le)
          rows_b.push(rhs)
        }
      }
    }
  }

  let m = rows_a.length()
  if m == 0 {
    // No constraints: check boundedness
    let x_out = Array::make(n_orig, 0.0)
    for j = 0; j < n_orig; j = j + 1 {
      let cj = model.lin_obj[j] * sense_sign
      if is_free[j] {
        if abs_d(cj) > tol {
          return {
            status: @spec.OptStatus::Unbounded,
            objective: 0.0,
            x: x_out,
            iterations: 0,
            nodes: 0,
          }
        }
      } else if cj < -tol {
        return {
          status: @spec.OptStatus::Unbounded,
          objective: 0.0,
          x: x_out,
          iterations: 0,
          nodes: 0,
        }
      } else {
        x_out[j] = shifts[j]
      }
    }
    return {
      status: @spec.OptStatus::Optimal,
      objective: model.eval_obj(x_out),
      x: x_out,
      iterations: 0,
      nodes: 0,
    }
  }

  let mut n_slack = 0
  let mut n_art = 0
  for op in rows_op {
    match op {
      @spec.RelOp::Le => n_slack += 1
      @spec.RelOp::Ge => {
        n_slack += 1
        n_art += 1
      }
      @spec.RelOp::Eq => n_art += 1
    }
  }

  let total_cols = n_dec + n_slack + n_art
  let tab : Array[Array[Double]] = []
  for i = 0; i <= m; i = i + 1 {
    tab.push(Array::make(total_cols + 1, 0.0))
  }
  let basis : Array[Int32] = Array::make(m, 0)

  let mut s_idx = n_dec
  let mut a_idx = n_dec + n_slack
  let art_start = n_dec + n_slack
  for i = 0; i < m; i = i + 1 {
    for j = 0; j < n_dec; j = j + 1 {
      tab[i][j] = rows_a[i][j]
    }
    tab[i][total_cols] = rows_b[i]
    match rows_op[i] {
      @spec.RelOp::Le => {
        tab[i][s_idx] = 1.0
        basis[i] = s_idx
        s_idx += 1
      }
      @spec.RelOp::Ge => {
        tab[i][s_idx] = -1.0
        tab[i][a_idx] = 1.0
        basis[i] = a_idx
        s_idx += 1
        a_idx += 1
      }
      @spec.RelOp::Eq => {
        tab[i][a_idx] = 1.0
        basis[i] = a_idx
        a_idx += 1
      }
    }
  }

  let mut total_iters = 0
  if n_art > 0 {
    // Phase I objective: minimise sum of artificial variables
    for j = art_start; j < total_cols; j = j + 1 {
      tab[m][j] = 1.0
    }
    // Eliminate basic artificials from Phase I objective row
    for i = 0; i < m; i = i + 1 {
      if basis[i] >= art_start {
        for j = 0; j <= total_cols; j = j + 1 {
          tab[m][j] -= tab[i][j]
        }
      }
    }
    let (p1_opt, _, p1_iters) = run_simplex_loop(
      tab, basis, m, total_cols, total_cols, max_iter, tol,
    )
    total_iters += p1_iters
    if !p1_opt {
      return {
        status: @spec.OptStatus::MaxIter,
        objective: 0.0,
        x: Array::make(n_orig, 0.0),
        iterations: total_iters,
        nodes: 0,
      }
    }
    // Phase I objective value is -tab[m][total_cols]
    if -tab[m][total_cols] > 1.0e-5 {
      return {
        status: @spec.OptStatus::Infeasible,
        objective: 0.0,
        x: Array::make(n_orig, 0.0),
        iterations: total_iters,
        nodes: 0,
      }
    }
    // Pivot out any basic artificial variables at zero if possible
    for i = 0; i < m; i = i + 1 {
      if basis[i] >= art_start {
        let mut pcol = -1
        for j = 0; j < art_start; j = j + 1 {
          if abs_d(tab[i][j]) > tol {
            pcol = j
            break
          }
        }
        if pcol != -1 {
          pivot(tab, basis, i, pcol, m, total_cols)
        }
      }
    }
  }

  // Phase II objective
  for j = 0; j <= total_cols; j = j + 1 {
    tab[m][j] = 0.0
  }
  for j = 0; j < n_dec; j = j + 1 {
    tab[m][j] = c_dec[j]
  }
  for i = 0; i < m; i = i + 1 {
    let bcol = basis[i]
    let cb = if bcol < n_dec { c_dec[bcol] } else { 0.0 }
    if abs_d(cb) > 1.0e-15 {
      for j = 0; j <= total_cols; j = j + 1 {
        tab[m][j] -= cb * tab[i][j]
      }
    }
  }

  let (p2_opt, p2_unb, p2_iters) = run_simplex_loop(
    tab,
    basis,
    m,
    art_start,
    total_cols,
    max_iter - total_iters,
    tol,
  )
  total_iters += p2_iters

  let x_dec = Array::make(n_dec, 0.0)
  for i = 0; i < m; i = i + 1 {
    if basis[i] < n_dec {
      x_dec[basis[i]] = tab[i][total_cols]
    }
  }
  let x_out = Array::make(n_orig, 0.0)
  for j = 0; j < n_orig; j = j + 1 {
    if is_free[j] {
      x_out[j] = x_dec[pos_col[j]] - x_dec[neg_col[j]]
    } else {
      x_out[j] = x_dec[pos_col[j]] + shifts[j]
    }
  }

  if p2_unb {
    return {
      status: @spec.OptStatus::Unbounded,
      objective: 0.0,
      x: x_out,
      iterations: total_iters,
      nodes: 0,
    }
  }
  if !p2_opt {
    return {
      status: @spec.OptStatus::MaxIter,
      objective: model.eval_obj(x_out),
      x: x_out,
      iterations: total_iters,
      nodes: 0,
    }
  }
  let _ = obj_shift
  {
    status: @spec.OptStatus::Optimal,
    objective: model.eval_obj(x_out),
    x: x_out,
    iterations: total_iters,
    nodes: 0,
  }
}

///|
