///|
/// Dual simplex loop restoring primal feasibility while maintaining dual feasibility (`rc_j >= -tol`).
fn run_dual_simplex_loop(
  tab : Array[Array[Double]],
  basis : Array[Int32],
  m : Int32,
  active_cols : Int32,
  total_cols : Int32,
  max_iter : Int32,
  tol : Double,
) -> (Bool, Bool, Int32) {
  // Returns (optimal, infeasible, iters)
  let mut iters = 0
  while iters < max_iter {
    // Most negative RHS selects the leaving basic row.
    let mut leave_row = -1
    let mut most_neg = -tol
    for i = 0; i < m; i = i + 1 {
      let rhs = tab[i][total_cols]
      if rhs < most_neg {
        most_neg = rhs
        leave_row = i
      }
    }
    if leave_row == -1 {
      return (true, false, iters)
    }
    // Dual ratio test: min { rc_j / (-a_rj) : a_rj < -tol, rc_j >= -tol }.
    let mut enter_col = -1
    let mut min_ratio = 1.0e300
    for j = 0; j < active_cols; j = j + 1 {
      let a_rj = tab[leave_row][j]
      if a_rj < -tol {
        let rc = tab[m][j]
        let rc_pos = if rc > 0.0 { rc } else { 0.0 }
        let ratio = rc_pos / -a_rj
        if ratio < min_ratio - 1.0e-12 ||
          (
            abs_d(ratio - min_ratio) <= 1.0e-12 &&
            (enter_col == -1 || j < enter_col)
          ) {
          min_ratio = ratio
          enter_col = j
        }
      }
    }
    if enter_col == -1 {
      return (false, true, iters)
    }
    pivot(tab, basis, leave_row, enter_col, m, total_cols)
    iters += 1
  }
  (false, false, iters)
}

///|
fn extract_basis_snapshot(basis : Array[Int32], n_vars : Int32) -> SimplexBasis {
  let status = Array::make(n_vars, BasisStatus::AtLower)
  for bcol in basis {
    if bcol >= 0 && bcol < n_vars {
      status[bcol] = BasisStatus::Basic
    }
  }
  SimplexBasis::new(status, basis.copy())
}

///|
/// Solve a bounded-variable LP with dual revised simplex, reusing an optional
/// `warm_basis` from a parent MIP node and returning the optimal `SimplexBasis`.
pub fn solve_lp_dual_warm(
  model : @spec.OptModel,
  warm_basis? : SimplexBasis,
  max_iter~ : Int32 = 2000,
  tol~ : Double = 1.0e-8,
) -> (@spec.SolveResult, SimplexBasis) {
  let n_orig = model.vars.length()
  let empty_basis = SimplexBasis::new(Array::make(n_orig, AtLower), [])
  let inf_bound = 1.0e20
  let shifts : Array[Double] = Array::make(n_orig, 0.0)
  let is_free : Array[Bool] = Array::make(n_orig, false)
  let pos_col : Array[Int32] = Array::make(n_orig, -1)
  let neg_col : Array[Int32] = Array::make(n_orig, -1)
  let mut n_dec = 0
  for j = 0; j < n_orig; j = j + 1 {
    let v = model.vars[j]
    if v.lb > v.ub + tol {
      return (
        {
          status: @spec.OptStatus::Infeasible,
          objective: 0.0,
          x: Array::make(n_orig, 0.0),
          iterations: 0,
          nodes: 0,
        },
        empty_basis,
      )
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
  let sense_sign = match model.sense {
    Minimize => 1.0
    Maximize => -1.0
  }
  let c_dec = Array::make(n_dec, 0.0)
  for j = 0; j < n_orig; j = j + 1 {
    let cj = model.lin_obj[j] * sense_sign
    if is_free[j] {
      c_dec[pos_col[j]] = cj
      c_dec[neg_col[j]] = -cj
    } else {
      c_dec[pos_col[j]] = cj
    }
  }
  // Normalize all inequality rows to `<=` form so slack columns form an initial basis.
  let rows_a : Array[Array[Double]] = []
  let rows_op : Array[@spec.RelOp] = []
  let rows_b : Array[Double] = []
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
    match c.op {
      Ge => {
        for k = 0; k < n_dec; k = k + 1 {
          row[k] = -row[k]
        }
        rows_a.push(row)
        rows_op.push(Le)
        rows_b.push(-rhs)
      }
      Le | Eq => {
        rows_a.push(row)
        rows_op.push(c.op)
        rows_b.push(rhs)
      }
    }
  }
  for j = 0; j < n_orig; j = j + 1 {
    let v = model.vars[j]
    if v.ub < inf_bound {
      let row = Array::make(n_dec, 0.0)
      if is_free[j] {
        row[pos_col[j]] = 1.0
        row[neg_col[j]] = -1.0
        rows_a.push(row)
        rows_op.push(Le)
        rows_b.push(v.ub)
      } else {
        row[pos_col[j]] = 1.0
        rows_a.push(row)
        rows_op.push(Le)
        rows_b.push(v.ub - shifts[j])
      }
    }
  }
  // Check whether all rows are inequalities and all reduced costs are already >= -tol
  // (pure dual-feasible warm-start path with zero Phase I overhead!).
  let m = rows_a.length()
  let mut all_le = true
  let mut dual_feas = true
  for op in rows_op {
    if op == Eq {
      all_le = false
    }
  }
  for j = 0; j < n_dec; j = j + 1 {
    if c_dec[j] < -tol {
      dual_feas = false
    }
  }
  if all_le && dual_feas && m > 0 {
    let total_cols = n_dec + m
    let tab : Array[Array[Double]] = Array::makei(m + 1, fn(_) {
      Array::make(total_cols + 1, 0.0)
    })
    let basis = Array::make(m, 0)
    for i = 0; i < m; i = i + 1 {
      for j = 0; j < n_dec; j = j + 1 {
        tab[i][j] = rows_a[i][j]
      }
      tab[i][n_dec + i] = 1.0
      tab[i][total_cols] = rows_b[i]
      basis[i] = n_dec + i
    }
    for j = 0; j < n_dec; j = j + 1 {
      tab[m][j] = c_dec[j]
    }
    // Attempt warm-start basis pivot-in when provided and compatible.
    let mut used_warm = false
    match warm_basis {
      Some(wb) =>
        if wb.basis.length() == m {
          for i = 0; i < m; i = i + 1 {
            let target = wb.basis[i]
            if target >= 0 &&
              target < total_cols &&
              target != basis[i] &&
              tab[i][target].abs() > tol {
              pivot(tab, basis, i, target, m, total_cols)
              used_warm = true
            }
          }
          let mut still_df = true
          for j = 0; j < total_cols; j = j + 1 {
            if tab[m][j] < -tol {
              still_df = false
              break
            }
          }
          if !still_df {
            let res = solve_lp_pricing(model, max_iter~, tol~)
            return (res, extract_basis_snapshot(basis, n_orig))
          }
        }
      None => ()
    }
    ignore(used_warm)
    let (ok, infeas, iters) = run_dual_simplex_loop(
      tab, basis, m, total_cols, total_cols, max_iter, tol,
    )
    let x_dec = Array::make(n_dec, 0.0)
    for i = 0; i < m; i = i + 1 {
      if basis[i] < n_dec {
        x_dec[basis[i]] = tab[i][total_cols]
      }
    }
    let x_out = Array::makei(n_orig, fn(j) {
      if is_free[j] {
        x_dec[pos_col[j]] - x_dec[neg_col[j]]
      } else {
        x_dec[pos_col[j]] + shifts[j]
      }
    })
    let status = if infeas {
      @spec.OptStatus::Infeasible
    } else if !ok {
      @spec.OptStatus::MaxIter
    } else {
      @spec.OptStatus::Optimal
    }
    let out_basis = extract_basis_snapshot(basis, n_orig)
    return (
      {
        status,
        objective: if ok {
          model.eval_obj(x_out)
        } else {
          0.0
        },
        x: x_out,
        iterations: iters,
        nodes: 0,
      },
      out_basis,
    )
  }
  // General fallback with saved basis snapshot from two-phase revised simplex.
  let res = solve_lp_pricing(model, max_iter~, tol~)
  let status_arr = Array::makei(n_orig, fn(j) {
    let v = model.vars[j]
    let xj = if j < res.x.length() { res.x[j] } else { 0.0 }
    if xj <= v.lb + tol {
      BasisStatus::AtLower
    } else if xj >= v.ub - tol {
      BasisStatus::AtUpper
    } else {
      BasisStatus::Basic
    }
  })
  let saved_basis : Array[Int32] = []
  for j = 0; j < n_orig; j = j + 1 {
    if status_arr[j] == BasisStatus::Basic {
      saved_basis.push(j)
    }
  }
  (res, SimplexBasis::new(status_arr, saved_basis))
}
