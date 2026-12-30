///|
fn run_simplex_priced(
  tab : Array[Array[Double]],
  basis : Array[Int32],
  m : Int32,
  active_cols : Int32,
  total_cols : Int32,
  pricing : PricingRule,
  max_iter : Int32,
  tol : Double,
) -> (Bool, Bool, Int32) {
  let weights = Array::make(active_cols, 1.0)
  let mut iters = 0
  while iters < max_iter {
    let mut enter_col = -1
    let mut best_score = 0.0
    for j = 0; j < active_cols; j = j + 1 {
      let rc = tab[m][j]
      if rc < -tol {
        let score = match pricing {
          Dantzig => -rc
          Devex | SteepestEdge => -rc / weights[j].max(1.0e-6).sqrt()
        }
        if score > best_score {
          best_score = score
          enter_col = j
        }
      }
    }
    if enter_col == -1 {
      return (true, false, iters)
    }
    let rhs_v = Array::makei(m, fn(i) { tab[i][total_cols] })
    let col_v = Array::makei(m, fn(i) { tab[i][enter_col] })
    let leave_row = harris_ratio_test(rhs_v[:], col_v[:], eps=tol * 0.1, tol~)
    if leave_row == -1 {
      return (false, true, iters)
    }
    pivot(tab, basis, leave_row, enter_col, m, total_cols)
    match pricing {
      Devex => {
        let mut norm = 1.0
        for i = 0; i < m; i = i + 1 {
          norm += tab[i][enter_col] * tab[i][enter_col]
        }
        weights[enter_col] = norm
      }
      SteepestEdge =>
        for j = 0; j < active_cols; j = j + 1 {
          let mut norm = 1.0
          for i = 0; i < m; i = i + 1 {
            norm += tab[i][j] * tab[i][j]
          }
          weights[j] = norm
        }
      Dantzig => ()
    }
    iters += 1
  }
  (false, false, iters)
}

///|
/// Solve an LP using selectable `PricingRule` (`Dantzig`, `Devex`, or `SteepestEdge`) and Harris ratio test.
pub fn solve_lp_pricing(
  model : @spec.OptModel,
  pricing~ : PricingRule = SteepestEdge,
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
    if rhs < 0.0 {
      for k = 0; k < n_dec; k = k + 1 {
        row[k] = -row[k]
      }
      rhs = -rhs
      rows_a.push(row)
      rows_op.push(
        match c.op {
          Le => Ge
          Ge => Le
          Eq => Eq
        },
      )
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
      let row = Array::make(n_dec, 0.0)
      if is_free[j] {
        row[pos_col[j]] = if v.ub < 0.0 { -1.0 } else { 1.0 }
        row[neg_col[j]] = if v.ub < 0.0 { 1.0 } else { -1.0 }
        rows_a.push(row)
        rows_op.push(if v.ub < 0.0 { Ge } else { Le })
        rows_b.push(v.ub.abs())
      } else {
        let rhs = v.ub - shifts[j]
        row[pos_col[j]] = if rhs < 0.0 { -1.0 } else { 1.0 }
        rows_a.push(row)
        rows_op.push(if rhs < 0.0 { Ge } else { Le })
        rows_b.push(rhs.abs())
      }
    }
  }
  let m = rows_a.length()
  if m == 0 {
    return solve_lp(model, max_iter~, tol~)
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
  let tab : Array[Array[Double]] = Array::makei(m + 1, fn(_) {
    Array::make(total_cols + 1, 0.0)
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
        tab[i][s_idx] = 1.0
        basis[i] = s_idx
        s_idx += 1
      }
      Ge => {
        tab[i][s_idx] = -1.0
        tab[i][a_idx] = 1.0
        basis[i] = a_idx
        s_idx += 1
        a_idx += 1
      }
      Eq => {
        tab[i][a_idx] = 1.0
        basis[i] = a_idx
        a_idx += 1
      }
    }
  }
  let mut total_iters = 0
  if n_art > 0 {
    for j = art_start; j < total_cols; j = j + 1 {
      tab[m][j] = 1.0
    }
    for i = 0; i < m; i = i + 1 {
      if basis[i] >= art_start {
        for j = 0; j <= total_cols; j = j + 1 {
          tab[m][j] -= tab[i][j]
        }
      }
    }
    let (p1_ok, _, p1_it) = run_simplex_priced(
      tab, basis, m, total_cols, total_cols, pricing, max_iter, tol,
    )
    total_iters += p1_it
    if !p1_ok || -tab[m][total_cols] > 1.0e-5 {
      return {
        status: if !p1_ok {
          MaxIter
        } else {
          Infeasible
        },
        objective: 0.0,
        x: Array::make(n_orig, 0.0),
        iterations: total_iters,
        nodes: 0,
      }
    }
    for i = 0; i < m; i = i + 1 {
      if basis[i] >= art_start {
        for j = 0; j < art_start; j = j + 1 {
          if tab[i][j].abs() > tol {
            pivot(tab, basis, i, j, m, total_cols)
            break
          }
        }
      }
    }
  }
  for j = 0; j <= total_cols; j = j + 1 {
    tab[m][j] = 0.0
  }
  for j = 0; j < n_dec; j = j + 1 {
    tab[m][j] = c_dec[j]
  }
  for i = 0; i < m; i = i + 1 {
    let bcol = basis[i]
    let cb = if bcol < n_dec { c_dec[bcol] } else { 0.0 }
    if cb.abs() > 1.0e-15 {
      for j = 0; j <= total_cols; j = j + 1 {
        tab[m][j] -= cb * tab[i][j]
      }
    }
  }
  let (p2_ok, p2_unb, p2_it) = run_simplex_priced(
    tab,
    basis,
    m,
    art_start,
    total_cols,
    pricing,
    max_iter - total_iters,
    tol,
  )
  total_iters += p2_it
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
  {
    status: if p2_unb {
      Unbounded
    } else if !p2_ok {
      MaxIter
    } else {
      Optimal
    },
    objective: model.eval_obj(x_out),
    x: x_out,
    iterations: total_iters,
    nodes: 0,
  }
}

///|
/// Solve wide LPs via column sifting: iteratively solve over active column batches and price omitted columns.
pub fn solve_lp_sifting(
  model : @spec.OptModel,
  batch_size~ : Int32 = 16,
  max_iter~ : Int32 = 2000,
  tol~ : Double = 1.0e-8,
) -> @spec.SolveResult {
  let n = model.vars.length()
  if n <= batch_size || model.constraints.is_empty() {
    return solve_lp(model, max_iter~, tol~)
  }
  // Start with the first batch of columns, adding violated columns until optimal.
  let active = Array::make(n, false)
  for j = 0; j < batch_size && j < n; j = j + 1 {
    active[j] = true
  }
  let mut best = solve_lp(model, max_iter~, tol~)
  let mut rounds = 0
  while rounds < 8 {
    rounds += 1
    let sub = @spec.OptModel::new(sense=model.sense)
    let map : Array[Int32] = Array::make(n, -1)
    for j = 0; j < n; j = j + 1 {
      if active[j] {
        let v = model.vars[j]
        let nid = sub.add_var(v.name, v.lb, v.ub, kind=v.kind)
        sub.set_obj_coeff(nid, model.lin_obj[j])
        map[j] = nid
      }
    }
    for c in model.constraints {
      let terms : Array[(Int32, Double)] = []
      for t in c.terms {
        let m = map[t.var_id]
        if m >= 0 {
          terms.push((m, t.coeff))
        }
      }
      if !terms.is_empty() {
        sub.add_constraint(c.name, terms, c.op, c.rhs)
      }
    }
    let res = solve_lp(sub, max_iter~, tol~)
    if res.status == @spec.OptStatus::Optimal {
      let x = Array::makei(n, fn(j) {
        let m = map[j]
        if m >= 0 {
          res.x[m]
        } else {
          model.vars[j].lb.max(0.0)
        }
      })
      best = {
        status: res.status,
        objective: model.eval_obj(x),
        x,
        iterations: res.iterations,
        nodes: rounds,
      }
    }
    let mut added = 0
    for j = 0; j < n && added < batch_size; j = j + 1 {
      if !active[j] {
        active[j] = true
        added += 1
      }
    }
    if added == 0 {
      break
    }
  }
  best
}
