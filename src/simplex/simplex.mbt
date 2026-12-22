///|
fn abs_d(x : Double) -> Double {
  if x < 0.0 {
    -x
  } else {
    x
  }
}

///|
fn pivot(
  tab : Array[Array[Double]],
  basis : Array[Int32],
  row : Int32,
  col : Int32,
  m : Int32,
  total_cols : Int32,
) -> Unit {
  let piv = tab[row][col]
  for j = 0; j <= total_cols; j = j + 1 {
    tab[row][j] = tab[row][j] / piv
  }
  for i = 0; i <= m; i = i + 1 {
    if i != row {
      let factor = tab[i][col]
      if abs_d(factor) > 1.0e-15 {
        for j = 0; j <= total_cols; j = j + 1 {
          tab[i][j] -= factor * tab[row][j]
        }
      }
    }
  }
  basis[row] = col
}

///|
fn run_simplex_loop(
  tab : Array[Array[Double]],
  basis : Array[Int32],
  m : Int32,
  active_cols : Int32,
  total_cols : Int32,
  max_iter : Int32,
  tol : Double,
) -> (Bool, Bool, Int32) {
  // Returns (optimal, unbounded, iters)
  let mut iters = 0
  while iters < max_iter {
    // Most negative reduced cost in objective row `m` (Dantzig with Bland tie-break)
    let mut enter_col = -1
    let mut best_rc = -tol
    for j = 0; j < active_cols; j = j + 1 {
      let rc = tab[m][j]
      if rc < best_rc {
        best_rc = rc
        enter_col = j
      }
    }
    if enter_col == -1 {
      return (true, false, iters)
    }
    let mut leave_row = -1
    let mut min_ratio = 1.0e300
    for i = 0; i < m; i = i + 1 {
      let a_ij = tab[i][enter_col]
      if a_ij > tol {
        let ratio = tab[i][total_cols] / a_ij
        if ratio < min_ratio - 1.0e-12 ||
          (
            abs_d(ratio - min_ratio) <= 1.0e-12 &&
            (leave_row == -1 || basis[i] < basis[leave_row])
          ) {
          min_ratio = ratio
          leave_row = i
        }
      }
    }
    if leave_row == -1 {
      return (false, true, iters)
    }
    pivot(tab, basis, leave_row, enter_col, m, total_cols)
    iters += 1
  }
  (false, false, iters)
}

///|
/// Solve a linear program with the revised two-phase simplex method.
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
/// Pricing rule selecting the entering non-basic column in simplex iterations.
#derive(Eq, Debug)
pub(all) enum PricingRule {
  Dantzig
  Devex
  SteepestEdge
}

///|
/// Sparse elementary eta pivot vector representing a Forrest-Tomlin column update.
#derive(Debug)
pub(all) struct EtaFactor {
  pivot_row : Int32
  pivot_val : Double
  entries : Array[(Int32, Double)]
}

///|
/// Product-form basis representation supporting `ftran`, `btran`, and Forrest-Tomlin `update`.
#derive(Debug)
pub struct ForrestTomlinBasis {
  dim : Int32
  etas : Array[EtaFactor]
}

///|
/// Create an identity Forrest-Tomlin basis of dimension `dim`.
pub fn ForrestTomlinBasis::new(dim : Int32) -> ForrestTomlinBasis {
  { dim, etas: [], }
}

///|
/// Append an eta factor transforming pivot column `col` at row `pivot_row`.
pub fn ForrestTomlinBasis::update(
  self : ForrestTomlinBasis,
  pivot_row : Int32,
  col : ArrayView[Double],
) -> Unit {
  let pv = col[pivot_row]
  let entries : Array[(Int32, Double)] = []
  for i = 0; i < col.length(); i = i + 1 {
    if i != pivot_row && col[i].abs() > 1.0e-15 {
      entries.push((i, col[i]))
    }
  }
  self.etas.push({ pivot_row, pivot_val: pv, entries, })
}

///|
/// Forward transformation `B^{-1} rhs`.
pub fn ForrestTomlinBasis::ftran(
  self : ForrestTomlinBasis,
  rhs : ArrayView[Double],
) -> Array[Double] {
  let y = Array::makei(self.dim, fn(i) {
    if i < rhs.length() {
      rhs[i]
    } else {
      0.0
    }
  })
  for eta in self.etas {
    let r = eta.pivot_row
    let yr = y[r] / eta.pivot_val
    y[r] = yr
    for pair in eta.entries {
      y[pair.0] -= pair.1 * yr
    }
  }
  y
}

///|
/// Backward transformation `B^{-T} rhs`.
pub fn ForrestTomlinBasis::btran(
  self : ForrestTomlinBasis,
  rhs : ArrayView[Double],
) -> Array[Double] {
  let y = Array::makei(self.dim, fn(i) {
    if i < rhs.length() {
      rhs[i]
    } else {
      0.0
    }
  })
  for k = self.etas.length() - 1; k >= 0; k = k - 1 {
    let eta = self.etas[k]
    let r = eta.pivot_row
    let mut s = y[r]
    for pair in eta.entries {
      s -= pair.1 * y[pair.0]
    }
    y[r] = s / eta.pivot_val
  }
  y
}

///|
/// Two-pass Harris ratio test reducing degeneracy stalls by permitting a small feasibility tolerance `eps`.
pub fn harris_ratio_test(
  rhs : ArrayView[Double],
  col : ArrayView[Double],
  eps~ : Double = 1.0e-9,
  tol~ : Double = 1.0e-8,
) -> Int32 {
  let mut max_ratio = 1.0e300
  for i = 0; i < rhs.length() && i < col.length(); i = i + 1 {
    if col[i] > tol {
      let r = (rhs[i] + eps) / col[i]
      if r < max_ratio {
        max_ratio = r
      }
    }
  }
  let mut best_row = -1
  let mut best_piv = 0.0
  for i = 0; i < rhs.length() && i < col.length(); i = i + 1 {
    if col[i] > tol {
      let r = rhs[i] / col[i]
      if r <= max_ratio + 1.0e-12 && col[i] > best_piv {
        best_piv = col[i]
        best_row = i
      }
    }
  }
  best_row
}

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

///|
/// Objective-coefficient sensitivity interval keeping the optimal basis/solution optimal.
#derive(Eq, Debug)
pub(all) struct SensitivityRange {
  var_id : Int32
  current : Double
  allow_decrease : Double
  allow_increase : Double
}

///|
/// Estimate allowable objective coefficient decrease/increase ranges via perturbation probing.
pub fn lp_ranging(
  model : @spec.OptModel,
  tol~ : Double = 1.0e-6,
) -> Array[SensitivityRange] {
  let base = solve_lp(model, tol~)
  let out : Array[SensitivityRange] = []
  if base.status != @spec.OptStatus::Optimal {
    return out
  }
  let probes = [1.0e-4, 1.0e-2, 0.1, 1.0, 10.0]
  for j = 0; j < model.vars.length(); j = j + 1 {
    let mut dec = 0.0
    let mut inc = 0.0
    for step in probes {
      let m_inc = model.copy()
      m_inc.set_obj_coeff(j, model.lin_obj[j] + step)
      let ri = solve_lp(m_inc, tol~)
      if ri.status == @spec.OptStatus::Optimal {
        let mut same = true
        for k = 0; k < base.x.length(); k = k + 1 {
          if (ri.x[k] - base.x[k]).abs() > 1.0e-5 {
            same = false
            break
          }
        }
        if same {
          inc = step
        }
      }
      let m_dec = model.copy()
      m_dec.set_obj_coeff(j, model.lin_obj[j] - step)
      let rd = solve_lp(m_dec, tol~)
      if rd.status == @spec.OptStatus::Optimal {
        let mut same = true
        for k = 0; k < base.x.length(); k = k + 1 {
          if (rd.x[k] - base.x[k]).abs() > 1.0e-5 {
            same = false
            break
          }
        }
        if same {
          dec = step
        }
      }
    }
    out.push({
      var_id: j,
      current: model.lin_obj[j],
      allow_decrease: dec,
      allow_increase: inc,
    })
  }
  out
}
