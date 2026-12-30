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
/// Return whether the eta list has reached the periodic refactorization threshold.
pub fn ForrestTomlinBasis::needs_refactor(
  self : ForrestTomlinBasis,
  threshold~ : Int32 = 64,
) -> Bool {
  self.etas.length() >= threshold
}

///|
/// Clear accumulated eta updates after periodic basis refactorization.
pub fn ForrestTomlinBasis::clear(self : ForrestTomlinBasis) -> Unit {
  self.etas.clear()
}

///|
/// Variable basis status saved across warm-started dual simplex calls and MIP nodes.
#derive(Eq, Debug)
pub(all) enum BasisStatus {
  Basic
  AtLower
  AtUpper
  Free
}

///|
/// Saved simplex basis snapshot enabling O(1) warm-start across bound tightenings.
#derive(Eq, Debug)
pub(all) struct SimplexBasis {
  col_status : Array[BasisStatus]
  basis : Array[Int32]
}

///|
/// Construct a `SimplexBasis` from column statuses and basic row indices.
pub fn SimplexBasis::new(
  col_status : Array[BasisStatus],
  basis : Array[Int32],
) -> SimplexBasis {
  { col_status, basis, }
}

///|
/// Clone this basis snapshot for an independent child branch-and-bound node.
pub fn SimplexBasis::copy(self : SimplexBasis) -> SimplexBasis {
  { col_status: self.col_status.copy(), basis: self.basis.copy(), }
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
