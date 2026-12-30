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
