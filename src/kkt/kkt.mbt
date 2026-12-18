///|
/// Residuals from the LP KKT check: primal, dual and complementarity slackness.
#derive(Eq, Debug)
pub(all) struct KktReport {
  primal_res : Double
  dual_res : Double
  comp_slack : Double
  valid : Bool
}

///|
fn abs_d(x : Double) -> Double {
  if x < 0.0 {
    -x
  } else {
    x
  }
}

///|
/// Check KKT optimality for standard-form LP: min c^T x s.t. A x <= b, x >= 0.
/// Dual multipliers y >= 0, dual slack s = c + A^T y >= 0.
pub fn check_lp_kkt(
  c : Array[Double],
  a : Array[Array[Double]],
  b : Array[Double],
  x : Array[Double],
  y : Array[Double],
  tol~ : Double = 1.0e-6,
) -> KktReport {
  let m = a.length()
  let n = c.length()
  let mut primal_res = 0.0
  let mut comp_slack = 0.0
  for j = 0; j < n; j = j + 1 {
    if x[j] < 0.0 && -x[j] > primal_res {
      primal_res = -x[j]
    }
  }
  for i = 0; i < m; i = i + 1 {
    let mut ax = 0.0
    for j = 0; j < n; j = j + 1 {
      ax += a[i][j] * x[j]
    }
    let slack = b[i] - ax
    if slack < 0.0 && -slack > primal_res {
      primal_res = -slack
    }
    let yi = if i < y.length() { y[i] } else { 0.0 }
    if yi < 0.0 && -yi > primal_res {
      primal_res = -yi
    }
    let cs = abs_d(yi * slack)
    if cs > comp_slack {
      comp_slack = cs
    }
  }
  let mut dual_res = 0.0
  for j = 0; j < n; j = j + 1 {
    let mut aty = 0.0
    for i = 0; i < m; i = i + 1 {
      let yi = if i < y.length() { y[i] } else { 0.0 }
      aty += a[i][j] * yi
    }
    let s_j = c[j] + aty
    if s_j < 0.0 && -s_j > dual_res {
      dual_res = -s_j
    }
    let cs = abs_d(x[j] * s_j)
    if cs > comp_slack {
      comp_slack = cs
    }
  }
  let valid = primal_res <= tol && dual_res <= tol && comp_slack <= tol
  { primal_res, dual_res, comp_slack, valid, }
}
