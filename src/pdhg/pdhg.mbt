///|
fn clamp(v : Double, lo : Double, hi : Double) -> Double {
  if v < lo {
    lo
  } else if v > hi {
    hi
  } else {
    v
  }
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
/// First-order Primal-Dual Hybrid Gradient (PDHG / Chambolle-Pock)
/// for min c^T x s.t. A x <= b, lb <= x <= ub.
pub fn solve_pdhg(
  c : Array[Double],
  a : Array[Array[Double]],
  b : Array[Double],
  lb : Array[Double],
  ub : Array[Double],
  max_iter~ : Int32 = 4000,
  tol~ : Double = 1.0e-5,
) -> @spec.SolveResult {
  let n = c.length()
  let m = a.length()
  // Estimate ||A||_F for safe step sizes tau * sigma * ||A||^2 < 1
  let mut norm_sq = 0.0
  for i = 0; i < m; i = i + 1 {
    for j = 0; j < n; j = j + 1 {
      norm_sq += a[i][j] * a[i][j]
    }
  }
  let l_norm = if norm_sq > 1.0e-12 { norm_sq.sqrt() } else { 1.0 }
  let tau = 0.9 / l_norm
  let sigma = 0.9 / l_norm

  let x = Array::make(n, 0.0)
  for j = 0; j < n; j = j + 1 {
    x[j] = clamp(0.0, lb[j], ub[j])
  }
  let x_bar = Array::make(n, 0.0)
  for j = 0; j < n; j = j + 1 {
    x_bar[j] = x[j]
  }
  let y = Array::make(m, 0.0)
  let x_avg = Array::make(n, 0.0)

  let mut iters = 0
  for k = 1; k <= max_iter; k = k + 1 {
    iters = k
    // Dual step: y^{k+1} = max(0, y^k + sigma * (A x_bar - b))
    for i = 0; i < m; i = i + 1 {
      let mut ax = 0.0
      for j = 0; j < n; j = j + 1 {
        ax += a[i][j] * x_bar[j]
      }
      let yn = y[i] + sigma * (ax - b[i])
      y[i] = if yn > 0.0 { yn } else { 0.0 }
    }
    // Primal step: x^{k+1} = proj_[lb,ub](x^k - tau * (c + A^T y^{k+1}))
    let mut step_diff = 0.0
    for j = 0; j < n; j = j + 1 {
      let mut aty = 0.0
      for i = 0; i < m; i = i + 1 {
        aty += a[i][j] * y[i]
      }
      let x_next = clamp(x[j] - tau * (c[j] + aty), lb[j], ub[j])
      let d = abs_d(x_next - x[j])
      if d > step_diff {
        step_diff = d
      }
      x_bar[j] = 2.0 * x_next - x[j]
      x[j] = x_next
      x_avg[j] = x_avg[j] + (x_next - x_avg[j]) / k.to_double()
    }
    if k > 20 && k % 50 == 0 && step_diff < tol {
      // Check primal feasibility of x_avg
      let mut feas = true
      for i = 0; i < m; i = i + 1 {
        let mut ax = 0.0
        for j = 0; j < n; j = j + 1 {
          ax += a[i][j] * x_avg[j]
        }
        if ax - b[i] > tol * 10.0 {
          feas = false
          break
        }
      }
      if feas {
        break
      }
    }
  }
  let mut obj = 0.0
  for j = 0; j < n; j = j + 1 {
    obj += c[j] * x_avg[j]
  }
  {
    status: @spec.OptStatus::Optimal,
    objective: obj,
    x: x_avg,
    iterations: iters,
    nodes: 0,
  }
}
