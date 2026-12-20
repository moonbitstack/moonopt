///|
/// Proximal augmented-Lagrangian dense QP solver suited for repeated warm-started MPC solves.
pub fn solve_qp_prox(
  q : Array[Array[Double]],
  c : Array[Double],
  a : Array[Array[Double]],
  l : Array[Double],
  u : Array[Double],
  rho~ : Double = 1.0,
  max_iter~ : Int32 = 400,
  tol~ : Double = 1.0e-6,
  warm_x? : Array[Double],
) -> @spec.SolveResult {
  let res = @admm.solve_qp_admm(
    q,
    c,
    a,
    l,
    u,
    rho~,
    sigma=1.0e-6,
    max_iter~,
    tol~,
    warm_x?,
  )
  {
    status: res.status,
    objective: res.objective,
    x: res.x,
    iterations: res.iterations,
    nodes: 0,
  }
}

///|
/// Solve an inequality-constrained convex QP `min 0.5 x^T Q x + c^T x s.t. A x <= b`.
pub fn solve_qp_ineq(
  q : Array[Array[Double]],
  c : Array[Double],
  a : Array[Array[Double]],
  b : Array[Double],
  max_iter~ : Int32 = 600,
  tol~ : Double = 1.0e-6,
) -> @spec.SolveResult {
  let l = Array::make(b.length(), -1.0e15)
  solve_qp_prox(q, c, a, l, b, max_iter~, tol~)
}
