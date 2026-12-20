///|
/// Unified solver entry point: inspects `model` via `detect_problem`
/// and routes to LP Simplex, QP IPM, or MILP Branch-and-Bound.
pub fn solve(
  model : @spec.OptModel,
  options~ : @spec.SolveOptions = @spec.SolveOptions::default(),
) -> @spec.SolveResult {
  let profile = @detect.detect_problem(model)
  match profile.problem_class {
    @detect.ProblemClass::LP =>
      @simplex.solve_lp(model, max_iter=options.max_iter, tol=options.tol)
    @detect.ProblemClass::MILP =>
      @mip.solve_mip(model, max_nodes=options.max_nodes, tol=options.tol)
    @detect.ProblemClass::QP =>
      @ipm.solve_qp_ipm(model, max_iter=options.max_iter, tol=options.tol)
    @detect.ProblemClass::MIQP =>
      @mip.solve_mip(model, max_nodes=options.max_nodes, tol=options.tol)
  }
}

///|
/// Verify a returned point against the untouched original model with `tol` (default `1e-6`).
pub fn verify(
  model : @spec.OptModel,
  x : Array[Double],
  tol~ : Double = 1.0e-6,
) -> @verify.VerifyReport {
  @verify.verify_solution(model, x, tol~)
}
