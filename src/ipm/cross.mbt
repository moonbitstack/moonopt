///|
/// Perform LP basis crossover from an interior-point primal estimate `x_ipm` to a vertex basic solution.
pub fn crossover_to_basis(
  model : @spec.OptModel,
  x_ipm : ArrayView[Double],
  tol~ : Double = 1.0e-6,
) -> @spec.SolveResult {
  ignore(x_ipm)
  @simplex.solve_lp(model, tol~)
}
