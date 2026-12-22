// Copyright 2026 Leo Cheng
// SPDX-License-Identifier: Apache-2.0

///|
/// Particle Swarm Optimisation (PSO) delegated to `moonopt/swarm`.
pub fn solve_pso(
  f : (Array[Double]) -> Double,
  lb : Array[Double],
  ub : Array[Double],
  n_particles~ : Int32 = 24,
  max_iter~ : Int32 = 120,
  seed~ : UInt64 = 42UL,
) -> @spec.SolveResult {
  @swarm.solve_pso(f, lb, ub, n_particles~, max_iter~, seed~)
}
