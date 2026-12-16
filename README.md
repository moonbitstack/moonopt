# moonopt

Pure MoonBit mathematical optimisation suite covering LP (two-phase Simplex & PDHG), MILP (Branch-and-Bound), KKT & primal/integrality verification, nonlinear BFGS with symbolic autodiff (`moonsym`), SMT-backed integer constraint programming (`moonsmt`), and black-box PSO.

## Packages

- `spec` — `OptModel`, variables, linear/quadratic terms, constraints, and `SolveResult`.
- `detect` — `detect_problem` classifying models into `LP`, `MILP`, `QP`, or `MIQP`.
- `verify` — `verify_solution` checking variable bounds, row residuals, and integrality.
- `kkt` — `check_lp_kkt` checking primal, dual, and complementary slackness residuals.
- `simplex` — `solve_lp` two-phase revised-tableau LP solver.
- `pdhg` — `solve_pdhg` first-order Chambolle-Pock LP solver.
- `nlp` — `solve_bfgs` and `solve_symbolic_nlp` using `@cas.diff` from `moonsym`.
- `mip` — `solve_mip` branch-and-bound MILP solver.
- `cp` — `solve_cp_smt` and `check_int_lin_sat` via `moonsmt`.
- `bo` — `solve_pso` derivative-free particle swarm optimiser.

## Quick Start

```moonbit
test "readme quick start" {
  let m = @spec.OptModel::new(sense=@spec.Sense::Minimize)
  let x = m.add_var("x", 0.0, 1.0e30)
  let y = m.add_var("y", 0.0, 1.0e30)
  m.set_linear_obj([-3.0, -2.0])
  m.add_constraint("c1", [(x, 1.0), (y, 1.0)], @spec.RelOp::Le, 4.0)
  m.add_constraint("c2", [(x, 2.0), (y, 1.0)], @spec.RelOp::Le, 5.0)
  let res = @moonopt.solve(m)
  assert_eq(res.status, @spec.OptStatus::Optimal)
}
```

## Conformance

- LP/MILP simplex/branch-and-bound and nonlinear optimization KKT/convergence invariants proved in `src/laws` (`moon prove src/laws`) and cross-checked against `scipy.optimize` (`scripts/verify_opt_ref.py`).
