---
name: moonopt
description: Use when modelling or solving LP, MILP, NLP, CP, or black-box optimisation problems in MoonBit with moonopt.
---

# moonopt

## Core Workflow

1. Construct an `@spec.OptModel::new(sense~)` and register variables via `add_var(name, lb, ub, kind?)`.
2. Set objective coefficients with `set_linear_obj` and add constraints via `add_constraint`.
3. Call `@moonopt.solve(model)` to dispatch to `@simplex.solve_lp` or `@mip.solve_mip`.
4. Verify feasibility and integrality independently with `@moonopt.verify(model, res.x)`.

## Subpackages

- `@pdhg.solve_pdhg`: first-order LP solver for box-constrained inequalities.
- `@nlp.solve_bfgs` / `@nlp.solve_symbolic_nlp`: quasi-Newton NLP with optional `moonsym` symbolic gradients.
- `@cp.check_int_lin_sat`: `QF_LIA` integer feasibility via `moonsmt`.
- `@bo.solve_pso`: derivative-free box-constrained particle swarm optimisation.
