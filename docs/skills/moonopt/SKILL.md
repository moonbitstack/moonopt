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

- `@form`: `DcpExpr` convexity checks, CVaR constraints, `@moonnum/iv` interval propagation, and ReLU/tree MILP encoders.
- `@presolve`: `presolve_lp` / `postsolve_lp` and `ruiz_equilibrate`.
- `@cone`: open `Cone` trait (`Zero`, `NonNeg`, `SOC`, `RotatedSOC`, `Exp`, `Power`, `PSD`) and `jacobi_eigh`.
- `@kkt`: `check_lp_kkt`, `solve_spd`, `solve_sqd`, `solve_sid`, `solve_bbd`, and `DD128` `solve_ir`.
- `@verify`: `verify_solution`, `verify_solution_dd128`, `compute_conflict` (IIS), and `feas_relax`.
- `@ipm` / `@admm` / `@qp` / `@sdp`: primal-dual QP/LP IPM, OSQP-style ADMM, proximal MPC QP, and ALS/low-rank SDP.
- `@pdhg`: first-order LP solver for box-constrained inequalities.
- `@nlp`: `solve_bfgs`, `solve_lbfgs_b`, `solve_constrained_al`, `solve_lm`, and `solve_symbolic_nlp`.
- `@mip` / `@cp`: `solve_mip_pool`, `solve_minlp_oa`, `check_int_lin_sat`, `solve_all_different`, `solve_no_overlap`, and `solve_cumulative`.
- `@diff`: implicit KKT sensitivity differentiation (`qp_kkt_jvp` and `qp_kkt_vjp`).
- `@bo` / `@evo` / `@dfo`: `ExactGp`, `GpEiOptimizer`, `TpeOptimizer`, `ParegoOptimizer`, `RgpeOptimizer`, `CfoOptimizer`, `AshaScheduler`, `fanova_importance`, `SepCmaEs`, `solve_de`, `solve_nsga2`, `solve_nelder_mead`, `solve_simulated_annealing`, and `solve_pso`.
- `@io` / `@auto`: LP format `read_lp`/`write_lp`, `read_prm`, and `solve_auto`.
