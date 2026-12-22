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
- `@ipm` / `@admm` / `@qp` / `@sdp`: conic/LP/QP IPM (Mehrotra/Gondzio + crossover), adaptive ADMM, proximal/DAQP MPC QP, and ALS/LRS/PD/SD SDP.
- `@pdhg` / `@drivers/wgpu`: restarted Halpern PDHG and isolated optional `moontile` WebGPU five-stage pipeline.
- `@nlp`: `solve_bfgs`, `solve_lbfgs_b`, `solve_constrained_al`, `solve_lm`, `solve_symbolic_nlp`, `solve_nlp_filter_ipm`, and `solve_nlp_sqp`.
- `@search` / `@mip` / `@cp` / `@minlp` / `@stoch`: rollbackable LCG `Trail`/`LcgPropagator`, five cut families, heuristics, Benders/Dantzig-Wolfe, global CP (`AllDifferent`/`NoOverlap`/`Cumulative`/`Circuit`/`Element`/`Table`/`LNS`), McCormick spatial B&B MINLP, and two-stage L-shaped stochastic LP.
- `@diff`: implicit KKT sensitivity differentiation (`qp_kkt_jvp` and `qp_kkt_vjp`).
- `@bo` / `@evo` / `@swarm` / `@local` / `@dfo`: `ExactGp`, `GpEiOptimizer`, `ConstrainedEiOptimizer`, `QehviOptimizer`, `TpeOptimizer`, `MotpeOptimizer`, `ParegoOptimizer`, `RgpeOptimizer`, `CfoOptimizer`, `AshaScheduler`, `fanova_importance`, `SepCmaEs`, `CmaEs`, `solve_de`, `solve_nsga2`, `solve_nsga3`, `solve_pso`/`PsoOptimizer`, `solve_aco`, `solve_abc`, `solve_gwo`, `solve_simulated_annealing`/`SimulatedAnnealing`, `solve_tabu`, `solve_vns`, `solve_nelder_mead`, `solve_powell`, `solve_cobyla`, `solve_bobyqa`, and `solve_direct`.
- `@io` / `@tune` / `@auto`: LP, MPS/QPS, `.mps.gz`, CBF, SDPA, FlatZinc, `.sol`/`.bas`/`.prm`, `FingerprintSelector`, `solve_auto`, and `solve_portfolio`.
- `cmd/opt` / `cmd/moonopt`: DSL code generator and CLI solver.
