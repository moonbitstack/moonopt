<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/assets/logo-dark.svg">
    <img src="docs/assets/logo.svg" width="88" height="88" alt="moonopt logo">
  </picture>
</p>

<h1 align="center">moonopt</h1>

<p align="center">Deterministic mathematical programming in MoonBit: build one model, detect its structure, solve it with the method that fits, and verify the answer against the original model.</p>

<p align="center">
  <a href="https://moonbitstack.github.io/moonopt/">Home</a> ·
  <a href="https://moonbitstack.github.io/moonopt/guide.html">Guide</a> ·
  <a href="https://moonbitstack.github.io/moonopt/api.html">API reference</a> ·
  <a href="https://mooncakes.io/docs/moonbitstack/moonopt">mooncakes</a>
</p>

---

## What it does

`moonopt` is a pure MoonBit optimisation suite built around a small, explicit contract:

- **One model** — variables with bounds and kinds, linear and quadratic objective terms, linear constraints and an optimisation sense.
- **Detection before solving** — `detect` classifies a model as LP, MILP, QP or MIQP from its variables, constraints and quadratic terms.
- **Multiple solvers behind the same record** — two-phase revised simplex, PDHG, branch-and-bound, BFGS, symbolic-autodiff nonlinear search and particle swarm share the `SolveResult` shape.
- **Independent verification** — `verify` substitutes a candidate point back into the untouched model and measures bound, row and integrality violations instead of trusting solver flags.
- **Residual checks** — `kkt` checks primal feasibility, dual feasibility and complementarity slackness for standard-form linear programs; `laws` collects proof obligations checked with `moon prove`.

## Packages

| Package | Responsibility |
|:--|:--|
| `moonopt` | Root facade: `solve` routes by detected class (LP → Simplex, QP → IPM, MILP → Branch-and-Bound); `verify` forwards to original-model verification. |
| `spec` | `OptModel`, `Var`, `LinearConstraint`, `SolutionPool`, `NumericFocus`, `SearchSpace`, `Trial`, and open `AskTellOptimizer` / `MultiFidelityScheduler` traits. |
| `form` | `DcpExpr` symbolic convexity checks (`check_minimize`/`check_maximize`), Rockafellar-Uryasev `add_cvar_constraints`, `@moonnum/iv` bound propagation, and shared ReLU/tree MILP encoders. |
| `presolve` | `presolve_lp` / `postsolve_lp` fixed-variable elimination and `ruiz_equilibrate` infinity-norm scaling. |
| `detect` | `detect_problem` returning a `ModelProfile` and `ProblemClass`. |
| `cone` | Open `Cone` trait (`ZeroCone`, `NonNegCone`, `SecondOrderCone`, `RotatedSocCone`, `ExpCone`, `PowerCone`, `PsdCone`) and symmetric `jacobi_eigh`. |
| `kkt` | `check_lp_kkt` plus dense SPD (`solve_spd`), SQD (`solve_sqd`), saddle-point SID (`solve_sid`), BBD Schur-complement (`solve_bbd`), and `DD128` iterative refinement (`solve_ir`). |
| `verify` | `verify_solution`, `verify_solution_dd128`, deletion-filter IIS (`compute_conflict`), and minimum-L1 `feas_relax`. |
| `simplex` | `solve_lp` revised two-phase simplex with explicit inequalities, equalities and free variables. |
| `ipm` | Primal-dual interior-point solver (`solve_lp_ipm`, `solve_qp_ipm` with `Mehrotra`/`Gondzio`/`Newton`). |
| `pdhg` | `solve_pdhg` and restarted Halpern `solve_pdhg_restarted` with Ruiz equilibration on box-constrained LPs. |
| `drivers/wgpu` | Optional isolated WebGPU five-stage PDHG kernel pipeline backed by `moontile` (zero GPU deps in core). |
| `admm` | `solve_qp_admm` and adaptive-`rho` `solve_qp_admm_adaptive` OSQP-style convex QP solvers with sparse KKT reuse. |
| `qp` | `solve_qp_prox`, `solve_qp_ineq`, and warm-started dual active-set `solve_qp_daqp` dense QP solvers for MPC. |
| `sdp` | `solve_sdp_als`, `solve_sdp_lrs`, primal-dual `solve_sdp_pd` (HKM/NT), and dual-scaling `solve_sdp_sd`. |
| `search` | Rollbackable integer-interval `Trail` and `LcgPropagator` implementing `moonsmt/ir.TheoryPropagator`. |
| `mip` | `solve_mip`, `solve_mip_pool`, `solve_minlp_oa`, five cut families (`gomory`/`mir`/`cover`/`clique`/`flow_cover`), `PseudocostTable`, `no_rel_dive`, `feasibility_pump`, `rins_search`, `solve_benders`, `solve_logic_benders`, and `solve_dantzig_wolfe`. |
| `nlp` | `solve_bfgs`, `solve_lbfgs_b`, `solve_constrained_al`, `solve_lm`, `solve_symbolic_nlp`, filter line-search IPM (`solve_nlp_filter_ipm`), and `solve_nlp_sqp`. |
| `cp` | `check_int_lin_sat`, `check_lcg_int_lin`, `solve_cp_smt`, `solve_lns`, and global `solve_all_different`, `solve_no_overlap`, `solve_cumulative`, `solve_circuit`, `solve_element`, and `solve_table`. |
| `minlp` | Deterministic global nonconvex bilinear MINLP (`mccormick_relax`, `BilinearProblem`, `solve_global_minlp`) with `@moonnum/iv` spatial branch-and-bound. |
| `stoch` | Two-stage stochastic LP via `solve_extensive_form` and L-shaped Benders `solve_l_shaped`. |
| `diff` | Implicit KKT sensitivity differentiation (`qp_kkt_jvp` and `qp_kkt_vjp`) for differentiable QP layers. |
| `bo` | `GpKernel` algebra, `Surrogate`, `ExactGp`, `GpEiOptimizer`, `ConstrainedEiOptimizer`, `hypervolume_2d`, `QehviOptimizer`, `TpeOptimizer`, `MotpeOptimizer`, `ParegoOptimizer`, `RgpeOptimizer`, `CfoOptimizer`, `AshaScheduler`, `fanova_importance`, and `solve_pso` delegate. |
| `evo` | `SepCmaEs`, full-covariance `CmaEs` (IPOP restarts), `solve_de`, `dominates`, `pareto_front_indices`, `solve_nsga2`, `das_dennis_points`, and `solve_nsga3`. |
| `swarm` | `solve_pso`, Ask-Tell `PsoOptimizer`, `solve_aco`, `solve_abc`, and `solve_gwo`. |
| `local` | `solve_simulated_annealing`, Ask-Tell `SimulatedAnnealing`, `solve_tabu`, and `solve_vns`. |
| `dfo` | `solve_nelder_mead`, `solve_powell`, `solve_cobyla`, `solve_bobyqa`, `solve_direct`, and `solve_simulated_annealing` delegate. |
| `io` | `read_lp` / `write_lp`, `read_mps` / `write_mps` (QPS), `read_mps_gz` / `write_mps_gz`, `write_cbf`, `write_sdpa`, `write_flatzinc`, `read_sol` / `write_sol`, `read_bas` / `write_bas`, and `read_prm`. |
| `tune` | Open `Selector` trait and rule-based `FingerprintSelector`. |
| `auto` | `solve_auto` and `solve_portfolio` combining structural detection, presolve, routing, and `DD128`/exact verification escalation. |
| `cmd/opt` · `cmd/moonopt` | DSL code generator (`cmd/opt`) and standalone CLI solver (`cmd/moonopt`). |
| `laws` | Formal invariant obligations for `moon prove`: bounds, duality gap, branch coverage, complementarity, step clamping, ASHA rungs, Ruiz bounds, Big-M ReLU, and WorkBudget. |

## Quick start

```mbt
test "readme quick start" {
  let m = @spec.OptModel::new(sense=@spec.Sense::Minimize)
  let x = m.add_var("x", 0.0, 1.0e30)
  let y = m.add_var("y", 0.0, 1.0e30)
  m.set_linear_obj([-3.0, -2.0])
  m.add_constraint("c1", [(x, 1.0), (y, 1.0)], @spec.RelOp::Le, 4.0)
  m.add_constraint("c2", [(x, 2.0), (y, 1.0)], @spec.RelOp::Le, 5.0)

  let res = @moonopt.solve(m)
  assert_eq(res.status, @spec.OptStatus::Optimal)
  assert_true(res.objective < -8.99)
  let report = @moonopt.verify(m, res.x)
  assert_true(report.valid)
}
```

The model above has optimum `(1, 3)` and objective `-9`. `verify` returns a `VerifyReport` with `primal_feasible`, `max_bound_viol`, `max_row_viol`, `integrality_viol` and `valid`.

### Mixed-integer models

```mbt
test "readme mixed integer" {
  let m = @spec.OptModel::new(sense=@spec.Sense::Minimize)
  let x = m.add_var("x", 0.0, 2.0, kind=@spec.VarKind::Integer)
  let y = m.add_var("y", 0.0, 2.0, kind=@spec.VarKind::Integer)
  m.set_linear_obj([-1.0, -2.0])
  m.add_constraint("cap", [(x, 2.0), (y, 2.0)], @spec.RelOp::Le, 5.0)

  let res = @moonopt.solve(m)
  assert_eq(res.status, @spec.OptStatus::Optimal)
  assert_eq(res.objective, -4.0)
}
```

Branch-and-bound returns the integer optimum `(0, 2)` with objective `-4` and records node and iteration counters in `SolveResult`.

### Other solver families

```mbt
test "readme first-order" {
  let res = @pdhg.solve_pdhg(
    [-3.0, -2.0],
    [[1.0, 1.0], [2.0, 1.0]],
    [4.0, 5.0],
    [0.0, 0.0],
    [10.0, 10.0],
  )
  assert_eq(res.status, @spec.OptStatus::Optimal)
  assert_true(res.objective < -8.99)
}
```

```mbt
test "readme nonlinear" {
  let f = fn(v : Array[Double]) -> Double {
    let a = 1.0 - v[0]
    let b = v[1] - v[0] * v[0]
    a * a + 100.0 * b * b
  }
  let g = fn(v : Array[Double]) -> Array[Double] {
    let b = v[1] - v[0] * v[0]
    [-2.0 * (1.0 - v[0]) - 400.0 * v[0] * b, 200.0 * b]
  }
  let res = @nlp.solve_bfgs(f, g, [-1.2, 1.0])
  assert_eq(res.status, @spec.OptStatus::Optimal)
  assert_true(res.objective < 1.0e-12)
}
```

```mbt
test "readme black box" {
  let sphere = fn(v : Array[Double]) -> Double {
    (v[0] - 1.5) * (v[0] - 1.5) + (v[1] + 0.5) * (v[1] + 0.5)
  }
  let res = @bo.solve_pso(sphere, [-5.0, -5.0], [5.0, 5.0])
  assert_eq(res.status, @spec.OptStatus::Optimal)
  assert_true(res.objective < 1.0e-10)
}
```

For feasibility problems, `@cp.check_int_lin_sat` encodes integer-linear constraints for the `moonsmt` backend and returns `Ok(true)` or `Ok(false)`. For smooth symbolic objectives, build an expression in a `SymArena` and call `@nlp.solve_symbolic_nlp`.

## Documentation

- **[Guide](https://moonbitstack.github.io/moonopt/guide.html)** — ten progressive pieces with compile-checked MoonBit blocks and real output for each solver family.
- **[Live workbench](https://moonbitstack.github.io/moonopt/workbench.html)** — runs the library compiled to JavaScript in the browser, showing real convergence traces and original-model verification.
- **[API reference](https://moonbitstack.github.io/moonopt/api.html)** — every public type, function and method generated from the package interfaces and doc comments.
- **[Home](https://moonbitstack.github.io/moonopt/)** — an operations-review case study showing the modelling, detection, solving and verification flow in one report.

## Scope and model semantics

- `OptModel` accepts continuous, integer and binary variables with lower and upper bounds. `Sense` is `Minimize` or `Maximize`; constraints use `Le`, `Eq` or `Ge` against a constant right-hand side.
- `detect_problem` returns `LP`, `MILP`, `QP` or `MIQP`; the root `solve` routes LP models to simplex and MILP models to branch-and-bound. Quadratic objective terms can be stored with `add_quad_obj` and inspected by detection.
- `verify` measures violations against the stored tolerances (`tol`, default `1e-6`). It never edits the model or fills missing values.
- `solve_pdhg` works directly on `c`, `A`, `b`, lower and upper bounds; `solve_bfgs` on objective/gradient closures; `solve_pso` on a bounded objective closure with optional seed and swarm size.
- The library is pure MoonBit and builds for `wasm`, `wasm-gc`, `js` and `native` targets from the same source.

## Conformance

CI verifies all targets on `ubuntu-26.04`, `macos-26`, and `windows-2025`, and runs a parallel `conformance` job covering `moon prove src/laws` formal invariants, `scripts/verify_opt_ref.py`, `moon test` conformance suite.
