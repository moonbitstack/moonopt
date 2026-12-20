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
| `pdhg` | `solve_pdhg` first-order Chambolle-Pock primal-dual hybrid gradient on box-constrained LPs. |
| `admm` | `solve_qp_admm` OSQP-style operator splitting convex QP solver with warm start. |
| `qp` | `solve_qp_prox` and `solve_qp_ineq` proximal augmented-Lagrangian dense QP solvers for MPC. |
| `sdp` | `solve_sdp_als` (ADMM PSD projection) and `solve_sdp_lrs` (Burer-Monteiro low-rank factorization). |
| `mip` | `solve_mip`, `solve_mip_pool` (no-good exclusion pool), and `solve_minlp_oa` outer-approximation MINLP driver. |
| `nlp` | `solve_bfgs`, `solve_lbfgs_b`, `solve_constrained_al` (equality/inequality AL), `solve_lm` (Levenberg-Marquardt), and `solve_symbolic_nlp`. |
| `cp` | `check_int_lin_sat`, `solve_cp_smt`, and global `solve_all_different`, `solve_no_overlap`, and `solve_cumulative` scheduling constraints. |
| `diff` | Implicit KKT sensitivity differentiation (`qp_kkt_jvp` and `qp_kkt_vjp`) for differentiable QP layers. |
| `bo` | `GpKernel` algebra, `Surrogate`, `ExactGp`, `GpEiOptimizer` (`ConstrainedEI`), `TpeOptimizer`, `ParegoOptimizer`, `RgpeOptimizer`, `CfoOptimizer`, `AshaScheduler`, `fanova_importance`, and `solve_pso`. |
| `evo` | `SepCmaEs` (Ask-Tell), `solve_de`, `dominates`, `pareto_front_indices`, and multi-objective `solve_nsga2`. |
| `dfo` | `solve_nelder_mead` simplex and `solve_simulated_annealing` black-box minimizers. |
| `io` | `read_lp` / `write_lp` LP format round-trip and `read_prm` parameter parser. |
| `auto` | `solve_auto` combining detection, LP presolve/postsolve, routing, and `DD128` verification. |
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
