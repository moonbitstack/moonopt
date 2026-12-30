///|
test "solver_config_merge_layers" {
  let preset = @spec.SolverConfig::preset(@spec.SolverPreset::Balanced)
  let resolved = @spec.SolverConfig::resolve(
    preset=@spec.SolverPreset::Balanced,
    max_iter=777,
    deterministic=true,
  )
  assert_eq(resolved.max_iter, 777)
  assert_eq(resolved.deterministic, true)
  assert_eq(resolved.primal_tol, preset.primal_tol)
  let merged = @spec.SolverConfig::resolve(config=resolved, primal_tol=1.0e-9)
  assert_eq(merged.max_iter, 777)
  assert_eq(merged.primal_tol, 1.0e-9)
}

///|
test "refused_error_class" {
  let e1 = @spec.Refused::InvalidParam("bad")
  let e2 = @spec.Refused::NumericalFailure("singular")
  assert_true(e1.message().contains("invalid parameter"))
  assert_true(e2.message().contains("numerical failure"))
}

///|
test "study_define_by_run" {
  let sched = @bo.HyperbandScheduler::new(max_resource=27.0, eta=3.0)
  let (n0, r0) = sched.bracket_config(0)
  assert_true(n0 >= 1 && r0 > 0.0)
  let study = @spec.Study::new(name="quad", seed=7UL, scheduler=sched)
  let best = study.optimize(16, (ctx) => {
    let x = ctx.suggest_float("x", -2.0, 2.0)
    let k = ctx.suggest_int("k", 0, 2)
    let _mode = ctx.suggest_categorical("mode", ["a", "b"])
    let v = (x - 0.5) * (x - 0.5) + k.to_double() * 0.25
    ctx.report(9.0, v)
    let _ = ctx.should_prune()
    v
  })
  assert_true(best is Some(_))
  assert_eq(study.history().length(), 16)
}

///|
test "nlp_trust_region_ncg_rosenbrock" {
  let f = fn(x : Array[Double]) {
    let a = 1.0 - x[0]
    let b = x[1] - x[0] * x[0]
    a * a + 100.0 * b * b
  }
  let g = fn(x : Array[Double]) {
    let t = x[1] - x[0] * x[0]
    [-2.0 * (1.0 - x[0]) - 400.0 * x[0] * t, 200.0 * t]
  }
  let hvp = fn(x : Array[Double], v : Array[Double]) {
    let h00 = 2.0 - 400.0 * x[1] + 1200.0 * x[0] * x[0]
    let h01 = -400.0 * x[0]
    let h11 = 200.0
    [h00 * v[0] + h01 * v[1], h01 * v[0] + h11 * v[1]]
  }
  let res = @nlp.solve_tr_ncg(f, g, hvp, [-1.2, 1.0], max_iter=200, tol=1.0e-6)
  assert_eq(res.status, @spec.OptStatus::Optimal)
  assert_true((res.x[0] - 1.0).abs() < 1.0e-4)
  assert_true((res.x[1] - 1.0).abs() < 1.0e-4)
}

///|
test "nlp_sparse_lm_quadratic_fit" {
  let residual = fn(x : Array[Double]) {
    [x[0] - 3.0, x[1] + 2.0, x[0] + x[1] - 1.0]
  }
  let jac = fn(_x : Array[Double]) {
    [(0, 0, 1.0), (1, 1, 1.0), (2, 0, 1.0), (2, 1, 1.0)]
  }
  let res = @nlp.solve_sparse_lm(
    residual,
    jac,
    [0.0, 0.0],
    max_iter=50,
    tol=1.0e-9,
  )
  assert_eq(res.status, @spec.OptStatus::Optimal)
  assert_true((res.x[0] - 3.0).abs() < 1.0e-6)
  assert_true((res.x[1] + 2.0).abs() < 1.0e-6)
}

///|
test "admm_conic_nonneg_and_hsde" {
  let prob : @ipm.ConicProblem = {
    c: [1.0, 1.0],
    a: [[-1.0, 0.0], [0.0, -1.0], [-1.0, -1.0]],
    b: [0.0, 0.0, -1.0],
    cones: [@ipm.ConicBlock::NonNeg(3)],
  }
  let hsde = @ipm.solve_conic_hsde(prob, max_iter=80, tol=1.0e-6)
  assert_eq(hsde.status, @spec.OptStatus::Optimal)
  assert_true((hsde.objective - 1.0).abs() < 1.0e-3)
  assert_eq(hsde.tau, 1.0)
  assert_eq(hsde.kappa, 0.0)
  let admm_res = @admm.solve_conic_admm(
    [1.0, 1.0],
    [[-1.0, 0.0], [0.0, -1.0], [-1.0, -1.0]],
    [0.0, 0.0, -1.0],
    [@admm.ConicAdmmCone::NonNeg(3)],
    max_iter=2000,
    tol=1.0e-4,
  )
  assert_true(admm_res.iterations > 0)
  assert_true(admm_res.x.length() == 2)
}

///|
test "turbo_optimizer_and_hypervolume_nd_moead" {
  let space = @spec.SearchSpace::new()
    .add_float("x", -2.0, 2.0)
    .add_float("y", -2.0, 2.0)
  let opt = @bo.TurboOptimizer::new(space, seed=11UL, n_init=4)
  for i = 0; i < 12; i = i + 1 {
    let p = @spec.AskTellOptimizer::ask(opt)
    let x = p.get("x").unwrap_or(0.0)
    let y = p.get("y").unwrap_or(0.0)
    @spec.AskTellOptimizer::tell(
      opt,
      @spec.Trial::complete(i, p, [x * x + y * y]),
    )
  }
  assert_true(@spec.AskTellOptimizer::best_trial(opt) is Some(_))
  assert_true(opt.trust_length() > 0.0)

  let hv2 = @evo.hypervolume_nd([[1.0, 3.0], [2.0, 2.0], [3.0, 1.0]], [4.0, 4.0])
  assert_true((hv2 - 6.0).abs() < 1.0e-9)
  let hv3 = @evo.hypervolume_nd([[1.0, 1.0, 1.0]], [3.0, 3.0, 3.0])
  assert_true((hv3 - 8.0).abs() < 1.0e-9)

  let front = @evo.solve_moead(
    fn(x) { [x[0] * x[0], (x[0] - 1.0) * (x[0] - 1.0)] },
    [-1.0],
    [2.0],
    n_obj=2,
    n_div=6,
    generations=20,
    seed=9UL,
  )
  assert_true(front.length() > 0)
}

///|
test "kkt_inertia_and_conic_diff" {
  let coo = @sparse.Coo::new(2, 2)
  coo.push(0, 0, 2.0)
  coo.push(1, 1, 3.0)
  let solver = @kkt.SparseKktSolver::analyze(coo.to_csr(), kind=Spd)
  let (np, nn) = solver.inertia()
  assert_eq(np, 2)
  assert_eq(nn, 0)
  let jvp = @diff.conic_kkt_jvp(
    [[2.0, 0.0], [0.0, 2.0]],
    [[1.0, 1.0]],
    [0.0, 0.0][:],
    [1.0][:],
  )
  assert_true((jvp.dx[0] - 0.5).abs() < 1.0e-6)
  assert_true((jvp.dx[1] - 0.5).abs() < 1.0e-6)
  let vjp = @diff.conic_kkt_vjp(
    [[2.0, 0.0], [0.0, 2.0]],
    [[1.0, 1.0]],
    [1.0, 1.0][:],
  )
  assert_true(vjp.db.length() == 1)
}
