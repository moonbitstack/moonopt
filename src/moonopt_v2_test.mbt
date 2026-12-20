///|
test "DCP convexity checks, interval propagation, ReLU/tree MILP encoding, and CVaR" {
  let conv = @form.DcpExpr::Add(
    @form.DcpExpr::Square(@form.DcpExpr::Var("x")),
    @form.DcpExpr::Exp(@form.DcpExpr::Var("y")),
  )
  assert_true(conv.is_dcp())
  conv.check_minimize()

  let nonconv = @form.DcpExpr::Scale(
    -1.0,
    @form.DcpExpr::Square(@form.DcpExpr::Var("x")),
  )
  let rejected = try {
    nonconv.check_minimize()
    false
  } catch {
    @spec.NonConvex(_) => true
    _ => false
  }
  assert_true(rejected)

  let iv_out = @form.propagate_linear_interval([2.0, -3.0][:], 1.0, [
    @iv.Iv::new(0.0, 2.0),
    @iv.Iv::new(1.0, 3.0),
  ])
  assert_true((iv_out.lo - -8.0).abs() < 1.0e-12)
  assert_true((iv_out.hi - 2.0).abs() < 1.0e-12)

  let m = @spec.OptModel::new()
  let xv = m.add_var("x", -2.0, 3.0)
  let yv = m.add_var("y", 0.0, 3.0)
  let zb = m.add_var("z", 0.0, 1.0, kind=Binary)
  let lb = m.add_var("left", 0.0, 1.0, kind=Binary)
  @form.add_relu_piecewise(m, xv, yv, zb, -2.0, 3.0)
  @form.add_tree_split_indicator(m, xv, lb, 0.5, -2.0, 3.0)
  assert_eq(m.constraints.length(), 6)

  let pm = @spec.OptModel::new()
  let w0 = pm.add_var("w0", 0.0, 1.0)
  let w1 = pm.add_var("w1", 0.0, 1.0)
  let (_, uvars) = @form.add_cvar_constraints(
    pm,
    [[0.1, -0.2], [-0.3, 0.05]],
    0.9,
    [w0, w1],
  )
  assert_eq(uvars.length(), 2)
}

///|
test "kkt SPD, SQD, SID, BBD, and DD128 iterative refinement on Hilbert matrix" {
  let spd_sol = @kkt.solve_spd([[4.0, 1.0], [1.0, 3.0]], [1.0, 2.0][:])
  assert_true((spd_sol[0] - 1.0 / 11.0).abs() < 1.0e-12)
  assert_true((spd_sol[1] - 7.0 / 11.0).abs() < 1.0e-12)

  let (dx, dy) = @kkt.solve_sid(
    [[2.0, 0.0], [0.0, 2.0]],
    [[1.0, 1.0]],
    [0.0, 0.0][:],
    [2.0][:],
    reg=1.0e-12,
  )
  assert_true((dx[0] - 1.0).abs() < 1.0e-9)
  assert_true((dx[1] - 1.0).abs() < 1.0e-9)
  assert_true((dy[0] - -2.0).abs() < 1.0e-9)

  // BBD with one 1x1 block and 1 coupling variable
  let (xs, y) = @kkt.solve_bbd([[[2.0]]], [[[1.0]]], [[3.0]], [[4.0]], [5.0][:])
  assert_true((2.0 * xs[0][0] + y[0] - 4.0).abs() < 1.0e-11)
  assert_true((xs[0][0] + 3.0 * y[0] - 5.0).abs() < 1.0e-11)

  // Hilbert 5x5 iterative refinement in DD128
  let h5 : Array[Array[Double]] = Array::makei(5, fn(i) {
    Array::makei(5, fn(j) { 1.0 / (i + j + 1).to_double() })
  })
  let b5 : Array[Double] = Array::makei(5, fn(i) {
    let mut s = 0.0
    for j = 0; j < 5; j = j + 1 {
      s += h5[i][j]
    }
    s
  })
  let x5 = @kkt.solve_ir(h5, b5[:], max_iter=10, tol=1.0e-13)
  for v in x5 {
    assert_true((v - 1.0).abs() < 1.0e-8)
  }
}

///|
test "presolve, Ruiz scaling, IIS conflict detection, feas_relax, and DD128 verify" {
  let m = @spec.OptModel::new(sense=Minimize)
  let x0 = m.add_var("fixed_x", 2.0, 2.0)
  let x1 = m.add_var("y", 0.0, 10.0)
  m.set_obj_coeff(x0, 3.0)
  m.set_obj_coeff(x1, 1.0)
  m.add_constraint("c1", [(x0, 1.0), (x1, 1.0)], Ge, 5.0)
  let pre = @presolve.presolve_lp(m)
  assert_eq(pre.n_eliminated_vars, 1)
  let r_sol = @simplex.solve_lp(pre.reduced_model)
  let full_x = @presolve.postsolve_lp(pre, r_sol.x[:])
  assert_true((full_x[0] - 2.0).abs() < 1.0e-9)
  assert_true((full_x[1] - 3.0).abs() < 1.0e-9)
  let vr = @verify.verify_solution_dd128(m, full_x)
  assert_true(vr.valid)

  let rs = @presolve.ruiz_equilibrate([[1000.0, 1.0], [1.0, 0.001]])
  assert_true(rs.iters >= 1)

  // Infeasible LP: x <= 1, x >= 3, y <= 10 (redundant)
  let inf = @spec.OptModel::new(sense=Minimize)
  let a = inf.add_var("a", 0.0, 10.0)
  let b = inf.add_var("b", 0.0, 10.0)
  inf.add_constraint("lo", [(a, 1.0)], Ge, 3.0)
  inf.add_constraint("hi", [(a, 1.0)], Le, 1.0)
  inf.add_constraint("red", [(b, 1.0)], Le, 10.0)
  let iis = @verify.compute_conflict(inf)
  assert_true(iis.is_infeasible)
  assert_eq(iis.conflict_constraints.length(), 2)
  let fr = @verify.feas_relax(inf)
  assert_eq(fr.status, @spec.OptStatus::Optimal)
  assert_true((fr.min_violation - 2.0).abs() < 1.0e-5)
}

///|
test "cones, QP IPM, ADMM, ProxQP, SDP, and KKT implicit JVP/VJP" {
  let soc = @cone.SecondOrderCone::new(3)
  let p_soc = @cone.Cone::project(soc, [1.0, 3.0, 4.0][:])
  assert_true(@cone.Cone::in_cone(soc, p_soc[:], tol=1.0e-9))

  let psd = @cone.PsdCone::new(2)
  let p_psd = @cone.Cone::project(psd, [1.0, 2.0, 2.0, 1.0][:])
  assert_true(@cone.Cone::in_cone(psd, p_psd[:], tol=1.0e-9))

  // Convex QP: min (x - 1)^2 + (y - 2)^2 s.t. x + y <= 2, x,y >= 0
  // Exact optimum: x = 0.5, y = 1.5, obj = 0.5 (constant 5 omitted => -2*0.5 - 4*1.5 + 0.5*(2*0.25+2*2.25) = -4.5)
  let qm = @spec.OptModel::new(sense=Minimize)
  let x = qm.add_var("x", 0.0, 10.0)
  let y = qm.add_var("y", 0.0, 10.0)
  qm.set_obj_coeff(x, -2.0)
  qm.set_obj_coeff(y, -4.0)
  qm.add_quad_obj(x, x, 2.0)
  qm.add_quad_obj(y, y, 2.0)
  qm.add_constraint("sum", [(x, 1.0), (y, 1.0)], Le, 2.0)
  let qres = @ipm.solve_qp_ipm(qm)
  assert_eq(qres.status, @spec.OptStatus::Optimal)
  assert_true((qres.x[0] - 0.5).abs() < 1.0e-4)
  assert_true((qres.x[1] - 1.5).abs() < 1.0e-4)

  let q_mat = [[2.0, 0.0], [0.0, 2.0]]
  let c_vec = [-2.0, -4.0]
  let a_mat = [[1.0, 1.0]]
  let l_vec = [-1.0e12]
  let u_vec = [2.0]
  let admm_r = @admm.solve_qp_admm(
    q_mat,
    c_vec,
    a_mat,
    l_vec,
    u_vec,
    max_iter=500,
    tol=1.0e-5,
  )
  assert_true((admm_r.x[0] - 0.5).abs() < 1.0e-3)
  assert_true((admm_r.x[1] - 1.5).abs() < 1.0e-3)

  let qp_r = @qp.solve_qp_ineq(q_mat, c_vec, a_mat, [2.0])
  assert_true((qp_r.x[0] - 0.5).abs() < 1.0e-3)

  // KKT implicit JVP: perturb b from 2.0 -> 2.0 + db => dx = [0.5*db, 0.5*db]
  let jvp = @diff.qp_kkt_jvp(q_mat, a_mat, [0.0, 0.0][:], [1.0][:])
  assert_true((jvp.dx[0] - 0.5).abs() < 1.0e-7)
  assert_true((jvp.dx[1] - 0.5).abs() < 1.0e-7)
  // VJP: for grad_x = [1.0, 0.0], dL/db = grad_x^T * dx/db = 0.5
  let vjp = @diff.qp_kkt_vjp(q_mat, a_mat, [1.0, 0.0][:])
  assert_true((vjp.db[0] - 0.5).abs() < 1.0e-7)

  // SDP: min X_00 + X_11 s.t. X_00 = 1, X_11 = 1, X >= 0 => obj = 2.0
  let sdp_p : @sdp.SdpProblem = {
    n: 2,
    c_mat: [[1.0, 0.0], [0.0, 1.0]],
    a_mats: [[[1.0, 0.0], [0.0, 0.0]], [[0.0, 0.0], [0.0, 1.0]]],
    b_vec: [1.0, 1.0],
  }
  let sdp_r = @sdp.solve_sdp_als(sdp_p, max_iter=200, tol=1.0e-4)
  assert_true((sdp_r.objective - 2.0).abs() < 1.0e-2)
}

///|
test "constrained NLP, LM, CP global constraints, and MIP solution pool" {
  // min (x - 1)^2 + (y - 2)^2 s.t. x + y = 2  => (0.5, 1.5)
  let al = @nlp.solve_constrained_al(
    fn(v) { (v[0] - 1.0) * (v[0] - 1.0) + (v[1] - 2.0) * (v[1] - 2.0) },
    fn(v) { [2.0 * (v[0] - 1.0), 2.0 * (v[1] - 2.0)] },
    [fn(v) { v[0] + v[1] - 2.0 }],
    [fn(_v) { [1.0, 1.0] }],
    [],
    [],
    [0.0, 0.0],
    [-10.0, -10.0],
    [10.0, 10.0],
  )
  assert_eq(al.status, @spec.OptStatus::Optimal)
  assert_true((al.x[0] - 0.5).abs() < 1.0e-3)
  assert_true((al.x[1] - 1.5).abs() < 1.0e-3)

  // Levenberg-Marquardt: solve x^2 - 4 = 0, y - 3 = 0
  let lm = @nlp.solve_lm(
    fn(v) { [v[0] * v[0] - 4.0, v[1] - 3.0] },
    fn(v) { [[2.0 * v[0], 0.0], [0.0, 1.0]] },
    [1.0, 0.0],
  )
  assert_eq(lm.status, @spec.OptStatus::Optimal)
  assert_true((lm.x[0] - 2.0).abs() < 1.0e-6)
  assert_true((lm.x[1] - 3.0).abs() < 1.0e-6)

  let ad = @cp.solve_all_different([[1, 2], [1, 2], [2, 3]])
  assert_true(ad is Some(_))

  let tasks : Array[@cp.IntervalTask] = [
    { id: 0, duration: 2, earliest: 0, latest: 5, demand: 1, },
    { id: 1, duration: 2, earliest: 0, latest: 5, demand: 1, },
  ]
  assert_true(@cp.solve_no_overlap(tasks) is Some(_))
  assert_true(@cp.solve_cumulative(tasks, 1) is Some(_))

  let bm = @spec.OptModel::new(sense=Maximize)
  let b0 = bm.add_var("b0", 0.0, 1.0, kind=Binary)
  let b1 = bm.add_var("b1", 0.0, 1.0, kind=Binary)
  bm.set_obj_coeff(b0, 2.0)
  bm.set_obj_coeff(b1, 1.0)
  bm.add_constraint("cap", [(b0, 1.0), (b1, 1.0)], Le, 1.0)
  let pool = @mip.solve_mip_pool(bm, max_solutions=3)
  assert_true(pool.solutions.length() >= 2)
}

///|
test "AskTell BO, GP, TPE, CFO, ASHA, fANOVA, SepCmaEs, NSGA-II, DE, DFO, IO, and auto" {
  let gp = @bo.ExactGp::new(
    @bo.Matern52Kernel::new(length_scale=1.0),
    noise=1.0e-6,
  )
  @bo.Surrogate::fit(gp, [[0.0], [1.0], [2.0]], [0.0, 1.0, 4.0][:])
  let (mu, sig) = @bo.Surrogate::predict(gp, [1.0][:])
  assert_true((mu - 1.0).abs() < 1.0e-3)
  assert_true(sig < 0.05)
  assert_true(gp.log_marginal_likelihood() > -50.0)

  let space = @spec.SearchSpace::new()
    .add_float("x", -2.0, 2.0)
    .add_float("y", -2.0, 2.0)
  let opt = @bo.TpeOptimizer::new(space, n_startup=4, n_candidates=16, seed=9UL)
  let trials : Array[@spec.Trial] = []
  for i = 0; i < 12; i = i + 1 {
    let p = @spec.AskTellOptimizer::ask(opt)
    let x = p["x"]
    let y = p["y"]
    let val = x * x + 0.01 * y * y
    let tr = @spec.Trial::complete(i, p, [val])
    trials.push(tr)
    @spec.AskTellOptimizer::tell(opt, tr)
  }
  assert_true(@spec.AskTellOptimizer::best_trial(opt) is Some(_))
  let imp = @bo.fanova_importance(trials, ["x", "y"])
  assert_true(imp["x"] > imp["y"])

  let asha = @bo.AshaScheduler::new(
    min_resource=1.0,
    max_resource=9.0,
    reduction_factor=3.0,
  )
  assert_true(@spec.MultiFidelityScheduler::next_rung(asha, 1.0) is Some(_))
  let _ = @spec.MultiFidelityScheduler::should_prune(asha, 0, 1.0, 1.0)
  let _ = @spec.MultiFidelityScheduler::should_prune(asha, 1, 1.0, 2.0)
  assert_true(@spec.MultiFidelityScheduler::should_prune(asha, 2, 1.0, 100.0))

  let cma = @evo.SepCmaEs::new(space, pop_size=6, seed=3UL)
  for i = 0; i < 12; i = i + 1 {
    let p = @spec.AskTellOptimizer::ask(cma)
    let val = p["x"] * p["x"] + p["y"] * p["y"]
    @spec.AskTellOptimizer::tell(cma, @spec.Trial::complete(i, p, [val]))
  }
  assert_true(@spec.AskTellOptimizer::best_trial(cma) is Some(_))

  let de = @evo.solve_de(
    fn(v) { (v[0] - 0.5) * (v[0] - 0.5) + (v[1] + 0.5) * (v[1] + 0.5) },
    [-2.0, -2.0],
    [2.0, 2.0],
    pop_size=16,
    max_gen=40,
  )
  assert_true(de.objective < 0.05)

  let nsga = @evo.solve_nsga2(
    fn(v) { [v[0] * v[0], (v[0] - 2.0) * (v[0] - 2.0)] },
    [-1.0],
    [3.0],
    pop_size=16,
    max_gen=20,
  )
  assert_true(nsga.pareto_f.length() >= 3)

  let nm = @dfo.solve_nelder_mead(
    fn(v) { (v[0] - 1.0) * (v[0] - 1.0) + (v[1] + 2.0) * (v[1] + 2.0) },
    [0.0, 0.0],
  )
  assert_true(nm.objective < 1.0e-5)

  // LP format round-trip + auto solver with DD128 verification
  let m = @spec.OptModel::new(sense=Minimize)
  let x0 = m.add_var("x", 0.0, 10.0)
  let x1 = m.add_var("y", 0.0, 10.0)
  m.set_obj_coeff(x0, -3.0)
  m.set_obj_coeff(x1, -2.0)
  m.add_constraint("c1", [(x0, 1.0), (x1, 1.0)], Le, 4.0)
  m.add_constraint("c2", [(x0, 2.0), (x1, 1.0)], Le, 5.0)
  let lp_text = @io.write_lp(m)
  let parsed = @io.read_lp(lp_text[:])
  let (ares, arep) = @auto.solve_auto(parsed)
  assert_eq(ares.status, @spec.OptStatus::Optimal)
  assert_true((ares.objective - -9.0).abs() < 1.0e-6)
  assert_true(arep.valid)
}
