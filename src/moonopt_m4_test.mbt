///|
test "op17 exp and power barrier exact 3rd-order derivative matches central fd" {
  let eps = 1.0e-4
  let inv_e2 = 1.0 / (eps * eps)
  // ExpCone interior point: s = (-0.5, 1.0, 2.0), ds = (0.1, -0.05, 0.15)
  let s_exp = [-0.5, 1.0, 2.0]
  let ds_exp = [0.1, -0.05, 0.15]
  let e0 = @cone.exp_barrier_eval(s_exp[:], ds_exp[:])
  let ep = @cone.exp_barrier_eval(
    [
      s_exp[0] + eps * ds_exp[0],
      s_exp[1] + eps * ds_exp[1],
      s_exp[2] + eps * ds_exp[2],
    ][:],
    ds_exp[:],
  )
  let em = @cone.exp_barrier_eval(
    [
      s_exp[0] - eps * ds_exp[0],
      s_exp[1] - eps * ds_exp[1],
      s_exp[2] - eps * ds_exp[2],
    ][:],
    ds_exp[:],
  )
  for i = 0; i < 3; i = i + 1 {
    let fd = (ep.grad[i] - 2.0 * e0.grad[i] + em.grad[i]) * inv_e2
    assert_true((e0.third_order_dir[i] - fd).abs() < 1.0e-4)
  }
  // PowerCone interior point: alpha = 0.4, s = (2.0, 1.5, 0.5), ds = (0.1, -0.08, 0.06)
  let s_pow = [2.0, 1.5, 0.5]
  let ds_pow = [0.1, -0.08, 0.06]
  let p0 = @cone.power_barrier_eval(0.4, s_pow[:], ds_pow[:])
  let pp = @cone.power_barrier_eval(
    0.4,
    [
      s_pow[0] + eps * ds_pow[0],
      s_pow[1] + eps * ds_pow[1],
      s_pow[2] + eps * ds_pow[2],
    ][:],
    ds_pow[:],
  )
  let pm = @cone.power_barrier_eval(
    0.4,
    [
      s_pow[0] - eps * ds_pow[0],
      s_pow[1] - eps * ds_pow[1],
      s_pow[2] - eps * ds_pow[2],
    ][:],
    ds_pow[:],
  )
  for i = 0; i < 3; i = i + 1 {
    let fd = (pp.grad[i] - 2.0 * p0.grad[i] + pm.grad[i]) * inv_e2
    assert_true((p0.third_order_dir[i] - fd).abs() < 1.0e-4)
  }
}

///|
test "op17 logdet, l1 epi, and linf epi cones with moreau decomposition" {
  let l1 = @cone.L1EpiCone::new(4)
  let linf = @cone.LinfEpiCone::new(4)
  let v = [1.0, 2.0, -1.5, 0.8]
  let neg_v = [-1.0, -2.0, 1.5, -0.8]
  let pk = @cone.Cone::project(l1, v[:])
  let pk_star = @cone.Cone::project(linf, neg_v[:])
  assert_true(@cone.Cone::in_cone(l1, pk[:], tol=1.0e-9))
  assert_true(@cone.Cone::in_cone(linf, pk_star[:], tol=1.0e-9))
  assert_true(@cone.moreau_check(pk, pk_star, v[:]) < 1.0e-9)
  // LogDetCone: t <= u * ln(det(X/u)), u = 1, X = diag(e, e) => ln(det) = 2
  let ld = @cone.LogDetCone::new(2)
  assert_eq(@cone.Cone::dim(ld), 6)
  let e = @math.exp(1.0)
  assert_true(
    @cone.Cone::in_cone(ld, [1.5, 1.0, e, 0.0, 0.0, e][:], tol=1.0e-9),
  )
  assert_true(
    !@cone.Cone::in_cone(ld, [2.5, 1.0, e, 0.0, 0.0, e][:], tol=1.0e-9),
  )
  let p_ld = @cone.Cone::project(ld, [2.5, 1.0, e, 0.0, 0.0, e][:])
  assert_true(@cone.Cone::in_cone(ld, p_ld[:], tol=1.0e-9))
}

///|
test "op19 simplex basis warm start and refactor threshold" {
  let ft = @simplex.ForrestTomlinBasis::new(2)
  assert_true(!ft.needs_refactor(threshold=1))
  ft.update(0, [2.0, 0.5][:])
  assert_true(ft.needs_refactor(threshold=1))
  ft.clear()
  assert_true(!ft.needs_refactor(threshold=1))
  // min x0 + 2 x1 s.t. x0 + x1 >= 2, x0 >= 0, x1 >= 0
  let m = @spec.OptModel::new(sense=@spec.Sense::Minimize)
  let x0 = m.add_var("x0", 0.0, 10.0)
  let x1 = m.add_var("x1", 0.0, 10.0)
  m.set_obj_coeff(x0, 1.0)
  m.set_obj_coeff(x1, 2.0)
  m.add_constraint("c0", [(x0, 1.0), (x1, 1.0)], @spec.RelOp::Ge, 2.0)
  let (res0, basis0) = @simplex.solve_lp_dual_warm(m)
  assert_eq(res0.status, @spec.OptStatus::Optimal)
  assert_true((res0.objective - 2.0).abs() < 1.0e-6)
  // Tighten bound x0 <= 1.0 and warm-start from basis0.
  let m2 = m.copy()
  m2.vars[0] = { id: 0, name: "x0", lb: 0.0, ub: 1.0, kind: Continuous, }
  let (res1, _) = @simplex.solve_lp_dual_warm(m2, warm_basis=basis0)
  assert_eq(res1.status, @spec.OptStatus::Optimal)
  assert_true((res1.objective - 3.0).abs() < 1.0e-6)
}

///|
test "op22 mip conflict cliques and branch-and-cut" {
  let m = @spec.OptModel::new(sense=@spec.Sense::Maximize)
  let x0 = m.add_var("x0", 0.0, 1.0, kind=@spec.VarKind::Binary)
  let x1 = m.add_var("x1", 0.0, 1.0, kind=@spec.VarKind::Binary)
  let x2 = m.add_var("x2", 0.0, 1.0, kind=@spec.VarKind::Binary)
  m.set_obj_coeff(x0, 5.0)
  m.set_obj_coeff(x1, 4.0)
  m.set_obj_coeff(x2, 3.0)
  // Pairwise conflict triangle => maximal clique {0, 1, 2}
  m.add_constraint("e01", [(x0, 1.0), (x1, 1.0)], @spec.RelOp::Le, 1.0)
  m.add_constraint("e12", [(x1, 1.0), (x2, 1.0)], @spec.RelOp::Le, 1.0)
  m.add_constraint("e02", [(x0, 1.0), (x2, 1.0)], @spec.RelOp::Le, 1.0)
  let cliques = @mip.extract_conflict_cliques(m)
  assert_true(!cliques.is_empty())
  assert_eq(cliques[0].terms.length(), 3)
  let res = @mip.solve_mip_bnc(m)
  assert_eq(res.status, @spec.OptStatus::Optimal)
  assert_true((res.objective - 5.0).abs() < 1.0e-6)
}

///|
test "op23 cp hall conflict, cumulative edge-finding, and unified cp model" {
  // Unsatisfiable AllDifferent: 3 variables in {1, 2}
  let hall = @cp.all_different_hall_conflict([[1, 2], [1, 2], [1, 2]])
  match hall {
    Some(c) => {
      assert_true(c.vars.length() > c.values.length())
      assert_eq(c.values.length(), 2)
    }
    None => fail("expected Hall conflict")
  }
  assert_true(
    @cp.all_different_hall_conflict([[1, 2], [2, 3], [1, 3]]) is None,
  )
  // SCC detects directed 3-cycle
  let sccs = @cp.precedence_sccs(3, [(0, 1), (1, 2), (2, 0)])
  assert_eq(sccs.length(), 1)
  // Cumulative overload detection
  let overloaded : Array[@cp.IntervalTask] = [
    { id: 0, duration: 3, earliest: 0, latest: 4, demand: 2, },
    { id: 1, duration: 3, earliest: 0, latest: 4, demand: 2, },
  ]
  assert_true(@cp.cumulative_edge_finding(overloaded, 2) is None)
  // Unified CpModel optimizing an integer upper bound
  let cm = @cp.CpModel::new()
  let x = cm.add_int_var(0, 5)
  let y = cm.add_int_var(0, 5)
  cm.add_linear_le([(x, -1), (y, -1)], -4)
  cm.add_all_different([x, y])
  cm.minimize_var(x)
  assert_true(cm.solve(max_tighten=10))
  assert_true(cm.ubs[x] <= 5)
}

///|
test "op25 multivariate tpe and constant-liar batch" {
  let space = @spec.SearchSpace::new()
    .add_float("x", -2.0, 2.0)
    .add_float("y", -2.0, 2.0)
  let opt = @bo.MultivariateTpe::new(
    space,
    n_startup=8,
    n_candidates=32,
    seed=99UL,
  )
  for id = 0; id < 20; id = id + 1 {
    let p = @spec.AskTellOptimizer::ask(opt)
    let x = p.get("x").unwrap_or(0.0)
    let y = p.get("y").unwrap_or(0.0)
    let val = (x - y) * (x - y) + 0.1 * (x + y) * (x + y)
    @spec.AskTellOptimizer::tell(opt, {
      id,
      params: p,
      values: [val],
      constraints: [],
      fidelity: 1.0,
      state: Complete,
    })
  }
  match @spec.AskTellOptimizer::best_trial(opt) {
    Some(bt) => assert_true(bt.primary_value() < 2.0)
    None => fail("expected best trial")
  }
  let batch = opt.ask_batch(batch_size=4)
  assert_eq(batch.length(), 4)
}

///|
test "op26 bipop cma-es with box reflection" {
  let opt = @evo.CmaEs::new([1.5, -1.5], sigma=0.5, seed=77UL)
  let lb = [-2.0, -2.0]
  let ub = [2.0, 2.0]
  let f = fn(x : Array[Double]) -> Double {
    let dx = x[0] - 0.5
    let dy = x[1] + 0.3
    dx * dx + 10.0 * dy * dy
  }
  let res = opt.minimize_bipop(
    f,
    max_gen=40,
    tol=1.0e-5,
    bipop_restarts=2,
    lb~,
    ub~,
  )
  assert_eq(res.status, @spec.OptStatus::Optimal)
  assert_true(res.objective < 1.0e-3)
  assert_true(res.x[0] >= -2.0 && res.x[0] <= 2.0)
  assert_true(res.x[1] >= -2.0 && res.x[1] <= 2.0)
}
