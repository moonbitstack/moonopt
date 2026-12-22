// Copyright 2026 Leo Cheng
// SPDX-License-Identifier: Apache-2.0

///|
test "OP17 search Trail exact rollback and LCG propagation" {
  let t = @search.Trail::new([0, 0], [10, 10])
  t.push_level()
  assert_true(t.tighten_lb(0, 3))
  assert_true(t.tighten_ub(1, 7))
  assert_eq(t.lb(0), 3)
  assert_eq(t.ub(1), 7)
  t.push_level()
  assert_true(t.tighten_lb(0, 6))
  assert_false(t.tighten_ub(0, 4))
  assert_eq(t.lb(0), 6)
  t.pop_to(1)
  assert_eq(t.lb(0), 3)
  assert_eq(t.ub(1), 7)
  t.pop_to(0)
  assert_eq(t.lb(0), 0)
  assert_eq(t.ub(1), 10)
  // LCG linear propagator tightening and conflict detection
  let prop = @search.LcgPropagator::new([0, 0], [5, 5])
  prop.add_linear_le([(0, 1), (1, 1)], 4)
  let _ = prop.trail.tighten_lb(0, 3)
  assert_eq(prop.propagate_linear(), None)
  assert_eq(prop.trail.ub(1), 1)
  assert_false(prop.trail.tighten_lb(1, 2))
  // Direct conflict detection on an initially infeasible constraint
  let bad = @search.LcgPropagator::new([3, 3], [5, 5])
  bad.add_linear_le([(0, 1), (1, 1)], 4)
  assert_true(bad.propagate_linear() is Some(_))
}

///|
test "OP18 five cut families, heuristics, Benders, and Dantzig-Wolfe" {
  // Clique cut
  let conflicts = [
    [false, true, true],
    [true, false, true],
    [true, true, false],
  ]
  let cl = @mip.clique_cut([0, 1, 2][:], conflicts, [0.5, 0.5, 0.5][:])
  assert_true(cl is Some(_))
  assert_eq(cl.unwrap().kind, @mip.CutKind::Clique)
  // Flow cover cut: x0 + x1 <= 5, u0=4, u1=4, excess=3, coef=1
  let fc = @mip.flow_cover_cut(
    [0, 1][:],
    [2, 3][:],
    [4.0, 4.0][:],
    5.0,
    [3.0, 3.0, 1.0, 1.0][:],
  )
  assert_true(fc is Some(_))
  assert_eq(fc.unwrap().kind, @mip.CutKind::FlowCover)
  // Pseudocost & heuristics
  let pc = @mip.PseudocostTable::new(2)
  pc.record(0, true, 0.5, 2.0)
  pc.record(0, false, 0.5, 1.5)
  assert_true(pc.score(0, 0.5) > 0.0)
  let m = @spec.OptModel::new(sense=Minimize)
  let x = m.add_var("x", 0.0, 1.0, kind=Binary)
  let y = m.add_var("y", 0.0, 1.0, kind=Binary)
  m.set_linear_obj([-2.0, -3.0])
  m.add_constraint("c1", [(x, 1.0), (y, 1.0)], Le, 1.0)
  assert_true(@mip.no_rel_dive(m) is Some(_))
  let fp = @mip.feasibility_pump(m)
  assert_true(fp is Some(_))
  let rins = @mip.rins_search(m, [0.0, 1.0][:], [0.0, 1.0][:])
  assert_eq(rins.status, @spec.OptStatus::Optimal)
  // Benders: min 2x + 3y s.t. x + y >= 4, 0 <= x <= 5, y >= 0 => x=4, y=0, obj=8
  let br = @mip.solve_benders(
    [2.0],
    [3.0],
    [],
    [],
    [[1.0]],
    [[1.0]],
    [4.0],
    [0.0],
    [5.0],
  )
  assert_eq(br.status, @spec.OptStatus::Optimal)
  assert_true((br.objective - 8.0).abs() < 1.0e-4)
  // Dantzig-Wolfe: min cost s.t. sum_j a_j lam_j >= 4; init col (10, [1]), pricing yields (1, [1])
  let dw = @mip.solve_dantzig_wolfe([4.0], [(10.0, [1.0])], fn(pi) {
    if 1.0 - pi[0] < -1.0e-6 {
      Some((1.0, [1.0]))
    } else {
      None
    }
  })
  assert_eq(dw.status, @spec.OptStatus::Optimal)
  assert_true((dw.objective - 4.0).abs() < 1.0e-5)
}

///|
test "OP19 cp Circuit, Element, Table, LNS, and LCG bridge" {
  let tour = @cp.solve_circuit([[1, 2], [2], [0]])
  assert_eq(tour, Some([1, 2, 0]))
  assert_eq(@cp.solve_element([10, 20, 30], [0, 2], [30]), Some((2, 30)))
  assert_eq(@cp.solve_table([[1, 2], [3, 4]], [[2, 5], [2, 3]]), Some([2, 3]))
  let best = @cp.solve_lns(
    [3, 3],
    [[0, 1, 2, 3], [0, 1, 2, 3]],
    fn(a) { a[0] + a[1] >= 2 },
    fn(a) { a[0] + a[1] },
    max_iter=120,
    seed=11UL,
  )
  assert_true(best[0] + best[1] <= 3)
  assert_true(@cp.check_lcg_int_lin([0, 0], [3, 3], [([(0, 1), (1, 1)], 2)]))
  assert_false(@cp.check_lcg_int_lin([2, 2], [3, 3], [([(0, 1), (1, 1)], 2)]))
}

///|
test "OP20 global spatial B&B with McCormick envelopes closes gap" {
  // min -x * y s.t. x + y <= 4, x in [0, 4], y in [0, 4] => x=2, y=2, obj=-4
  let prob = @minlp.BilinearProblem::new(
    [0.0, 0.0],
    [{ var_i: 0, var_j: 1, coeff: -1.0, }],
    [0.0, 0.0],
    [4.0, 4.0],
    lin_constraints=[([(0, 1.0), (1, 1.0)], Le, 4.0)],
  )
  let res = @minlp.solve_global_minlp(prob, max_nodes=250, tol=0.05)
  assert_true(
    res.gap <= 0.15,
    msg="lb=\{res.lower_bound} ub=\{res.upper_bound} gap=\{res.gap} nodes=\{res.nodes}",
  )
  assert_true((res.upper_bound - -4.0).abs() < 0.15)
}

///|
test "OP21 two-stage stochastic L-shaped matches extensive form" {
  let prob : @stoch.TwoStageProblem = {
    c: [2.0],
    a: [],
    b: [],
    x_lb: [0.0],
    x_ub: [10.0],
    scenarios: [
      { prob: 0.5, q: [5.0], t_mat: [[1.0]], w_mat: [[1.0]], h: [4.0], },
      { prob: 0.5, q: [5.0], t_mat: [[1.0]], w_mat: [[1.0]], h: [8.0], },
    ],
  }
  let ef = @stoch.solve_extensive_form(prob)
  let ls = @stoch.solve_l_shaped(prob)
  assert_eq(ef.status, @spec.OptStatus::Optimal)
  assert_eq(ls.status, @spec.OptStatus::Optimal)
  assert_true((ef.objective - ls.objective).abs() < 1.0e-4)
}

///|
test "OP24 ConstrainedEI, exact 2D hypervolume qEHVI, and MOTPE" {
  let sp = @spec.SearchSpace::new().add_float("x", 0.0, 1.0)
  // Exact 2D hypervolume: {(1, 3), (2, 1)} with ref (4, 4)
  // Area = (4-1)*(4-3) + (4-2)*(3-1) = 3 + 4 = 7
  let hv = @bo.hypervolume_2d([(1.0, 3.0), (2.0, 1.0)], (4.0, 4.0))
  assert_true((hv - 7.0).abs() < 1.0e-9)
  let cei = @bo.ConstrainedEiOptimizer::new(sp, n_startup=4, n_candidates=16)
  let qeh = @bo.QehviOptimizer::new(
    sp,
    ref_pt=(5.0, 5.0),
    n_startup=4,
    n_candidates=16,
  )
  let mot = @bo.MotpeOptimizer::new(sp, n_startup=4, n_candidates=16)
  for i = 0; i < 8; i = i + 1 {
    let p1 = @spec.AskTellOptimizer::ask(cei)
    let x1 = p1.get("x").unwrap_or(0.5)
    @spec.AskTellOptimizer::tell(
      cei,
      @spec.Trial::complete(i, p1, [(x1 - 0.3) * (x1 - 0.3)], constraints=[
        x1 - 0.6,
      ]),
    )
    let p2 = @spec.AskTellOptimizer::ask(qeh)
    let x2 = p2.get("x").unwrap_or(0.5)
    @spec.AskTellOptimizer::tell(
      qeh,
      @spec.Trial::complete(i, p2, [x2, 1.0 - x2]),
    )
    let p3 = @spec.AskTellOptimizer::ask(mot)
    let x3 = p3.get("x").unwrap_or(0.5)
    @spec.AskTellOptimizer::tell(
      mot,
      @spec.Trial::complete(i, p3, [x3, 1.0 - x3]),
    )
  }
  assert_true(@spec.AskTellOptimizer::best_trial(cei) is Some(_))
  assert_true(@spec.AskTellOptimizer::best_trial(qeh) is Some(_))
  assert_true(@spec.AskTellOptimizer::best_trial(mot) is Some(_))
}

///|
test "OP25 full-covariance CMA-ES on rotated ellipsoid and NSGA-III" {
  let rot_ellip = fn(v : Array[Double]) -> Double {
    let u = 0.70710678 * (v[0] + v[1])
    let w = 0.70710678 * (v[0] - v[1])
    u * u + 25.0 * w * w
  }
  let cma = @evo.CmaEs::new([2.0, -1.5], sigma=0.8, seed=7UL)
  let res = cma.minimize(rot_ellip, max_gen=80, ipop_restarts=1)
  assert_true(res.objective < 1.0e-3)
  let refs = @evo.das_dennis_points(3, 3)
  assert_eq(refs.length(), 10)
  let n3 = @evo.solve_nsga3(
    fn(x) { [x[0], x[1], 1.0 - 0.5 * (x[0] + x[1])] },
    [0.0, 0.0],
    [1.0, 1.0],
    n_obj=3,
    divisions=3,
    pop_size=18,
    max_gen=15,
  )
  assert_true(!n3.pareto_f.is_empty())
}

///|
test "OP26 swarm and local search subpackages deterministic" {
  let sphere = fn(v : Array[Double]) -> Double {
    (v[0] - 1.0) * (v[0] - 1.0) + (v[1] + 0.5) * (v[1] + 0.5)
  }
  assert_true(
    @swarm.solve_pso(sphere, [-3.0, -3.0], [3.0, 3.0]).objective < 1.0e-3,
  )
  assert_true(
    @swarm.solve_abc(sphere, [-3.0, -3.0], [3.0, 3.0]).objective < 0.05,
  )
  assert_true(
    @swarm.solve_gwo(sphere, [-3.0, -3.0], [3.0, 3.0]).objective < 0.05,
  )
  let dist = [
    [0.0, 1.0, 4.0, 2.0],
    [1.0, 0.0, 2.0, 5.0],
    [4.0, 2.0, 0.0, 1.0],
    [2.0, 5.0, 1.0, 0.0],
  ]
  let (tcost, tour) = @swarm.solve_aco(dist, n_ants=12, max_iter=30)
  assert_eq(tour.length(), 4)
  assert_true(tcost <= 6.5)
  assert_true(
    @local.solve_simulated_annealing(sphere, [-3.0, -3.0], [3.0, 3.0]).objective <
    0.2,
  )
  assert_true(
    @local.solve_vns(sphere, [-3.0, -3.0], [3.0, 3.0]).objective < 0.05,
  )
  let (tf, _) = @local.solve_tabu(
    fn(s) { -(s[0] + s[1] + s[2]).to_double() },
    [0, 0, 0],
    fn(s) {
      Array::makei(3, fn(i) {
        let nxt = s.copy()
        nxt[i] = 1 - nxt[i]
        (i, nxt)
      })
    },
    max_iter=15,
  )
  assert_true(tf <= -2.9)
}

///|
test "OP27 dfo Powell, COBYLA, BOBYQA, and DIRECT" {
  let sphere = fn(v : Array[Double]) -> Double {
    (v[0] - 1.2) * (v[0] - 1.2) + (v[1] + 0.8) * (v[1] + 0.8)
  }
  assert_true(
    @dfo.solve_powell(sphere, [0.0, 0.0], step=2.0).objective < 1.0e-5,
  )
  assert_true(
    @dfo.solve_bobyqa(sphere, [0.0, 0.0], [-3.0, -3.0], [3.0, 3.0]).objective <
    1.0e-4,
  )
  let cob = @dfo.solve_cobyla(
    fn(v) { v[0] + v[1] },
    [fn(v) { 2.0 - v[0] - v[1] }, fn(v) { -v[0] }, fn(v) { -v[1] }],
    [2.0, 2.0],
  )
  assert_true(cob.objective >= 1.9 && cob.objective <= 2.2)
  let dr = @dfo.solve_direct(sphere, [-2.0, -2.0], [2.0, 2.0], max_evals=120)
  assert_true(dr.objective < 0.1)
}

///|
test "OP28 io MPS/QPS, gzip .mps.gz, CBF, SDPA, FlatZinc, sol, bas round-trip" {
  let m = @spec.OptModel::new(sense=Minimize)
  let x = m.add_var("x", 0.0, 10.0)
  let y = m.add_var("y", 0.0, 10.0)
  m.set_linear_obj([-3.0, -2.0])
  m.add_constraint("c1", [(x, 1.0), (y, 1.0)], Le, 4.0)
  m.add_constraint("c2", [(x, 2.0), (y, 1.0)], Le, 5.0)
  let mps = @io.write_mps(m)
  let m2 = @io.read_mps(mps)
  let r1 = @moonopt.solve(m)
  let r2 = @moonopt.solve(m2)
  assert_true((r1.objective - r2.objective).abs() < 1.0e-7)
  let gz = @io.write_mps_gz(m)
  let m3 = @io.read_mps_gz(gz[:])
  let r3 = @moonopt.solve(m3)
  assert_true((r1.objective - r3.objective).abs() < 1.0e-7)
  assert_true(@io.write_cbf(m).contains("OBJSENSE"))
  assert_true(@io.write_sdpa(1, [2], [1.0], [(0, 1, 1, 1, 1.0)]).contains("1"))
  assert_true(@io.write_flatzinc(m).contains("solve satisfy;"))
  let sol_txt = @io.write_sol(m, r1)
  let (sobj, smap) = @io.read_sol(sol_txt)
  assert_true((sobj - r1.objective).abs() < 1.0e-7)
  assert_true((smap.get("x").unwrap_or(-1.0) - 1.0).abs() < 1.0e-7)
  let bas_txt = @io.write_bas(["B", "B"], ["L", "L"])
  let (cs, rs) = @io.read_bas(bas_txt)
  assert_eq(cs, ["B", "B"])
  assert_eq(rs, ["L", "L"])
}

///|
test "OP29 tune FingerprintSelector and deterministic portfolio auto" {
  let m = @spec.OptModel::new(sense=Minimize)
  let x = m.add_var("x", 0.0, 10.0)
  let y = m.add_var("y", 0.0, 10.0)
  m.set_linear_obj([-3.0, -2.0])
  m.add_constraint("c1", [(x, 1.0), (y, 1.0)], Le, 4.0)
  m.add_constraint("c2", [(x, 2.0), (y, 1.0)], Le, 5.0)
  let fp = @detect.detect_structure(m)
  let plan = @tune.Selector::select(@tune.FingerprintSelector::default(), fp)
  assert_true(!plan.is_empty())
  let (r1, v1) = @auto.solve_portfolio(m, deterministic=true)
  let (r2, v2) = @auto.solve_portfolio(m, deterministic=true)
  assert_true(v1.valid && v2.valid)
  assert_eq(r1.objective, r2.objective)
  assert_eq(r1.x, r2.x)
}
