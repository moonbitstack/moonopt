// Copyright 2026 Leo Cheng
// SPDX-License-Identifier: Apache-2.0

///|
test "OP01 Termination, WorkBudget, Goals, and Param contracts" {
  assert_eq(
    @spec.Termination::from_status(@spec.OptStatus::Optimal).to_status(),
    @spec.OptStatus::Optimal,
  )
  assert_eq(
    @spec.Termination::AlmostOptimal.to_status(),
    @spec.OptStatus::Optimal,
  )
  assert_eq(
    @spec.Termination::InfeasibleOrUnbounded.to_status(),
    @spec.OptStatus::Infeasible,
  )
  let wb = @spec.WorkBudget::default()
  assert_false(wb.exhausted(10, 10, 100.0))
  assert_true(wb.exhausted(3000, 0, 0.0))
  let goals = @spec.Goals::new()
  goals.add(1, 1.0, [1.0, 0.0])
  goals.add(5, 2.0, [0.0, 1.0])
  assert_eq(goals.goals[0].priority, 5)
  let ev = @spec.Events::none()
  assert_true((ev.on_iter)(1, 0.0, 0.0))
}

///|
test "OP03 & OP05 DSL parser, bridge shortest path, DGP, DQCP, GDP, robust, chordal" {
  let dsl =
    #|var x 0 10
    #|var y 0 10
    #|minimize -3*x - 2*y
    #|st c1: x + y <= 4
    #|st c2: 2*x + y <= 5
  let m = @form.parse_opt_dsl(dsl)
  let r = @moonopt.solve(m)
  assert_eq(r.status, @spec.OptStatus::Optimal)
  assert_true((r.objective - -9.0).abs() < 1.0e-7)
  let code = @form.emit_opt_model_code(dsl)
  assert_true(code.contains("OptModel::new"))
  let g = @form.BridgeGraph::default_moi_graph()
  let path = g
    .shortest_path(@form.AtomKind::LinearGe, [@form.AtomKind::NonNeg])
    .unwrap()
  assert_eq(path.length(), 2)
  let stack = @form.BridgeStack::new()
  stack.push(0, 1, scale=2.0)
  assert_eq(stack.map_duals(1, [0.0, 3.0][:]), [6.0])
  let dgp = @form.DgpExpr::Posynomial([
    @form.DgpExpr::Monomial(2.0, [("x", 1.0)]),
    @form.DgpExpr::Monomial(3.0, [("y", -1.0)]),
  ])
  assert_true(dgp.is_dgp())
  let env : Map[String, Double] = Map([("x", 0.0), ("y", 0.0)])
  assert_true((dgp.lower_log_exp(env) - @math.ln(5.0)).abs() < 1.0e-12)
  let dq = @form.solve_dqcp_bisection(
    fn(t) { t >= 0.375 },
    0.0,
    1.0,
    tol=1.0e-9,
  )
  assert_true((dq - 0.375).abs() < 1.0e-7)
  // Chordal decomposition of a 4-node path graph has max clique size 2.
  let ct = @form.chordal_decompose(4, [(0, 1), (1, 2), (2, 3)])
  assert_eq(ct.max_clique_size, 2)
  assert_eq(ct.cliques.length(), 3)
  assert_eq(ct.edges.length(), 2)
  // GDP big-M encoding
  let gm = @spec.OptModel::new()
  let x = gm.add_var("x", 0.0, 10.0)
  gm.set_obj_coeff(x, 1.0)
  let disj : @form.Disjunction = {
    name: "d",
    disjuncts: [
      { name: "a", constraints: [([(x, -1.0)], -2.0)], },
      { name: "b", constraints: [([(x, -1.0)], -5.0)], },
    ],
  }
  let bins = @form.encode_gdp_bigm(gm, disj, big_m=100.0)
  assert_eq(bins.length(), 2)
  let gr = @mip.solve_mip(gm)
  assert_eq(gr.status, @spec.OptStatus::Optimal)
  assert_true((gr.objective - 2.0).abs() < 1.0e-6)
}

///|
test "OP06 presolve_full/postsolve_full and detect_structure" {
  let m = @spec.OptModel::new(sense=Minimize)
  let x = m.add_var("x", 0.0, 10.0)
  let y = m.add_var("y", 2.0, 2.0) // fixed
  let z = m.add_var("z", 0.0, 10.0)
  m.set_obj_coeff(x, 1.0)
  m.set_obj_coeff(y, 5.0)
  m.set_obj_coeff(z, 2.0)
  m.add_constraint("s1", [(x, 1.0)], Ge, 3.0) // singleton row tightens x >= 3
  m.add_constraint("c1", [(x, 1.0), (y, 1.0), (z, 1.0)], Ge, 7.0)
  let (pr, st) = @presolve.presolve_full(m)
  let rres = @simplex.solve_lp(pr.reduced_model)
  assert_eq(rres.status, @spec.OptStatus::Optimal)
  let full_x = @presolve.postsolve_full(pr, st, rres.x[:])
  let rep = @verify.verify_solution(m, full_x, tol=1.0e-9)
  assert_true(rep.valid)
  assert_true(
    (full_x[0] - 5.0).abs() < 1.0e-8 || (full_x[0] - 3.0).abs() < 1.0e-8,
  )
  // Network flow detection
  let net = @spec.OptModel::new()
  let e0 = net.add_var("e0", 0.0, 5.0)
  let e1 = net.add_var("e1", 0.0, 5.0)
  net.add_constraint("n0", [(e0, 1.0)], Eq, 2.0)
  net.add_constraint("n1", [(e0, -1.0), (e1, 1.0)], Eq, 0.0)
  net.add_constraint("n2", [(e1, -1.0)], Eq, -2.0)
  let fp = @detect.detect_structure(net)
  assert_true(fp.is_network_flow)
}

///|
test "OP07 verify_and_escalate intercepts corrupted candidate and solves exactly" {
  let m = @spec.OptModel::new(sense=Minimize)
  let x = m.add_var("x", 0.0, 10.0)
  let y = m.add_var("y", 0.0, 10.0)
  m.set_obj_coeff(x, -3.0)
  m.set_obj_coeff(y, -2.0)
  m.add_constraint("c1", [(x, 1.0), (y, 1.0)], Le, 4.0)
  m.add_constraint("c2", [(x, 2.0), (y, 1.0)], Le, 5.0)
  let esc = @verify.verify_and_escalate(m, [99.0, 99.0], tol=1.0e-8)
  assert_true(esc.escalated)
  assert_eq(esc.focus, @spec.NumericFocus::Exact)
  assert_true(esc.report.valid)
  assert_true((esc.x[0] - 1.0).abs() < 1.0e-9)
  assert_true((esc.x[1] - 3.0).abs() < 1.0e-9)
}

///|
test "OP08 cone Moreau decomposition, barrier derivatives, and NT scaling" {
  // Exponential cone Moreau decomposition: p in K_exp, d = p - v in K_exp*, and <p, d> == 0
  let ec = @cone.ExpCone::new()
  let v_exp = [0.5, 0.2, 0.1]
  let p_exp = @cone.Cone::project(ec, v_exp[:])
  let d_exp = [p_exp[0] - v_exp[0], p_exp[1] - v_exp[1], p_exp[2] - v_exp[2]]
  assert_true(@cone.moreau_check(p_exp, d_exp, v_exp[:]) < 1.0e-12)
  assert_true(@cone.Cone::in_cone(ec, p_exp[:], tol=1.0e-8))
  let ortho_exp = p_exp[0] * d_exp[0] +
    p_exp[1] * d_exp[1] +
    p_exp[2] * d_exp[2]
  assert_true(ortho_exp.abs() < 1.0e-8)
  // Power cone exact projection + orthogonality check
  let pc = @cone.PowerCone::new(0.4)
  let v_pow = [0.5, 0.5, 2.0]
  let p_pow = @cone.Cone::project(pc, v_pow[:])
  assert_true(@cone.Cone::in_cone(pc, p_pow[:], tol=1.0e-8))
  let d_pow = [p_pow[0] - v_pow[0], p_pow[1] - v_pow[1], p_pow[2] - v_pow[2]]
  let ortho_pow = p_pow[0] * d_pow[0] +
    p_pow[1] * d_pow[1] +
    p_pow[2] * d_pow[2]
  assert_true(ortho_pow.abs() < 1.0e-8)
  // ExpCone barrier gradient vs central finite differences
  let s = [0.1, 1.0, 2.5]
  let ds = [0.2, -0.1, 0.3]
  let be = @cone.exp_barrier_eval(s[:], ds[:])
  let eps = 1.0e-6
  for i = 0; i < 3; i = i + 1 {
    let sp = s.copy()
    let sm = s.copy()
    sp[i] += eps
    sm[i] -= eps
    let fd = (
        @cone.exp_barrier_eval(sp[:], ds[:]).value -
        @cone.exp_barrier_eval(sm[:], ds[:]).value
      ) /
      (2.0 * eps)
    assert_true((be.grad[i] - fd).abs() < 1.0e-6)
  }
  // PowerCone barrier gradient vs central finite differences
  let ps = [1.2, 1.5, 0.4]
  let pb = @cone.power_barrier_eval(0.4, ps[:], ds[:])
  for i = 0; i < 3; i = i + 1 {
    let sp = ps.copy()
    let sm = ps.copy()
    sp[i] += eps
    sm[i] -= eps
    let fd = (
        @cone.power_barrier_eval(0.4, sp[:], ds[:]).value -
        @cone.power_barrier_eval(0.4, sm[:], ds[:]).value
      ) /
      (2.0 * eps)
    assert_true((pb.grad[i] - fd).abs() < 1.0e-6)
  }
  // SOC Nesterov-Todd scaling: W(w)^2 z == s
  let s_soc = [2.0, 1.0, 0.3]
  let z_soc = [2.5, -0.4, 0.2]
  let w = @cone.nt_scaling_soc(s_soc[:], z_soc[:])
  let mapped = @cone.nt_apply_soc_sq(w[:], z_soc[:])
  for i = 0; i < 3; i = i + 1 {
    assert_true((mapped[i] - s_soc[i]).abs() < 1.0e-10)
  }
}

///|
test "OP09 SparseKktSolver reuses symbolic analysis across 30 refactors" {
  let n = 32
  let coo = @sparse.Coo::new(n, n)
  for i = 0; i < n; i = i + 1 {
    coo.push(i, i, 4.0)
    if i + 1 < n {
      coo.push(i, i + 1, -1.0)
      coo.push(i + 1, i, -1.0)
    }
  }
  let csr = coo.to_csr()
  let solver = @kkt.SparseKktSolver::analyze(csr, kind=Spd, dense_crossover=4)
  let rhs = Array::make(n, 1.0)
  for step = 1; step < 30; step = step + 1 {
    let coo2 = @sparse.Coo::new(n, n)
    let diag = 4.0 + step.to_double() * 0.1
    for i = 0; i < n; i = i + 1 {
      coo2.push(i, i, diag)
      if i + 1 < n {
        coo2.push(i, i + 1, -1.0)
        coo2.push(i + 1, i, -1.0)
      }
    }
    solver.refactor(coo2.to_csr())
  }
  let (sym_cnt, fac_cnt) = solver.counts()
  assert_eq(sym_cnt, 1)
  assert_eq(fac_cnt, 30)
  let x = solver.solve_refined(
    {
      let c = @sparse.Coo::new(n, n)
      let diag = 4.0 + 29.0 * 0.1
      for i = 0; i < n; i = i + 1 {
        c.push(i, i, diag)
        if i + 1 < n {
          c.push(i, i + 1, -1.0)
          c.push(i + 1, i, -1.0)
        }
      }
      c.to_csr()
    },
    rhs[:],
    tol=1.0e-12,
  )
  assert_eq(x.length(), n)
}

///|
test "OP10 pricing, Forrest-Tomlin, min-cost flow, ranging, and exact rational simplex" {
  let m = @spec.OptModel::new(sense=Minimize)
  let x = m.add_var("x", 0.0, 10.0)
  let y = m.add_var("y", 0.0, 10.0)
  m.set_obj_coeff(x, -3.0)
  m.set_obj_coeff(y, -2.0)
  m.add_constraint("c1", [(x, 1.0), (y, 1.0)], Le, 4.0)
  m.add_constraint("c2", [(x, 2.0), (y, 1.0)], Le, 5.0)
  let r_dev = @simplex.solve_lp_pricing(m, pricing=Devex)
  let r_se = @simplex.solve_lp_pricing(m, pricing=SteepestEdge)
  assert_true((r_dev.objective - -9.0).abs() < 1.0e-8)
  assert_true((r_se.objective - -9.0).abs() < 1.0e-8)
  let ft = @simplex.ForrestTomlinBasis::new(2)
  ft.update(0, [2.0, 1.0][:])
  let fx = ft.ftran([4.0, 3.0][:])
  assert_true((fx[0] - 2.0).abs() < 1.0e-12)
  assert_true((fx[1] - 1.0).abs() < 1.0e-12)
  let ranges = @simplex.lp_ranging(m)
  assert_eq(ranges.length(), 2)
  // Minimum-cost flow: 0 -> 1 -> 2 (cost 3) vs 0 -> 2 (cost 10)
  let net : @simplex.NetworkProblem = {
    num_nodes: 3,
    supply: [4.0, 0.0, -4.0],
    arcs: [
      { from: 0, to: 1, cap: 3.0, cost: 1.0, },
      { from: 1, to: 2, cap: 3.0, cost: 2.0, },
      { from: 0, to: 2, cap: 4.0, cost: 10.0, },
    ],
  }
  let nr = @simplex.solve_min_cost_flow(net)
  assert_eq(nr.status, @spec.OptStatus::Optimal)
  assert_true((nr.cost - 19.0).abs() < 1.0e-9)
  // Exact rational simplex
  let er = @simplex.solve_lp_exact(m)
  assert_eq(er.status, @spec.OptStatus::Optimal)
  assert_eq(er.objective.to_string(), "-9")
  assert_eq(er.x[0].to_string(), "1")
  assert_eq(er.x[1].to_string(), "3")
}
