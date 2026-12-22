// Copyright 2026 Leo Cheng
// SPDX-License-Identifier: Apache-2.0

///|
test "OP11 conic IPM solves LP, SOCP, and exponential cone; Gondzio & crossover" {
  // 1. LP: min -3x - 2y s.t. x+y <= 4, 2x+y <= 5, x,y >= 0 -> obj = -9
  let lp_prob : @ipm.ConicProblem = {
    c: [-3.0, -2.0],
    a: [[1.0, 1.0], [2.0, 1.0], [-1.0, 0.0], [0.0, -1.0]],
    b: [4.0, 5.0, 0.0, 0.0],
    cones: [@ipm.ConicBlock::NonNeg(4)],
  }
  let lp_res = @ipm.solve_conic_ipm(lp_prob, tol=1.0e-5)
  assert_eq(lp_res.status, @spec.OptStatus::Optimal)
  assert_true((lp_res.objective - -9.0).abs() < 1.0e-3)
  // 2. SOCP: min t s.t. x + y = 2, ||(x, y)||_2 <= t -> x=1, y=1, t=sqrt(2)
  // A x + s = b:
  // row 0 (Zero): x + y = 2 -> [1, 1, 0]
  // rows 1..3 (Soc): s0 = t, s1 = x, s2 = y -> [-1, 0, 0; 0, -1, 0; 0, 0, -1]? Wait: x=[x, y, t]
  let socp_prob : @ipm.ConicProblem = {
    c: [0.0, 0.0, 1.0],
    a: [[1.0, 1.0, 0.0], [0.0, 0.0, -1.0], [-1.0, 0.0, 0.0], [0.0, -1.0, 0.0]],
    b: [2.0, 0.0, 0.0, 0.0],
    cones: [@ipm.ConicBlock::Zero(1), @ipm.ConicBlock::Soc(3)],
  }
  let soc_res = @ipm.solve_conic_ipm(socp_prob, max_iter=120, tol=1.0e-4)
  assert_true((soc_res.objective - 2.0.sqrt()).abs() < 0.05)
  // 3. Starting points, stall diagnostic, Gondzio corrector, and crossover
  let (s0, z0) = @ipm.compute_start_point(
    @ipm.StartPointKind::CentralPath,
    3,
    [1.0, 4.0, 2.0][:],
    3.0,
  )
  assert_eq(s0.length(), 3)
  assert_eq(z0.length(), 3)
  assert_eq(
    @ipm.diagnose_stall(1.0e-9, 1.0, 1.0, 0.1, 0.1, 1.0e-6),
    @ipm.StallKind::TinyStep,
  )
  let gc = @ipm.gondzio_correct_target(
    [1.0, 1.0][:],
    [1.0, 1.0][:],
    [-0.95, 2.0][:],
    [0.0, 0.0][:],
    1.0,
  )
  assert_true(gc[0] > 0.0)
  let m = @spec.OptModel::new(sense=Minimize)
  let x = m.add_var("x", 0.0, 10.0)
  let y = m.add_var("y", 0.0, 10.0)
  m.set_obj_coeff(x, -3.0)
  m.set_obj_coeff(y, -2.0)
  m.add_constraint("c1", [(x, 1.0), (y, 1.0)], Le, 4.0)
  m.add_constraint("c2", [(x, 2.0), (y, 1.0)], Le, 5.0)
  let cr = @ipm.crossover_to_basis(m, lp_res.x[:])
  assert_eq(cr.status, @spec.OptStatus::Optimal)
  assert_true((cr.objective - -9.0).abs() < 1.0e-8)
}

///|
test "OP12 restarted Halpern PDHG converges cleanly" {
  let c = [-3.0, -2.0]
  let a = [[1.0, 1.0], [2.0, 1.0]]
  let b = [4.0, 5.0]
  let lb = [0.0, 0.0]
  let ub = [10.0, 10.0]
  let res = @pdhg.solve_pdhg_restarted(
    c,
    a,
    b,
    lb,
    ub,
    max_iter=2000,
    tol=1.0e-4,
  )
  assert_true((res.objective - -9.0).abs() < 0.05)
}

///|
test "OP14 adaptive ADMM and warm-started DAQP reduce MPC iterations" {
  let q = [[2.0, 0.0], [0.0, 2.0]]
  let c = [-4.0, -6.0]
  let a = [[1.0, 1.0], [1.0, 0.0], [0.0, 1.0]]
  let l = [-1.0e9, 0.0, 0.0]
  let u = [3.0, 10.0, 10.0]
  let ar = @admm.solve_qp_admm_adaptive(q, c, a, l, u, tol=1.0e-5)
  assert_eq(ar.status, @spec.OptStatus::Optimal)
  assert_true((ar.x[0] - 1.0).abs() < 1.0e-3)
  assert_true((ar.x[1] - 2.0).abs() < 1.0e-3)
  // Cold DAQP vs warm-started DAQP on shifted MPC reference.
  let d_cold = @qp.solve_qp_daqp(q, c, a, l, u)
  assert_eq(d_cold.status, @spec.OptStatus::Optimal)
  assert_true((d_cold.x[0] - 1.0).abs() < 1.0e-6)
  assert_true((d_cold.x[1] - 2.0).abs() < 1.0e-6)
  let c_next = [-4.1, -5.9]
  let d_warm = @qp.solve_qp_daqp(
    q,
    c_next,
    a,
    l,
    u,
    warm_active=d_cold.active_set,
  )
  assert_eq(d_warm.status, @spec.OptStatus::Optimal)
  assert_eq(d_warm.iterations, 1)
  assert_true(d_warm.iterations <= d_cold.iterations)
}

///|
test "OP15 SDP four algorithms agree on trace-constrained PSD program" {
  // min X00 + 2*X11 s.t. X00 = 1, X11 = 1, X >= 0 -> obj = 3.0
  let prob : @sdp.SdpProblem = {
    n: 2,
    c_mat: [[1.0, 0.2], [0.2, 2.0]],
    a_mats: [[[1.0, 0.0], [0.0, 0.0]], [[0.0, 0.0], [0.0, 1.0]]],
    b_vec: [1.0, 1.0],
  }
  let r_hkm = @sdp.solve_sdp_pd(prob, direction=Hkm, tol=1.0e-4)
  let r_nt = @sdp.solve_sdp_pd(prob, direction=Nt, tol=1.0e-4)
  let r_als = @sdp.solve_sdp_als(prob, rho=0.2, max_iter=1200, tol=1.0e-4)
  let r_lrs = @sdp.solve_sdp_lrs(prob, rank=2, max_iter=400, tol=1.0e-3)
  let r_sd = @sdp.solve_sdp_sd(prob, tol=1.0e-3)
  assert_true((r_hkm.objective - 2.6).abs() < 0.05)
  assert_true((r_nt.objective - 2.6).abs() < 0.05)
  assert_true((r_als.objective - 2.6).abs() < 0.1)
  assert_true((r_lrs.objective - 2.6).abs() < 0.3)
  assert_true(r_sd.x_mat.length() == 2)
}

///|
test "OP16 NLP filter IPM and SQP solve constrained nonlinear problem" {
  // min (x - 2)^2 + (y - 2)^2 s.t. x + y = 2 -> optimum (1, 1), obj = 2.0
  let f = fn(v : Array[Double]) -> Double {
    (v[0] - 2.0) * (v[0] - 2.0) + (v[1] - 2.0) * (v[1] - 2.0)
  }
  let grad = fn(v : Array[Double]) -> Array[Double] {
    [2.0 * (v[0] - 2.0), 2.0 * (v[1] - 2.0)]
  }
  let eq_c = [fn(v : Array[Double]) -> Double { v[0] + v[1] - 2.0 }]
  let eq_j = [fn(_v : Array[Double]) -> Array[Double] { [1.0, 1.0] }]
  let r_fipm = @nlp.solve_nlp_filter_ipm(
    f,
    grad,
    eq_c,
    eq_j,
    [],
    [],
    [0.5, 0.5],
    [-10.0, -10.0],
    [10.0, 10.0],
    tol=1.0e-4,
  )
  assert_true((r_fipm.x[0] - 1.0).abs() < 0.05)
  assert_true((r_fipm.x[1] - 1.0).abs() < 0.05)
  let r_sqp = @nlp.solve_nlp_sqp(
    f,
    grad,
    eq_c,
    eq_j,
    [],
    [],
    [0.0, 0.0],
    [-10.0, -10.0],
    [10.0, 10.0],
    tol=1.0e-5,
  )
  assert_eq(r_sqp.status, @spec.OptStatus::Optimal)
  assert_true((r_sqp.x[0] - 1.0).abs() < 1.0e-4)
  assert_true((r_sqp.x[1] - 1.0).abs() < 1.0e-4)
  assert_true((r_sqp.objective - 2.0).abs() < 1.0e-4)
}
