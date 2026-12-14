///|
fn approx_eq(a : Double, b : Double, tol : Double) -> Bool {
  let d = if a < b { b - a } else { a - b }
  d <= tol
}

///|
test "lp simplex matches scipy highs reference" {
  // min -3x - 2y s.t. x + y <= 4, 2x + y <= 5, x,y >= 0
  // SciPy HiGHS reference: obj = -9.0, x = [1.0, 3.0]
  let m = @spec.OptModel::new(sense=@spec.Sense::Minimize)
  let x = m.add_var("x", 0.0, 1.0e30)
  let y = m.add_var("y", 0.0, 1.0e30)
  m.set_linear_obj([-3.0, -2.0])
  m.add_constraint("c1", [(x, 1.0), (y, 1.0)], @spec.RelOp::Le, 4.0)
  m.add_constraint("c2", [(x, 2.0), (y, 1.0)], @spec.RelOp::Le, 5.0)

  let res = @moonopt.solve(m)
  assert_eq(res.status, @spec.OptStatus::Optimal)
  assert_true(approx_eq(res.objective, -9.0, 1.0e-7))
  assert_true(approx_eq(res.x[0], 1.0, 1.0e-7))
  assert_true(approx_eq(res.x[1], 3.0, 1.0e-7))
  assert_true(@moonopt.verify(m, res.x).valid)

  // Verify KKT optimality (dual y* = [1.0, 1.0])
  let kkt = @kkt.check_lp_kkt(
    [-3.0, -2.0],
    [[1.0, 1.0], [2.0, 1.0]],
    [4.0, 5.0],
    res.x,
    [1.0, 1.0],
  )
  assert_true(kkt.valid)
}

///|
test "lp two-phase handles equality and >= constraints" {
  // min x + 2y s.t. x + y >= 3, x + 2y == 4, x,y >= 0
  // x + 2y = 4 => x = 4 - 2y >= 0 => y <= 2
  // x + y = 4 - y >= 3 => y <= 1. Min x + 2y = 4 at y=0..1, x=4..2 -> obj=4.
  let m = @spec.OptModel::new(sense=@spec.Sense::Minimize)
  let x = m.add_var("x", 0.0, 1.0e30)
  let y = m.add_var("y", 0.0, 1.0e30)
  m.set_linear_obj([1.0, 2.0])
  m.add_constraint("ge", [(x, 1.0), (y, 1.0)], @spec.RelOp::Ge, 3.0)
  m.add_constraint("eq", [(x, 1.0), (y, 2.0)], @spec.RelOp::Eq, 4.0)

  let res = @moonopt.solve(m)
  assert_eq(res.status, @spec.OptStatus::Optimal)
  assert_true(approx_eq(res.objective, 4.0, 1.0e-7))
  assert_true(@moonopt.verify(m, res.x).valid)
}

///|
test "mip branch-and-bound matches scipy milp reference" {
  // min -x - 2y s.t. 2x + 2y <= 5, 0 <= x,y <= 2, x,y in Z
  // LP relaxation: x=0.5, y=2, obj=-4.5
  // SciPy MILP reference: obj=-4.0, x=[0.0, 2.0]
  let m = @spec.OptModel::new(sense=@spec.Sense::Minimize)
  let x = m.add_var("x", 0.0, 2.0, kind=@spec.VarKind::Integer)
  let y = m.add_var("y", 0.0, 2.0, kind=@spec.VarKind::Integer)
  m.set_linear_obj([-1.0, -2.0])
  m.add_constraint("cap", [(x, 2.0), (y, 2.0)], @spec.RelOp::Le, 5.0)

  let res = @moonopt.solve(m)
  assert_eq(res.status, @spec.OptStatus::Optimal)
  assert_true(approx_eq(res.objective, -4.0, 1.0e-7))
  assert_true(approx_eq(res.x[0], 0.0, 1.0e-7))
  assert_true(approx_eq(res.x[1], 2.0, 1.0e-7))
  assert_true(@moonopt.verify(m, res.x).valid)
}

///|
test "verify rejects non-integer candidate for mip" {
  let m = @spec.OptModel::new(sense=@spec.Sense::Minimize)
  let x = m.add_var("x", 0.0, 2.0, kind=@spec.VarKind::Integer)
  let y = m.add_var("y", 0.0, 2.0, kind=@spec.VarKind::Integer)
  m.add_constraint("cap", [(x, 2.0), (y, 2.0)], @spec.RelOp::Le, 5.0)
  let rep = @moonopt.verify(m, [0.5, 2.0])
  assert_false(rep.valid)
  assert_true(rep.integrality_viol > 0.4)
}

///|
test "pdhg first-order lp converges near optimum" {
  // min -3x - 2y s.t. x + y <= 4, 2x + y <= 5, 0 <= x,y <= 10
  let res = @pdhg.solve_pdhg(
    [-3.0, -2.0],
    [[1.0, 1.0], [2.0, 1.0]],
    [4.0, 5.0],
    [0.0, 0.0],
    [10.0, 10.0],
    max_iter=8000,
    tol=1.0e-5,
  )
  assert_eq(res.status, @spec.OptStatus::Optimal)
  assert_true(approx_eq(res.objective, -9.0, 0.1))
}

///|
test "nlp bfgs and symbolic moonsym autodiff solve rosenbrock" {
  // Direct BFGS
  let f = fn(v : Array[Double]) -> Double {
    let x = v[0]
    let y = v[1]
    (1.0 - x) * (1.0 - x) + 100.0 * (y - x * x) * (y - x * x)
  }
  let g = fn(v : Array[Double]) -> Array[Double] {
    let x = v[0]
    let y = v[1]
    [-2.0 * (1.0 - x) - 400.0 * x * (y - x * x), 200.0 * (y - x * x)]
  }
  let res = @nlp.solve_bfgs(f, g, [-1.2, 1.0])
  assert_eq(res.status, @spec.OptStatus::Optimal)
  assert_true(res.objective < 1.0e-8)
  assert_true(approx_eq(res.x[0], 1.0, 1.0e-4))
  assert_true(approx_eq(res.x[1], 1.0, 1.0e-4))

  // Symbolic moonsym autodiff: f(x, y) = (x - 2)^2 + (y + 3)^2
  let arena = @expr.SymArena::new()
  let x = arena.sym("x")
  let y = arena.sym("y")
  let dx = arena.sub(x, arena.int(2L))
  let dy = arena.add(y, arena.int(3L))
  let obj = arena.add(arena.mul(dx, dx), arena.mul(dy, dy))
  let sym_res = @nlp.solve_symbolic_nlp(arena, obj, ["x", "y"], [0.0, 0.0])
  assert_eq(sym_res.status, @spec.OptStatus::Optimal)
  assert_true(sym_res.objective < 1.0e-8)
  assert_true(approx_eq(sym_res.x[0], 2.0, 1.0e-4))
  assert_true(approx_eq(sym_res.x[1], -3.0, 1.0e-4))
}

///|
test "cp smt solves integer linear feasibility" {
  let sat = @cp.check_int_lin_sat([("x", 0, 5), ("y", 0, 5)], [
    ([("x", 1), ("y", 1)], @spec.RelOp::Eq, 7),
    ([("x", 1)], @spec.RelOp::Ge, 3),
  ])
  assert_eq(sat, Ok(true))
  let unsat = @cp.check_int_lin_sat([("x", 0, 2), ("y", 0, 2)], [
    ([("x", 1), ("y", 1)], @spec.RelOp::Ge, 5),
  ])
  assert_eq(unsat, Ok(false))
}

///|
test "bo pso minimises sphere function" {
  let sphere = fn(v : Array[Double]) -> Double {
    (v[0] - 1.5) * (v[0] - 1.5) + (v[1] + 0.5) * (v[1] + 0.5)
  }
  let res = @bo.solve_pso(sphere, [-5.0, -5.0], [5.0, 5.0])
  assert_eq(res.status, @spec.OptStatus::Optimal)
  assert_true(res.objective < 1.0e-4)
}
