///|
fn docs_near(a : Double, b : Double, tol : Double) -> Bool {
  let d = if a < b { b - a } else { a - b }
  d <= tol
}

///|
test "docs guide detect profile for lp and mip" {
  let lp = @spec.OptModel::new(sense=@spec.Sense::Minimize)
  let x = lp.add_var("x", 0.0, 10.0)
  let y = lp.add_var("y", 0.0, 10.0)
  lp.set_linear_obj([-3.0, -2.0])
  lp.add_constraint("c1", [(x, 1.0), (y, 1.0)], @spec.RelOp::Le, 4.0)
  lp.add_constraint("c2", [(x, 2.0), (y, 1.0)], @spec.RelOp::Le, 5.0)
  let prof = @detect.detect_problem(lp)
  assert_eq(prof.problem_class, @detect.ProblemClass::LP)
  assert_eq(prof.num_vars, 2)
  assert_eq(prof.num_constraints, 2)
  assert_eq(prof.nnz, 4)
  assert_false(prof.has_quad)

  let mip = @spec.OptModel::new(sense=@spec.Sense::Minimize)
  let ix = mip.add_var("x", 0.0, 2.0, kind=@spec.VarKind::Integer)
  let iy = mip.add_var("y", 0.0, 2.0, kind=@spec.VarKind::Binary)
  mip.set_linear_obj([-1.0, -2.0])
  mip.add_constraint("cap", [(ix, 2.0), (iy, 2.0)], @spec.RelOp::Le, 5.0)
  let mprof = @detect.detect_problem(mip)
  assert_eq(mprof.problem_class, @detect.ProblemClass::MILP)
  assert_eq(mprof.num_int, 1)
  assert_eq(mprof.num_bin, 1)
}

///|
test "docs guide verify measures row and bound violations" {
  let m = @spec.OptModel::new(sense=@spec.Sense::Minimize)
  let x = m.add_var("x", 0.0, 2.0)
  let y = m.add_var("y", 0.0, 2.0)
  m.set_linear_obj([1.0, 1.0])
  m.add_constraint("cap", [(x, 1.0), (y, 1.0)], @spec.RelOp::Le, 3.0)
  let bad = @moonopt.verify(m, [3.0, 1.0], tol=1.0e-7)
  assert_false(bad.valid)
  assert_false(bad.primal_feasible)
  assert_true(docs_near(bad.max_bound_viol, 1.0, 1.0e-9))
  assert_true(docs_near(bad.max_row_viol, 1.0, 1.0e-9))
  assert_eq(bad.integrality_viol, 0.0)
  let good = @moonopt.verify(m, [1.0, 2.0], tol=1.0e-7)
  assert_true(good.valid)
}

///|
test "docs guide quadratic objective term evaluates" {
  let m = @spec.OptModel::new(sense=@spec.Sense::Minimize)
  let x = m.add_var("x", 0.0, 5.0)
  let y = m.add_var("y", 0.0, 5.0)
  m.set_linear_obj([-3.0, -2.0])
  m.add_quad_obj(0, 1, 2.0)
  let _ = x
  let _ = y
  assert_true(docs_near(m.eval_obj([1.0, 2.0]), -5.0, 1.0e-12))
  let prof = @detect.detect_problem(m)
  assert_true(prof.has_quad)
  assert_eq(prof.problem_class, @detect.ProblemClass::QP)
}
