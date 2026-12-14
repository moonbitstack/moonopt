///|
fn main {
  // 1. LP
  let lp = @spec.OptModel::new(sense=@spec.Sense::Minimize)
  let x = lp.add_var("x", 0.0, 1.0e30)
  let y = lp.add_var("y", 0.0, 1.0e30)
  lp.set_linear_obj([-3.0, -2.0])
  lp.add_constraint("c1", [(x, 1.0), (y, 1.0)], @spec.RelOp::Le, 4.0)
  lp.add_constraint("c2", [(x, 2.0), (y, 1.0)], @spec.RelOp::Le, 5.0)
  let lp_res = @moonopt.solve(lp)
  println("LP obj=" + lp_res.objective.to_string())

  // 2. MILP
  let mip = @spec.OptModel::new(sense=@spec.Sense::Minimize)
  let ix = mip.add_var("x", 0.0, 2.0, kind=@spec.VarKind::Integer)
  let iy = mip.add_var("y", 0.0, 2.0, kind=@spec.VarKind::Integer)
  mip.set_linear_obj([-1.0, -2.0])
  mip.add_constraint("cap", [(ix, 2.0), (iy, 2.0)], @spec.RelOp::Le, 5.0)
  let mip_res = @moonopt.solve(mip)
  println("MILP obj=" + mip_res.objective.to_string())

  // 3. NLP (Rosenbrock)
  let nlp_res = @nlp.solve_bfgs(
    fn(v) {
      let a = 1.0 - v[0]
      let b = v[1] - v[0] * v[0]
      a * a + 100.0 * b * b
    },
    fn(v) {
      let b = v[1] - v[0] * v[0]
      [-2.0 * (1.0 - v[0]) - 400.0 * v[0] * b, 200.0 * b]
    },
    [-1.2, 1.0],
  )
  println("NLP obj=" + nlp_res.objective.to_string())
}
