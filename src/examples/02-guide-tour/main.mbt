///|
fn st(s : @spec.OptStatus) -> String {
  match s {
    @spec.OptStatus::Optimal => "Optimal"
    @spec.OptStatus::Infeasible => "Infeasible"
    @spec.OptStatus::Unbounded => "Unbounded"
    @spec.OptStatus::MaxIter => "MaxIter"
    @spec.OptStatus::TimeLimit => "TimeLimit"
    @spec.OptStatus::Numerical => "Numerical"
  }
}

///|
fn arr(xs : Array[Double]) -> String {
  let mut out = "["
  for i = 0; i < xs.length(); i = i + 1 {
    if i > 0 {
      out += ", "
    }
    out += xs[i].to_string()
  }
  out + "]"
}

///|
fn okstr(r : Result[Bool, String]) -> String {
  match r {
    Ok(b) => "Ok(" + b.to_string() + ")"
    Err(e) => "Err(" + e + ")"
  }
}

///|
fn class_s(c : @detect.ProblemClass) -> String {
  match c {
    @detect.ProblemClass::LP => "LP"
    @detect.ProblemClass::MILP => "MILP"
    @detect.ProblemClass::QP => "QP"
    @detect.ProblemClass::MIQP => "MIQP"
  }
}

///|
fn main {
  // 01 first LP
  let m = @spec.OptModel::new(sense=@spec.Sense::Minimize)
  let x = m.add_var("x", 0.0, 1.0e30)
  let y = m.add_var("y", 0.0, 1.0e30)
  m.set_linear_obj([-3.0, -2.0])
  m.add_constraint("c1", [(x, 1.0), (y, 1.0)], @spec.RelOp::Le, 4.0)
  m.add_constraint("c2", [(x, 2.0), (y, 1.0)], @spec.RelOp::Le, 5.0)
  let res = @moonopt.solve(m)
  let rep = @moonopt.verify(m, res.x)
  println("01 LP: status=" + st(res.status))
  println(
    "01 obj=" +
    res.objective.to_string() +
    " x=" +
    arr(res.x) +
    " iters=" +
    res.iterations.to_string(),
  )
  println(
    "01 verify: valid=" +
    rep.valid.to_string() +
    " bound=" +
    rep.max_bound_viol.to_string() +
    " row=" +
    rep.max_row_viol.to_string() +
    " int=" +
    rep.integrality_viol.to_string(),
  )

  // 02 detect
  let prof = @detect.detect_problem(m)
  println(
    "02 detect: class=" +
    class_s(prof.problem_class) +
    " vars=" +
    prof.num_vars.to_string() +
    " int=" +
    prof.num_int.to_string() +
    " cons=" +
    prof.num_constraints.to_string() +
    " nnz=" +
    prof.nnz.to_string() +
    " quad=" +
    prof.has_quad.to_string(),
  )

  // 03 kkt
  let kkt = @kkt.check_lp_kkt(
    [-3.0, -2.0],
    [[1.0, 1.0], [2.0, 1.0]],
    [4.0, 5.0],
    res.x,
    [1.0, 1.0],
    tol=1.0e-7,
  )
  println(
    "03 kkt: valid=" +
    kkt.valid.to_string() +
    " primal=" +
    kkt.primal_res.to_string() +
    " dual=" +
    kkt.dual_res.to_string() +
    " comp=" +
    kkt.comp_slack.to_string(),
  )

  // 04 MIP
  let mi = @spec.OptModel::new(sense=@spec.Sense::Minimize)
  let ix = mi.add_var("x", 0.0, 2.0, kind=@spec.VarKind::Integer)
  let iy = mi.add_var("y", 0.0, 2.0, kind=@spec.VarKind::Integer)
  mi.set_linear_obj([-1.0, -2.0])
  mi.add_constraint("cap", [(ix, 2.0), (iy, 2.0)], @spec.RelOp::Le, 5.0)
  let mres = @mip.solve_mip(mi)
  println(
    "04 MIP: status=" +
    st(mres.status) +
    " obj=" +
    mres.objective.to_string() +
    " x=" +
    arr(mres.x) +
    " nodes=" +
    mres.nodes.to_string() +
    " iters=" +
    mres.iterations.to_string(),
  )

  // 05 PDHG
  let pres = @pdhg.solve_pdhg(
    [-3.0, -2.0],
    [[1.0, 1.0], [2.0, 1.0]],
    [4.0, 5.0],
    [0.0, 0.0],
    [10.0, 10.0],
    max_iter=8000,
    tol=1.0e-5,
  )
  println(
    "05 PDHG: status=" +
    st(pres.status) +
    " obj=" +
    pres.objective.to_string() +
    " x=" +
    arr(pres.x) +
    " iters=" +
    pres.iterations.to_string(),
  )

  // 06 NLP BFGS
  let f = fn(v : Array[Double]) -> Double {
    let a = 1.0 - v[0]
    let b = v[1] - v[0] * v[0]
    a * a + 100.0 * b * b
  }
  let g = fn(v : Array[Double]) -> Array[Double] {
    let b = v[1] - v[0] * v[0]
    [-2.0 * (1.0 - v[0]) - 400.0 * v[0] * b, 200.0 * b]
  }
  let nres = @nlp.solve_bfgs(f, g, [-1.2, 1.0])
  println(
    "06 BFGS: status=" +
    st(nres.status) +
    " obj=" +
    nres.objective.to_string() +
    " x=" +
    arr(nres.x) +
    " iters=" +
    nres.iterations.to_string(),
  )

  // 07 symbolic
  let arena = @expr.SymArena::new()
  let sx = arena.sym("x")
  let sy = arena.sym("y")
  let dx = arena.sub(sx, arena.int(2L))
  let dy = arena.add(sy, arena.int(3L))
  let obj = arena.add(arena.mul(dx, dx), arena.mul(dy, dy))
  let sres = @nlp.solve_symbolic_nlp(arena, obj, ["x", "y"], [0.0, 0.0])
  println(
    "07 SymNLP: status=" +
    st(sres.status) +
    " obj=" +
    sres.objective.to_string() +
    " x=" +
    arr(sres.x) +
    " iters=" +
    sres.iterations.to_string(),
  )

  // 08 CP
  let sat = @cp.check_int_lin_sat([("x", 0, 5), ("y", 0, 5)], [
    ([("x", 1), ("y", 1)], @spec.RelOp::Eq, 7),
    ([("x", 1)], @spec.RelOp::Ge, 3),
  ])
  let unsat = @cp.check_int_lin_sat([("x", 0, 2), ("y", 0, 2)], [
    ([("x", 1), ("y", 1)], @spec.RelOp::Ge, 5),
  ])
  println("08 CP: sat=" + okstr(sat) + " unsat=" + okstr(unsat))

  // 09 PSO
  let sphere = fn(v : Array[Double]) -> Double {
    (v[0] - 1.5) * (v[0] - 1.5) + (v[1] + 0.5) * (v[1] + 0.5)
  }
  let bres = @bo.solve_pso(sphere, [-5.0, -5.0], [5.0, 5.0])
  println(
    "09 PSO: status=" +
    st(bres.status) +
    " obj=" +
    bres.objective.to_string() +
    " x=" +
    arr(bres.x) +
    " iters=" +
    bres.iterations.to_string(),
  )
  // 10 laws
  println(
    "10 law: bounds_order=" + @laws.law_box_bounds_order(0, 5).to_string(),
  )
}
