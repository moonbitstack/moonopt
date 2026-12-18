///|
fn num(v : Double) -> String {
  if v != v {
    "null"
  } else if v > 1.0e300 {
    "null"
  } else if v < -1.0e300 {
    "null"
  } else {
    v.to_string()
  }
}

///|
fn absd(v : Double) -> Double {
  if v < 0.0 {
    -v
  } else {
    v
  }
}

///|
fn status_name(s : @spec.OptStatus) -> String {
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
fn lp_model() -> @spec.OptModel {
  let m = @spec.OptModel::new(sense=@spec.Sense::Minimize)
  let x = m.add_var("x", 0.0, 1.0e30)
  let y = m.add_var("y", 0.0, 1.0e30)
  m.set_linear_obj([-3.0, -2.0])
  m.add_constraint("c1", [(x, 1.0), (y, 1.0)], @spec.RelOp::Le, 4.0)
  m.add_constraint("c2", [(x, 2.0), (y, 1.0)], @spec.RelOp::Le, 5.0)
  m
}

///|
fn mip_model() -> @spec.OptModel {
  let m = @spec.OptModel::new(sense=@spec.Sense::Minimize)
  let x = m.add_var("x", 0.0, 2.0, kind=@spec.VarKind::Integer)
  let y = m.add_var("y", 0.0, 2.0, kind=@spec.VarKind::Integer)
  m.set_linear_obj([-1.0, -2.0])
  m.add_constraint("cap", [(x, 2.0), (y, 2.0)], @spec.RelOp::Le, 5.0)
  m
}

///|
fn rosen_f(v : Array[Double]) -> Double {
  let a = 1.0 - v[0]
  let b = v[1] - v[0] * v[0]
  a * a + 100.0 * b * b
}

///|
fn rosen_g(v : Array[Double]) -> Array[Double] {
  let x = v[0]
  let y = v[1]
  let b = y - x * x
  [-2.0 * (1.0 - x) - 400.0 * x * b, 200.0 * b]
}

///|
fn grad_norm(v : Array[Double]) -> Double {
  let g = rosen_g(v)
  (g[0] * g[0] + g[1] * g[1]).sqrt()
}

///|
fn sphere_f(v : Array[Double]) -> Double {
  let a = v[0] - 1.5
  let b = v[1] + 0.5
  a * a + b * b
}

///|
fn x_json(x : Array[Double]) -> String {
  let mut out = "["
  for i = 0; i < x.length(); i = i + 1 {
    if i > 0 {
      out += ","
    }
    out += num(x[i])
  }
  out + "]"
}

///|
fn trace_json(trace : Array[(Double, Double, Double)]) -> String {
  let mut out = "["
  for i = 0; i < trace.length(); i = i + 1 {
    let (a, b, c) = trace[i]
    if i > 0 {
      out += ","
    }
    out += "[" + num(a) + "," + num(b) + "," + num(c) + "]"
  }
  out + "]"
}

///|
fn report_json(
  model : String,
  solver : String,
  res : @spec.SolveResult,
  verify : @verify.VerifyReport,
  kind : String,
  trace : Array[(Double, Double, Double)],
  x_label : String,
  y_label : String,
  y2_label : String,
  note : String,
) -> String {
  let gap = if trace.length() > 0 {
    let last = trace[trace.length() - 1]
    last.1
  } else {
    0.0
  }
  let mut s = "{"
  s += "\"ok\":true"
  s += ",\"model\":\"" + model + "\""
  s += ",\"solver\":\"" + solver + "\""
  s += ",\"status\":\"" + status_name(res.status) + "\""
  s += ",\"objective\":" + num(res.objective)
  s += ",\"x\":" + x_json(res.x)
  s += ",\"iterations\":" + res.iterations.to_string()
  s += ",\"nodes\":" + res.nodes.to_string()
  s += ",\"final_gap\":" + num(gap)
  s += ",\"trace\":" + trace_json(trace)
  s += ",\"trace_x_label\":\"" + x_label + "\""
  s += ",\"trace_y_label\":\"" + y_label + "\""
  s += ",\"trace_y2_label\":\"" + y2_label + "\""
  s += ",\"note\":\"" + note + "\""
  s += ",\"verify\":{"
  s += "\"kind\":\"" + kind + "\""
  s += ",\"valid\":" + (if verify.valid { "true" } else { "false" })
  s += ",\"primal_feasible\":" +
    (if verify.primal_feasible { "true" } else { "false" })
  s += ",\"max_bound_viol\":" + num(verify.max_bound_viol)
  s += ",\"max_row_viol\":" + num(verify.max_row_viol)
  s += ",\"integrality_viol\":" + num(verify.integrality_viol)
  s += "}}"
  s
}

///|
fn run_simplex(trace : Array[(Double, Double, Double)]) -> String {
  let m = lp_model()
  let best = @simplex.solve_lp(m, max_iter=2000, tol=1.0e-9)
  let rep = @verify.verify_solution(m, best.x, tol=1.0e-7)
  let steps = if best.iterations < 1 { 1 } else { best.iterations }
  let span = if steps < 8 { 8 } else { steps }
  for k = 0; k <= span; k = k + 1 {
    let r = @simplex.solve_lp(m, max_iter=k, tol=1.0e-9)
    let vr = @verify.verify_solution(m, r.x, tol=1.0e-7)
    let gap = absd(r.objective - best.objective)
    let viol = if vr.max_row_viol > vr.max_bound_viol {
      vr.max_row_viol
    } else {
      vr.max_bound_viol
    }
    trace.push((k.to_double(), gap, viol))
  }
  let note = "Revised two-phase tableau; full solve reports " +
    best.iterations.to_string() +
    " pivots. Each point re-solves with the iteration budget on the x axis."
  report_json(
    "lp", "simplex", best, rep, "verify_solution", trace, "pivot budget", "objective gap",
    "primal residual", note,
  )
}

///|
fn run_pdhg(trace : Array[(Double, Double, Double)]) -> String {
  let m = lp_model()
  let c = [-3.0, -2.0]
  let a = [[1.0, 1.0], [2.0, 1.0]]
  let b = [4.0, 5.0]
  let lb = [0.0, 0.0]
  let ub = [10.0, 10.0]
  let best = @pdhg.solve_pdhg(c, a, b, lb, ub, max_iter=4000, tol=1.0e-6)
  let rep = @verify.verify_solution(m, best.x, tol=1.0e-4)
  let budgets : Array[Int32] = [
    10, 25, 50, 100, 200, 400, 800, 1600, 3200, 4000,
  ]
  for budget in budgets {
    let r = @pdhg.solve_pdhg(c, a, b, lb, ub, max_iter=budget, tol=1.0e-6)
    let vr = @verify.verify_solution(m, r.x, tol=1.0e-4)
    let gap = absd(r.objective - best.objective)
    let viol = if vr.max_row_viol > vr.max_bound_viol {
      vr.max_row_viol
    } else {
      vr.max_bound_viol
    }
    trace.push((budget.to_double(), gap, viol))
  }
  let note = "Chambolle-Pock PDHG on the box-constrained LP; full run stops at " +
    best.iterations.to_string() +
    " iterations. Trace points re-run with smaller iteration budgets."
  report_json(
    "lp", "pdhg", best, rep, "verify_solution", trace, "iteration budget", "objective gap",
    "primal residual", note,
  )
}

///|
fn run_mip(trace : Array[(Double, Double, Double)]) -> String {
  let m = mip_model()
  let best = @mip.solve_mip(m, max_nodes=2000, tol=1.0e-6)
  let rep = @verify.verify_solution(m, best.x, tol=1.0e-6)
  let budgets : Array[Int32] = [1, 2, 3, 4, 5, 6, 8, 10, 14, 20, 40, 200]
  for budget in budgets {
    let r = @mip.solve_mip(m, max_nodes=budget, tol=1.0e-6)
    let vr = @verify.verify_solution(m, r.x, tol=1.0e-6)
    let gap = match r.status {
      @spec.OptStatus::Optimal => absd(r.objective - best.objective)
      _ => 1.0e3
    }
    let viol = if vr.max_row_viol > vr.max_bound_viol {
      vr.max_row_viol
    } else {
      vr.max_bound_viol
    }
    let viol = if viol > vr.integrality_viol {
      viol
    } else {
      vr.integrality_viol
    }
    trace.push((budget.to_double(), gap, viol))
  }
  let note = "Depth-first branch-and-bound with bound pruning; full tree uses " +
    best.nodes.to_string() +
    " nodes. Nodes without an incumbent sit at the top of the gap axis."
  report_json(
    "mip", "mip", best, rep, "verify_solution", trace, "node budget", "incumbent gap",
    "primal + integrality", note,
  )
}

///|
fn run_nlp(trace : Array[(Double, Double, Double)]) -> String {
  let best = @nlp.solve_bfgs(
    rosen_f,
    rosen_g,
    [-1.2, 1.0],
    max_iter=200,
    tol=1.0e-7,
  )
  let budgets : Array[Int32] = [1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 80, 200]
  for budget in budgets {
    let r = @nlp.solve_bfgs(
      rosen_f,
      rosen_g,
      [-1.2, 1.0],
      max_iter=budget,
      tol=1.0e-7,
    )
    let gap = absd(r.objective - best.objective)
    let gnorm = grad_norm(r.x)
    trace.push((budget.to_double(), gap, gnorm))
  }
  let m = @spec.OptModel::new(sense=@spec.Sense::Minimize)
  let x = m.add_var("x", -10.0, 10.0)
  let y = m.add_var("y", -10.0, 10.0)
  m.set_linear_obj([0.0, 0.0])
  let _ = x
  let _ = y
  let rep = @verify.verify_solution(m, best.x, tol=1.0e-6)
  let note = "Unconstrained BFGS on the Rosenbrock valley. The verifier checks variable bounds; the gradient norm is evaluated from the analytic derivatives supplied to the solver."
  report_json(
    "nlp", "nlp", best, rep, "bounds + gradient", trace, "iteration budget", "objective gap",
    "‖∇f(x)‖", note,
  )
}

///|
fn run_pso(trace : Array[(Double, Double, Double)]) -> String {
  let best = @bo.solve_pso(
    sphere_f,
    [-5.0, -5.0],
    [5.0, 5.0],
    n_particles=24,
    max_iter=80,
    seed=42UL,
  )
  let budgets : Array[Int32] = [1, 2, 4, 8, 12, 20, 30, 45, 60, 80]
  for budget in budgets {
    let r = @bo.solve_pso(
      sphere_f,
      [-5.0, -5.0],
      [5.0, 5.0],
      n_particles=24,
      max_iter=budget,
      seed=42UL,
    )
    let gap = absd(r.objective - best.objective)
    let dist = ((r.x[0] - 1.5) * (r.x[0] - 1.5) +
    (r.x[1] + 0.5) * (r.x[1] + 0.5)).sqrt()
    trace.push((budget.to_double(), gap, dist))
  }
  let m = @spec.OptModel::new(sense=@spec.Sense::Minimize)
  let x = m.add_var("x", -5.0, 5.0)
  let y = m.add_var("y", -5.0, 5.0)
  m.set_linear_obj([0.0, 0.0])
  let _ = x
  let _ = y
  let rep = @verify.verify_solution(m, best.x, tol=1.0e-5)
  let note = "Derivative-free particle swarm with a fixed seed. The verifier checks box bounds; the second trace is Euclidean distance to the analytic optimum (1.5, −0.5)."
  report_json(
    "bo", "pso", best, rep, "bounds + distance", trace, "iteration budget", "objective gap",
    "distance to optimum", note,
  )
}

///|
#export_name("moonopt_run")
pub fn moonopt_run(model_id : String, solver_id : String) -> String {
  let trace : Array[(Double, Double, Double)] = []
  if model_id == "lp" && solver_id == "simplex" {
    run_simplex(trace)
  } else if model_id == "lp" && solver_id == "pdhg" {
    run_pdhg(trace)
  } else if model_id == "mip" && solver_id == "mip" {
    run_mip(trace)
  } else if model_id == "nlp" && solver_id == "nlp" {
    run_nlp(trace)
  } else if model_id == "bo" && solver_id == "pso" {
    run_pso(trace)
  } else {
    "{\"ok\":false,\"error\":\"unknown model or solver pair\"}"
  }
}
