///|
/// Collect up to `max_solutions` distinct feasible integer solutions via iterative no-good exclusion.
pub fn solve_mip_pool(
  model : @spec.OptModel,
  max_solutions~ : Int32 = 5,
  max_nodes~ : Int32 = 2000,
  tol~ : Double = 1.0e-6,
) -> @spec.SolutionPool {
  let pool = @spec.SolutionPool::new(max_size=max_solutions, sense=model.sense)
  let work = model.copy()
  for _s = 0; _s < max_solutions; _s = _s + 1 {
    let res = solve_mip(work, max_nodes~, tol~)
    if res.status != @spec.OptStatus::Optimal {
      break
    }
    pool.push(res)
    // Add a binary no-good cut excluding this exact binary assignment when binary vars exist.
    let bin_terms : Array[(Int32, Double)] = []
    let mut ones = 0.0
    for i = 0; i < work.vars.length(); i = i + 1 {
      if work.vars[i].kind == @spec.VarKind::Binary {
        if res.x[i] >= 0.5 {
          bin_terms.push((i, 1.0))
          ones += 1.0
        } else {
          bin_terms.push((i, -1.0))
        }
      }
    }
    if bin_terms.is_empty() {
      break
    }
    work.add_constraint("nogood_\{_s}", bin_terms, Le, ones - 1.0)
  }
  pool
}

///|
/// Outer Approximation (OA) cutting-plane driver for separable convex MINLP:
/// alternates evaluating linearized cuts at candidate integer points and solving the MILP master.
pub fn solve_minlp_oa(
  master : @spec.OptModel,
  nlp_eval : (Array[Double]) -> (Double, Array[Double], Array[Double]),
  max_iters~ : Int32 = 20,
  max_nodes~ : Int32 = 1000,
  tol~ : Double = 1.0e-5,
) -> @spec.SolveResult {
  let work = master.copy()
  let n = work.vars.length()
  let epi = work.add_var("_oa_eta", -1.0e9, 1.0e9, kind=Continuous)
  work.set_obj_coeff(epi, 1.0)
  let mut best_ub = 1.0e300
  let mut best_x = Array::make(n, 0.0)
  let mut lb = -1.0e300
  let mut iters = 0
  let mut status = @spec.OptStatus::MaxIter
  for it = 1; it <= max_iters; it = it + 1 {
    iters = it
    let mres = solve_mip(work, max_nodes~, tol~)
    if mres.status != @spec.OptStatus::Optimal {
      if best_ub < 1.0e299 {
        status = @spec.OptStatus::Optimal
      } else {
        status = mres.status
      }
      break
    }
    lb = mres.objective
    let cand = Array::makei(n, fn(i) { mres.x[i] })
    let (fval, grad, viols) = nlp_eval(cand)
    let mut max_v = 0.0
    for v in viols {
      if v > max_v {
        max_v = v
      }
    }
    if max_v <= tol && fval < best_ub {
      best_ub = fval
      best_x = cand.copy()
    }
    if best_ub - lb <= tol * (1.0 + best_ub.abs()) {
      status = @spec.OptStatus::Optimal
      break
    }
    // Add supporting hyperplane cut: f(cand) + grad^T (x - cand) <= epi
    let terms : Array[(Int32, Double)] = [(epi, -1.0)]
    let mut rhs = -fval
    for i = 0; i < n && i < grad.length(); i = i + 1 {
      terms.push((i, grad[i]))
      rhs += grad[i] * cand[i]
    }
    work.add_constraint("oa_cut_\{it}", terms, Le, rhs)
  }
  {
    status,
    objective: if best_ub < 1.0e299 {
      best_ub
    } else {
      lb
    },
    x: best_x,
    iterations: iters,
    nodes: iters,
  }
}
