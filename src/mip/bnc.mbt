///|
/// Build a binary variable conflict graph using `@moongraph` and extract maximal cliques
/// of size `>= 3` representing valid clique cuts `sum_{j in C} x_j <= 1`.
pub fn extract_conflict_cliques(model : @spec.OptModel) -> Array[LinearCut] {
  let n = model.vars.length()
  let bin_ids : Array[Int32] = []
  let var_to_node = Array::make(n, -1)
  for j = 0; j < n; j = j + 1 {
    if model.vars[j].kind == @spec.VarKind::Binary {
      var_to_node[j] = bin_ids.length()
      bin_ids.push(j)
    }
  }
  let nb = bin_ids.length()
  if nb < 3 {
    return []
  }
  let g : @moongraph.Graph[Int32, Unit] = @moongraph.Graph::new(directed=false)
  for u = 0; u < nb; u = u + 1 {
    ignore(g.add_node(bin_ids[u]))
  }
  let added_edge = Array::make(nb * nb, false)
  let mark_conflict = fn(u : Int32, v : Int32) -> Unit {
    let a = if u < v { u } else { v }
    let b = if u < v { v } else { u }
    if a != b && !added_edge[a * nb + b] {
      added_edge[a * nb + b] = true
      ignore(g.add_edge(a, b, ()))
    }
  }
  for c in model.constraints {
    if c.op != @spec.RelOp::Le {
      continue
    }
    let mut all_bin_nonneg = true
    let pairs : Array[(Int32, Double)] = []
    for t in c.terms {
      let node = if t.var_id >= 0 && t.var_id < n {
        var_to_node[t.var_id]
      } else {
        -1
      }
      if node < 0 || t.coeff < 0.0 {
        all_bin_nonneg = false
        break
      }
      if t.coeff > 0.0 {
        pairs.push((node, t.coeff))
      }
    }
    if all_bin_nonneg && pairs.length() >= 2 {
      for i = 0; i < pairs.length(); i = i + 1 {
        for j = i + 1; j < pairs.length(); j = j + 1 {
          if pairs[i].1 + pairs[j].1 > c.rhs + 1.0e-9 {
            mark_conflict(pairs[i].0, pairs[j].0)
          }
        }
      }
    }
  }
  let cliques = @clique.maximal_cliques(g)
  let cuts : Array[LinearCut] = []
  for mem in cliques.members {
    if mem.length() >= 3 {
      let terms : Array[(Int32, Double)] = []
      for u in mem {
        terms.push((bin_ids[u], 1.0))
      }
      cuts.push({ kind: CutKind::Clique, terms, rhs: 1.0, })
    }
  }
  cuts
}

///|
/// Solve a MILP via Branch-and-Cut combining root prescan heuristics (`no_rel_dive`,
/// `feasibility_pump`), `@moongraph` conflict-graph clique cuts, knapsack cover cuts,
/// and warm-started `@simplex.SimplexBasis` dual simplex node relaxations.
pub fn solve_mip_bnc(
  model : @spec.OptModel,
  max_nodes~ : Int32 = 2000,
  tol~ : Double = 1.0e-6,
  use_cuts~ : Bool = true,
  use_heuristics~ : Bool = true,
) -> @spec.SolveResult {
  let n = model.vars.length()
  let state : BnBState = {
    has_incumbent: false,
    best_obj: 0.0,
    best_x: Array::make(n, 0.0),
    nodes: 0,
    total_iters: 0,
  }
  // Step 1: Root prescan heuristics to seed a strong incumbent early.
  if use_heuristics {
    match no_rel_dive(model, max_steps=60, tol~) {
      Some(hr) => {
        state.has_incumbent = true
        state.best_obj = hr.objective
        state.best_x = hr.x.copy()
      }
      None => ()
    }
    if !state.has_incumbent {
      match feasibility_pump(model, max_iters=15, tol~) {
        Some(fp) => {
          state.has_incumbent = true
          state.best_obj = fp.objective
          state.best_x = fp.x.copy()
        }
        None => ()
      }
    }
  }
  // Step 2: Build working model with root clique + cover cuts separated against root LP.
  let work = model.copy()
  if use_cuts {
    let clique_cuts = extract_conflict_cliques(model)
    for k = 0; k < clique_cuts.length() && k < 16; k = k + 1 {
      let cut = clique_cuts[k]
      work.add_constraint(
        "clique_" + k.to_string(),
        cut.terms,
        @spec.RelOp::Le,
        cut.rhs,
      )
    }
    let (root_res, _) = @simplex.solve_lp_dual_warm(work.relax(), tol~)
    state.total_iters += root_res.iterations
    if root_res.status == @spec.OptStatus::Optimal {
      let mut added_covers = 0
      for c in model.constraints {
        if added_covers >= 8 {
          break
        }
        if c.op != @spec.RelOp::Le || c.terms.length() < 3 {
          continue
        }
        let mut all_bin = true
        let vids : Array[Int32] = []
        let ws : Array[Double] = []
        for t in c.terms {
          if t.var_id < 0 ||
            t.var_id >= n ||
            model.vars[t.var_id].kind != @spec.VarKind::Binary ||
            t.coeff <= 0.0 {
            all_bin = false
            break
          }
          vids.push(t.var_id)
          ws.push(t.coeff)
        }
        if all_bin {
          match cover_cut(vids[:], ws[:], c.rhs, root_res.x[:], tol~) {
            Some(cut) => {
              work.add_constraint(
                "cover_" + added_covers.to_string(),
                cut.terms,
                @spec.RelOp::Le,
                cut.rhs,
              )
              added_covers += 1
            }
            None => ()
          }
        }
      }
    }
  }
  // Step 3: Branch-and-bound with warm-started dual simplex basis passed to child nodes.
  let lbs : Array[Double] = []
  let ubs : Array[Double] = []
  for v in work.vars {
    lbs.push(v.lb)
    ubs.push(v.ub)
  }
  fn bnc_dfs(
    lbs_cur : Array[Double],
    ubs_cur : Array[Double],
    parent_basis : @simplex.SimplexBasis?,
  ) -> Unit {
    if state.nodes >= max_nodes {
      return
    }
    state.nodes += 1
    let lp = clone_with_bounds(work, lbs_cur, ubs_cur)
    let (res, out_basis) = match parent_basis {
      Some(pb) => @simplex.solve_lp_dual_warm(lp, warm_basis=pb, tol~)
      None => @simplex.solve_lp_dual_warm(lp, tol~)
    }
    state.total_iters += res.iterations
    match res.status {
      @spec.OptStatus::Optimal => ()
      _ => return
    }
    if state.has_incumbent &&
      can_prune(work.sense, res.objective, state.best_obj, tol) {
      return
    }
    let mut branch_var = -1
    let mut max_frac = tol
    for i = 0; i < work.vars.length(); i = i + 1 {
      match work.vars[i].kind {
        @spec.VarKind::Integer | @spec.VarKind::Binary => {
          let xi = res.x[i]
          let frac = abs_d(xi - xi.round())
          if frac > max_frac {
            max_frac = frac
            branch_var = i
          }
        }
        @spec.VarKind::Continuous => ()
      }
    }
    if branch_var == -1 {
      let rounded = res.x.copy()
      for i = 0; i < work.vars.length(); i = i + 1 {
        match work.vars[i].kind {
          @spec.VarKind::Integer | @spec.VarKind::Binary =>
            rounded[i] = rounded[i].round()
          @spec.VarKind::Continuous => ()
        }
      }
      let obj = model.eval_obj(rounded)
      if !state.has_incumbent ||
        is_better(model.sense, obj, state.best_obj, 1.0e-9) {
        state.has_incumbent = true
        state.best_obj = obj
        state.best_x = rounded
      }
      return
    }
    let xv = res.x[branch_var]
    let fl = xv.floor()
    let ce = xv.ceil()
    if fl >= lbs_cur[branch_var] - 1.0e-9 {
      let lbs_l = lbs_cur.copy()
      let ubs_l = ubs_cur.copy()
      ubs_l[branch_var] = if fl < ubs_l[branch_var] {
        fl
      } else {
        ubs_l[branch_var]
      }
      bnc_dfs(lbs_l, ubs_l, Some(out_basis.copy()))
    }
    if ce <= ubs_cur[branch_var] + 1.0e-9 {
      let lbs_r = lbs_cur.copy()
      let ubs_r = ubs_cur.copy()
      lbs_r[branch_var] = if ce > lbs_r[branch_var] {
        ce
      } else {
        lbs_r[branch_var]
      }
      bnc_dfs(lbs_r, ubs_r, Some(out_basis.copy()))
    }
  }
  bnc_dfs(lbs, ubs, None)
  if state.has_incumbent {
    {
      status: @spec.OptStatus::Optimal,
      objective: state.best_obj,
      x: state.best_x,
      iterations: state.total_iters,
      nodes: state.nodes,
    }
  } else {
    {
      status: @spec.OptStatus::Infeasible,
      objective: 0.0,
      x: Array::make(n, 0.0),
      iterations: state.total_iters,
      nodes: state.nodes,
    }
  }
}
