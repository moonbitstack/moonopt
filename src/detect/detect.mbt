///|
/// Coarse model class detected from variable kinds and quadratic terms.
#derive(Eq, Debug)
pub(all) enum ProblemClass {
  LP
  MILP
  QP
  MIQP
}

///|
/// Structural fingerprint: dimensions, non-zeros, quadratic flag and class.
#derive(Eq, Debug)
pub(all) struct ModelProfile {
  num_vars : Int32
  num_int : Int32
  num_bin : Int32
  num_constraints : Int32
  nnz : Int32
  has_quad : Bool
  problem_class : ProblemClass
}

///|
/// Inspect a model and classify it as LP, MILP, QP or MIQP.
pub fn detect_problem(model : @spec.OptModel) -> ModelProfile {
  let mut num_int = 0
  let mut num_bin = 0
  for v in model.vars {
    match v.kind {
      @spec.VarKind::Integer => num_int += 1
      @spec.VarKind::Binary => num_bin += 1
      @spec.VarKind::Continuous => ()
    }
  }
  let mut nnz = 0
  for c in model.constraints {
    nnz += c.terms.length()
  }
  let has_quad = model.quad_obj.length() > 0
  let has_discrete = num_int > 0 || num_bin > 0
  let problem_class : ProblemClass = match (has_quad, has_discrete) {
    (false, false) => LP
    (false, true) => MILP
    (true, false) => QP
    (true, true) => MIQP
  }
  {
    num_vars: model.vars.length(),
    num_int,
    num_bin,
    num_constraints: model.constraints.length(),
    nnz,
    has_quad,
    problem_class,
  }
}

///|
/// Extended structural fingerprint detecting network flow, disconnected blocks, BBD linking rows, and density.
#derive(Eq, Debug)
pub(all) struct StructureFingerprint {
  profile : ModelProfile
  is_network_flow : Bool
  num_components : Int32
  has_bbd : Bool
  linking_rows : Array[Int32]
  chordal_max_clique : Int32
  density : Double
}

///|
fn find_root(parent : Array[Int32], x : Int32) -> Int32 {
  let mut r = x
  while parent[r] != r {
    r = parent[r]
  }
  let mut cur = x
  while parent[cur] != r {
    let nxt = parent[cur]
    parent[cur] = r
    cur = nxt
  }
  r
}

///|
fn union_set(parent : Array[Int32], a : Int32, b : Int32) -> Unit {
  let ra = find_root(parent, a)
  let rb = find_root(parent, b)
  if ra != rb {
    parent[rb] = ra
  }
}

///|
/// Detect rich sparsity and combinatorial structure on `model` for solver routing and decomposition.
pub fn detect_structure(model : @spec.OptModel) -> StructureFingerprint {
  let profile = detect_problem(model)
  let n = model.vars.length()
  let m = model.constraints.length()
  // Check network-flow node-arc incidence pattern: each column has at most one +1 and one -1 across Eq rows.
  let pos_cnt = Array::make(n, 0)
  let neg_cnt = Array::make(n, 0)
  let mut is_net = n > 0 && m > 0 && !profile.has_quad
  for c in model.constraints {
    if c.op != @spec.RelOp::Eq {
      is_net = false
    }
    for t in c.terms {
      if (t.coeff - 1.0).abs() < 1.0e-12 {
        pos_cnt[t.var_id] += 1
      } else if (t.coeff + 1.0).abs() < 1.0e-12 {
        neg_cnt[t.var_id] += 1
      } else {
        is_net = false
      }
    }
  }
  if is_net {
    for j = 0; j < n; j = j + 1 {
      if pos_cnt[j] > 1 || neg_cnt[j] > 1 || pos_cnt[j] + neg_cnt[j] == 0 {
        is_net = false
        break
      }
    }
  }
  // Connected components via variable co-occurrence in constraints.
  let parent = Array::makei(n, fn(i) { i })
  let linking_rows : Array[Int32] = []
  let link_thresh = if n > 6 { n * 3 / 4 } else { n + 1 }
  for ri = 0; ri < m; ri = ri + 1 {
    let c = model.constraints[ri]
    if c.terms.length() >= link_thresh {
      linking_rows.push(ri)
      continue
    }
    if c.terms.length() >= 2 {
      let first = c.terms[0].var_id
      for k = 1; k < c.terms.length(); k = k + 1 {
        union_set(parent, first, c.terms[k].var_id)
      }
    }
  }
  let roots : Map[Int32, Bool] = Map([])
  for j = 0; j < n; j = j + 1 {
    roots[find_root(parent, j)] = true
  }
  let num_components = roots.length()
  let has_bbd = !linking_rows.is_empty() && num_components >= 2
  // Conservative clique upper bound from maximum row width.
  let mut max_clique = 0
  for c in model.constraints {
    if c.terms.length() > max_clique {
      max_clique = c.terms.length()
    }
  }
  let total_cells = (n * m).to_double()
  let density = if total_cells > 0.0 {
    profile.nnz.to_double() / total_cells
  } else {
    0.0
  }
  {
    profile,
    is_network_flow: is_net,
    num_components,
    has_bbd,
    linking_rows,
    chordal_max_clique: max_clique,
    density,
  }
}
