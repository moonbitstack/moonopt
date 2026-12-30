///|
/// Single linear disjunct `A x <= rhs` participating in a Generalized Disjunctive Program (GDP).
#derive(Debug)
pub(all) struct Disjunct {
  name : String
  constraints : Array[(Array[(Int32, Double)], Double)]
}

///|
/// Disjunction requiring at least one disjunct to hold (binary indicator variables summed to 1).
#derive(Debug)
pub(all) struct Disjunction {
  name : String
  disjuncts : Array[Disjunct]
}

///|
/// Encode a GDP disjunction via Big-M relaxation, returning the created binary indicator variable IDs.
pub fn encode_gdp_bigm(
  model : @spec.OptModel,
  disj : Disjunction,
  big_m~ : Double = 1.0e4,
) -> Array[Int32] {
  let bins : Array[Int32] = Array(capacity=disj.disjuncts.length())
  let sum_terms : Array[(Int32, Double)] = []
  for di = 0; di < disj.disjuncts.length(); di = di + 1 {
    let d = disj.disjuncts[di]
    let z = model.add_var("\{disj.name}_z_\{di}", 0.0, 1.0, kind=Binary)
    bins.push(z)
    sum_terms.push((z, 1.0))
    for ci = 0; ci < d.constraints.length(); ci = ci + 1 {
      let (terms, rhs) = d.constraints[ci]
      let row = terms.copy()
      // a^T x <= rhs + M (1 - z)  <=>  a^T x + M z <= rhs + M
      row.push((z, big_m))
      model.add_constraint("\{d.name}_bm_\{ci}", row, Le, rhs + big_m)
    }
  }
  model.add_constraint("\{disj.name}_xor", sum_terms, Eq, 1.0)
  bins
}

///|
/// Encode a GDP disjunction via exact Convex Hull (Balas) disaggregation.
pub fn encode_gdp_hull(
  model : @spec.OptModel,
  disj : Disjunction,
  var_lb : ArrayView[Double],
  var_ub : ArrayView[Double],
) -> Array[Int32] {
  let n_vars = model.vars.length()
  let bins : Array[Int32] = Array(capacity=disj.disjuncts.length())
  let sum_z : Array[(Int32, Double)] = []
  let disagg : Array[Array[Int32]] = Array(capacity=disj.disjuncts.length())
  for di = 0; di < disj.disjuncts.length(); di = di + 1 {
    let d = disj.disjuncts[di]
    let z = model.add_var("\{disj.name}_hz_\{di}", 0.0, 1.0, kind=Binary)
    bins.push(z)
    sum_z.push((z, 1.0))
    let xs_d : Array[Int32] = Array(capacity=n_vars)
    for j = 0; j < n_vars; j = j + 1 {
      let lb = if j < var_lb.length() { var_lb[j] } else { model.vars[j].lb }
      let ub = if j < var_ub.length() { var_ub[j] } else { model.vars[j].ub }
      let xj = model.add_var("\{disj.name}_h_\{di}_\{j}", -1.0e9, 1.0e9)
      xs_d.push(xj)
      // lb * z <= xj <= ub * z
      model.add_constraint("\{d.name}_lb_\{j}", [(xj, 1.0), (z, -lb)], Ge, 0.0)
      model.add_constraint("\{d.name}_ub_\{j}", [(xj, 1.0), (z, -ub)], Le, 0.0)
    }
    disagg.push(xs_d)
    for ci = 0; ci < d.constraints.length(); ci = ci + 1 {
      let (terms, rhs) = d.constraints[ci]
      let row : Array[(Int32, Double)] = []
      for pair in terms {
        let (vid, coeff) = pair
        if vid >= 0 && vid < n_vars {
          row.push((xs_d[vid], coeff))
        }
      }
      row.push((z, -rhs))
      model.add_constraint("\{d.name}_hull_\{ci}", row, Le, 0.0)
    }
  }
  for j = 0; j < n_vars; j = j + 1 {
    let link : Array[(Int32, Double)] = [(j, 1.0)]
    for di = 0; di < disj.disjuncts.length(); di = di + 1 {
      link.push((disagg[di][j], -1.0))
    }
    model.add_constraint("\{disj.name}_link_\{j}", link, Eq, 0.0)
  }
  model.add_constraint("\{disj.name}_hxor", sum_z, Eq, 1.0)
  bins
}

///|
/// Add the robust linear counterpart of `(a + delta)^T x <= rhs` under box uncertainty `|delta_j| <= rad_j`.
pub fn encode_robust_box(
  model : @spec.OptModel,
  name : String,
  nominal : Array[(Int32, Double)],
  radii : Array[(Int32, Double)],
  rhs : Double,
) -> Unit {
  let row = nominal.copy()
  for pair in radii {
    let (vid, r) = pair
    if r <= 0.0 {
      continue
    }
    let t = model.add_var("\{name}_abs_\{vid}", 0.0, 1.0e12)
    model.add_constraint("\{name}_ap_\{vid}", [(t, 1.0), (vid, -1.0)], Ge, 0.0)
    model.add_constraint("\{name}_an_\{vid}", [(t, 1.0), (vid, 1.0)], Ge, 0.0)
    row.push((t, r))
  }
  model.add_constraint(name, row, Le, rhs)
}

///|
/// Compute the worst-case deterministic margin `gamma * ||P^T x||_2` for an ellipsoidal uncertainty set.
pub fn encode_robust_ellipsoid_margin(
  p_radii : ArrayView[Double],
  x : ArrayView[Double],
  gamma : Double,
) -> Double {
  let n = if p_radii.length() < x.length() {
    p_radii.length()
  } else {
    x.length()
  }
  let mut s2 = 0.0
  for i = 0; i < n; i = i + 1 {
    let v = p_radii[i] * x[i]
    s2 += v * v
  }
  gamma * s2.sqrt()
}

///|
/// Add the robust linear counterpart under polyhedral uncertainty `D delta <= d` via dual variables `y >= 0`.
pub fn encode_robust_polyhedral(
  model : @spec.OptModel,
  name : String,
  nominal : Array[(Int32, Double)],
  var_ids : ArrayView[Int32],
  d_mat : Array[Array[Double]],
  d_rhs : ArrayView[Double],
  rhs : Double,
) -> Unit {
  let p = d_mat.length()
  let y_vars : Array[Int32] = Array(capacity=p)
  let main_row = nominal.copy()
  for k = 0; k < p; k = k + 1 {
    let yk = model.add_var("\{name}_ry_\{k}", 0.0, 1.0e12)
    y_vars.push(yk)
    main_row.push((yk, d_rhs[k]))
  }
  model.add_constraint(name, main_row, Le, rhs)
  for j = 0; j < var_ids.length(); j = j + 1 {
    let dual_eq : Array[(Int32, Double)] = [(var_ids[j], -1.0)]
    for k = 0; k < p; k = k + 1 {
      if j < d_mat[k].length() && d_mat[k][j] != 0.0 {
        dual_eq.push((y_vars[k], d_mat[k][j]))
      }
    }
    model.add_constraint("\{name}_rd_\{j}", dual_eq, Eq, 0.0)
  }
}

///|
fn parse_num_token(raw : String) -> Double raise @spec.Refused {
  let s = raw.trim().to_owned()
  match
    (@moonjson.loads(s, flavor=@moonjson.strict) catch { _ => Json::null() }) {
    Number(n, ..) => n
    _ => raise @spec.InvalidParam("expected number, got '\{s}'")
  }
}

///|
fn parse_linear_expr(
  expr : String,
  var_map : Map[String, Int32],
) -> (Array[(Int32, Double)], Double) raise @spec.Refused {
  let terms : Array[(Int32, Double)] = []
  let mut constant = 0.0
  let compact = expr.replace_all(old=" ", new="").replace_all(old="-", new="+-")
  for raw_part in compact.split("+") {
    let part = raw_part.trim().to_owned()
    if part.is_empty() {
      continue
    }
    let mult_parts = part.split("*").to_array()
    if mult_parts.length() == 2 {
      let c = parse_num_token(mult_parts[0].to_owned())
      let vname = mult_parts[1].trim().to_owned()
      match var_map.get(vname) {
        Some(vid) => terms.push((vid, c))
        None => raise @spec.InvalidParam("unknown DSL variable '\{vname}'")
      }
    } else if mult_parts.length() == 1 {
      let tok = mult_parts[0].trim().to_owned()
      if tok.has_prefix("-") {
        let bare = tok[1:].to_owned()
        match var_map.get(bare) {
          Some(vid) => terms.push((vid, -1.0))
          None => constant += parse_num_token(tok)
        }
      } else {
        match var_map.get(tok) {
          Some(vid) => terms.push((vid, 1.0))
          None => constant += parse_num_token(tok)
        }
      }
    } else {
      raise @spec.InvalidParam("unsupported DSL term '\{part}'")
    }
  }
  (terms, constant)
}

///|
/// Parse the compact `#opt.model` text DSL into a standard `@spec.OptModel`.
/// Syntax: `var x lb ub [bin|int]`, `minimize|maximize <expr>`, `st <name>: <expr> <=|>=|== <rhs>`.
pub fn parse_opt_dsl(src : String) -> @spec.OptModel raise @spec.Refused {
  let mut sense = @spec.Sense::Minimize
  let model = @spec.OptModel::new(sense~)
  let var_map : Map[String, Int32] = Map([])
  let mut obj_expr = ""
  let raw_cons : Array[(String, String, @spec.RelOp, Double)] = []
  for raw_line in src.split("\n") {
    let line = raw_line.trim().to_owned()
    if line.is_empty() || line.has_prefix("//") || line.has_prefix("#") {
      continue
    }
    if line.has_prefix("var ") {
      let toks = line
        .split(" ")
        .to_array()
        .filter(fn(t) { !t.trim().is_empty() })
      if toks.length() < 4 {
        raise @spec.InvalidParam("var requires: var <name> <lb> <ub> [int|bin]")
      }
      let name = toks[1].trim().to_owned()
      let lb = parse_num_token(toks[2].to_owned())
      let ub = parse_num_token(toks[3].to_owned())
      let kind : @spec.VarKind = if toks.length() >= 5 {
        match toks[4].trim().to_owned() {
          "bin" | "binary" => Binary
          "int" | "integer" => Integer
          _ => Continuous
        }
      } else {
        Continuous
      }
      let id = model.add_var(name, lb, ub, kind~)
      var_map[name] = id
    } else if line.has_prefix("minimize ") {
      sense = Minimize
      obj_expr = line[9:].trim().to_owned()
    } else if line.has_prefix("maximize ") {
      sense = Maximize
      obj_expr = line[9:].trim().to_owned()
    } else if line.has_prefix("st ") {
      let rest = line[3:].trim().to_owned()
      let colon = rest.find(":")
      let (cname, body) = match colon {
        Some(idx) =>
          (rest[:idx].trim().to_owned(), rest[idx + 1:].trim().to_owned())
        None => ("c_\{raw_cons.length()}", rest)
      }
      if body.contains("<=") {
        let p = body.split("<=").to_array()
        raw_cons.push(
          (cname, p[0].to_owned(), Le, parse_num_token(p[1].to_owned())),
        )
      } else if body.contains(">=") {
        let p = body.split(">=").to_array()
        raw_cons.push(
          (cname, p[0].to_owned(), Ge, parse_num_token(p[1].to_owned())),
        )
      } else if body.contains("==") {
        let p = body.split("==").to_array()
        raw_cons.push(
          (cname, p[0].to_owned(), Eq, parse_num_token(p[1].to_owned())),
        )
      } else {
        raise @spec.InvalidParam("constraint missing <=, >=, or ==: \{body}")
      }
    }
  }
  let out = @spec.OptModel::new(sense~)
  for v in model.vars {
    let _ = out.add_var(v.name, v.lb, v.ub, kind=v.kind)
  }
  if !obj_expr.is_empty() {
    let (oterms, _) = parse_linear_expr(obj_expr, var_map)
    for pair in oterms {
      out.set_obj_coeff(pair.0, out.lin_obj[pair.0] + pair.1)
    }
  }
  for item in raw_cons {
    let (cname, expr, op, rhs) = item
    let (terms, c0) = parse_linear_expr(expr, var_map)
    out.add_constraint(cname, terms, op, rhs - c0)
  }
  out
}

///|
/// Emit deterministic MoonBit builder code for a `#opt.model` DSL specification.
pub fn emit_opt_model_code(src : String) -> String raise @spec.Refused {
  let m = parse_opt_dsl(src)
  let out = StringBuilder()
  let sense_s = match m.sense {
    Minimize => "Minimize"
    Maximize => "Maximize"
  }
  out.write_string(
    "let model = @spec.OptModel::new(sense=@spec.Sense::\{sense_s})\n",
  )
  for v in m.vars {
    let kind_s = match v.kind {
      Continuous => "Continuous"
      Integer => "Integer"
      Binary => "Binary"
    }
    out.write_string(
      "let _ = model.add_var(\"\{v.name}\", \{v.lb}, \{v.ub}, kind=@spec.VarKind::\{kind_s})\n",
    )
  }
  for i = 0; i < m.lin_obj.length(); i = i + 1 {
    if m.lin_obj[i] != 0.0 {
      out.write_string("model.set_obj_coeff(\{i}, \{m.lin_obj[i]})\n")
    }
  }
  for c in m.constraints {
    let op_s = match c.op {
      Le => "Le"
      Ge => "Ge"
      Eq => "Eq"
    }
    out.write_string("model.add_constraint(\"\{c.name}\", [")
    for j = 0; j < c.terms.length(); j = j + 1 {
      if j > 0 {
        out.write_string(", ")
      }
      out.write_string("(\{c.terms[j].var_id}, \{c.terms[j].coeff})")
    }
    out.write_string("], @spec.RelOp::\{op_s}, \{c.rhs})\n")
  }
  out.to_string()
}
