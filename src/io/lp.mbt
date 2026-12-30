///|
fn parse_f64(s : String) -> Double raise @spec.Refused {
  let n = s.length()
  if n == 0 {
    raise @spec.InvalidParam("empty number")
  }
  let mut i = 0
  let mut sign = 1.0
  let c0 = s[0].to_int()
  if c0 == 45 {
    sign = -1.0
    i = 1
  } else if c0 == 43 {
    i = 1
  }
  let mut int_part = 0.0
  let mut digits = 0
  while i < n {
    let ch = s[i].to_int()
    if ch >= 48 && ch <= 57 {
      int_part = int_part * 10.0 + (ch - 48).to_double()
      digits = digits + 1
      i = i + 1
    } else {
      break
    }
  }
  let mut frac_part = 0.0
  let mut frac_scale = 1.0
  if i < n && s[i].to_int() == 46 {
    i = i + 1
    while i < n {
      let ch = s[i].to_int()
      if ch >= 48 && ch <= 57 {
        frac_part = frac_part * 10.0 + (ch - 48).to_double()
        frac_scale = frac_scale * 10.0
        digits = digits + 1
        i = i + 1
      } else {
        break
      }
    }
  }
  if digits == 0 {
    raise @spec.InvalidParam("invalid number: \{s}")
  }
  let mut val = sign * (int_part + frac_part / frac_scale)
  if i < n && (s[i].to_int() == 101 || s[i].to_int() == 69) {
    i = i + 1
    let mut e_sign = 1
    if i < n && s[i].to_int() == 45 {
      e_sign = -1
      i = i + 1
    } else if i < n && s[i].to_int() == 43 {
      i = i + 1
    }
    let mut exp_val = 0
    let mut e_digits = 0
    while i < n {
      let ch = s[i].to_int()
      if ch >= 48 && ch <= 57 {
        exp_val = exp_val * 10 + (ch - 48)
        e_digits = e_digits + 1
        i = i + 1
      } else {
        break
      }
    }
    if e_digits == 0 {
      raise @spec.InvalidParam("invalid exponent in number: \{s}")
    }
    let mut p = 1.0
    for _k = 0; _k < exp_val; _k = _k + 1 {
      p = p * 10.0
    }
    val = if e_sign > 0 { val * p } else { val / p }
  }
  if i != n {
    raise @spec.InvalidParam("trailing characters in number: \{s}")
  }
  val
}

///|
/// Serialize an `OptModel` to a clean LP format string.
pub fn write_lp(model : @spec.OptModel) -> String {
  let sb = StringBuilder()
  match model.sense {
    Minimize => sb.write_string("Minimize\n obj:")
    Maximize => sb.write_string("Maximize\n obj:")
  }
  for i = 0; i < model.vars.length(); i = i + 1 {
    let c = model.lin_obj[i]
    if c != 0.0 {
      if c >= 0.0 {
        sb.write_string(" + \{c} \{model.vars[i].name}")
      } else {
        sb.write_string(" - \{-c} \{model.vars[i].name}")
      }
    }
  }
  sb.write_string("\nSubject To\n")
  for con in model.constraints {
    sb.write_string(" \{con.name}:")
    for t in con.terms {
      let nm = model.vars[t.var_id].name
      if t.coeff >= 0.0 {
        sb.write_string(" + \{t.coeff} \{nm}")
      } else {
        sb.write_string(" - \{-t.coeff} \{nm}")
      }
    }
    let op_s = match con.op {
      Le => "<="
      Ge => ">="
      Eq => "="
    }
    sb.write_string(" \{op_s} \{con.rhs}\n")
  }
  sb.write_string("Bounds\n")
  for v in model.vars {
    sb.write_string(" \{v.lb} <= \{v.name} <= \{v.ub}\n")
  }
  let ints : Array[String] = []
  let bins : Array[String] = []
  for v in model.vars {
    match v.kind {
      Integer => ints.push(v.name)
      Binary => bins.push(v.name)
      Continuous => ()
    }
  }
  if !ints.is_empty() {
    sb.write_string("General\n")
    for nm in ints {
      sb.write_string(" \{nm}")
    }
    sb.write_string("\n")
  }
  if !bins.is_empty() {
    sb.write_string("Binary\n")
    for nm in bins {
      sb.write_string(" \{nm}")
    }
    sb.write_string("\n")
  }
  sb.write_string("End\n")
  sb.to_string()
}

///|
/// Parse a `.prm` key-value solver parameter file, ignoring blank lines and `#` comments.
pub fn read_prm(text : StringView) -> Map[String, String] {
  let out : Map[String, String] = Map([])
  for raw in text.to_owned().split("\n") {
    let line = raw.trim().to_owned()
    if line.is_empty() || line.has_prefix("#") {
      continue
    }
    let parts : Array[String] = []
    for tok in line.split(" ") {
      let t = tok.trim().to_owned()
      if !t.is_empty() {
        parts.push(t)
      }
    }
    if parts.length() >= 2 {
      out[parts[0]] = parts[1]
    }
  }
  out
}

///|
fn parse_lin_expr(
  expr : String,
  model : @spec.OptModel,
  var_ids : Map[String, Int32],
) -> Array[(Int32, Double)] raise @spec.Refused {
  let cleaned = expr
    .replace_all(old=" - ", new=" + -")
    .replace_all(old="- ", new="-")
    .replace_all(old="+ ", new="+")
  let terms : Array[(Int32, Double)] = []
  for raw_term in cleaned.split("+") {
    let t = raw_term.trim().to_owned()
    if t.is_empty() {
      continue
    }
    let toks : Array[String] = []
    for part in t.split(" ") {
      let p = part.trim().to_owned()
      if !p.is_empty() {
        toks.push(p)
      }
    }
    let (coeff, name) = if toks.length() == 1 {
      if toks[0].has_prefix("-") {
        (-1.0, toks[0][1:].to_owned())
      } else {
        (1.0, toks[0])
      }
    } else if toks.length() >= 2 {
      let c = parse_f64(toks[0])
      (c, toks[1])
    } else {
      continue
    }
    if name.is_empty() {
      continue
    }
    let vid = match var_ids.get(name) {
      Some(id) => id
      None => {
        let id = model.add_var(name, 0.0, 1.0e12)
        var_ids[name] = id
        id
      }
    }
    terms.push((vid, coeff))
  }
  terms
}

///|
/// Parse a compact LP format model string into an `@spec.OptModel`.
pub fn read_lp(text : StringView) -> @spec.OptModel raise @spec.Refused {
  let lines = text.to_owned().split("\n").to_array()
  let mut sense = @spec.Sense::Minimize
  for raw in lines {
    let l = raw.trim().to_owned().to_lower()
    if l.has_prefix("max") {
      sense = @spec.Sense::Maximize
      break
    }
    if l.has_prefix("min") {
      sense = @spec.Sense::Minimize
      break
    }
  }
  let model = @spec.OptModel::new(sense~)
  let var_ids : Map[String, Int32] = Map([])
  let mut section = ""
  for raw in lines {
    let line = raw.trim().to_owned()
    if line.is_empty() || line.has_prefix("\\") {
      continue
    }
    let low = line.to_lower()
    if low == "minimize" || low == "maximize" {
      section = "obj"
      continue
    }
    if low == "subject to" || low == "st" || low == "s.t." {
      section = "st"
      continue
    }
    if low == "bounds" {
      section = "bounds"
      continue
    }
    if low == "general" || low == "generals" {
      section = "gen"
      continue
    }
    if low == "binary" || low == "binaries" {
      section = "bin"
      continue
    }
    if low == "end" {
      break
    }
    if section == "obj" {
      let body = match line.find(":") {
        Some(idx) => line[idx + 1:].to_owned()
        None => line
      }
      for (vid, c) in parse_lin_expr(body, model, var_ids) {
        model.set_obj_coeff(vid, model.lin_obj[vid] + c)
      }
    } else if section == "st" {
      let (cname, body) = match line.find(":") {
        Some(idx) => (line[:idx].trim().to_owned(), line[idx + 1:].to_owned())
        None => ("c_\{model.constraints.length()}", line)
      }
      let (op, lhs, rhs_s) = match body.find("<=") {
        Some(idx) =>
          (
            @spec.RelOp::Le,
            body[:idx].to_owned(),
            body[idx + 2:].trim().to_owned(),
          )
        None =>
          match body.find(">=") {
            Some(idx) =>
              (
                @spec.RelOp::Ge,
                body[:idx].to_owned(),
                body[idx + 2:].trim().to_owned(),
              )
            None =>
              match body.find("=") {
                Some(idx) =>
                  (
                    @spec.RelOp::Eq,
                    body[:idx].to_owned(),
                    body[idx + 1:].trim().to_owned(),
                  )
                None =>
                  raise @spec.InvalidParam(
                    "LP constraint missing relation: \{line}",
                  )
              }
          }
      }
      let rhs = parse_f64(rhs_s)
      let terms = parse_lin_expr(lhs, model, var_ids)
      model.add_constraint(cname, terms, op, rhs)
    } else if section == "bounds" {
      let parts = line.split("<=").to_array()
      if parts.length() == 3 {
        let lb = parse_f64(parts[0].trim().to_owned()) catch { _ => continue }
        let nm = parts[1].trim().to_owned()
        let ub = parse_f64(parts[2].trim().to_owned()) catch { _ => continue }
        match var_ids.get(nm) {
          Some(vid) => {
            let v = model.vars[vid]
            model.vars[vid] = { id: v.id, name: v.name, lb, ub, kind: v.kind, }
          }
          None => ()
        }
      }
    } else if section == "gen" || section == "bin" {
      for tok in line.split(" ") {
        let nm = tok.trim().to_owned()
        match var_ids.get(nm) {
          Some(vid) => {
            let v = model.vars[vid]
            let kind = if section == "bin" {
              @spec.VarKind::Binary
            } else {
              @spec.VarKind::Integer
            }
            let lb = if section == "bin" { 0.0 } else { v.lb }
            let ub = if section == "bin" { 1.0 } else { v.ub }
            model.vars[vid] = { id: v.id, name: v.name, lb, ub, kind, }
          }
          None => ()
        }
      }
    }
  }
  model
}
