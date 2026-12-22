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

///|
fn split_ws(line : String) -> Array[String] {
  let out : Array[String] = []
  let cur = StringBuilder()
  for ch in line {
    if ch == ' ' || ch == '\t' || ch == '\r' {
      let s = cur.to_string()
      if !s.is_empty() {
        out.push(s)
        cur.reset()
      }
    } else {
      cur.write_char(ch)
    }
  }
  let tail = cur.to_string()
  if !tail.is_empty() {
    out.push(tail)
  }
  out
}

///|
/// Serialize an `@spec.OptModel` to fixed/free MPS (and QPS when `quad_obj` is non-empty) format.
pub fn write_mps(model : @spec.OptModel, name~ : String = "MOONOPT") -> String {
  let sb = StringBuilder()
  sb.write_string("NAME          \{name}\n")
  sb.write_string("ROWS\n")
  sb.write_string(" N  OBJ\n")
  for c in model.constraints {
    let tag = match c.op {
      Le => "L"
      Ge => "G"
      Eq => "E"
    }
    sb.write_string(" \{tag}  \{c.name}\n")
  }
  sb.write_string("COLUMNS\n")
  let sign = if model.sense == @spec.Sense::Maximize { -1.0 } else { 1.0 }
  for j = 0; j < model.vars.length(); j = j + 1 {
    let v = model.vars[j]
    let is_int = v.kind != @spec.VarKind::Continuous
    if is_int {
      sb.write_string("    INTMARK   'MARKER'                 'INTORG'\n")
    }
    let cj = sign * model.lin_obj[j]
    if cj != 0.0 {
      sb.write_string("    \{v.name} OBJ \{cj}\n")
    }
    for c in model.constraints {
      for t in c.terms {
        if t.var_id == j && t.coeff != 0.0 {
          sb.write_string("    \{v.name} \{c.name} \{t.coeff}\n")
        }
      }
    }
    if is_int {
      sb.write_string("    INTEND    'MARKER'                 'INTEND'\n")
    }
  }
  sb.write_string("RHS\n")
  for c in model.constraints {
    if c.rhs != 0.0 {
      sb.write_string("    RHS1 \{c.name} \{c.rhs}\n")
    }
  }
  sb.write_string("BOUNDS\n")
  for v in model.vars {
    match v.kind {
      @spec.VarKind::Binary => sb.write_string(" BV BND1 \{v.name}\n")
      _ => {
        if v.lb != 0.0 {
          sb.write_string(" LO BND1 \{v.name} \{v.lb}\n")
        }
        sb.write_string(" UP BND1 \{v.name} \{v.ub}\n")
      }
    }
  }
  if !model.quad_obj.is_empty() {
    sb.write_string("QUADOBJ\n")
    for q in model.quad_obj {
      let ni = model.vars[q.var_i].name
      let nj = model.vars[q.var_j].name
      sb.write_string("    \{ni} \{nj} \{sign * q.coeff}\n")
    }
  }
  sb.write_string("ENDATA\n")
  sb.to_string()
}

///|
/// Parse a free-format MPS/QPS model string into an `@spec.OptModel` (minimization canonical form).
pub fn read_mps(text : StringView) -> @spec.OptModel raise @spec.Refused {
  let model = @spec.OptModel::new(sense=Minimize)
  let row_ops : Map[String, @spec.RelOp] = Map([])
  let row_idx : Map[String, Int32] = Map([])
  let var_ids : Map[String, Int32] = Map([])
  let mut obj_name = ""
  let mut section = ""
  let mut in_int = false
  let ensure_var = fn(nm : String) -> Int32 {
    match var_ids.get(nm) {
      Some(id) => id
      None => {
        let kind = if in_int {
          @spec.VarKind::Integer
        } else {
          @spec.VarKind::Continuous
        }
        let id = model.add_var(nm, 0.0, 1.0e12, kind~)
        var_ids[nm] = id
        id
      }
    }
  }
  for raw in text.to_owned().split("\n") {
    let line = raw.trim().to_owned()
    if line.is_empty() || line.has_prefix("*") {
      continue
    }
    let toks = split_ws(line)
    if toks.is_empty() {
      continue
    }
    let head = toks[0]
    if head == "NAME" ||
      head == "ROWS" ||
      head == "COLUMNS" ||
      head == "RHS" ||
      head == "BOUNDS" ||
      head == "QUADOBJ" ||
      head == "ENDATA" {
      section = head
      if head == "ENDATA" {
        break
      }
      continue
    }
    if section == "ROWS" && toks.length() >= 2 {
      let rtype = toks[0]
      let rname = toks[1]
      if rtype == "N" {
        obj_name = rname
      } else {
        let op = match rtype {
          "L" => @spec.RelOp::Le
          "G" => @spec.RelOp::Ge
          "E" => @spec.RelOp::Eq
          _ => raise @spec.InvalidParam("unknown MPS row type: \{rtype}")
        }
        row_ops[rname] = op
        row_idx[rname] = model.constraints.length()
        model.add_constraint(rname, [], op, 0.0)
      }
    } else if section == "COLUMNS" && toks.length() >= 3 {
      if line.contains("'INTORG'") {
        in_int = true
        continue
      }
      if line.contains("'INTEND'") {
        in_int = false
        continue
      }
      let vid = ensure_var(toks[0])
      let mut p = 1
      while p + 1 < toks.length() {
        let rname = toks[p]
        let val = parse_f64(toks[p + 1])
        if rname == obj_name {
          model.set_obj_coeff(vid, model.lin_obj[vid] + val)
        } else {
          match row_idx.get(rname) {
            Some(ri) =>
              model.constraints[ri].terms.push({ var_id: vid, coeff: val, })
            None => ()
          }
        }
        p += 2
      }
    } else if section == "RHS" && toks.length() >= 3 {
      let mut p = 1
      while p + 1 < toks.length() {
        let rname = toks[p]
        let val = parse_f64(toks[p + 1])
        match row_idx.get(rname) {
          Some(ri) => {
            let c = model.constraints[ri]
            model.constraints[ri] = {
              name: c.name,
              terms: c.terms,
              op: c.op,
              rhs: val,
            }
          }
          None => ()
        }
        p += 2
      }
    } else if section == "BOUNDS" && toks.length() >= 3 {
      let btype = toks[0]
      let vid = ensure_var(toks[2])
      let v = model.vars[vid]
      if btype == "BV" {
        model.vars[vid] = {
          id: v.id,
          name: v.name,
          lb: 0.0,
          ub: 1.0,
          kind: @spec.VarKind::Binary,
        }
      } else if toks.length() >= 4 {
        let val = parse_f64(toks[3])
        let (nlb, nub) = match btype {
          "LO" => (val, v.ub)
          "UP" => (v.lb, val)
          "FX" => (val, val)
          _ => (v.lb, v.ub)
        }
        model.vars[vid] = {
          id: v.id,
          name: v.name,
          lb: nlb,
          ub: nub,
          kind: v.kind,
        }
      }
    } else if section == "QUADOBJ" && toks.length() >= 3 {
      let vi = ensure_var(toks[0])
      let vj = ensure_var(toks[1])
      let val = parse_f64(toks[2])
      model.add_quad_obj(vi, vj, val)
    }
  }
  ignore(row_ops)
  model
}

///|
fn ascii_to_bytes(s : String) -> Bytes {
  let out : Array[Byte] = Array(capacity=s.length())
  for ch in s {
    out.push(ch.to_int().to_byte())
  }
  Bytes::from_array(out)
}

///|
fn bytes_to_ascii(data : BytesView) -> String {
  let sb = StringBuilder()
  for b in data {
    sb.write_char(b.to_int().unsafe_to_char())
  }
  sb.to_string()
}

///|
/// Compress an MPS string into gzip bytes (`.mps.gz`) via `moonzip/gzip`.
pub fn write_mps_gz(
  model : @spec.OptModel,
  name~ : String = "MOONOPT",
) -> Bytes {
  let raw = write_mps(model, name~)
  let bytes = ascii_to_bytes(raw)
  @gzip.gzip(bytes[:])
}

///|
/// Decompress gzip bytes (`.mps.gz`) via `moonzip/gzip` and parse into an `@spec.OptModel`.
pub fn read_mps_gz(data : BytesView) -> @spec.OptModel raise @spec.Refused {
  let inflated = @gzip.gunzip(data) catch {
    err => raise @spec.InvalidParam("gunzip failed: \{err}")
  }
  read_mps(bytes_to_ascii(inflated[:]))
}

///|
/// Serialize a model in Conic Benchmark Format (CBF) version 3 header + linear rows.
pub fn write_cbf(model : @spec.OptModel) -> String {
  let sb = StringBuilder()
  sb.write_string("VER\n3\nOBJSENSE\n")
  sb.write_string(
    match model.sense {
      Minimize => "MIN\n"
      Maximize => "MAX\n"
    },
  )
  sb.write_string("VAR\n\{model.vars.length()} 1\nF \{model.vars.length()}\n")
  sb.write_string("OBJACOORD\n")
  let mut nnz_o = 0
  for c in model.lin_obj {
    if c != 0.0 {
      nnz_o += 1
    }
  }
  sb.write_string("\{nnz_o}\n")
  for j = 0; j < model.lin_obj.length(); j = j + 1 {
    if model.lin_obj[j] != 0.0 {
      sb.write_string("\{j} \{model.lin_obj[j]}\n")
    }
  }
  sb.write_string(
    "CON\n\{model.constraints.length()} 1\nL- \{model.constraints.length()}\n",
  )
  sb.write_string("BCOORD\n\{model.constraints.length()}\n")
  for i = 0; i < model.constraints.length(); i = i + 1 {
    sb.write_string("\{i} \{model.constraints[i].rhs}\n")
  }
  sb.to_string()
}

///|
/// Serialize a tiny SDPA sparse format representation for a linear objective & RHS vector.
pub fn write_sdpa(
  m : Int32,
  block_sizes : Array[Int32],
  c_vec : Array[Double],
  entries : Array[(Int32, Int32, Int32, Int32, Double)],
) -> String {
  let sb = StringBuilder()
  sb.write_string("\{m}\n\{block_sizes.length()}\n")
  for i = 0; i < block_sizes.length(); i = i + 1 {
    if i > 0 {
      sb.write_string(" ")
    }
    sb.write_string("\{block_sizes[i]}")
  }
  sb.write_string("\n")
  for i = 0; i < c_vec.length(); i = i + 1 {
    if i > 0 {
      sb.write_string(" ")
    }
    sb.write_string("\{c_vec[i]}")
  }
  sb.write_string("\n")
  for e in entries {
    sb.write_string("\{e.0} \{e.1} \{e.2} \{e.3} \{e.4}\n")
  }
  sb.to_string()
}

///|
/// Serialize a FlatZinc integer-linear decision model header for CP solver interchange.
pub fn write_flatzinc(model : @spec.OptModel) -> String {
  let sb = StringBuilder()
  for v in model.vars {
    let lo = v.lb.to_int()
    let hi = v.ub.to_int()
    sb.write_string("var \{lo}..\{hi}: \{v.name};\n")
  }
  sb.write_string("solve satisfy;\n")
  sb.to_string()
}

///|
/// Serialize a solution vector to `.sol` text format.
pub fn write_sol(model : @spec.OptModel, res : @spec.SolveResult) -> String {
  let sb = StringBuilder()
  sb.write_string("# objective \{res.objective}\n")
  for i = 0; i < model.vars.length() && i < res.x.length(); i = i + 1 {
    sb.write_string("\{model.vars[i].name} \{res.x[i]}\n")
  }
  sb.to_string()
}

///|
/// Parse a `.sol` text file returning `(objective, variable_map)`.
pub fn read_sol(
  text : StringView,
) -> (Double, Map[String, Double]) raise @spec.Refused {
  let mut obj = 0.0
  let vals : Map[String, Double] = Map([])
  for raw in text.to_owned().split("\n") {
    let line = raw.trim().to_owned()
    if line.is_empty() {
      continue
    }
    let toks = split_ws(line)
    if toks.length() >= 3 && toks[0] == "#" && toks[1] == "objective" {
      obj = parse_f64(toks[2])
      continue
    }
    if line.has_prefix("#") {
      continue
    }
    if toks.length() >= 2 {
      vals[toks[0]] = parse_f64(toks[1])
    }
  }
  (obj, vals)
}

///|
/// Serialize basic/nonbasic status tags (`B`/`L`/`U`) to `.bas` format.
pub fn write_bas(
  col_status : Array[String],
  row_status : Array[String],
) -> String {
  let sb = StringBuilder()
  sb.write_string("COLUMNS\n")
  for i = 0; i < col_status.length(); i = i + 1 {
    sb.write_string("\{i} \{col_status[i]}\n")
  }
  sb.write_string("ROWS\n")
  for i = 0; i < row_status.length(); i = i + 1 {
    sb.write_string("\{i} \{row_status[i]}\n")
  }
  sb.write_string("END\n")
  sb.to_string()
}

///|
/// Parse a `.bas` basis file returning `(col_status, row_status)`.
pub fn read_bas(text : StringView) -> (Array[String], Array[String]) {
  let cols : Array[String] = []
  let rows : Array[String] = []
  let mut section = ""
  for raw in text.to_owned().split("\n") {
    let line = raw.trim().to_owned()
    if line == "COLUMNS" || line == "ROWS" || line == "END" {
      section = line
      continue
    }
    let toks = split_ws(line)
    if toks.length() >= 2 {
      if section == "COLUMNS" {
        cols.push(toks[1])
      } else if section == "ROWS" {
        rows.push(toks[1])
      }
    }
  }
  (cols, rows)
}
