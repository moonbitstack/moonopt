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
