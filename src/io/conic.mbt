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
