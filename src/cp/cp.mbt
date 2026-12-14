///|
/// Run a raw SMT-LIB2 constraint problem via `moonsmt`.
pub fn solve_cp_smt(smt2 : StringView) -> Result[Array[String], String] {
  let out = @moonsmt.solve_smt2(smt2) catch {
    err => return Err(Show::to_string(err))
  }
  Ok(out)
}

///|
/// Encode integer-linear feasibility problem in SMT-LIB2 (`QF_LIA`) and check satisfiability.
pub fn check_int_lin_sat(
  vars : Array[(String, Int32, Int32)],
  constraints : Array[(Array[(String, Int32)], @spec.RelOp, Int32)],
) -> Result[Bool, String] {
  let buf = StringBuilder()
  buf.write_string("(set-logic QF_LIA)\n")
  for v in vars {
    let (name, lb, ub) = v
    buf.write_string("(declare-const ")
    buf.write_string(name)
    buf.write_string(" Int)\n")
    buf.write_string("(assert (>= ")
    buf.write_string(name)
    buf.write_string(" ")
    buf.write_string(lb.to_string())
    buf.write_string("))\n")
    buf.write_string("(assert (<= ")
    buf.write_string(name)
    buf.write_string(" ")
    buf.write_string(ub.to_string())
    buf.write_string("))\n")
  }
  for c in constraints {
    let (terms, op, rhs) = c
    let op_str = match op {
      @spec.RelOp::Le => "<="
      @spec.RelOp::Eq => "="
      @spec.RelOp::Ge => ">="
    }
    buf.write_string("(assert (")
    buf.write_string(op_str)
    buf.write_string(" (+ 0")
    for t in terms {
      let (vname, coeff) = t
      buf.write_string(" (* ")
      buf.write_string(coeff.to_string())
      buf.write_string(" ")
      buf.write_string(vname)
      buf.write_string(")")
    }
    buf.write_string(") ")
    buf.write_string(rhs.to_string())
    buf.write_string("))\n")
  }
  buf.write_string("(check-sat)\n")
  let lines = @moonsmt.solve_smt2(buf.to_string()) catch {
    err => return Err(Show::to_string(err))
  }
  for line in lines {
    if line == "sat" {
      return Ok(true)
    }
    if line == "unsat" {
      return Ok(false)
    }
  }
  Err("Unexpected SMT output")
}
