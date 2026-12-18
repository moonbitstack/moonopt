///|
/// Original-model feasibility report measured on a candidate point.
#derive(Eq, Debug)
pub(all) struct VerifyReport {
  primal_feasible : Bool
  max_bound_viol : Double
  max_row_viol : Double
  integrality_viol : Double
  valid : Bool
}

///|
fn abs_d(x : Double) -> Double {
  if x < 0.0 {
    -x
  } else {
    x
  }
}

///|
/// Substitute `x` into `model` and measure bound, row and integrality violations.
pub fn verify_solution(
  model : @spec.OptModel,
  x : Array[Double],
  tol~ : Double = 1.0e-6,
) -> VerifyReport {
  if x.length() != model.vars.length() {
    return {
      primal_feasible: false,
      max_bound_viol: 1.0e30,
      max_row_viol: 1.0e30,
      integrality_viol: 1.0e30,
      valid: false,
    }
  }
  let mut max_bound_viol = 0.0
  let mut integrality_viol = 0.0
  for i = 0; i < model.vars.length(); i = i + 1 {
    let v = model.vars[i]
    let xi = x[i]
    if xi < v.lb {
      let d = v.lb - xi
      if d > max_bound_viol {
        max_bound_viol = d
      }
    }
    if xi > v.ub {
      let d = xi - v.ub
      if d > max_bound_viol {
        max_bound_viol = d
      }
    }
    match v.kind {
      @spec.VarKind::Integer | @spec.VarKind::Binary => {
        let r = xi.round()
        let d = abs_d(xi - r)
        if d > integrality_viol {
          integrality_viol = d
        }
      }
      @spec.VarKind::Continuous => ()
    }
  }
  let mut max_row_viol = 0.0
  for c in model.constraints {
    let mut lhs = 0.0
    for t in c.terms {
      if t.var_id >= 0 && t.var_id < x.length() {
        lhs += t.coeff * x[t.var_id]
      }
    }
    let viol = match c.op {
      @spec.RelOp::Le => if lhs > c.rhs { lhs - c.rhs } else { 0.0 }
      @spec.RelOp::Ge => if lhs < c.rhs { c.rhs - lhs } else { 0.0 }
      @spec.RelOp::Eq => abs_d(lhs - c.rhs)
    }
    if viol > max_row_viol {
      max_row_viol = viol
    }
  }
  let primal_feasible = max_bound_viol <= tol &&
    max_row_viol <= tol &&
    integrality_viol <= tol
  {
    primal_feasible,
    max_bound_viol,
    max_row_viol,
    integrality_viol,
    valid: primal_feasible,
  }
}
