///|
/// Disciplined Geometric Programming (DGP) expression over positive variables.
#derive(Eq, Debug)
pub(all) enum DgpExpr {
  PosConst(Double)
  PosVar(String)
  Monomial(Double, Array[(String, Double)])
  Posynomial(Array[DgpExpr])
  Prod(DgpExpr, DgpExpr)
  Pow(DgpExpr, Double)
}

///|
/// Return `true` when every constant is strictly positive and powers are valid for DGP.
pub fn DgpExpr::is_dgp(self : DgpExpr) -> Bool {
  match self {
    PosConst(c) => c > 0.0
    PosVar(_) => true
    Monomial(c, _) => c > 0.0
    Posynomial(terms) => {
      if terms.is_empty() {
        return false
      }
      for t in terms {
        if !t.is_dgp() {
          return false
        }
      }
      true
    }
    Prod(a, b) => a.is_dgp() && b.is_dgp()
    Pow(inner, p) =>
      match inner {
        PosConst(_) | PosVar(_) | Monomial(_, _) => inner.is_dgp()
        _ => p >= 0.0 && inner.is_dgp()
      }
  }
}

///|
/// Evaluate a `DgpExpr` at positive variable bindings `env` (or log-transformed variables via `lower_log_exp`).
pub fn DgpExpr::lower_log_exp(
  self : DgpExpr,
  log_env : Map[String, Double],
) -> Double raise @spec.Refused {
  match self {
    PosConst(c) => {
      if c <= 0.0 {
        raise @spec.InvalidParam("DGP constant must be strictly positive")
      }
      @math.ln(c)
    }
    PosVar(name) =>
      match log_env.get(name) {
        Some(lv) => lv
        None => raise @spec.InvalidParam("missing DGP variable: \{name}")
      }
    Monomial(c, powers) => {
      if c <= 0.0 {
        raise @spec.InvalidParam("DGP monomial coefficient must be positive")
      }
      let mut acc = @math.ln(c)
      for pair in powers {
        let (vname, p) = pair
        let lv = match log_env.get(vname) {
          Some(v) => v
          None => raise @spec.InvalidParam("missing DGP variable: \{vname}")
        }
        acc += p * lv
      }
      acc
    }
    Posynomial(terms) => {
      if terms.is_empty() {
        raise @spec.InvalidParam("DGP posynomial requires >= 1 term")
      }
      let logs : Array[Double] = Array(capacity=terms.length())
      let mut m = -1.0e300
      for t in terms {
        let lv = t.lower_log_exp(log_env)
        logs.push(lv)
        if lv > m {
          m = lv
        }
      }
      let mut sum = 0.0
      for lv in logs {
        sum += @math.exp(lv - m)
      }
      m + @math.ln(sum)
    }
    Prod(a, b) => a.lower_log_exp(log_env) + b.lower_log_exp(log_env)
    Pow(inner, p) => p * inner.lower_log_exp(log_env)
  }
}

///|
/// Quasi-convexity curvature tag for Disciplined Quasiconvex Programming (DQCP).
#derive(Eq, Debug)
pub(all) enum DqcpKind {
  Quasiconvex
  Quasiconcave
  Quasilinear
  Unknown
}

///|
/// Check whether a rational ratio `num / den` with positive denominator is quasiconvex.
pub fn is_quasiconvex_ratio(
  num : DcpExpr,
  den : DcpExpr,
  den_positive~ : Bool = true,
) -> DqcpKind {
  if !den_positive {
    return Unknown
  }
  let nk = num.curvature()
  let dk = den.curvature()
  match (nk, dk) {
    (Constant | Affine, Constant | Affine) => Quasilinear
    (Constant | Affine | Convex, Constant | Affine) => Quasiconvex
    (Constant | Affine | Concave, Constant | Affine) => Quasiconcave
    _ => Unknown
  }
}

///|
/// Bisection solver for DQCP level-set minimization given a monotone feasibility oracle.
pub fn solve_dqcp_bisection(
  feasible_at : (Double) -> Bool,
  lo : Double,
  hi : Double,
  tol~ : Double = 1.0e-7,
  max_iter~ : Int32 = 80,
) -> Double {
  let mut l = lo
  let mut r = hi
  for _it = 0; _it < max_iter && r - l > tol; _it = _it + 1 {
    let mid = 0.5 * (l + r)
    if feasible_at(mid) {
      r = mid
    } else {
      l = mid
    }
  }
  r
}
