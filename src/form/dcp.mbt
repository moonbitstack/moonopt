///|
/// Symbolic curvature classification for Disciplined Convex Programming (DCP).
#derive(Eq, Debug)
pub(all) enum Curvature {
  Constant
  Affine
  Convex
  Concave
  Unknown
}

///|
/// Symbolic sign classification for DCP composition rules.
#derive(Eq, Debug)
pub(all) enum Sign {
  Zero
  NonNeg
  NonPos
  Unknown
}

///|
/// Symbolic expression AST checked statically for DCP convexity before lowering to a solver.
#derive(Eq, Debug)
pub(all) enum DcpExpr {
  Const(Double)
  Var(String)
  Add(DcpExpr, DcpExpr)
  Scale(Double, DcpExpr)
  Abs(DcpExpr)
  Square(DcpExpr)
  Exp(DcpExpr)
  Log(DcpExpr)
  Max(DcpExpr, DcpExpr)
  Min(DcpExpr, DcpExpr)
}

///|
/// Infer the symbolic sign of a `DcpExpr`.
pub fn DcpExpr::sign(self : DcpExpr) -> Sign {
  match self {
    Const(v) => if v == 0.0 { Zero } else if v > 0.0 { NonNeg } else { NonPos }
    Var(_) => Unknown
    Abs(_) | Square(_) | Exp(_) => NonNeg
    Log(_) => Unknown
    Scale(c, inner) => {
      let s = inner.sign()
      if c == 0.0 || s == Zero {
        Zero
      } else if c > 0.0 {
        s
      } else if s == NonNeg {
        NonPos
      } else if s == NonPos {
        NonNeg
      } else {
        Unknown
      }
    }
    Add(a, b) => {
      let sa = a.sign()
      let sb = b.sign()
      if sa == Zero {
        sb
      } else if sb == Zero {
        sa
      } else if sa == sb {
        sa
      } else {
        Unknown
      }
    }
    Max(a, b) => {
      let sa = a.sign()
      let sb = b.sign()
      if sa == NonNeg || sb == NonNeg {
        NonNeg
      } else if sa == NonPos && sb == NonPos {
        NonPos
      } else {
        Unknown
      }
    }
    Min(a, b) => {
      let sa = a.sign()
      let sb = b.sign()
      if sa == NonPos || sb == NonPos {
        NonPos
      } else if sa == NonNeg && sb == NonNeg {
        NonNeg
      } else {
        Unknown
      }
    }
  }
}

///|
fn combine_curv(a : Curvature, b : Curvature) -> Curvature {
  match (a, b) {
    (Constant, x) | (x, Constant) => x
    (Affine, x) | (x, Affine) => x
    (Convex, Convex) => Convex
    (Concave, Concave) => Concave
    _ => Unknown
  }
}

///|
/// Infer the symbolic curvature of a `DcpExpr` using standard DCP composition rules.
pub fn DcpExpr::curvature(self : DcpExpr) -> Curvature {
  match self {
    Const(_) => Constant
    Var(_) => Affine
    Scale(c, inner) => {
      let k = inner.curvature()
      if c == 0.0 {
        Constant
      } else if c > 0.0 {
        k
      } else {
        match k {
          Constant => Constant
          Affine => Affine
          Convex => Concave
          Concave => Convex
          Unknown => Unknown
        }
      }
    }
    Add(a, b) => combine_curv(a.curvature(), b.curvature())
    Abs(inner) =>
      match inner.curvature() {
        Constant => Constant
        Affine => Convex
        Convex => if inner.sign() == NonNeg { Convex } else { Unknown }
        Concave => if inner.sign() == NonPos { Convex } else { Unknown }
        Unknown => Unknown
      }
    Square(inner) =>
      match inner.curvature() {
        Constant => Constant
        Affine => Convex
        Convex => if inner.sign() == NonNeg { Convex } else { Unknown }
        Concave => if inner.sign() == NonPos { Convex } else { Unknown }
        Unknown => Unknown
      }
    Exp(inner) =>
      match inner.curvature() {
        Constant => Constant
        Affine | Convex => Convex
        _ => Unknown
      }
    Log(inner) =>
      match inner.curvature() {
        Constant => Constant
        Affine | Concave => Concave
        _ => Unknown
      }
    Max(a, b) => {
      let ka = a.curvature()
      let kb = b.curvature()
      match (ka, kb) {
        (Constant, Constant) => Constant
        (Constant | Affine | Convex, Constant | Affine | Convex) => Convex
        _ => Unknown
      }
    }
    Min(a, b) => {
      let ka = a.curvature()
      let kb = b.curvature()
      match (ka, kb) {
        (Constant, Constant) => Constant
        (Constant | Affine | Concave, Constant | Affine | Concave) => Concave
        _ => Unknown
      }
    }
  }
}

///|
/// Return `true` when `self` satisfies DCP rules (curvature is not `Unknown`).
pub fn DcpExpr::is_dcp(self : DcpExpr) -> Bool {
  self.curvature() != Unknown
}

///|
fn curv_label(c : Curvature) -> String {
  match c {
    Constant => "Constant"
    Affine => "Affine"
    Convex => "Convex"
    Concave => "Concave"
    Unknown => "Unknown"
  }
}

///|
/// Verify statically that minimizing `self` is a valid convex program; raises `NonConvex` otherwise.
pub fn DcpExpr::check_minimize(self : DcpExpr) -> Unit raise @spec.Refused {
  match self.curvature() {
    Constant | Affine | Convex => ()
    other =>
      raise @spec.NonConvex(
        "cannot minimize expression with curvature " + curv_label(other),
      )
  }
}

///|
/// Verify statically that maximizing `self` is a valid concave program; raises `NonConvex` otherwise.
pub fn DcpExpr::check_maximize(self : DcpExpr) -> Unit raise @spec.Refused {
  match self.curvature() {
    Constant | Affine | Concave => ()
    other =>
      raise @spec.NonConvex(
        "cannot maximize expression with curvature " + curv_label(other),
      )
  }
}
