///|
/// Primal exponential cone `cl{(x, y, z) : y > 0, y * exp(x / y) <= z}`.
#derive(Eq, Debug)
pub(all) struct ExpCone {}

///|
/// Construct the 3D primal exponential cone.
pub fn ExpCone::new() -> ExpCone {
  ExpCone::{ }
}

///|
pub impl Cone for ExpCone with fn dim(_self) {
  3
}

///|
pub impl Cone for ExpCone with fn degree(_self) {
  3
}

///|
pub impl Cone for ExpCone with fn in_cone(_self, v, tol~) {
  if v.length() != 3 {
    return false
  }
  let (x, y, z) = (v[0], v[1], v[2])
  if y > tol {
    y * @math.exp(x / y) <= z + tol
  } else if y.abs() <= tol {
    x <= tol && z >= -tol
  } else {
    false
  }
}

///|
fn in_exp_dual(w : ArrayView[Double], tol : Double) -> Bool {
  if w.length() != 3 {
    return false
  }
  let (u, v, t) = (w[0], w[1], w[2])
  if u < -tol {
    -u * @math.exp(v / u - 1.0) <= t + tol
  } else if u.abs() <= tol {
    v >= -tol && t >= -tol
  } else {
    false
  }
}

///|
/// Exact Euclidean projection onto the 3D primal exponential cone via Friberg's 1D KKT root solver.
fn exp_cone_project_exact(v : ArrayView[Double]) -> Array[Double] {
  let (v0, v1, v2) = (v[0], v[1], v[2])
  if in_exp_dual([-v0, -v1, -v2][:], 1.0e-12) {
    return [0.0, 0.0, 0.0]
  }
  if v0 <= 0.0 && v1 <= 0.0 {
    return [v0, 0.0, if v2 > 0.0 { v2 } else { 0.0 }]
  }
  // Feasibility bracket for r = x / y requiring:
  //   y(r) > 0  <=>  (r - 1)*v0 + v1 > 0
  //   lam(r) > 0 <=> v0 - r*v1 > 0
  let mut r_lo = -60.0
  let mut r_hi = 60.0
  if v0 > 0.0 {
    let b = 1.0 - v1 / v0
    if b > r_lo {
      r_lo = b
    }
  } else if v0 < 0.0 {
    let b = 1.0 - v1 / v0
    if b < r_hi {
      r_hi = b
    }
  }
  if v1 > 0.0 {
    let b = v0 / v1
    if b < r_hi {
      r_hi = b
    }
  } else if v1 < 0.0 {
    let b = v0 / v1
    if b > r_lo {
      r_lo = b
    }
  }
  let g = fn(r : Double) -> Double {
    let er = @math.exp(
      if r > 60.0 {
        60.0
      } else if r < -60.0 {
        -60.0
      } else {
        r
      },
    )
    let inv_er = @math.exp(
      if r > 60.0 {
        -60.0
      } else if r < -60.0 {
        60.0
      } else {
        -r
      },
    )
    let d = r * r - r + 1.0
    er * ((r - 1.0) * v0 + v1) - v2 * d - inv_er * (v0 - r * v1)
  }
  let mut a = r_lo + 1.0e-12
  let mut b = r_hi - 1.0e-12
  if a >= b {
    let yp = if v1 > 0.0 { v1 } else { 0.0 }
    return [if v0 < 0.0 { v0 } else { 0.0 }, yp, if v2 > yp { v2 } else { yp }]
  }
  // Narrow bracket where g crosses zero (g is strictly increasing in r).
  let mut ga = g(a)
  let mut gb = g(b)
  for it = 0; it < 100 && b - a > 1.0e-14; it = it + 1 {
    let mid = 0.5 * (a + b)
    let gm = g(mid)
    if gm < 0.0 {
      a = mid
      ga = gm
    } else {
      b = mid
      gb = gm
    }
  }
  ignore(ga)
  ignore(gb)
  let r = 0.5 * (a + b)
  let d = r * r - r + 1.0
  let y = ((r - 1.0) * v0 + v1) / d
  let x = r * y
  let z = y * @math.exp(r)
  [x, y, z]
}

///|
pub impl Cone for ExpCone with fn project(self, v) {
  if Cone::in_cone(self, v, tol=1.0e-12) {
    return Array::makei(3, fn(i) { v[i] })
  }
  exp_cone_project_exact(v)
}

///|
pub impl Cone for ExpCone with fn step_to_boundary(_self, _x, _dx) {
  1.0
}

///|
/// Three-dimensional primal power cone `{(x, y, z) : x >= 0, y >= 0, x^a * y^(1-a) >= |z|}`.
#derive(Eq, Debug)
pub(all) struct PowerCone {
  alpha : Double
}

///|
/// Construct a power cone with exponent `alpha` in `(0, 1)`.
pub fn PowerCone::new(alpha : Double) -> PowerCone {
  { alpha, }
}

///|
pub impl Cone for PowerCone with fn dim(_self) {
  3
}

///|
pub impl Cone for PowerCone with fn degree(_self) {
  3
}

///|
pub impl Cone for PowerCone with fn in_cone(self, v, tol~) {
  if v.length() != 3 {
    return false
  }
  let (x, y, z) = (v[0], v[1], v[2])
  if x < -tol || y < -tol {
    return false
  }
  let xp = if x > 0.0 { x } else { 0.0 }
  let yp = if y > 0.0 { y } else { 0.0 }
  @math.pow(xp, self.alpha) * @math.pow(yp, 1.0 - self.alpha) + tol >= z.abs()
}

///|
fn in_power_dual(alpha : Double, w : ArrayView[Double], tol : Double) -> Bool {
  if w.length() != 3 {
    return false
  }
  let (u, v, t) = (w[0], w[1], w[2])
  if u < -tol || v < -tol {
    return false
  }
  let up = if u > 0.0 { u / alpha } else { 0.0 }
  let vp = if v > 0.0 { v / (1.0 - alpha) } else { 0.0 }
  @math.pow(up, alpha) * @math.pow(vp, 1.0 - alpha) + tol >= t.abs()
}

///|
/// Exact Euclidean projection onto the 3D primal power cone via 1D KKT bisection.
pub impl Cone for PowerCone with fn project(self, v) {
  if Cone::in_cone(self, v, tol=1.0e-12) {
    return Array::makei(3, fn(i) { v[i] })
  }
  let a = self.alpha
  let b = 1.0 - a
  let (x0, y0, z0_raw) = (v[0], v[1], v[2])
  if in_power_dual(a, [-x0, -y0, -z0_raw][:], 1.0e-12) {
    return [0.0, 0.0, 0.0]
  }
  if z0_raw.abs() <= 1.0e-15 {
    return [
      if x0 > 0.0 {
        x0
      } else {
        0.0
      },
      if y0 > 0.0 {
        y0
      } else {
        0.0
      },
      0.0,
    ]
  }
  let z_sign = if z0_raw >= 0.0 { 1.0 } else { -1.0 }
  let z0 = z0_raw.abs()
  let phi = fn(r : Double) -> Double {
    let lam = z0 - r
    let x = 0.5 * (x0 + (x0 * x0 + 4.0 * a * lam * r).sqrt())
    let y = 0.5 * (y0 + (y0 * y0 + 4.0 * b * lam * r).sqrt())
    @math.pow(x, a) * @math.pow(y, b) - r
  }
  let mut lo = 0.0
  let mut hi = z0
  for it = 0; it < 90 && hi - lo > 1.0e-14; it = it + 1 {
    let mid = 0.5 * (lo + hi)
    if phi(mid) >= 0.0 {
      lo = mid
    } else {
      hi = mid
    }
  }
  let r = 0.5 * (lo + hi)
  let lam = z0 - r
  let x = 0.5 * (x0 + (x0 * x0 + 4.0 * a * lam * r).sqrt())
  let y = 0.5 * (y0 + (y0 * y0 + 4.0 * b * lam * r).sqrt())
  [x, y, z_sign * r]
}

///|
pub impl Cone for PowerCone with fn step_to_boundary(_self, _x, _dx) {
  1.0
}
