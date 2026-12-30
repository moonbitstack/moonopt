///|
/// Open cone contract unifying zero, nonnegative, SOC, rotated SOC, exponential, power, and PSD cones.
pub(open) trait Cone {
  fn dim(Self) -> Int32
  fn degree(Self) -> Int32
  fn project(Self, ArrayView[Double]) -> Array[Double]
  fn in_cone(Self, ArrayView[Double], tol~ : Double) -> Bool
  fn step_to_boundary(Self, ArrayView[Double], ArrayView[Double]) -> Double
}

///|
/// Zero cone `{x : x = 0}` representing linear equality constraints.
#derive(Eq, Debug)
pub(all) struct ZeroCone {
  n : Int32
}

///|
/// Construct a zero cone of dimension `n`.
pub fn ZeroCone::new(n : Int32) -> ZeroCone {
  { n, }
}

///|
pub impl Cone for ZeroCone with fn dim(self) {
  self.n
}

///|
pub impl Cone for ZeroCone with fn degree(_self) {
  0
}

///|
pub impl Cone for ZeroCone with fn project(self, _x) {
  Array::make(self.n, 0.0)
}

///|
pub impl Cone for ZeroCone with fn in_cone(_self, x, tol~) {
  for v in x {
    if v.abs() > tol {
      return false
    }
  }
  true
}

///|
pub impl Cone for ZeroCone with fn step_to_boundary(_self, _x, _dx) {
  1.0
}

///|
/// Non-negative orthant `{x : x >= 0}`.
#derive(Eq, Debug)
pub(all) struct NonNegCone {
  n : Int32
}

///|
/// Construct a non-negative orthant of dimension `n`.
pub fn NonNegCone::new(n : Int32) -> NonNegCone {
  { n, }
}

///|
pub impl Cone for NonNegCone with fn dim(self) {
  self.n
}

///|
pub impl Cone for NonNegCone with fn degree(self) {
  self.n
}

///|
pub impl Cone for NonNegCone with fn project(_self, x) {
  Array::makei(x.length(), fn(i) { if x[i] > 0.0 { x[i] } else { 0.0 } })
}

///|
pub impl Cone for NonNegCone with fn in_cone(_self, x, tol~) {
  for v in x {
    if v < -tol {
      return false
    }
  }
  true
}

///|
pub impl Cone for NonNegCone with fn step_to_boundary(_self, x, dx) {
  let mut alpha = 1.0e30
  for i = 0; i < x.length() && i < dx.length(); i = i + 1 {
    if dx[i] < 0.0 {
      let a = -x[i] / dx[i]
      if a < alpha {
        alpha = a
      }
    }
  }
  alpha
}

///|
/// Second-order (Lorentz) cone `{(t, u) : ||u||_2 <= t}`.
#derive(Eq, Debug)
pub(all) struct SecondOrderCone {
  n : Int32
}

///|
/// Construct a second-order cone of total dimension `n` (`t` plus `n - 1` tail entries).
pub fn SecondOrderCone::new(n : Int32) -> SecondOrderCone {
  { n, }
}

///|
pub impl Cone for SecondOrderCone with fn dim(self) {
  self.n
}

///|
pub impl Cone for SecondOrderCone with fn degree(_self) {
  1
}

///|
pub impl Cone for SecondOrderCone with fn project(_self, x) {
  let n = x.length()
  if n == 0 {
    return []
  }
  let t = x[0]
  let mut norm2 = 0.0
  for i = 1; i < n; i = i + 1 {
    norm2 += x[i] * x[i]
  }
  let u_norm = norm2.sqrt()
  if u_norm <= t {
    return Array::makei(n, fn(i) { x[i] })
  }
  if u_norm <= -t {
    return Array::make(n, 0.0)
  }
  let scale = 0.5 * (1.0 + t / u_norm)
  Array::makei(n, fn(i) { if i == 0 { scale * u_norm } else { scale * x[i] } })
}

///|
pub impl Cone for SecondOrderCone with fn in_cone(_self, x, tol~) {
  if x.is_empty() {
    return true
  }
  let mut norm2 = 0.0
  for i = 1; i < x.length(); i = i + 1 {
    norm2 += x[i] * x[i]
  }
  norm2.sqrt() <= x[0] + tol
}

///|
pub impl Cone for SecondOrderCone with fn step_to_boundary(_self, x, dx) {
  if x.is_empty() {
    return 1.0e30
  }
  let mut xx = x[0] * x[0]
  let mut xd = x[0] * dx[0]
  let mut dd = dx[0] * dx[0]
  for i = 1; i < x.length() && i < dx.length(); i = i + 1 {
    xx -= x[i] * x[i]
    xd -= x[i] * dx[i]
    dd -= dx[i] * dx[i]
  }
  let mut alpha = 1.0e30
  if dx[0] < 0.0 {
    let a = -x[0] / dx[0]
    if a < alpha {
      alpha = a
    }
  }
  let disc = xd * xd - dd * xx
  if dd.abs() > 1.0e-18 && disc >= 0.0 {
    let r1 = (-xd - disc.sqrt()) / dd
    let r2 = (-xd + disc.sqrt()) / dd
    if r1 >= 0.0 && r1 < alpha {
      alpha = r1
    }
    if r2 >= 0.0 && r2 < alpha {
      alpha = r2
    }
  }
  alpha
}

///|
/// Rotated second-order cone `{(u, v, w) : u >= 0, v >= 0, 2*u*v >= ||w||_2^2}`.
#derive(Eq, Debug)
pub(all) struct RotatedSocCone {
  n : Int32
}

///|
/// Construct a rotated second-order cone of dimension `n >= 3`.
pub fn RotatedSocCone::new(n : Int32) -> RotatedSocCone {
  { n, }
}

///|
pub impl Cone for RotatedSocCone with fn dim(self) {
  self.n
}

///|
pub impl Cone for RotatedSocCone with fn degree(_self) {
  1
}

///|
pub impl Cone for RotatedSocCone with fn project(_self, x) {
  let n = x.length()
  if n < 3 {
    return Array::makei(n, fn(i) { x[i] })
  }
  let inv_s2 = 1.0 / 2.0.sqrt()
  let y = Array::makei(n, fn(i) {
    if i == 0 {
      (x[0] + x[1]) * inv_s2
    } else if i == 1 {
      (x[0] - x[1]) * inv_s2
    } else {
      x[i]
    }
  })
  let py = Cone::project(SecondOrderCone::new(n), y[:])
  Array::makei(n, fn(i) {
    if i == 0 {
      (py[0] + py[1]) * inv_s2
    } else if i == 1 {
      (py[0] - py[1]) * inv_s2
    } else {
      py[i]
    }
  })
}

///|
pub impl Cone for RotatedSocCone with fn in_cone(_self, x, tol~) {
  if x.length() < 3 {
    return false
  }
  let mut w2 = 0.0
  for i = 2; i < x.length(); i = i + 1 {
    w2 += x[i] * x[i]
  }
  x[0] >= -tol && x[1] >= -tol && 2.0 * x[0] * x[1] + tol >= w2
}

///|
pub impl Cone for RotatedSocCone with fn step_to_boundary(_self, x, dx) {
  let inv_s2 = 1.0 / 2.0.sqrt()
  let y = Array::makei(x.length(), fn(i) {
    if i == 0 {
      (x[0] + x[1]) * inv_s2
    } else if i == 1 {
      (x[0] - x[1]) * inv_s2
    } else {
      x[i]
    }
  })
  let dy = Array::makei(dx.length(), fn(i) {
    if i == 0 {
      (dx[0] + dx[1]) * inv_s2
    } else if i == 1 {
      (dx[0] - dx[1]) * inv_s2
    } else {
      dx[i]
    }
  })
  Cone::step_to_boundary(SecondOrderCone::new(x.length()), y[:], dy[:])
}
