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
pub impl Cone for ExpCone with fn project(self, v) {
  if Cone::in_cone(self, v, tol=1.0e-12) {
    return Array::makei(3, fn(i) { v[i] })
  }
  // Safe boundary clamping for closure edge cases
  let (x, y, z) = (v[0], v[1], v[2])
  if y <= 0.0 && z >= 0.0 && x <= 0.0 {
    return [x, 0.0, z]
  }
  let y_p = if y > 1.0e-9 { y } else { 1.0e-9 }
  let z_p = y_p * @math.exp(if x / y_p < 40.0 { x / y_p } else { 40.0 })
  [x, y_p, if z > z_p { z } else { z_p }]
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
pub impl Cone for PowerCone with fn project(self, v) {
  if Cone::in_cone(self, v, tol=1.0e-12) {
    return Array::makei(3, fn(i) { v[i] })
  }
  let xp = if v[0] > 0.0 { v[0] } else { 0.0 }
  let yp = if v[1] > 0.0 { v[1] } else { 0.0 }
  let lim = @math.pow(xp, self.alpha) * @math.pow(yp, 1.0 - self.alpha)
  let zp = if v[2] > lim { lim } else if v[2] < -lim { -lim } else { v[2] }
  [xp, yp, zp]
}

///|
pub impl Cone for PowerCone with fn step_to_boundary(_self, _x, _dx) {
  1.0
}

///|
/// Jacobi eigendecomposition of a real symmetric `n x n` matrix.
/// Returns `(eigenvalues, eigenvectors_columns)`.
pub fn jacobi_eigh(
  mat : Array[Array[Double]],
  max_sweeps~ : Int32 = 50,
  tol~ : Double = 1.0e-12,
) -> (Array[Double], Array[Array[Double]]) {
  let n = mat.length()
  let a : Array[Array[Double]] = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { 0.5 * (mat[i][j] + mat[j][i]) })
  })
  let v : Array[Array[Double]] = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { if i == j { 1.0 } else { 0.0 } })
  })
  for _sw = 0; _sw < max_sweeps; _sw = _sw + 1 {
    let mut max_off = 0.0
    for p = 0; p < n; p = p + 1 {
      for q = p + 1; q < n; q = q + 1 {
        let apq = a[p][q].abs()
        if apq > max_off {
          max_off = apq
        }
        if apq > tol {
          let diff = a[q][q] - a[p][p]
          let t = if apq * 1.0e14 < diff.abs() {
            a[p][q] / diff
          } else {
            let theta = 0.5 * diff / a[p][q]
            let sign = if theta >= 0.0 { 1.0 } else { -1.0 }
            sign / (theta.abs() + (1.0 + theta * theta).sqrt())
          }
          let c = 1.0 / (1.0 + t * t).sqrt()
          let s = t * c
          let app = a[p][p]
          let aqq = a[q][q]
          let apq_v = a[p][q]
          a[p][p] = app - t * apq_v
          a[q][q] = aqq + t * apq_v
          a[p][q] = 0.0
          a[q][p] = 0.0
          for r = 0; r < n; r = r + 1 {
            if r != p && r != q {
              let arp = a[r][p]
              let arq = a[r][q]
              a[r][p] = c * arp - s * arq
              a[p][r] = a[r][p]
              a[r][q] = s * arp + c * arq
              a[q][r] = a[r][q]
            }
            let vrp = v[r][p]
            let vrq = v[r][q]
            v[r][p] = c * vrp - s * vrq
            v[r][q] = s * vrp + c * vrq
          }
        }
      }
    }
    if max_off <= tol {
      break
    }
  }
  let evals = Array::makei(n, fn(i) { a[i][i] })
  (evals, v)
}

///|
/// Symmetric positive semidefinite matrix cone (`n x n` row-major flattened representation).
#derive(Eq, Debug)
pub(all) struct PsdCone {
  n : Int32
}

///|
/// Construct a positive semidefinite cone for `n x n` matrices.
pub fn PsdCone::new(n : Int32) -> PsdCone {
  { n, }
}

///|
pub impl Cone for PsdCone with fn dim(self) {
  self.n * self.n
}

///|
pub impl Cone for PsdCone with fn degree(self) {
  self.n
}

///|
pub impl Cone for PsdCone with fn project(self, flat) {
  let n = self.n
  let mat : Array[Array[Double]] = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { flat[i * n + j] })
  })
  let (evals, evecs) = jacobi_eigh(mat)
  let out = Array::make(n * n, 0.0)
  for k = 0; k < n; k = k + 1 {
    if evals[k] > 0.0 {
      for i = 0; i < n; i = i + 1 {
        for j = 0; j < n; j = j + 1 {
          out[i * n + j] += evals[k] * evecs[i][k] * evecs[j][k]
        }
      }
    }
  }
  out
}

///|
pub impl Cone for PsdCone with fn in_cone(self, flat, tol~) {
  let n = self.n
  let mat : Array[Array[Double]] = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { flat[i * n + j] })
  })
  let (evals, _) = jacobi_eigh(mat)
  for e in evals {
    if e < -tol {
      return false
    }
  }
  true
}

///|
pub impl Cone for PsdCone with fn step_to_boundary(_self, _x, _dx) {
  1.0
}
