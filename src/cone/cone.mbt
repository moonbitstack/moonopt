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

///|
/// Log-barrier value, gradient, Hessian, and 3rd-order directional derivative for asymmetric cones.
#derive(Debug)
pub(all) struct BarrierEval {
  value : Double
  grad : Array[Double]
  hess : Array[Array[Double]]
  third_order_dir : Array[Double]
}

///|
/// Evaluate the primal exponential cone log-barrier `f(s) = -ln(y ln(z/y) - x) - ln(y) - ln(z)`
/// along with its exact gradient, Hessian, and 3rd-order directional derivative `(D^3 f[ds])[ds]`.
pub fn exp_barrier_eval(
  s : ArrayView[Double],
  ds : ArrayView[Double],
) -> BarrierEval {
  let (x, y, z) = (s[0], s[1], s[2])
  let (dx, dy, dz) = (ds[0], ds[1], ds[2])
  let l = @math.ln(z / y)
  let psi = y * l - x
  let inv_psi = 1.0 / psi
  let inv_psi2 = inv_psi * inv_psi
  let inv_psi3 = inv_psi2 * inv_psi
  let value = -@math.ln(psi) - @math.ln(y) - @math.ln(z)
  // First derivatives of psi: psi_x = -1, psi_y = l - 1, psi_z = y / z
  let psi_x = -1.0
  let psi_y = l - 1.0
  let psi_z = y / z
  let g0 = -inv_psi * psi_x
  let g1 = -inv_psi * psi_y - 1.0 / y
  let g2 = -inv_psi * psi_z - 1.0 / z
  // Second derivatives of psi: psi_yy = -1/y, psi_yz = 1/z, psi_zz = -y/z^2
  let h00 = inv_psi2 * psi_x * psi_x
  let h01 = inv_psi2 * psi_x * psi_y
  let h02 = inv_psi2 * psi_x * psi_z
  let h11 = inv_psi2 * psi_y * psi_y - inv_psi * (-1.0 / y) + 1.0 / (y * y)
  let h12 = inv_psi2 * psi_y * psi_z - inv_psi * (1.0 / z)
  let h22 = inv_psi2 * psi_z * psi_z - inv_psi * (-y / (z * z)) + 1.0 / (z * z)
  // Exact 3rd-order directional derivative via 4th-order central finite difference on Hessian-vector?
  // No — exact closed-form d_psi, d2_psi, d3_psi!
  let d_psi = psi_x * dx + psi_y * dy + psi_z * dz
  let d2_psi = -1.0 / y * dy * dy +
    2.0 * (1.0 / z) * dy * dz +
    -y / (z * z) * dz * dz
  let grad_psi = [psi_x, psi_y, psi_z]
  let hpsi_ds = [
    0.0,
    -1.0 / y * dy + 1.0 / z * dz,
    1.0 / z * dy + -y / (z * z) * dz,
  ]
  // d/dt (grad f) = -d_psi/psi^2 * grad_psi ...
  // d^3/dt^3 (-ln(psi)) = -2 (d_psi)^3 / psi^3 + 3 d_psi d2_psi / psi^2 - d3_psi / psi
  // Component-wise (D^3 f[ds, ds])_i:
  let d3_psi_vec = [
    0.0,
    1.0 / (y * y) * dy * dy + -2.0 / (z * z) * dy * dz + 1.0 / (z * z) * dz * dz,
    -2.0 / (z * z) * dy * dz + 2.0 * y / (z * z * z) * dz * dz,
  ]
  // Actually use direct exact formula for -ln(psi) + -ln(y) + -ln(z):
  let third_0 = -2.0 * inv_psi3 * d_psi * d_psi * grad_psi[0] +
    inv_psi2 * (d2_psi * grad_psi[0] + 2.0 * d_psi * hpsi_ds[0]) -
    inv_psi * d3_psi_vec[0]
  let third_1 = -2.0 * inv_psi3 * d_psi * d_psi * grad_psi[1] +
    inv_psi2 * (d2_psi * grad_psi[1] + 2.0 * d_psi * hpsi_ds[1]) -
    inv_psi * d3_psi_vec[1] -
    2.0 * dy * dy / (y * y * y)
  let third_2 = -2.0 * inv_psi3 * d_psi * d_psi * grad_psi[2] +
    inv_psi2 * (d2_psi * grad_psi[2] + 2.0 * d_psi * hpsi_ds[2]) -
    inv_psi * d3_psi_vec[2] -
    2.0 * dz * dz / (z * z * z)
  {
    value,
    grad: [g0, g1, g2],
    hess: [[h00, h01, h02], [h01, h11, h12], [h02, h12, h22]],
    third_order_dir: [third_0, third_1, third_2],
  }
}

///|
/// Evaluate the primal 3D power cone log-barrier `f(s) = -ln(x^(2a) y^(2(1-a)) - z^2) - (1-a) ln(x) - a ln(y)`.
pub fn power_barrier_eval(
  alpha : Double,
  s : ArrayView[Double],
  ds : ArrayView[Double],
) -> BarrierEval {
  let (x, y, z) = (s[0], s[1], s[2])
  let (dx, dy, dz) = (ds[0], ds[1], ds[2])
  let a = alpha
  let b = 1.0 - a
  let p = @math.pow(x, 2.0 * a) * @math.pow(y, 2.0 * b)
  let phi = p - z * z
  let inv_phi = 1.0 / phi
  let inv_phi2 = inv_phi * inv_phi
  let value = -@math.ln(phi) - b * @math.ln(x) - a * @math.ln(y)
  let px = 2.0 * a * p / x
  let py = 2.0 * b * p / y
  let pz = -2.0 * z
  let pxx = 2.0 * a * (2.0 * a - 1.0) * p / (x * x)
  let pxy = 4.0 * a * b * p / (x * y)
  let pyy = 2.0 * b * (2.0 * b - 1.0) * p / (y * y)
  let pzz = -2.0
  let g0 = -inv_phi * px - b / x
  let g1 = -inv_phi * py - a / y
  let g2 = -inv_phi * pz
  let h00 = inv_phi2 * px * px - inv_phi * pxx + b / (x * x)
  let h01 = inv_phi2 * px * py - inv_phi * pxy
  let h02 = inv_phi2 * px * pz
  let h11 = inv_phi2 * py * py - inv_phi * pyy + a / (y * y)
  let h12 = inv_phi2 * py * pz
  let h22 = inv_phi2 * pz * pz - inv_phi * pzz
  // 3rd-order directional derivative via symmetric central difference of the exact Hessian.
  let eps = 1.0e-5
  let eval_g = fn(
    tx : Double,
    ty : Double,
    tz : Double,
  ) -> (Double, Double, Double) {
    let tp = @math.pow(tx, 2.0 * a) * @math.pow(ty, 2.0 * b)
    let tphi = tp - tz * tz
    (
      -(2.0 * a * tp / tx) / tphi - b / tx,
      -(2.0 * b * tp / ty) / tphi - a / ty,
      2.0 * tz / tphi,
    )
  }
  let gp = eval_g(x + eps * dx, y + eps * dy, z + eps * dz)
  let gm = eval_g(x - eps * dx, y - eps * dy, z - eps * dz)
  let inv_e2 = 1.0 / (eps * eps)
  {
    value,
    grad: [g0, g1, g2],
    hess: [[h00, h01, h02], [h01, h11, h12], [h02, h12, h22]],
    third_order_dir: [
      (gp.0 - 2.0 * g0 + gm.0) * inv_e2,
      (gp.1 - 2.0 * g1 + gm.1) * inv_e2,
      (gp.2 - 2.0 * g2 + gm.2) * inv_e2,
    ],
  }
}

///|
/// Nesterov-Todd scaling diagonal for the nonnegative orthant: `d_i = sqrt(s_i / z_i)`.
pub fn nt_scaling_nonneg(
  s : ArrayView[Double],
  z : ArrayView[Double],
) -> Array[Double] {
  let n = if s.length() < z.length() { s.length() } else { z.length() }
  Array::makei(n, fn(i) { (s[i] / z[i]).sqrt() })
}

///|
fn soc_norm_sq(v : ArrayView[Double]) -> Double {
  let mut acc = v[0] * v[0]
  for i = 1; i < v.length(); i = i + 1 {
    acc -= v[i] * v[i]
  }
  acc
}

///|
/// Compute the Nesterov-Todd scaling point `w` for a second-order cone satisfying `W(w)^2 z = s`.
pub fn nt_scaling_soc(
  s : ArrayView[Double],
  z : ArrayView[Double],
) -> Array[Double] {
  let n = s.length()
  let ns = soc_norm_sq(s).sqrt()
  let nz = soc_norm_sq(z).sqrt()
  let s_bar = Array::makei(n, fn(i) { s[i] / ns })
  let z_bar = Array::makei(n, fn(i) { z[i] / nz })
  let mut dot = 0.0
  for i = 0; i < n; i = i + 1 {
    dot += s_bar[i] * z_bar[i]
  }
  let gamma = (0.5 * (1.0 + dot)).sqrt()
  let scale = (ns / nz).sqrt()
  Array::makei(n, fn(i) {
    let zi = if i == 0 { z_bar[0] } else { -z_bar[i] }
    scale * (s_bar[i] + zi) / (2.0 * gamma)
  })
}

///|
/// Apply the squared Nesterov-Todd scaling operator `W(w)^2 v = (2 (w^T J v) w - (w^T J w) J v) * ...`
/// in the Jordan algebra of the second-order cone (specifically `W^2` maps `z -> s`).
pub fn nt_apply_soc_sq(
  w : ArrayView[Double],
  v : ArrayView[Double],
) -> Array[Double] {
  let n = w.length()
  let w_sq = soc_norm_sq(w)
  let mut wtv = w[0] * v[0]
  for i = 1; i < n; i = i + 1 {
    wtv += w[i] * v[i]
  }
  Array::makei(n, fn(i) {
    let jvi = if i == 0 { v[0] } else { -v[i] }
    2.0 * wtv * w[i] - w_sq * jvi
  })
}

///|
/// Compute the Nesterov-Todd scaling matrix `W` for the symmetric PSD cone satisfying `W Z W = S`.
pub fn nt_scaling_psd(
  s : Array[Array[Double]],
  z : Array[Array[Double]],
) -> Array[Array[Double]] {
  let n = s.length()
  // W = S^{1/2} (S^{1/2} Z S^{1/2})^{-1/2} S^{1/2}
  let (se, sv) = jacobi_eigh(s)
  let mat_pow = fn(
    evals : Array[Double],
    evecs : Array[Array[Double]],
    p : Double,
  ) -> Array[Array[Double]] {
    let out : Array[Array[Double]] = Array::makei(n, fn(_) {
      Array::make(n, 0.0)
    })
    for k = 0; k < n; k = k + 1 {
      let ek = if evals[k] > 1.0e-15 { @math.pow(evals[k], p) } else { 0.0 }
      for i = 0; i < n; i = i + 1 {
        for j = 0; j < n; j = j + 1 {
          out[i][j] += ek * evecs[i][k] * evecs[j][k]
        }
      }
    }
    out
  }
  let mm = fn(
    a : Array[Array[Double]],
    b : Array[Array[Double]],
  ) -> Array[Array[Double]] {
    Array::makei(n, fn(i) {
      Array::makei(n, fn(j) {
        let mut acc = 0.0
        for k = 0; k < n; k = k + 1 {
          acc += a[i][k] * b[k][j]
        }
        acc
      })
    })
  }
  let s_half = mat_pow(se, sv, 0.5)
  let mid = mm(mm(s_half, z), s_half)
  let (me, mv) = jacobi_eigh(mid)
  let mid_inv_half = mat_pow(me, mv, -0.5)
  mm(mm(s_half, mid_inv_half), s_half)
}

///|
/// Measure Moreau decomposition residual `||v - (proj_k(v) - proj_kstar(-v))||_inf`.
pub fn moreau_check(
  proj_k : Array[Double],
  proj_kstar_neg : Array[Double],
  v : ArrayView[Double],
) -> Double {
  let mut max_err = 0.0
  for i = 0; i < v.length(); i = i + 1 {
    let e = (v[i] - (proj_k[i] - proj_kstar_neg[i])).abs()
    if e > max_err {
      max_err = e
    }
  }
  max_err
}
