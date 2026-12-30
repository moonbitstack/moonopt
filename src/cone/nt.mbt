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
    1.0 / (y * y) * dy * dy - 1.0 / (z * z) * dz * dz,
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
  let inv_phi3 = inv_phi2 * inv_phi
  // Exact closed-form 3rd-order directional derivative (D^3 f[ds])[ds]
  let sx = dx / x
  let sy = dy / y
  let d_phi = px * dx + py * dy + pz * dz
  let q2 = 2.0 * a * (2.0 * a - 1.0) * sx * sx +
    8.0 * a * b * sx * sy +
    2.0 * b * (2.0 * b - 1.0) * sy * sy
  let d2_phi = p * q2 + pzz * dz * dz
  let hphi_0 = pxx * dx + pxy * dy
  let hphi_1 = pxy * dx + pyy * dy
  let hphi_2 = pzz * dz
  let t0 = px * (q2 - 2.0 * sx * ((2.0 * a - 1.0) * sx + 2.0 * b * sy))
  let t1 = py * (q2 - 2.0 * sy * (2.0 * a * sx + (2.0 * b - 1.0) * sy))
  let third_0 = -2.0 * inv_phi3 * d_phi * d_phi * px +
    inv_phi2 * (d2_phi * px + 2.0 * d_phi * hphi_0) -
    inv_phi * t0 -
    2.0 * b * dx * dx / (x * x * x)
  let third_1 = -2.0 * inv_phi3 * d_phi * d_phi * py +
    inv_phi2 * (d2_phi * py + 2.0 * d_phi * hphi_1) -
    inv_phi * t1 -
    2.0 * a * dy * dy / (y * y * y)
  let third_2 = -2.0 * inv_phi3 * d_phi * d_phi * pz +
    inv_phi2 * (d2_phi * pz + 2.0 * d_phi * hphi_2)
  {
    value,
    grad: [g0, g1, g2],
    hess: [[h00, h01, h02], [h01, h11, h12], [h02, h12, h22]],
    third_order_dir: [third_0, third_1, third_2],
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
