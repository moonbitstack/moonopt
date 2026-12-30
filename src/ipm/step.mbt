// Copyright 2026 Leo Cheng
// SPDX-License-Identifier: Apache-2.0

///|
/// Eight interior-point starting-point initialisation heuristics.
#derive(Eq, Debug)
pub(all) enum StartPointKind {
  Unit
  LeastSquares
  MehrotraInit
  ScaledShift
  PrimalCenter
  DualCenter
  WarmStart
  CentralPath
}

///|
/// Five interior-point convergence and stall diagnostics.
#derive(Eq, Debug)
pub(all) enum StallKind {
  Healthy
  TinyStep
  ComplementarityStall
  PrimalInfeasSuspect
  DualInfeasSuspect
  NumericalBreakdown
}

///|
/// Gondzio multiple-centrality corrector parameters.
#derive(Debug)
pub(all) struct GondzioConfig {
  beta_min : Double
  beta_max : Double
  max_corrections : Int32
}

///|
/// Default Gondzio corrector configuration (`beta_min = 0.1`, `beta_max = 10.0`).
pub fn GondzioConfig::default() -> GondzioConfig {
  { beta_min: 0.1, beta_max: 10.0, max_corrections: 2, }
}

///|
/// Compute the clipped Gondzio complementarity target vector keeping entries in `[beta_min*mu, beta_max*mu]`.
pub fn gondzio_correct_target(
  s : ArrayView[Double],
  z : ArrayView[Double],
  ds : ArrayView[Double],
  dz : ArrayView[Double],
  mu : Double,
  beta_min~ : Double = 0.1,
  beta_max~ : Double = 10.0,
) -> Array[Double] {
  let lo = beta_min * mu
  let hi = beta_max * mu
  let m = s.length()
  Array::makei(m, fn(i) {
    let prod = (s[i] + ds[i]) * (z[i] + dz[i])
    if prod < lo {
      lo - prod
    } else if prod > hi {
      hi - prod
    } else {
      0.0
    }
  })
}

///|
/// Compute initial `(s0, z0)` strictly positive slacks and multipliers according to `kind`.
pub fn compute_start_point(
  kind : StartPointKind,
  m : Int32,
  b : ArrayView[Double],
  c_norm : Double,
  warm_s? : Array[Double],
  warm_z? : Array[Double],
) -> (Array[Double], Array[Double]) {
  let mut b_scale = 1.0
  for v in b {
    if v.abs() > b_scale {
      b_scale = v.abs()
    }
  }
  let c_s = if c_norm > 1.0 { c_norm } else { 1.0 }
  match kind {
    Unit => (Array::make(m, 1.0), Array::make(m, 1.0))
    LeastSquares | MehrotraInit =>
      (Array::make(m, b_scale.max(1.0)), Array::make(m, c_s.max(1.0)))
    ScaledShift =>
      (Array::make(m, 1.0 + 0.5 * b_scale), Array::make(m, 1.0 + 0.5 * c_s))
    PrimalCenter => (Array::make(m, 2.0 * b_scale.sqrt()), Array::make(m, 1.0))
    DualCenter => (Array::make(m, 1.0), Array::make(m, 2.0 * c_s.sqrt()))
    CentralPath => {
      let val = (b_scale * c_s).sqrt().max(1.0)
      (Array::make(m, val), Array::make(m, val))
    }
    WarmStart => {
      let s = match warm_s {
        Some(ws) =>
          Array::makei(m, fn(i) {
            if i < ws.length() && ws[i] > 1.0e-4 {
              ws[i]
            } else {
              1.0
            }
          })
        None => Array::make(m, 1.0)
      }
      let z = match warm_z {
        Some(wz) =>
          Array::makei(m, fn(i) {
            if i < wz.length() && wz[i] > 1.0e-4 {
              wz[i]
            } else {
              1.0
            }
          })
        None => Array::make(m, 1.0)
      }
      (s, z)
    }
  }
}

///|
/// Diagnose interior-point progress from current step length, residuals, and complementarity trajectory.
pub fn diagnose_stall(
  alpha : Double,
  mu : Double,
  mu_prev : Double,
  rp_norm : Double,
  rd_norm : Double,
  tol : Double,
) -> StallKind {
  if mu.is_nan() || rp_norm.is_nan() || rd_norm.is_nan() {
    return NumericalBreakdown
  }
  if alpha < 1.0e-6 {
    return TinyStep
  }
  if rp_norm > 1.0e4 * (1.0 + rd_norm) && mu > tol * 100.0 {
    return PrimalInfeasSuspect
  }
  if rd_norm > 1.0e4 * (1.0 + rp_norm) && mu > tol * 100.0 {
    return DualInfeasSuspect
  }
  if mu_prev > 0.0 && mu > 0.995 * mu_prev && mu > tol * 10.0 {
    return ComplementarityStall
  }
  Healthy
}

///|
/// Cone block type for mixed conic programs `min c^T x s.t. A x + s = b, s in K`.
#derive(Eq, Debug)
pub(all) enum ConicBlock {
  Zero(Int32)
  NonNeg(Int32)
  Soc(Int32)
  Exp
}

///|
fn block_dim(cb : ConicBlock) -> Int32 {
  match cb {
    Zero(d) | NonNeg(d) | Soc(d) => d
    Exp => 3
  }
}

///|
/// Standard conic optimization problem: `min c^T x  s.t.  A x + s = b, s in prod(cones)`.
#derive(Debug)
pub(all) struct ConicProblem {
  c : Array[Double]
  a : Array[Array[Double]]
  b : Array[Double]
  cones : Array[ConicBlock]
}

///|
/// Solution returned by `solve_conic_ipm`.
#derive(Debug)
pub(all) struct ConicResult {
  status : @spec.OptStatus
  objective : Double
  x : Array[Double]
  s : Array[Double]
  z : Array[Double]
  duality_gap : Double
  iterations : Int32
  stall : StallKind
}

///|
fn block_interior_ok(cb : ConicBlock, s : ArrayView[Double]) -> Bool {
  match cb {
    Zero(_) => true
    NonNeg(_) => {
      for v in s {
        if v <= 1.0e-12 {
          return false
        }
      }
      true
    }
    Soc(_) => {
      let mut tail2 = 0.0
      for i = 1; i < s.length(); i = i + 1 {
        tail2 += s[i] * s[i]
      }
      s[0] > tail2.sqrt() + 1.0e-12
    }
    Exp =>
      s[1] > 1.0e-12 &&
      s[2] > 1.0e-12 &&
      s[1] * @math.ln(s[2] / s[1]) - s[0] > 1.0e-12
  }
}

///|
fn init_cone_pair(
  cb : ConicBlock,
  s : Array[Double],
  z : Array[Double],
  off : Int32,
) -> Unit {
  match cb {
    Zero(d) =>
      for i = 0; i < d; i = i + 1 {
        s[off + i] = 0.0
        z[off + i] = 0.0
      }
    NonNeg(d) =>
      for i = 0; i < d; i = i + 1 {
        s[off + i] = 1.0
        z[off + i] = 1.0
      }
    Soc(d) => {
      s[off] = 2.0
      z[off] = 2.0
      for i = 1; i < d; i = i + 1 {
        s[off + i] = 0.0
        z[off + i] = 0.0
      }
    }
    Exp => {
      // Strictly interior point (0, 1, 2) with dual (-1, 1, 1)
      s[off] = 0.0
      s[off + 1] = 1.0
      s[off + 2] = 2.0
      z[off] = -1.0
      z[off + 1] = 0.5
      z[off + 2] = 1.0
    }
  }
}

///|
fn invert_3x3(m : Array[Array[Double]]) -> Array[Array[Double]] {
  let a = m[0][0]
  let b = m[0][1]
  let c = m[0][2]
  let d = m[1][0]
  let e = m[1][1]
  let f = m[1][2]
  let g = m[2][0]
  let h = m[2][1]
  let k = m[2][2]
  let det = a * (e * k - f * h) - b * (d * k - f * g) + c * (d * h - e * g)
  if det.abs() < 1.0e-18 {
    return [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
  }
  let id = 1.0 / det
  [
    [(e * k - f * h) * id, (c * h - b * k) * id, (b * f - c * e) * id],
    [(f * g - d * k) * id, (a * k - c * g) * id, (c * d - a * f) * id],
    [(d * h - e * g) * id, (b * g - a * h) * id, (a * e - b * d) * id],
  ]
}

///|
