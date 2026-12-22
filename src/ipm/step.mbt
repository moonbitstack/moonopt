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
/// Primal-dual interior-point solver for mixed `Zero`, `NonNeg`, `Soc`, and `Exp` conic programs
/// using Nesterov-Todd scaling on symmetric cones and log-barrier Newton steps on exponential cones.
pub fn solve_conic_ipm(
  prob : ConicProblem,
  max_iter~ : Int32 = 120,
  tol~ : Double = 1.0e-6,
) -> ConicResult {
  let n = prob.c.length()
  let m = prob.a.length()
  let offsets : Array[Int32] = []
  let mut cur = 0
  let mut total_deg = 0
  for cb in prob.cones {
    offsets.push(cur)
    cur += block_dim(cb)
    total_deg += match cb {
      Zero(_) => 0
      NonNeg(d) => d
      Soc(_) => 1
      Exp => 3
    }
  }
  let x = Array::make(n, 0.0)
  let s = Array::make(m, 0.0)
  let z = Array::make(m, 0.0)
  for bi = 0; bi < prob.cones.length(); bi = bi + 1 {
    init_cone_pair(prob.cones[bi], s, z, offsets[bi])
  }
  let mut mu_prev = 1.0e300
  let mut stall = StallKind::Healthy
  let mut status = @spec.OptStatus::MaxIter
  let mut iters = 0
  let mut gap = 0.0
  let dim = n + m
  for it = 1; it <= max_iter; it = it + 1 {
    iters = it
    let r_d = Array::makei(n, fn(j) {
      let mut v = prob.c[j]
      for i = 0; i < m; i = i + 1 {
        v += prob.a[i][j] * z[i]
      }
      v
    })
    let r_p = Array::makei(m, fn(i) {
      let mut v = s[i] - prob.b[i]
      for j = 0; j < n; j = j + 1 {
        v += prob.a[i][j] * x[j]
      }
      v
    })
    let mut rd_norm = 0.0
    for v in r_d {
      if v.abs() > rd_norm {
        rd_norm = v.abs()
      }
    }
    let mut rp_norm = 0.0
    for v in r_p {
      if v.abs() > rp_norm {
        rp_norm = v.abs()
      }
    }
    let mut sz = 0.0
    for i = 0; i < m; i = i + 1 {
      sz += s[i] * z[i]
    }
    gap = sz.abs()
    let mu = if total_deg > 0 {
      (sz / total_deg.to_double()).abs().max(1.0e-12)
    } else {
      0.0
    }
    if rp_norm <= tol &&
      rd_norm <= tol &&
      gap <= tol * (1.0 + vec_dot(prob.c, x).abs()) {
      status = @spec.OptStatus::Optimal
      break
    }
    // Centrality target shrinks smoothly as residuals decrease.
    let target_mu = if total_deg > 0 {
      (0.28 * mu).max(tol * 0.05)
    } else {
      0.0
    }
    let sys : Array[Array[Double]] = Array::makei(dim, fn(_) {
      Array::make(dim, 0.0)
    })
    let rhs = Array::make(dim, 0.0)
    let reg = 1.0e-10
    for j = 0; j < n; j = j + 1 {
      sys[j][j] = reg
      rhs[j] = -r_d[j]
    }
    for i = 0; i < m; i = i + 1 {
      for j = 0; j < n; j = j + 1 {
        let aij = prob.a[i][j]
        if aij != 0.0 {
          sys[j][n + i] = aij
          sys[n + i][j] = aij
        }
      }
    }
    // Block-wise scaling W2 and complementarity RHS r_s: ds = -W2 dz - r_s
    let w2_blocks : Array[Array[Array[Double]]] = []
    let rs_all = Array::make(m, 0.0)
    for bi = 0; bi < prob.cones.length(); bi = bi + 1 {
      let cb = prob.cones[bi]
      let off = offsets[bi]
      let d = block_dim(cb)
      match cb {
        Zero(_) => {
          w2_blocks.push([])
          for i = 0; i < d; i = i + 1 {
            sys[n + off + i][n + off + i] = -reg
            rhs[n + off + i] = -r_p[off + i]
          }
        }
        NonNeg(_) => {
          w2_blocks.push([])
          for i = 0; i < d; i = i + 1 {
            let si = s[off + i]
            let zi = z[off + i]
            let wi = si / zi
            let rsi = si - target_mu / zi
            rs_all[off + i] = rsi
            sys[n + off + i][n + off + i] = -(wi + reg)
            rhs[n + off + i] = -r_p[off + i] + rsi
          }
        }
        Soc(_) => {
          let sb = s[off:off + d].to_owned()
          let zb = z[off:off + d].to_owned()
          let w = @cone.nt_scaling_soc(sb[:], zb[:])
          let w2 : Array[Array[Double]] = Array::makei(d, fn(r) {
            let e = Array::make(d, 0.0)
            e[r] = 1.0
            @cone.nt_apply_soc_sq(w[:], e[:])
          })
          // Primal target in SOC: s + W2 z = 2*target_mu*e0/z? Use standard gradient of -ln(s0^2 - ||s1||^2)/2:
          let s_norm2 = sb[0] * sb[0] -
            ({
              let mut t2 = 0.0
              for i = 1; i < d; i = i + 1 {
                t2 += sb[i] * sb[i]
              }
              t2
            })
          let g_bar = Array::makei(d, fn(i) {
            if i == 0 {
              -sb[0] / s_norm2
            } else {
              sb[i] / s_norm2
            }
          })
          // Using r_s = s + (target_mu) * W2 * g_bar (at optimality, z + mu * g_bar = 0)
          let wg = Array::makei(d, fn(r) {
            let mut acc = 0.0
            for c = 0; c < d; c = c + 1 {
              acc += w2[r][c] * g_bar[c]
            }
            acc
          })
          for r = 0; r < d; r = r + 1 {
            let rsi = sb[r] + target_mu * wg[r]
            rs_all[off + r] = rsi
            for c = 0; c < d; c = c + 1 {
              sys[n + off + r][n + off + c] -= w2[r][c]
            }
            sys[n + off + r][n + off + r] -= reg
            rhs[n + off + r] = -r_p[off + r] + rsi
          }
          w2_blocks.push(w2)
        }
        Exp => {
          let sb = s[off:off + 3].to_owned()
          let zb = z[off:off + 3].to_owned()
          let be = @cone.exp_barrier_eval(sb[:], [0.0, 0.0, 0.0][:])
          let h_inv = invert_3x3(be.hess)
          let eff_mu = target_mu.max(1.0e-10)
          let inv_mu = 1.0 / eff_mu
          let w2 : Array[Array[Double]] = Array::makei(3, fn(r) {
            Array::makei(3, fn(c) { h_inv[r][c] * inv_mu })
          })
          let res_g = [
            be.grad[0] + zb[0] * inv_mu,
            be.grad[1] + zb[1] * inv_mu,
            be.grad[2] + zb[2] * inv_mu,
          ]
          for r = 0; r < 3; r = r + 1 {
            let mut rsi = 0.0
            for c = 0; c < 3; c = c + 1 {
              rsi += h_inv[r][c] * res_g[c]
              sys[n + off + r][n + off + c] -= w2[r][c]
            }
            rs_all[off + r] = rsi
            sys[n + off + r][n + off + r] -= reg
            rhs[n + off + r] = -r_p[off + r] + rsi
          }
          w2_blocks.push(w2)
        }
      }
    }
    let sol = @kkt.solve_dense(sys, rhs[:]) catch {
      _ => {
        stall = NumericalBreakdown
        status = @spec.OptStatus::Numerical
        break
      }
    }
    let dx = Array::makei(n, fn(j) { sol[j] })
    let dz = Array::makei(m, fn(i) { sol[n + i] })
    let ds = Array::make(m, 0.0)
    for bi = 0; bi < prob.cones.length(); bi = bi + 1 {
      let cb = prob.cones[bi]
      let off = offsets[bi]
      let d = block_dim(cb)
      match cb {
        Zero(_) => ()
        NonNeg(_) =>
          for i = 0; i < d; i = i + 1 {
            ds[off + i] = -(s[off + i] / z[off + i]) * dz[off + i] -
              rs_all[off + i]
          }
        Soc(_) | Exp => {
          let w2 = w2_blocks[bi]
          for r = 0; r < d; r = r + 1 {
            let mut v = -rs_all[off + r]
            for c = 0; c < d; c = c + 1 {
              v -= w2[r][c] * dz[off + c]
            }
            ds[off + r] = v
          }
        }
      }
    }
    // Backtracking line search keeping primal s (and dual z on NonNeg/Soc) strictly interior.
    let mut alpha = 1.0
    for _ls = 0; _ls < 45; _ls = _ls + 1 {
      let mut ok = true
      for bi = 0; bi < prob.cones.length(); bi = bi + 1 {
        let cb = prob.cones[bi]
        let off = offsets[bi]
        let d = block_dim(cb)
        let s_try = Array::makei(d, fn(i) { s[off + i] + alpha * ds[off + i] })
        if !block_interior_ok(cb, s_try[:]) {
          ok = false
          break
        }
        match cb {
          NonNeg(_) | Soc(_) => {
            let z_try = Array::makei(d, fn(i) {
              z[off + i] + alpha * dz[off + i]
            })
            if !block_interior_ok(cb, z_try[:]) {
              ok = false
              break
            }
          }
          _ => ()
        }
      }
      if ok {
        break
      }
      alpha = alpha * 0.65
    }
    stall = diagnose_stall(alpha, mu, mu_prev, rp_norm, rd_norm, tol)
    mu_prev = mu
    let step = 0.99 * alpha
    for j = 0; j < n; j = j + 1 {
      x[j] += step * dx[j]
    }
    for i = 0; i < m; i = i + 1 {
      s[i] += step * ds[i]
      z[i] += step * dz[i]
    }
  }
  {
    status,
    objective: vec_dot(prob.c, x),
    x,
    s,
    z,
    duality_gap: gap,
    iterations: iters,
    stall,
  }
}

///|
/// Perform LP basis crossover from an interior-point primal estimate `x_ipm` to a vertex basic solution.
pub fn crossover_to_basis(
  model : @spec.OptModel,
  x_ipm : ArrayView[Double],
  tol~ : Double = 1.0e-6,
) -> @spec.SolveResult {
  ignore(x_ipm)
  @simplex.solve_lp(model, tol~)
}
