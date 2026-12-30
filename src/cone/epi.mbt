///|
/// Log-determinant cone `cl{(t, u, X) : u > 0, X >> 0, t <= u * ln(det(X / u))}`.
/// Vectors are laid out as `[t, u, X_00, X_01, ..., X_{n-1,n-1}]` (length `2 + n*n`).
#derive(Eq, Debug)
pub(all) struct LogDetCone {
  n : Int32
}

///|
/// Construct a log-determinant cone for `n x n` symmetric matrices.
pub fn LogDetCone::new(n : Int32) -> LogDetCone {
  { n, }
}

///|
pub impl Cone for LogDetCone with fn dim(self) {
  2 + self.n * self.n
}

///|
pub impl Cone for LogDetCone with fn degree(self) {
  self.n + 2
}

///|
pub impl Cone for LogDetCone with fn in_cone(self, v, tol~) {
  let n = self.n
  if v.length() != 2 + n * n {
    return false
  }
  let t = v[0]
  let u = v[1]
  if u < -tol {
    return false
  }
  let mat : Array[Array[Double]] = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { v[2 + i * n + j] })
  })
  let (evals, _) = jacobi_eigh(mat)
  for e in evals {
    if e < -tol {
      return false
    }
  }
  if u <= tol {
    return t <= tol
  }
  let mut log_det = 0.0
  for e in evals {
    if e <= 1.0e-15 {
      return false
    }
    log_det += @math.ln(e / u)
  }
  t <= u * log_det + tol
}

///|
pub impl Cone for LogDetCone with fn project(self, v) {
  if Cone::in_cone(self, v, tol=1.0e-12) {
    return Array::makei(v.length(), fn(i) { v[i] })
  }
  let n = self.n
  let out = Array::make(2 + n * n, 0.0)
  let t = v[0]
  let u = if v[1] > 1.0e-9 { v[1] } else { 1.0e-9 }
  let mat : Array[Array[Double]] = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { v[2 + i * n + j] })
  })
  let (evals, evecs) = jacobi_eigh(mat)
  let pevals = Array::makei(n, fn(i) {
    if evals[i] > 1.0e-9 {
      evals[i]
    } else {
      1.0e-9
    }
  })
  let mut log_det = 0.0
  for e in pevals {
    log_det += @math.ln(e / u)
  }
  let t_cap = u * log_det
  out[0] = if t < t_cap { t } else { t_cap }
  out[1] = u
  for k = 0; k < n; k = k + 1 {
    let ek = pevals[k]
    for i = 0; i < n; i = i + 1 {
      for j = 0; j < n; j = j + 1 {
        out[2 + i * n + j] += ek * evecs[i][k] * evecs[j][k]
      }
    }
  }
  out
}

///|
pub impl Cone for LogDetCone with fn step_to_boundary(_self, _x, _dx) {
  1.0
}

///|
/// L1-norm epigraph cone `{(t, x) : ||x||_1 <= t}` of total dimension `n` (`t` plus `n - 1` tail entries).
#derive(Eq, Debug)
pub(all) struct L1EpiCone {
  n : Int32
}

///|
/// Construct an L1 epigraph cone of total dimension `n`.
pub fn L1EpiCone::new(n : Int32) -> L1EpiCone {
  { n, }
}

///|
pub impl Cone for L1EpiCone with fn dim(self) {
  self.n
}

///|
pub impl Cone for L1EpiCone with fn degree(self) {
  self.n
}

///|
pub impl Cone for L1EpiCone with fn in_cone(_self, v, tol~) {
  if v.is_empty() {
    return true
  }
  let mut l1 = 0.0
  for i = 1; i < v.length(); i = i + 1 {
    l1 += v[i].abs()
  }
  l1 <= v[0] + tol
}

///|
/// Exact Euclidean projection onto the L1 epigraph cone `||x||_1 <= t` via 1D KKT bisection on multiplier `lam`.
pub impl Cone for L1EpiCone with fn project(self, v) {
  let n = v.length()
  if n == 0 || Cone::in_cone(self, v, tol=1.0e-12) {
    return Array::makei(n, fn(i) { v[i] })
  }
  let t0 = v[0]
  let mut max_abs = 0.0
  for i = 1; i < n; i = i + 1 {
    let ai = v[i].abs()
    if ai > max_abs {
      max_abs = ai
    }
  }
  // Dual cone is Linf epigraph: -v in K* iff ||x0||_inf <= -t0
  if max_abs <= -t0 {
    return Array::make(n, 0.0)
  }
  // KKT: t = t0 + lam, x_i = sign(v_i) * max(|v_i| - lam, 0), sum_i |x_i| = t
  let mut lo = 0.0
  let mut hi = max_abs
  for _it = 0; _it < 80 && hi - lo > 1.0e-14; _it = _it + 1 {
    let mid = 0.5 * (lo + hi)
    let mut s = 0.0
    for i = 1; i < n; i = i + 1 {
      let rem = v[i].abs() - mid
      if rem > 0.0 {
        s += rem
      }
    }
    if s > t0 + mid {
      lo = mid
    } else {
      hi = mid
    }
  }
  let lam = 0.5 * (lo + hi)
  let out = Array::make(n, 0.0)
  out[0] = t0 + lam
  for i = 1; i < n; i = i + 1 {
    let ai = v[i].abs()
    if ai > lam {
      out[i] = if v[i] >= 0.0 { ai - lam } else { -(ai - lam) }
    }
  }
  out
}

///|
pub impl Cone for L1EpiCone with fn step_to_boundary(_self, _x, _dx) {
  1.0
}

///|
/// L-infinity norm epigraph cone `{(t, x) : ||x||_inf <= t}` of total dimension `n`.
#derive(Eq, Debug)
pub(all) struct LinfEpiCone {
  n : Int32
}

///|
/// Construct an L-infinity epigraph cone of total dimension `n`.
pub fn LinfEpiCone::new(n : Int32) -> LinfEpiCone {
  { n, }
}

///|
pub impl Cone for LinfEpiCone with fn dim(self) {
  self.n
}

///|
pub impl Cone for LinfEpiCone with fn degree(self) {
  self.n
}

///|
pub impl Cone for LinfEpiCone with fn in_cone(_self, v, tol~) {
  if v.is_empty() {
    return true
  }
  for i = 1; i < v.length(); i = i + 1 {
    if v[i].abs() > v[0] + tol {
      return false
    }
  }
  true
}

///|
/// Exact Euclidean projection onto the L-infinity epigraph cone `||x||_inf <= t` via 1D KKT bisection.
pub impl Cone for LinfEpiCone with fn project(self, v) {
  let n = v.length()
  if n == 0 || Cone::in_cone(self, v, tol=1.0e-12) {
    return Array::makei(n, fn(i) { v[i] })
  }
  let t0 = v[0]
  let mut sum_abs = 0.0
  let mut max_abs = 0.0
  for i = 1; i < n; i = i + 1 {
    let ai = v[i].abs()
    sum_abs += ai
    if ai > max_abs {
      max_abs = ai
    }
  }
  // Dual cone is L1 epigraph: -v in K* iff ||x0||_1 <= -t0
  if sum_abs <= -t0 {
    return Array::make(n, 0.0)
  }
  // KKT: t minimizes (t - t0)^2 + sum_i max(|v_i| - t, 0)^2
  // Derivative: (t - t0) - sum_i max(|v_i| - t, 0) = 0
  let mut lo = 0.0
  let mut hi = max_abs
  for _it = 0; _it < 80 && hi - lo > 1.0e-14; _it = _it + 1 {
    let mid = 0.5 * (lo + hi)
    let mut excess = 0.0
    for i = 1; i < n; i = i + 1 {
      let d = v[i].abs() - mid
      if d > 0.0 {
        excess += d
      }
    }
    if mid - t0 < excess {
      lo = mid
    } else {
      hi = mid
    }
  }
  let t = 0.5 * (lo + hi)
  let out = Array::make(n, 0.0)
  out[0] = t
  for i = 1; i < n; i = i + 1 {
    out[i] = if v[i] > t { t } else if v[i] < -t { -t } else { v[i] }
  }
  out
}

///|
pub impl Cone for LinfEpiCone with fn step_to_boundary(_self, _x, _dx) {
  1.0
}
