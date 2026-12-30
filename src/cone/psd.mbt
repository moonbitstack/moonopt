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
