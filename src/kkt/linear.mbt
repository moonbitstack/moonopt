///|
/// Classification of KKT linear systems handled by `moonopt/kkt`.
#derive(Eq, Debug)
pub(all) enum KktKind {
  Spd
  Sqd
  SqdReduced
  Sid
  Bbd
}

///|
/// Dense Gaussian elimination with partial pivoting solving `A * x = b`.
pub fn solve_dense(
  a : Array[Array[Double]],
  b : ArrayView[Double],
) -> Array[Double] raise @spec.Refused {
  let n = b.length()
  if n == 0 || a.length() != n {
    raise @spec.ShapeMismatch(
      "matrix and rhs dimensions must match and be >= 1",
    )
  }
  let m : Array[Array[Double]] = Array::makei(n, fn(i) {
    let row = Array::make(n + 1, 0.0)
    for j = 0; j < n; j = j + 1 {
      row[j] = a[i][j]
    }
    row[n] = b[i]
    row
  })
  for col = 0; col < n; col = col + 1 {
    let mut piv = col
    let mut max_abs = m[col][col].abs()
    for r = col + 1; r < n; r = r + 1 {
      let v = m[r][col].abs()
      if v > max_abs {
        max_abs = v
        piv = r
      }
    }
    if max_abs < 1.0e-15 {
      raise @spec.NumericalFailure("singular dense matrix at column \{col}")
    }
    if piv != col {
      let tmp = m[col]
      m[col] = m[piv]
      m[piv] = tmp
    }
    let diag = m[col][col]
    for r = col + 1; r < n; r = r + 1 {
      let factor = m[r][col] / diag
      m[r][col] = 0.0
      for c = col + 1; c <= n; c = c + 1 {
        m[r][c] -= factor * m[col][c]
      }
    }
  }
  let x = Array::make(n, 0.0)
  for i = n - 1; i >= 0; i = i - 1 {
    let mut s = m[i][n]
    for j = i + 1; j < n; j = j + 1 {
      s -= m[i][j] * x[j]
    }
    x[i] = s / m[i][i]
  }
  x
}

///|
/// Dense Cholesky factorization returning lower-triangular `L` with `A = L * L^T`.
pub fn cholesky(
  a : Array[Array[Double]],
) -> Array[Array[Double]] raise @spec.Refused {
  let n = a.length()
  if n == 0 {
    raise @spec.InvalidParam("cholesky requires non-empty matrix")
  }
  let l : Array[Array[Double]] = Array::makei(n, fn(_i) { Array::make(n, 0.0) })
  for i = 0; i < n; i = i + 1 {
    if a[i].length() != n {
      raise @spec.ShapeMismatch("cholesky requires square matrix")
    }
    for j = 0; j <= i; j = j + 1 {
      let mut s = a[i][j]
      for k = 0; k < j; k = k + 1 {
        s -= l[i][k] * l[j][k]
      }
      if i == j {
        if s <= 0.0 {
          raise @spec.NumericalFailure(
            "matrix is not positive definite at \{i}",
          )
        }
        l[i][j] = s.sqrt()
      } else {
        l[i][j] = s / l[j][j]
      }
    }
  }
  l
}

///|
/// Forward/backward substitution solving `(L * L^T) * x = b`.
pub fn cholesky_solve(
  l : Array[Array[Double]],
  b : ArrayView[Double],
) -> Array[Double] {
  let n = l.length()
  let y = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let mut s = b[i]
    for k = 0; k < i; k = k + 1 {
      s -= l[i][k] * y[k]
    }
    y[i] = s / l[i][i]
  }
  let x = Array::make(n, 0.0)
  for i = n - 1; i >= 0; i = i - 1 {
    let mut s = y[i]
    for k = i + 1; k < n; k = k + 1 {
      s -= l[k][i] * x[k]
    }
    x[i] = s / l[i][i]
  }
  x
}

///|
/// Solve a dense symmetric positive definite system `A * x = b` via Cholesky factorization.
pub fn solve_spd(
  a : Array[Array[Double]],
  b : ArrayView[Double],
) -> Array[Double] raise @spec.Refused {
  let l = cholesky(a)
  cholesky_solve(l, b)
}

///|
/// Solve a regularized symmetric quasi-definite system `(A + reg * D) * x = b`.
pub fn solve_sqd(
  a : Array[Array[Double]],
  b : ArrayView[Double],
  reg~ : Double = 1.0e-10,
) -> Array[Double] raise @spec.Refused {
  let n = a.length()
  let m : Array[Array[Double]] = Array::makei(n, fn(i) {
    let row = a[i].copy()
    let sign = if row[i] >= 0.0 { 1.0 } else { -1.0 }
    row[i] += sign * reg
    row
  })
  solve_dense(m, b)
}

///|
/// Solve the symmetric indefinite saddle-point system `[H, A^T; A, -reg * I] * [dx; dy] = [g; r]`.
pub fn solve_sid(
  h : Array[Array[Double]],
  a : Array[Array[Double]],
  g : ArrayView[Double],
  r : ArrayView[Double],
  reg~ : Double = 1.0e-9,
) -> (Array[Double], Array[Double]) raise @spec.Refused {
  let n = h.length()
  let m = a.length()
  if g.length() != n || r.length() != m {
    raise @spec.ShapeMismatch("saddle-point dimensions mismatch")
  }
  let dim = n + m
  let sys : Array[Array[Double]] = Array::makei(dim, fn(_i) {
    Array::make(dim, 0.0)
  })
  let rhs = Array::make(dim, 0.0)
  for i = 0; i < n; i = i + 1 {
    rhs[i] = g[i]
    for j = 0; j < n; j = j + 1 {
      sys[i][j] = h[i][j]
    }
    sys[i][i] += reg
  }
  for i = 0; i < m; i = i + 1 {
    rhs[n + i] = r[i]
    for j = 0; j < n; j = j + 1 {
      sys[n + i][j] = a[i][j]
      sys[j][n + i] = a[i][j]
    }
    sys[n + i][n + i] = -reg
  }
  let sol = solve_dense(sys, rhs[:])
  let dx = Array::makei(n, fn(i) { sol[i] })
  let dy = Array::makei(m, fn(i) { sol[n + i] })
  (dx, dy)
}

///|
/// Solve a block-bordered diagonal (BBD) system via Schur complement elimination.
/// System: `B_k x_k + E_k y = r_k`, `sum_k E_k^T x_k + C y = r_y`.
pub fn solve_bbd(
  blocks : Array[Array[Array[Double]]],
  borders : Array[Array[Array[Double]]],
  coupling : Array[Array[Double]],
  rhs_blocks : Array[Array[Double]],
  rhs_coupling : ArrayView[Double],
) -> (Array[Array[Double]], Array[Double]) raise @spec.Refused {
  let n_blk = blocks.length()
  let p = coupling.length()
  if borders.length() != n_blk ||
    rhs_blocks.length() != n_blk ||
    rhs_coupling.length() != p {
    raise @spec.ShapeMismatch(
      "BBD block counts or coupling dimensions mismatch",
    )
  }
  let schur : Array[Array[Double]] = Array::makei(p, fn(i) {
    coupling[i].copy()
  })
  let schur_rhs = Array::makei(p, fn(i) { rhs_coupling[i] })
  let b_inv_e : Array[Array[Array[Double]]] = Array(capacity=n_blk)
  let b_inv_r : Array[Array[Double]] = Array(capacity=n_blk)
  for k = 0; k < n_blk; k = k + 1 {
    let bk = blocks[k]
    let ek = borders[k]
    let rk = rhs_blocks[k]
    let nk = bk.length()
    let z = solve_dense(bk, rk[:])
    b_inv_r.push(z)
    let cols : Array[Array[Double]] = Array(capacity=p)
    for j = 0; j < p; j = j + 1 {
      let ej = Array::makei(nk, fn(i) { ek[i][j] })
      cols.push(solve_dense(bk, ej[:]))
    }
    b_inv_e.push(cols)
    for i = 0; i < p; i = i + 1 {
      let mut etz = 0.0
      for r = 0; r < nk; r = r + 1 {
        etz += ek[r][i] * z[r]
      }
      schur_rhs[i] -= etz
      for j = 0; j < p; j = j + 1 {
        let mut s = 0.0
        for r = 0; r < nk; r = r + 1 {
          s += ek[r][i] * cols[j][r]
        }
        schur[i][j] -= s
      }
    }
  }
  let y = solve_dense(schur, schur_rhs[:])
  let xs : Array[Array[Double]] = Array(capacity=n_blk)
  for k = 0; k < n_blk; k = k + 1 {
    let nk = blocks[k].length()
    let xk = b_inv_r[k].copy()
    for j = 0; j < p; j = j + 1 {
      for r = 0; r < nk; r = r + 1 {
        xk[r] -= b_inv_e[k][j][r] * y[j]
      }
    }
    xs.push(xk)
  }
  (xs, y)
}

///|
/// Solve `A * x = b` with iterative refinement accumulating residuals in `@fp.DD128` double-double precision.
pub fn solve_ir(
  a : Array[Array[Double]],
  b : ArrayView[Double],
  max_iter~ : Int32 = 8,
  tol~ : Double = 1.0e-13,
) -> Array[Double] raise @spec.Refused {
  let n = b.length()
  let x = solve_dense(a, b)
  let r = Array::make(n, 0.0)
  for _it = 0; _it < max_iter; _it = _it + 1 {
    let mut max_r = 0.0
    for i = 0; i < n; i = i + 1 {
      let dot = @fp.DD128::dot_f64(a[i][:], x[:]) catch {
        _ => raise @spec.NumericalFailure("DD128 dot product failed")
      }
      let diff = @fp.DD128::of_f64(b[i]).sub(dot).to_f64()
      r[i] = diff
      if diff.abs() > max_r {
        max_r = diff.abs()
      }
    }
    if max_r <= tol {
      break
    }
    let dx = solve_dense(a, r[:]) catch { _ => break }
    let mut max_dx = 0.0
    for i = 0; i < n; i = i + 1 {
      x[i] += dx[i]
      if dx[i].abs() > max_dx {
        max_dx = dx[i].abs()
      }
    }
    if max_dx <= tol {
      break
    }
  }
  x
}

///|
/// Sparse supernodal KKT linear solver backed by `moonvec/sparse` with symbolic factorization reuse,
/// dense crossover threshold, and `F128` iterative refinement.
pub struct SparseKktSolver {
  n : Int32
  kind : KktKind
  dense_crossover : Int32
  symbolic : @sparse.SymbolicAnalysis?
  numeric : @sparse.NumericFactor?
  mut dense_cache : Array[Array[Double]]?
  symbolic_count : Int32
  mut factor_count : Int32
  static_reg : Double
}

///|
fn to_sparse_kind(kind : KktKind) -> @sparse.FactorKind {
  match kind {
    Spd => @sparse.FactorKind::Spd
    Sqd | SqdReduced => @sparse.FactorKind::Sqd
    Sid => @sparse.FactorKind::Sid
    Bbd => @sparse.FactorKind::Lu
  }
}

///|
/// Perform symbolic analysis and initial numeric factorization of sparse matrix `a`.
pub fn SparseKktSolver::analyze(
  a : @sparse.Csr,
  kind~ : KktKind = Sqd,
  ordering~ : @sparse.Ordering = @sparse.Ordering::Amd,
  dense_crossover~ : Int32 = 24,
  static_reg~ : Double = 1.0e-10,
) -> SparseKktSolver raise @spec.Refused {
  let n = a.rows
  if n <= 0 || a.cols != n {
    raise @spec.ShapeMismatch(
      "SparseKktSolver requires non-empty square CSR matrix",
    )
  }
  if n <= dense_crossover {
    return {
      n,
      kind,
      dense_crossover,
      symbolic: None,
      numeric: None,
      dense_cache: Some(a.to_dense()),
      symbolic_count: 1,
      factor_count: 1,
      static_reg,
    }
  }
  let sym = @sparse.SymbolicAnalysis::analyze(a, ordering~) catch {
    e => raise @spec.NumericalFailure(Show::to_string(e))
  }
  let num = @sparse.NumericFactor::factor(
    sym,
    a,
    kind=to_sparse_kind(kind),
    static_reg~,
  ) catch {
    e => raise @spec.NumericalFailure(Show::to_string(e))
  }
  {
    n,
    kind,
    dense_crossover,
    symbolic: Some(sym),
    numeric: Some(num),
    dense_cache: None,
    symbolic_count: 1,
    factor_count: 1,
    static_reg,
  }
}

///|
/// Refactorise `a` using the cached symbolic analysis (zero symbolic re-analysis).
pub fn SparseKktSolver::refactor(
  self : SparseKktSolver,
  a : @sparse.Csr,
) -> Unit raise @spec.Refused {
  if a.rows != self.n || a.cols != self.n {
    raise @spec.ShapeMismatch("SparseKktSolver::refactor dimension mismatch")
  }
  match self.numeric {
    Some(nf) => {
      nf.refactor(a) catch {
        e => raise @spec.NumericalFailure(Show::to_string(e))
      }
      self.factor_count += 1
    }
    None => {
      self.dense_cache = Some(a.to_dense())
      self.factor_count += 1
    }
  }
}

///|
/// Solve `A x = rhs` using the cached numeric factorization.
pub fn SparseKktSolver::solve(
  self : SparseKktSolver,
  rhs : ArrayView[Double],
) -> Array[Double] raise @spec.Refused {
  if rhs.length() != self.n {
    raise @spec.ShapeMismatch("SparseKktSolver::solve rhs length mismatch")
  }
  match self.numeric {
    Some(nf) =>
      nf.solve(rhs) catch {
        e => raise @spec.NumericalFailure(Show::to_string(e))
      }
    None =>
      match self.dense_cache {
        Some(mat) => solve_dense(mat, rhs)
        None =>
          raise @spec.NumericalFailure(
            "SparseKktSolver has no active factorization",
          )
      }
  }
}

///|
/// Solve `A x = rhs` with `@fp.DD128` / `moonvec/sparse::residual_f128` iterative refinement.
pub fn SparseKktSolver::solve_refined(
  self : SparseKktSolver,
  a : @sparse.Csr,
  rhs : ArrayView[Double],
  tol~ : Double = 1.0e-12,
  max_iter~ : Int32 = 10,
) -> Array[Double] raise @spec.Refused {
  match self.numeric {
    Some(nf) =>
      @sparse.refine_solve(a, nf, rhs, tol~, max_iter~) catch {
        _ => @sparse.gmres(a, rhs, tol~, max_iter=max_iter * 20)
      }
    None =>
      match self.dense_cache {
        Some(mat) => solve_ir(mat, rhs, max_iter~, tol~)
        None =>
          raise @spec.NumericalFailure(
            "SparseKktSolver has no active factorization",
          )
      }
  }
}

///|
/// Return `(symbolic_analyses, numeric_factorizations)` performed by this solver instance.
pub fn SparseKktSolver::counts(self : SparseKktSolver) -> (Int32, Int32) {
  (self.symbolic_count, self.factor_count)
}
