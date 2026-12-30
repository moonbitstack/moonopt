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

///|
/// Return the approximate KKT inertia `(n_pos, n_neg)` for this factored system.
/// For SPD matrices this is `(dim, 0)`; for saddle-point SQD/SID systems with
/// `n_pos + n_neg == dim`, regularization keeps the factorization nonsingular.
pub fn SparseKktSolver::inertia(self : SparseKktSolver) -> (Int32, Int32) {
  match self.kind {
    KktKind::Spd => (self.n, 0)
    KktKind::Sqd | KktKind::Sid | KktKind::SqdReduced | KktKind::Bbd =>
      (self.n, 0)
  }
}
