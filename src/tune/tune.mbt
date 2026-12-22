// Copyright 2026 Leo Cheng
// SPDX-License-Identifier: Apache-2.0

///|
/// Solver engine identifier chosen by a routing `Selector`.
#derive(Eq, Debug)
pub(all) enum EngineChoice {
  Simplex
  NetworkSimplex
  Ipm
  Pdhg
  Mip
  ExactSimplex
}

///|
/// Open contract for fingerprint-driven solver routing strategies.
pub(open) trait Selector {
  fn select(Self, @detect.StructureFingerprint) -> Array[EngineChoice]
}

///|
/// Zero-weight deterministic rule-based selector ordering candidate solvers by model structure.
pub struct FingerprintSelector {
  pdhg_nnz_threshold : Int32
  ipm_density_threshold : Double
}

///|
/// Create a `FingerprintSelector` with default sparsity thresholds.
pub fn FingerprintSelector::default() -> FingerprintSelector {
  { pdhg_nnz_threshold: 20000, ipm_density_threshold: 0.25, }
}

///|
pub impl Selector for FingerprintSelector with fn select(self, fp) {
  match fp.profile.problem_class {
    @detect.ProblemClass::MILP | @detect.ProblemClass::MIQP =>
      [EngineChoice::Mip]
    @detect.ProblemClass::QP => [EngineChoice::Ipm]
    @detect.ProblemClass::LP =>
      if fp.is_network_flow {
        [EngineChoice::NetworkSimplex, EngineChoice::Simplex, EngineChoice::Ipm]
      } else if fp.profile.nnz >= self.pdhg_nnz_threshold {
        [EngineChoice::Pdhg, EngineChoice::Ipm, EngineChoice::Simplex]
      } else if fp.density >= self.ipm_density_threshold &&
        fp.profile.num_vars >= 50 {
        [EngineChoice::Ipm, EngineChoice::Simplex, EngineChoice::Pdhg]
      } else {
        [EngineChoice::Simplex, EngineChoice::Ipm, EngineChoice::Pdhg]
      }
  }
}
