///|
/// Named solver configuration presets for `SolverConfig`.
#derive(Eq, Debug)
pub(all) enum SolverPreset {
  Fast
  Balanced
  Accurate
  Deterministic
}

///|
/// Unified three-layer solver configuration resolved via `@moonknob.Merge`
/// (`Preset < SolverConfig < Flat`).
#derive(Eq, Debug)
pub(all) struct SolverConfig {
  primal_tol : Double
  dual_tol : Double
  gap_tol : Double
  max_iter : Int32
  max_nodes : Int32
  budget : Int32
  presolve : Bool
  verify_escalate : Bool
  deterministic : Bool
}

///|
/// Construct a `SolverConfig` from a named preset.
pub fn SolverConfig::preset(p : SolverPreset) -> SolverConfig {
  match p {
    Fast =>
      {
        primal_tol: 1.0e-5,
        dual_tol: 1.0e-5,
        gap_tol: 1.0e-5,
        max_iter: 200,
        max_nodes: 500,
        budget: 5000,
        presolve: true,
        verify_escalate: false,
        deterministic: false,
      }
    Balanced =>
      {
        primal_tol: 1.0e-7,
        dual_tol: 1.0e-7,
        gap_tol: 1.0e-7,
        max_iter: 500,
        max_nodes: 2000,
        budget: 20000,
        presolve: true,
        verify_escalate: true,
        deterministic: false,
      }
    Accurate =>
      {
        primal_tol: 1.0e-10,
        dual_tol: 1.0e-10,
        gap_tol: 1.0e-10,
        max_iter: 2000,
        max_nodes: 10000,
        budget: 100000,
        presolve: true,
        verify_escalate: true,
        deterministic: true,
      }
    Deterministic =>
      {
        primal_tol: 1.0e-8,
        dual_tol: 1.0e-8,
        gap_tol: 1.0e-8,
        max_iter: 500,
        max_nodes: 2000,
        budget: 20000,
        presolve: true,
        verify_escalate: true,
        deterministic: true,
      }
  }
}

///|
/// Resolve a `SolverConfig` by layering `Preset < config < flat overrides` via `@moonknob.Merge`.
#callsite(autofill(loc))
pub fn SolverConfig::resolve(
  preset~ : SolverPreset = Balanced,
  config? : SolverConfig,
  primal_tol? : Double,
  dual_tol? : Double,
  gap_tol? : Double,
  max_iter? : Int32,
  max_nodes? : Int32,
  budget? : Int32,
  presolve? : Bool,
  verify_escalate? : Bool,
  deterministic? : Bool,
  wins~ : @moonknob.Wins = @moonknob.Wins::Extra,
  loc~ : SourceLoc,
) -> SolverConfig {
  let _ = loc
  let base = match config {
    Some(c) => c
    None => SolverConfig::preset(preset)
  }
  let m = @moonknob.Merge::new(wins)
  {
    primal_tol: m.pick("primal_tol", base.primal_tol, primal_tol),
    dual_tol: m.pick("dual_tol", base.dual_tol, dual_tol),
    gap_tol: m.pick("gap_tol", base.gap_tol, gap_tol),
    max_iter: m.pick("max_iter", base.max_iter, max_iter),
    max_nodes: m.pick("max_nodes", base.max_nodes, max_nodes),
    budget: m.pick("budget", base.budget, budget),
    presolve: m.pick("presolve", base.presolve, presolve),
    verify_escalate: m.pick(
      "verify_escalate",
      base.verify_escalate,
      verify_escalate,
    ),
    deterministic: m.pick("deterministic", base.deterministic, deterministic),
  }
}

///|
pub impl @moonknob.Mergeable for SolverConfig with fn merge_into(
  self,
  other,
  m,
  prefix,
) {
  let k = fn(name) { @moonknob.Merge::scoped_name(prefix, name) }
  {
    primal_tol: m.pick(k("primal_tol"), self.primal_tol, Some(other.primal_tol)),
    dual_tol: m.pick(k("dual_tol"), self.dual_tol, Some(other.dual_tol)),
    gap_tol: m.pick(k("gap_tol"), self.gap_tol, Some(other.gap_tol)),
    max_iter: m.pick(k("max_iter"), self.max_iter, Some(other.max_iter)),
    max_nodes: m.pick(k("max_nodes"), self.max_nodes, Some(other.max_nodes)),
    budget: m.pick(k("budget"), self.budget, Some(other.budget)),
    presolve: m.pick(k("presolve"), self.presolve, Some(other.presolve)),
    verify_escalate: m.pick(
      k("verify_escalate"),
      self.verify_escalate,
      Some(other.verify_escalate),
    ),
    deterministic: m.pick(
      k("deterministic"),
      self.deterministic,
      Some(other.deterministic),
    ),
  }
}

///|
/// Convert this unified `SolverConfig` into legacy `SolveOptions`.
pub fn SolverConfig::to_options(self : SolverConfig) -> SolveOptions {
  { max_iter: self.max_iter, max_nodes: self.max_nodes, tol: self.primal_tol, }
}
