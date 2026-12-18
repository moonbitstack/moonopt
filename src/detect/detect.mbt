///|
/// Coarse model class detected from variable kinds and quadratic terms.
#derive(Eq, Debug)
pub(all) enum ProblemClass {
  LP
  MILP
  QP
  MIQP
}

///|
/// Structural fingerprint: dimensions, non-zeros, quadratic flag and class.
#derive(Eq, Debug)
pub(all) struct ModelProfile {
  num_vars : Int32
  num_int : Int32
  num_bin : Int32
  num_constraints : Int32
  nnz : Int32
  has_quad : Bool
  problem_class : ProblemClass
}

///|
/// Inspect a model and classify it as LP, MILP, QP or MIQP.
pub fn detect_problem(model : @spec.OptModel) -> ModelProfile {
  let mut num_int = 0
  let mut num_bin = 0
  for v in model.vars {
    match v.kind {
      @spec.VarKind::Integer => num_int += 1
      @spec.VarKind::Binary => num_bin += 1
      @spec.VarKind::Continuous => ()
    }
  }
  let mut nnz = 0
  for c in model.constraints {
    nnz += c.terms.length()
  }
  let has_quad = model.quad_obj.length() > 0
  let has_discrete = num_int > 0 || num_bin > 0
  let problem_class : ProblemClass = match (has_quad, has_discrete) {
    (false, false) => LP
    (false, true) => MILP
    (true, false) => QP
    (true, true) => MIQP
  }
  {
    num_vars: model.vars.length(),
    num_int,
    num_bin,
    num_constraints: model.constraints.length(),
    nnz,
    has_quad,
    problem_class,
  }
}
