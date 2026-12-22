///|
/// Storage class of a model variable.
#derive(Eq, Debug)
pub(all) enum VarKind {
  Continuous
  Integer
  Binary
}

///|
/// Optimisation direction: minimise or maximise the objective.
#derive(Eq, Debug)
pub(all) enum Sense {
  Minimize
  Maximize
}

///|
/// Relation between a linear expression and its right-hand side.
#derive(Eq, Debug)
pub(all) enum RelOp {
  Le
  Eq
  Ge
}

///|
/// Termination status reported by a solver.
#derive(Eq, Debug)
pub(all) enum OptStatus {
  Optimal
  Infeasible
  Unbounded
  MaxIter
  TimeLimit
  Numerical
}

///|
/// A named decision variable with bounds `[lb, ub]` and kind.
#derive(Eq, Debug)
pub(all) struct Var {
  id : Int32
  name : String
  lb : Double
  ub : Double
  kind : VarKind
}

///|
/// One `coeff * x[var_id]` term in a linear constraint.
#derive(Eq, Debug)
pub(all) struct LinearTerm {
  var_id : Int32
  coeff : Double
}

///|
/// One quadratic objective term `coeff * x[var_i] * x[var_j]`.
#derive(Eq, Debug)
pub(all) struct QuadTerm {
  var_i : Int32
  var_j : Int32
  coeff : Double
}

///|
/// A named linear constraint `terms op rhs`.
#derive(Eq, Debug)
pub(all) struct LinearConstraint {
  name : String
  terms : Array[LinearTerm]
  op : RelOp
  rhs : Double
}

///|
/// Mutable optimisation model: variables, objective and linear constraints.
#derive(Debug)
pub(all) struct OptModel {
  sense : Sense
  vars : Array[Var]
  lin_obj : Array[Double]
  quad_obj : Array[QuadTerm]
  constraints : Array[LinearConstraint]
  obj_offset : Double
}

///|
/// Solver budget and tolerance overrides.
#derive(Debug)
pub(all) struct SolveOptions {
  max_iter : Int32
  max_nodes : Int32
  tol : Double
}

///|
/// Point, objective value and work counters returned by a solver.
#derive(Debug)
pub(all) struct SolveResult {
  status : OptStatus
  objective : Double
  x : Array[Double]
  iterations : Int32
  nodes : Int32
}

///|
/// Default options: 2000 iterations, 2000 nodes and `1e-8` tolerance.
pub fn SolveOptions::default() -> SolveOptions {
  { max_iter: 2000, max_nodes: 2000, tol: 1.0e-7, }
}

///|
/// Create an empty model with the requested optimisation sense (minimise by default).
pub fn OptModel::new(sense~ : Sense = Minimize) -> OptModel {
  {
    sense,
    vars: [],
    lin_obj: [],
    quad_obj: [],
    constraints: [],
    obj_offset: 0.0,
  }
}

///|
/// Append a variable named `name` with bounds `[lb, ub]` and optional kind (continuous by default); returns its index.
pub fn OptModel::add_var(
  self : OptModel,
  name : String,
  lb : Double,
  ub : Double,
  kind~ : VarKind = Continuous,
) -> Int32 {
  let id = self.vars.length()
  let eff_lb = match kind {
    Binary => if lb < 0.0 { 0.0 } else { lb }
    _ => lb
  }
  let eff_ub = match kind {
    Binary => if ub > 1.0 { 1.0 } else { ub }
    _ => ub
  }
  self.vars.push({ id, name, lb: eff_lb, ub: eff_ub, kind, })
  self.lin_obj.push(0.0)
  id
}

///|
/// Set a single linear objective coefficient `coeff` at variable `j`.
pub fn OptModel::set_obj_coeff(
  self : OptModel,
  var_id : Int32,
  coeff : Double,
) -> Unit {
  if var_id >= 0 && var_id < self.lin_obj.length() {
    self.lin_obj[var_id] = coeff
  }
}

///|
/// Replace the linear objective vector with `coeffs`.
pub fn OptModel::set_linear_obj(
  self : OptModel,
  coeffs : Array[Double],
) -> Unit {
  let n = if coeffs.length() < self.lin_obj.length() {
    coeffs.length()
  } else {
    self.lin_obj.length()
  }
  for i = 0; i < n; i = i + 1 {
    self.lin_obj[i] = coeffs[i]
  }
}

///|
/// Add `coeff * x_i * x_j` to the quadratic objective.
pub fn OptModel::add_quad_obj(
  self : OptModel,
  var_i : Int32,
  var_j : Int32,
  coeff : Double,
) -> Unit {
  self.quad_obj.push({ var_i, var_j, coeff, })
}

///|
/// Add a named linear constraint `sum(coeff * x[var_id]) op rhs`.
pub fn OptModel::add_constraint(
  self : OptModel,
  name : String,
  terms : Array[(Int32, Double)],
  op : RelOp,
  rhs : Double,
) -> Unit {
  let lin_terms : Array[LinearTerm] = []
  for pair in terms {
    let (var_id, coeff) = pair
    lin_terms.push({ var_id, coeff, })
  }
  self.constraints.push({ name, terms: lin_terms, op, rhs, })
}

///|
/// Evaluate the objective at `x`: linear terms, offset and each quadratic term with its 0.5 factor.
pub fn OptModel::eval_obj(self : OptModel, x : Array[Double]) -> Double {
  let mut val = self.obj_offset
  for i = 0; i < self.lin_obj.length() && i < x.length(); i = i + 1 {
    val += self.lin_obj[i] * x[i]
  }
  for qt in self.quad_obj {
    if qt.var_i >= 0 &&
      qt.var_i < x.length() &&
      qt.var_j >= 0 &&
      qt.var_j < x.length() {
      val += 0.5 * qt.coeff * x[qt.var_i] * x[qt.var_j]
    }
  }
  val
}

///|
/// Rich fourteen-state solver termination status aligned with mathematical programming standards.
#derive(Eq, Debug)
pub(all) enum Termination {
  Optimal
  Infeasible
  Unbounded
  InfeasibleOrUnbounded
  DualInfeasible
  AlmostOptimal
  IterLimit
  NodeLimit
  WorkLimit
  TimeLimit
  SolutionLimit
  NumericalError
  UserInterrupt
  NotSolved
}

///|
/// Convert a legacy six-state `OptStatus` into its `Termination` counterpart.
pub fn Termination::from_status(st : OptStatus) -> Termination {
  match st {
    OptStatus::Optimal => Optimal
    OptStatus::Infeasible => Infeasible
    OptStatus::Unbounded => Unbounded
    OptStatus::MaxIter => IterLimit
    OptStatus::TimeLimit => TimeLimit
    OptStatus::Numerical => NumericalError
  }
}

///|
/// Project a `Termination` status back onto the compact `OptStatus` enum.
pub fn Termination::to_status(self : Termination) -> OptStatus {
  match self {
    Optimal | AlmostOptimal | SolutionLimit => OptStatus::Optimal
    Infeasible | InfeasibleOrUnbounded => OptStatus::Infeasible
    Unbounded | DualInfeasible => OptStatus::Unbounded
    IterLimit | NodeLimit | WorkLimit | UserInterrupt | NotSolved =>
      OptStatus::MaxIter
    TimeLimit => OptStatus::TimeLimit
    NumericalError => OptStatus::Numerical
  }
}

///|
/// Deterministic solver effort budget replacing wall-clock timeouts for reproducible runs.
#derive(Eq, Debug)
pub(all) struct WorkBudget {
  max_work : Double
  max_iters : Int32
  max_nodes : Int32
  deterministic : Bool
}

///|
/// Construct the default deterministic work budget.
pub fn WorkBudget::default() -> WorkBudget {
  { max_work: 1.0e7, max_iters: 2000, max_nodes: 2000, deterministic: true, }
}

///|
/// Return whether `iters`, `nodes`, or `work` has exhausted this budget.
pub fn WorkBudget::exhausted(
  self : WorkBudget,
  iters : Int32,
  nodes : Int32,
  work : Double,
) -> Bool {
  iters >= self.max_iters || nodes >= self.max_nodes || work >= self.max_work
}

///|
/// Named symbolic parameter enabling sensitivity differentiation and model updates.
#derive(Eq, Debug)
pub(all) struct Param {
  id : Int32
  name : String
  value : Double
}

///|
/// One weighted/lexicographic objective layer in a multi-objective specification.
#derive(Eq, Debug)
pub(all) struct Goal {
  priority : Int32
  weight : Double
  lin_obj : Array[Double]
}

///|
/// Container for multi-objective hierarchical and weighted goals.
#derive(Debug)
pub(all) struct Goals {
  goals : Array[Goal]
}

///|
/// Create an empty multi-objective `Goals` list.
pub fn Goals::new() -> Goals {
  { goals: [], }
}

///|
/// Append a goal sorted by descending `priority`.
pub fn Goals::add(
  self : Goals,
  priority : Int32,
  weight : Double,
  lin_obj : Array[Double],
) -> Unit {
  self.goals.push({ priority, weight, lin_obj, })
  self.goals.sort_by(fn(a, b) { b.priority - a.priority })
}

///|
/// Special Ordered Set constraint kind (`SOS1`: at most one nonzero; `SOS2`: at most two adjacent nonzeros).
#derive(Eq, Debug)
pub(all) enum SosKind {
  Sos1
  Sos2
}

///|
/// Special Ordered Set constraint over weighted variable references.
#derive(Eq, Debug)
pub(all) struct SosConstraint {
  name : String
  kind : SosKind
  vars : Array[Int32]
  weights : Array[Double]
}

///|
/// Indicator constraint: when binary `ind_var == active_val`, enforce `linear`.
#derive(Eq, Debug)
pub(all) struct IndicatorConstraint {
  name : String
  ind_var : Int32
  active_val : Bool
  linear : LinearConstraint
}

///|
/// Two-sided ranged linear constraint `lhs <= sum(coeff * x_j) <= rhs`.
#derive(Eq, Debug)
pub(all) struct RangeConstraint {
  name : String
  terms : Array[LinearTerm]
  lhs : Double
  rhs : Double
}

///|
/// Symmetric positive semidefinite linear matrix inequality constraint `sum x_k A_k - B >= 0`.
#derive(Debug)
pub(all) struct PsdConstraint {
  name : String
  dim : Int32
  var_ids : Array[Int32]
  coeffs : Array[Array[Double]]
  rhs : Array[Double]
}

///|
/// Lifecycle progress callback bundle invoked during long solves.
pub(all) struct Events {
  on_iter : (Int32, Double, Double) -> Bool
  on_incumbent : (Int32, Double, ArrayView[Double]) -> Unit
}

///|
/// Construct a no-op `Events` callback bundle that never interrupts.
pub fn Events::none() -> Events {
  { on_iter: fn(_, _, _) { true }, on_incumbent: fn(_, _, _) { () }, }
}

///|
/// Open nonlinear oracle contract separating objective/constraint evaluation from solvers.
pub(open) trait Evaluator {
  fn eval_obj(Self, ArrayView[Double]) -> Double
  fn eval_grad(Self, ArrayView[Double]) -> Array[Double]
  fn eval_constraints(Self, ArrayView[Double]) -> Array[Double]
  fn eval_jacobian(Self, ArrayView[Double]) -> Array[Array[Double]]
}
