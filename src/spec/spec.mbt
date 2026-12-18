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
