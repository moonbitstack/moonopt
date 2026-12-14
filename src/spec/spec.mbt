///|
#derive(Eq, Debug)
pub(all) enum VarKind {
  Continuous
  Integer
  Binary
}

///|
#derive(Eq, Debug)
pub(all) enum Sense {
  Minimize
  Maximize
}

///|
#derive(Eq, Debug)
pub(all) enum RelOp {
  Le
  Eq
  Ge
}

///|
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
#derive(Eq, Debug)
pub(all) struct Var {
  id : Int32
  name : String
  lb : Double
  ub : Double
  kind : VarKind
}

///|
#derive(Eq, Debug)
pub(all) struct LinearTerm {
  var_id : Int32
  coeff : Double
}

///|
#derive(Eq, Debug)
pub(all) struct QuadTerm {
  var_i : Int32
  var_j : Int32
  coeff : Double
}

///|
#derive(Eq, Debug)
pub(all) struct LinearConstraint {
  name : String
  terms : Array[LinearTerm]
  op : RelOp
  rhs : Double
}

///|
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
#derive(Debug)
pub(all) struct SolveOptions {
  max_iter : Int32
  max_nodes : Int32
  tol : Double
}

///|
#derive(Debug)
pub(all) struct SolveResult {
  status : OptStatus
  objective : Double
  x : Array[Double]
  iterations : Int32
  nodes : Int32
}

///|
pub fn SolveOptions::default() -> SolveOptions {
  { max_iter: 2000, max_nodes: 2000, tol: 1.0e-7, }
}

///|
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
pub fn OptModel::add_quad_obj(
  self : OptModel,
  var_i : Int32,
  var_j : Int32,
  coeff : Double,
) -> Unit {
  self.quad_obj.push({ var_i, var_j, coeff, })
}

///|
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
