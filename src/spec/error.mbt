///|
/// Unified domain and validation error for modeling, DCP checks, and numerical routines.
#derive(Eq, Debug)
pub(all) suberror Refused {
  InvalidParam(String)
  ShapeMismatch(String)
  NonConvex(String)
  NumericalFailure(String)
}

///|
/// Return a human-readable explanation of this refusal error.
pub fn Refused::message(self : Refused) -> String {
  match self {
    InvalidParam(msg) => "invalid parameter: " + msg
    ShapeMismatch(msg) => "shape mismatch: " + msg
    NonConvex(msg) => "non-convex expression: " + msg
    NumericalFailure(msg) => "numerical failure: " + msg
  }
}

///|
/// Classify this refusal error for `@moonward` retry/breaker policies.
pub fn Refused::error_class(self : Refused) -> @moonward.ErrorClass {
  match self {
    InvalidParam(_) | ShapeMismatch(_) | NonConvex(_) =>
      @moonward.ErrorClass::Refused
    NumericalFailure(_) => @moonward.ErrorClass::Broken
  }
}

///|
pub impl @moonward.ErrorClassified for Refused with fn error_class(self) {
  Refused::error_class(self)
}

///|
/// Numerical accuracy focus level controlling refinement and precision escalation.
#derive(Eq, Debug)
pub(all) enum NumericFocus {
  Default
  Moderate
  High
  Exact
}

///|
/// Bounded pool storing distinct feasible solutions ranked by objective value.
#derive(Debug)
pub struct SolutionPool {
  solutions : Array[SolveResult]
  max_size : Int32
  sense : Sense
}

///|
/// Create an empty `SolutionPool` retaining at most `max_size` solutions.
pub fn SolutionPool::new(
  max_size~ : Int32 = 10,
  sense~ : Sense = Minimize,
) -> SolutionPool {
  let cap = if max_size < 1 { 1 } else { max_size }
  { solutions: [], max_size: cap, sense, }
}

///|
/// Insert a feasible candidate into the pool, keeping entries sorted best-first.
pub fn SolutionPool::push(self : SolutionPool, sol : SolveResult) -> Unit {
  if sol.status != Optimal {
    return
  }
  self.solutions.push(sol)
  let is_min = self.sense == Minimize
  self.solutions.sort_by(fn(a, b) {
    if is_min {
      if a.objective < b.objective {
        -1
      } else if a.objective > b.objective {
        1
      } else {
        0
      }
    } else if a.objective > b.objective {
      -1
    } else if a.objective < b.objective {
      1
    } else {
      0
    }
  })
  while self.solutions.length() > self.max_size {
    let _ = self.solutions.pop()
  }
}

///|
/// Return the best solution currently recorded in the pool, if any.
pub fn SolutionPool::best(self : SolutionPool) -> SolveResult? {
  if self.solutions.is_empty() {
    None
  } else {
    Some(self.solutions[0])
  }
}

///|
/// Return a deep copy of this optimization model.
pub fn OptModel::copy(self : OptModel) -> OptModel {
  let vars : Array[Var] = Array(capacity=self.vars.length())
  for v in self.vars {
    vars.push(v)
  }
  let quad_obj : Array[QuadTerm] = Array(capacity=self.quad_obj.length())
  for q in self.quad_obj {
    quad_obj.push(q)
  }
  let constraints : Array[LinearConstraint] = Array(
    capacity=self.constraints.length(),
  )
  for c in self.constraints {
    constraints.push({
      name: c.name,
      terms: c.terms.copy(),
      op: c.op,
      rhs: c.rhs,
    })
  }
  {
    sense: self.sense,
    vars,
    lin_obj: self.lin_obj.copy(),
    quad_obj,
    constraints,
    obj_offset: self.obj_offset,
  }
}

///|
/// Return a continuous LP/QP relaxation of this model with all integer and binary kinds relaxed.
pub fn OptModel::relax(self : OptModel) -> OptModel {
  let m = self.copy()
  for i = 0; i < m.vars.length(); i = i + 1 {
    let v = m.vars[i]
    m.vars[i] = {
      id: v.id,
      name: v.name,
      lb: v.lb,
      ub: v.ub,
      kind: Continuous,
    }
  }
  m
}

///|
/// Zero out all linear and quadratic objective coefficients while keeping variables and constraints.
pub fn OptModel::reset_obj(self : OptModel) -> OptModel {
  let m = self.copy()
  for i = 0; i < m.lin_obj.length(); i = i + 1 {
    m.lin_obj[i] = 0.0
  }
  m.quad_obj.clear()
  m
}
