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

///|
/// Domain specification for a single black-box or hyperparameter search dimension.
#derive(Eq, Debug)
pub(all) enum ParamDomain {
  Float(lo~ : Double, hi~ : Double, log_scale~ : Bool)
  Int(lo~ : Int32, hi~ : Int32, log_scale~ : Bool)
  Categorical(choices~ : Array[String])
}

///|
/// One named search parameter with optional conditional activation predicate.
#derive(Eq, Debug)
pub(all) struct ParamSpec {
  name : String
  domain : ParamDomain
  cond_parent : String?
  cond_value : Double?
}

///|
/// Search space definition shared across all `AskTellOptimizer` implementations and `*/auto`.
#derive(Eq, Debug)
pub struct SearchSpace {
  params : Array[ParamSpec]
}

///|
/// Create an empty search space.
pub fn SearchSpace::new() -> SearchSpace {
  { params: [], }
}

///|
/// Register a continuous floating-point hyperparameter.
pub fn SearchSpace::add_float(
  self : SearchSpace,
  name : String,
  lo : Double,
  hi : Double,
  log_scale~ : Bool = false,
  cond_parent? : String,
  cond_value? : Double,
) -> SearchSpace raise Refused {
  if hi < lo || lo.is_nan() || hi.is_nan() {
    raise InvalidParam("float domain requires finite lo <= hi for \{name}")
  }
  if log_scale && lo <= 0.0 {
    raise InvalidParam("log_scale float domain requires lo > 0 for \{name}")
  }
  self.params.push({
    name,
    domain: Float(lo~, hi~, log_scale~),
    cond_parent,
    cond_value,
  })
  self
}

///|
/// Register an integer hyperparameter.
pub fn SearchSpace::add_int(
  self : SearchSpace,
  name : String,
  lo : Int32,
  hi : Int32,
  log_scale~ : Bool = false,
  cond_parent? : String,
  cond_value? : Double,
) -> SearchSpace raise Refused {
  if hi < lo {
    raise InvalidParam("int domain requires lo <= hi for \{name}")
  }
  if log_scale && lo <= 0 {
    raise InvalidParam("log_scale int domain requires lo > 0 for \{name}")
  }
  self.params.push({
    name,
    domain: Int(lo~, hi~, log_scale~),
    cond_parent,
    cond_value,
  })
  self
}

///|
/// Register a categorical hyperparameter indexed by `0 .. choices.length() - 1`.
pub fn SearchSpace::add_categorical(
  self : SearchSpace,
  name : String,
  choices : Array[String],
  cond_parent? : String,
  cond_value? : Double,
) -> SearchSpace raise Refused {
  if choices.is_empty() {
    raise InvalidParam("categorical domain requires >= 1 choice for \{name}")
  }
  self.params.push({
    name,
    domain: Categorical(choices~),
    cond_parent,
    cond_value,
  })
  self
}

///|
/// Return the number of declared parameters in this search space.
pub fn SearchSpace::dim(self : SearchSpace) -> Int32 {
  self.params.length()
}

///|
/// Check whether parameter `spec` is active under the sampled values in `params`.
pub fn SearchSpace::is_active(
  _self : SearchSpace,
  spec : ParamSpec,
  params : Map[String, Double],
) -> Bool {
  match (spec.cond_parent, spec.cond_value) {
    (Some(parent), Some(target)) =>
      match params.get(parent) {
        Some(v) => (v - target).abs() < 1.0e-9
        None => false
      }
    _ => true
  }
}

///|
/// Clamp a raw parameter value into the valid bounds of `spec.domain`.
pub fn SearchSpace::clip(
  _self : SearchSpace,
  spec : ParamSpec,
  value : Double,
) -> Double {
  match spec.domain {
    Float(lo~, hi~, ..) =>
      if value < lo {
        lo
      } else if value > hi {
        hi
      } else {
        value
      }
    Int(lo~, hi~, ..) => {
      let r = value.round()
      let l = lo.to_double()
      let h = hi.to_double()
      if r < l {
        l
      } else if r > h {
        h
      } else {
        r
      }
    }
    Categorical(choices~) => {
      let r = value.round()
      let max_i = (choices.length() - 1).to_double()
      if r < 0.0 {
        0.0
      } else if r > max_i {
        max_i
      } else {
        r
      }
    }
  }
}

///|
/// Map a unit coordinate `u` in `[0, 1]` into the parameter's natural domain.
pub fn ParamSpec::from_unit(self : ParamSpec, u : Double) -> Double {
  let t = if u < 0.0 { 0.0 } else if u > 1.0 { 1.0 } else { u }
  match self.domain {
    Float(lo~, hi~, log_scale~) =>
      if log_scale {
        let ll = @math.ln(lo)
        let lh = @math.ln(hi)
        @math.exp(ll + t * (lh - ll))
      } else {
        lo + t * (hi - lo)
      }
    Int(lo~, hi~, log_scale~) => {
      let raw = if log_scale {
        let ll = @math.ln(lo.to_double())
        let lh = @math.ln(hi.to_double())
        @math.exp(ll + t * (lh - ll))
      } else {
        lo.to_double() + t * (hi - lo).to_double()
      }
      let r = raw.round()
      if r < lo.to_double() {
        lo.to_double()
      } else if r > hi.to_double() {
        hi.to_double()
      } else {
        r
      }
    }
    Categorical(choices~) => {
      let n = choices.length()
      let idx = (t * n.to_double()).to_int()
      if idx >= n {
        (n - 1).to_double()
      } else {
        idx.to_double()
      }
    }
  }
}

///|
/// Map a natural domain value `v` back into `[0, 1]`.
pub fn ParamSpec::to_unit(self : ParamSpec, v : Double) -> Double {
  let u = match self.domain {
    Float(lo~, hi~, log_scale~) =>
      if hi == lo {
        0.5
      } else if log_scale {
        (@math.ln(v) - @math.ln(lo)) / (@math.ln(hi) - @math.ln(lo))
      } else {
        (v - lo) / (hi - lo)
      }
    Int(lo~, hi~, log_scale~) =>
      if hi == lo {
        0.5
      } else if log_scale {
        (@math.ln(v) - @math.ln(lo.to_double())) /
        (@math.ln(hi.to_double()) - @math.ln(lo.to_double()))
      } else {
        (v - lo.to_double()) / (hi - lo).to_double()
      }
    Categorical(choices~) =>
      if choices.length() <= 1 {
        0.5
      } else {
        v / (choices.length() - 1).to_double()
      }
  }
  if u < 0.0 {
    0.0
  } else if u > 1.0 {
    1.0
  } else {
    u
  }
}

///|
/// Lifecycle status of a single hyperparameter evaluation trial.
#derive(Eq, Debug)
pub(all) enum TrialState {
  Running
  Complete
  Pruned
  Failed
}

///|
/// Evaluation record passed to `AskTellOptimizer::tell` (minimization convention; constraints `<= 0` are feasible).
#derive(Debug)
pub(all) struct Trial {
  id : Int32
  params : Map[String, Double]
  values : Array[Double]
  constraints : Array[Double]
  fidelity : Double
  state : TrialState
}

///|
/// Construct a completed minimization trial record.
pub fn Trial::complete(
  id : Int32,
  params : Map[String, Double],
  values : Array[Double],
  constraints~ : Array[Double] = [],
  fidelity~ : Double = 1.0,
) -> Trial {
  { id, params, values, constraints, fidelity, state: Complete, }
}

///|
/// Return `true` when every recorded constraint value satisfies `c <= 0.0`.
pub fn Trial::is_feasible(self : Trial) -> Bool {
  for c in self.constraints {
    if c > 0.0 {
      return false
    }
  }
  true
}

///|
/// Return the primary (first) objective value, or `+1e300` when missing.
pub fn Trial::primary_value(self : Trial) -> Double {
  if self.values.is_empty() {
    1.0e300
  } else {
    self.values[0]
  }
}

///|
/// Open contract for decoupled Ask-Tell black-box and hyperparameter optimizers.
pub(open) trait AskTellOptimizer {
  fn ask(Self) -> Map[String, Double]
  fn tell(Self, Trial) -> Unit
  fn best_trial(Self) -> Trial?
}

///|
/// Open contract for multi-fidelity rung schedulers such as Hyperband and ASHA.
pub(open) trait MultiFidelityScheduler {
  fn should_prune(Self, Int32, Double, Double) -> Bool
  fn next_rung(Self, Double) -> Double?
}
