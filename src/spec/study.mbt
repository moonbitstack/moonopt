///|
/// Optuna-style define-by-run trial context passed into an objective closure.
pub struct TrialCtx {
  id : Int32
  params : Map[String, Double]
  mut state : TrialState
  mut last_step : Double
  mut last_value : Double
  mut rng : UInt64
  scheduler : &MultiFidelityScheduler?
}

///|
fn TrialCtx::next_u01(self : TrialCtx) -> Double {
  let mut x = self.rng
  x = x ^ (x << 13)
  x = x ^ (x >> 7)
  x = x ^ (x << 17)
  self.rng = if x == 0UL { 0x9e3779b97f4a7c15UL } else { x }
  (self.rng >> 11).to_double() / 9007199254740992.0
}

///|
/// Suggest a continuous floating-point parameter dynamically inside a trial.
pub fn TrialCtx::suggest_float(
  self : TrialCtx,
  name : String,
  lo : Double,
  hi : Double,
  log_scale~ : Bool = false,
) -> Double raise Refused {
  if hi < lo || (log_scale && lo <= 0.0) {
    raise InvalidParam("invalid float range for \{name}")
  }
  match self.params.get(name) {
    Some(v) => v
    None => {
      let u = self.next_u01()
      let v = if log_scale {
        let ll = @math.ln(lo)
        let lh = @math.ln(hi)
        @math.exp(ll + u * (lh - ll))
      } else {
        lo + u * (hi - lo)
      }
      self.params[name] = v
      v
    }
  }
}

///|
/// Suggest an integer parameter dynamically inside a trial.
pub fn TrialCtx::suggest_int(
  self : TrialCtx,
  name : String,
  lo : Int32,
  hi : Int32,
  log_scale~ : Bool = false,
) -> Int32 raise Refused {
  if hi < lo || (log_scale && lo <= 0) {
    raise InvalidParam("invalid int range for \{name}")
  }
  match self.params.get(name) {
    Some(v) => v.round().to_int()
    None => {
      let u = self.next_u01()
      let raw = if log_scale {
        let ll = @math.ln(lo.to_double())
        let lh = @math.ln(hi.to_double())
        @math.exp(ll + u * (lh - ll))
      } else {
        lo.to_double() + u * (hi - lo).to_double()
      }
      let r = raw.round().to_int()
      let c = if r < lo { lo } else if r > hi { hi } else { r }
      self.params[name] = c.to_double()
      c
    }
  }
}

///|
/// Suggest a categorical parameter choice dynamically inside a trial.
pub fn TrialCtx::suggest_categorical(
  self : TrialCtx,
  name : String,
  choices : Array[String],
) -> String raise Refused {
  if choices.is_empty() {
    raise InvalidParam("categorical choices must be non-empty for \{name}")
  }
  let idx = match self.params.get(name) {
    Some(v) => {
      let k = v.round().to_int()
      if k < 0 {
        0
      } else if k >= choices.length() {
        choices.length() - 1
      } else {
        k
      }
    }
    None => {
      let u = self.next_u01()
      let k = (u * choices.length().to_double()).to_int()
      let c = if k >= choices.length() { choices.length() - 1 } else { k }
      self.params[name] = c.to_double()
      c
    }
  }
  choices[idx]
}

///|
/// Record an intermediate objective value at resource `step`.
pub fn TrialCtx::report(self : TrialCtx, step : Double, value : Double) -> Unit {
  self.last_step = step
  self.last_value = value
}

///|
/// Return `true` when the attached multi-fidelity scheduler recommends pruning this trial.
pub fn TrialCtx::should_prune(self : TrialCtx) -> Bool {
  match self.scheduler {
    Some(s) => {
      let prune = s.should_prune(self.id, self.last_step, self.last_value)
      if prune {
        self.state = Pruned
      }
      prune
    }
    None => false
  }
}

///|
/// Define-by-run optimization study wrapping trial history, optional optimizer, and pruner.
pub struct Study {
  name : String
  sense : Sense
  trials : Array[Trial]
  mut next_id : Int32
  seed : UInt64
  optimizer : &AskTellOptimizer?
  scheduler : &MultiFidelityScheduler?
}

///|
/// Create a new `Study` (defaults to minimization).
pub fn Study::new(
  name~ : String = "default",
  sense~ : Sense = Minimize,
  seed~ : UInt64 = 42UL,
  optimizer? : &AskTellOptimizer,
  scheduler? : &MultiFidelityScheduler,
) -> Study {
  { name, sense, trials: [], next_id: 0, seed, optimizer, scheduler, }
}

///|
/// Run `n_trials` sequential define-by-run trials and return the best completed trial.
pub fn Study::optimize(
  self : Study,
  n_trials : Int32,
  objective : (TrialCtx) -> Double raise Refused,
) -> Trial? {
  for _i = 0; _i < n_trials; _i = _i + 1 {
    let id = self.next_id
    self.next_id = id + 1
    let seed = self.seed +
      (id.to_int64().reinterpret_as_uint64() + 1UL) * 0x9e3779b97f4a7c15UL
    let seeded_params = match self.optimizer {
      Some(opt) => opt.ask()
      None => Map([])
    }
    let ctx : TrialCtx = {
      id,
      params: seeded_params,
      state: Running,
      last_step: 1.0,
      last_value: 0.0,
      rng: if seed == 0UL {
        1UL
      } else {
        seed
      },
      scheduler: self.scheduler,
    }
    let outcome : Result[Double, Refused] = Ok(objective(ctx)) catch {
      e => Err(e)
    }
    let trial : Trial = match outcome {
      Ok(val) => {
        let min_val = match self.sense {
          Minimize => val
          Maximize => -val
        }
        let st = if ctx.state == Pruned { Pruned } else { Complete }
        {
          id,
          params: ctx.params,
          values: [min_val],
          constraints: [],
          fidelity: ctx.last_step,
          state: st,
        }
      }
      Err(_) =>
        {
          id,
          params: ctx.params,
          values: [],
          constraints: [],
          fidelity: ctx.last_step,
          state: Failed,
        }
    }
    self.trials.push(trial)
    match self.optimizer {
      Some(opt) => opt.tell(trial)
      None => ()
    }
  }
  self.best_trial()
}

///|
/// Return the best completed trial recorded in this study.
pub fn Study::best_trial(self : Study) -> Trial? {
  let mut best : Trial? = None
  for t in self.trials {
    if t.state != Complete {
      continue
    }
    match best {
      None => best = Some(t)
      Some(b) => if t.primary_value() < b.primary_value() { best = Some(t) }
    }
  }
  best
}

///|
/// Return all trials recorded in this study.
pub fn Study::history(self : Study) -> ArrayView[Trial] {
  self.trials[:]
}
