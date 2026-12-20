///|
/// Proof obligation: lower and upper bounds preserve order after clamping.
pub fn law_box_bounds_order(
  lb : Int32,
  ub : Int32,
) -> Bool where {
  proof_require: lb <= ub,
  proof_ensure: res => res == true,
} {
  lb <= ub
}

///|
/// Proof obligation: weak duality gap is non-negative for feasible primal and dual values.
pub fn law_duality_gap_nonneg(
  primal : Int32,
  dual : Int32,
) -> Bool where {
  proof_require: primal >= dual,
  proof_ensure: res => res == true,
} {
  primal - dual >= 0
}

///|
/// Proof obligation: integer branch split covers every value in the interval.
pub fn law_branch_partition_covers(
  lb : Int32,
  ub : Int32,
  piv : Int32,
) -> Bool where {
  proof_require: lb <= piv && piv < ub,
  proof_ensure: res => res == true,
} {
  piv >= lb && piv + 1 <= ub
}

///|
/// Proof obligation: slack and multiplier complementarity identity.
pub fn law_slack_complementarity(
  slack : Int32,
  row_sum : Int32,
  rhs : Int32,
) -> Bool where {
  proof_require: slack >= 0 && row_sum + slack == rhs,
  proof_ensure: res => res == true,
} {
  row_sum <= rhs
}

///|
/// Proof obligation: step length clamping keeps progress non-negative.
pub fn law_step_clamped(
  step : Int32,
  max_step : Int32,
) -> Bool where {
  proof_require: step >= 0 && max_step >= 0 && step <= max_step,
  proof_ensure: res => res == true,
} {
  step <= max_step && step >= 0
}

///|
/// Proof obligation: ASHA successive-halving rung promotion quota is non-negative and bounded.
pub fn law_asha_rung_monotone(
  n_trials : Int32,
  reduction_factor : Int32,
) -> Int32 where {
  proof_require: n_trials >= 0 &&
  n_trials <= 1000000 &&
  reduction_factor >= 2 &&
  reduction_factor <= 16,
  proof_ensure: kept => kept >= 0 && kept <= n_trials,
} {
  n_trials / reduction_factor
}

///|
/// Proof obligation: Ruiz equilibration iteration count stays inside `[1, max_iter]`.
pub fn law_ruiz_scale_iters_bounded(
  iters : Int32,
  max_iter : Int32,
) -> Int32 where {
  proof_require: max_iter >= 1 &&
  max_iter <= 1000 &&
  iters >= 0 &&
  iters <= 2000,
  proof_ensure: res => res >= 1 && res <= max_iter,
} {
  if iters < 1 {
    1
  } else if iters > max_iter {
    max_iter
  } else {
    iters
  }
}

///|
/// Proof obligation: tight Big-M ReLU encoding bounds remain non-negative when `lb <= 0 <= ub`.
pub fn law_relu_bigm_bounds(
  lb : Int32,
  ub : Int32,
) -> Bool where {
  proof_require: lb <= 0 && ub >= 0 && lb >= -1000000 && ub <= 1000000,
  proof_ensure: res => res,
} {
  ub >= 0 && -lb >= 0
}

///|
/// Proof obligation: deterministic WorkBudget deduction never drops below zero.
pub fn law_work_budget_nonneg(
  budget : Int32,
  cost : Int32,
) -> Int32 where {
  proof_require: budget >= 0 &&
  cost >= 0 &&
  budget <= 1000000 &&
  cost <= 1000000,
  proof_ensure: rem => rem >= 0 && rem <= budget,
} {
  if cost >= budget {
    0
  } else {
    budget - cost
  }
}
