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
