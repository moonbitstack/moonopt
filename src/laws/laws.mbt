///|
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
pub fn law_step_clamped(
  step : Int32,
  max_step : Int32,
) -> Bool where {
  proof_require: step >= 0 && max_step >= 0 && step <= max_step,
  proof_ensure: res => res == true,
} {
  step <= max_step && step >= 0
}
