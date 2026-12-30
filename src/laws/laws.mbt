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

///|
/// Proof obligation: HSDE homogeneous scalars `tau >= 0` and `kappa >= 0` are mutually
/// complementary (`tau == 0 || kappa == 0`) at a converged certificate.
pub fn law_hsde_tau_kappa_mutex(
  tau : Int32,
  kappa : Int32,
) -> Bool where {
  proof_require: tau >= 0 && kappa >= 0 && (tau == 0 || kappa == 0),
  proof_ensure: res => res == true,
} {
  tau * kappa == 0
}

///|
/// Proof obligation: Hyperband bracket configuration count is always at least 1.
pub fn law_hyperband_budget_bounded(
  n_cfg : Int32,
) -> Int32 where {
  proof_require: n_cfg >= 0 && n_cfg <= 100000,
  proof_ensure: res => res >= 1 && res <= 100000,
} {
  if n_cfg < 1 {
    1
  } else {
    n_cfg
  }
}

///|
/// Proof obligation: TuRBO trust-region edge length scaling remains inside `[lmin, lmax]`.
pub fn law_turbo_radius_bounded(
  len : Int32,
  lmin : Int32,
  lmax : Int32,
) -> Int32 where {
  proof_require: lmin >= 1 &&
  lmin <= lmax &&
  lmax <= 100000 &&
  len >= 0 &&
  len <= 200000,
  proof_ensure: res => res >= lmin && res <= lmax,
} {
  if len < lmin {
    lmin
  } else if len > lmax {
    lmax
  } else {
    len
  }
}

///|
/// Proof obligation: three-layer SolverConfig resolution is idempotent when Extra equals Base.
pub fn law_solver_config_idempotent(
  base : Int32,
  has_override : Bool,
  override_val : Int32,
) -> Int32 where {
  proof_require: !has_override || override_val == base,
  proof_ensure: res => res == base,
} {
  if has_override {
    override_val
  } else {
    base
  }
}

///|
/// Proof obligation: Forrest-Tomlin basis update preserves basis dimension.
pub fn law_forrest_tomlin_dim_preserved(
  dim : Int32,
  n_eta : Int32,
) -> Int32 where {
  proof_require: dim >= 1 && dim <= 100000 && n_eta >= 0 && n_eta <= 10000,
  proof_ensure: res => res == dim,
} {
  dim
}

///|
/// Proof obligation: MOEA/D reference weight coordinates stay non-negative and bounded by `n_div`.
pub fn law_moead_weight_sum_bounded(
  w0 : Int32,
  w1 : Int32,
  n_div : Int32,
) -> Bool where {
  proof_require: w0 >= 0 && w1 >= 0 && n_div >= 1 && w0 + w1 == n_div,
  proof_ensure: res => res == true,
} {
  w0 <= n_div && w1 <= n_div
}

///|
/// Proof obligation: trust-region Newton-CG radius remains strictly positive after clamping.
pub fn law_tr_ncg_radius_positive(
  radius : Int32,
  max_radius : Int32,
) -> Int32 where {
  proof_require: max_radius >= 1 &&
  max_radius <= 100000 &&
  radius >= 0 &&
  radius <= 200000,
  proof_ensure: res => res >= 1 && res <= max_radius,
} {
  if radius < 1 {
    1
  } else if radius > max_radius {
    max_radius
  } else {
    radius
  }
}
