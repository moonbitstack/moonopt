///|
/// Propagate linear bounds `sum(w_i * x_i) + bias` using `@moonnum/iv` interval arithmetic.
pub fn propagate_linear_interval(
  weights : ArrayView[Double],
  bias : Double,
  var_bounds : Array[@iv.Iv],
) -> @iv.Iv {
  let mut acc = @iv.Iv::point(bias)
  let n = if weights.length() < var_bounds.length() {
    weights.length()
  } else {
    var_bounds.length()
  }
  for i = 0; i < n; i = i + 1 {
    let w = weights[i]
    let term = @iv.Iv::point(w).mul(var_bounds[i])
    acc = acc.add(term)
  }
  acc
}

///|
/// Add tight Big-M MILP constraints encoding `y = max(0, x)` for `lb <= x <= ub`.
pub fn add_relu_piecewise(
  model : @spec.OptModel,
  x_var : Int32,
  y_var : Int32,
  z_bin : Int32,
  lb : Double,
  ub : Double,
) -> Unit {
  if ub <= 0.0 {
    model.add_constraint("relu_zero", [(y_var, 1.0)], Eq, 0.0)
    return
  }
  if lb >= 0.0 {
    model.add_constraint("relu_id", [(y_var, 1.0), (x_var, -1.0)], Eq, 0.0)
    return
  }
  // y >= 0, y >= x, y <= ub * z, y <= x - lb * (1 - z)
  model.add_constraint("relu_ge_0", [(y_var, 1.0)], Ge, 0.0)
  model.add_constraint("relu_ge_x", [(y_var, 1.0), (x_var, -1.0)], Ge, 0.0)
  model.add_constraint("relu_le_ubz", [(y_var, 1.0), (z_bin, -ub)], Le, 0.0)
  model.add_constraint(
    "relu_le_xm",
    [(y_var, 1.0), (x_var, -1.0), (z_bin, -lb)],
    Le,
    -lb,
  )
}

///|
/// Add exact Big-M indicator constraints linking binary `left_bin` to `x <= threshold`.
/// Shared encoder for counterfactual search and tree-ensemble robustness proofs.
pub fn add_tree_split_indicator(
  model : @spec.OptModel,
  feat_var : Int32,
  left_bin : Int32,
  threshold : Double,
  lb : Double,
  ub : Double,
  eps~ : Double = 1.0e-5,
) -> Unit {
  // If left_bin == 1 => x <= threshold; if left_bin == 0 => x >= threshold + eps
  let m_hi = ub - threshold
  let m_lo = threshold + eps - lb
  model.add_constraint(
    "tree_left",
    [(feat_var, 1.0), (left_bin, m_hi)],
    Le,
    threshold + m_hi,
  )
  model.add_constraint(
    "tree_right",
    [(feat_var, 1.0), (left_bin, m_lo)],
    Ge,
    threshold + eps,
  )
}

///|
/// Add Rockafellar-Uryasev linear CVaR constraints at tail level `alpha` in `(0, 1)`.
/// Returns the `(var_t, u_vars)` variable IDs encoding `CVaR_alpha(-r^T w) = t + 1/((1-alpha)*S) * sum u_s`.
pub fn add_cvar_constraints(
  model : @spec.OptModel,
  scenario_returns : Array[Array[Double]],
  alpha : Double,
  weight_vars : Array[Int32],
) -> (Int32, Array[Int32]) raise @spec.Refused {
  let s = scenario_returns.length()
  if s == 0 || alpha <= 0.0 || alpha >= 1.0 {
    raise @spec.InvalidParam("CVaR requires >= 1 scenario and alpha in (0, 1)")
  }
  let var_t = model.add_var("cvar_t", -1.0e9, 1.0e9)
  let u_vars : Array[Int32] = Array(capacity=s)
  for i = 0; i < s; i = i + 1 {
    let ui = model.add_var("cvar_u_\{i}", 0.0, 1.0e9)
    u_vars.push(ui)
    let terms : Array[(Int32, Double)] = [(ui, 1.0), (var_t, 1.0)]
    let row = scenario_returns[i]
    for j = 0; j < weight_vars.length() && j < row.length(); j = j + 1 {
      // Loss = -r_ij * w_j, so u_i >= -r_ij * w_j - t  <=> u_i + t + r_ij * w_j >= 0
      terms.push((weight_vars[j], row[j]))
    }
    model.add_constraint("cvar_sc_\{i}", terms, Ge, 0.0)
  }
  (var_t, u_vars)
}
