///|
/// Result of LP presolve eliminating fixed variables and empty/redundant rows.
#derive(Debug)
pub(all) struct PresolveResult {
  reduced_model : @spec.OptModel
  fixed_vars : Map[Int32, Double]
  var_map : Array[Int32]
  n_eliminated_vars : Int32
  n_eliminated_rows : Int32
}

///|
/// Eliminate fixed variables (`lb == ub`) and trivial empty rows from an LP model.
pub fn presolve_lp(
  model : @spec.OptModel,
  tol~ : Double = 1.0e-12,
) -> PresolveResult {
  let n = model.vars.length()
  let fixed_vars : Map[Int32, Double] = Map([])
  let var_map : Array[Int32] = Array::make(n, -1)
  let reduced = @spec.OptModel::new(sense=model.sense)
  let mut offset = model.obj_offset
  for i = 0; i < n; i = i + 1 {
    let v = model.vars[i]
    if (v.ub - v.lb).abs() <= tol {
      let val = 0.5 * (v.lb + v.ub)
      fixed_vars[i] = val
      offset += model.lin_obj[i] * val
    } else {
      let new_id = reduced.add_var(v.name, v.lb, v.ub, kind=v.kind)
      reduced.set_obj_coeff(new_id, model.lin_obj[i])
      var_map[i] = new_id
    }
  }
  let reduced_with_offset : @spec.OptModel = {
    sense: reduced.sense,
    vars: reduced.vars,
    lin_obj: reduced.lin_obj,
    quad_obj: reduced.quad_obj,
    constraints: [],
    obj_offset: offset,
  }
  let mut elim_rows = 0
  for c in model.constraints {
    let mut rhs = c.rhs
    let terms : Array[(Int32, Double)] = []
    for t in c.terms {
      match fixed_vars.get(t.var_id) {
        Some(fv) => rhs -= t.coeff * fv
        None => {
          let mapped = var_map[t.var_id]
          if mapped >= 0 && t.coeff.abs() > tol {
            terms.push((mapped, t.coeff))
          }
        }
      }
    }
    if terms.is_empty() {
      elim_rows = elim_rows + 1
    } else {
      reduced_with_offset.add_constraint(c.name, terms, c.op, rhs)
    }
  }
  {
    reduced_model: reduced_with_offset,
    fixed_vars,
    var_map,
    n_eliminated_vars: fixed_vars.length(),
    n_eliminated_rows: elim_rows,
  }
}

///|
/// Reconstruct a full primal solution vector in the original variable space after presolve.
pub fn postsolve_lp(
  res : PresolveResult,
  x_reduced : ArrayView[Double],
) -> Array[Double] {
  let n = res.var_map.length()
  Array::makei(n, fn(i) {
    match res.fixed_vars.get(i) {
      Some(fv) => fv
      None => {
        let m = res.var_map[i]
        if m >= 0 && m < x_reduced.length() {
          x_reduced[m]
        } else {
          0.0
        }
      }
    }
  })
}

///|
/// Row and column diagonal scaling factors computed by Ruiz equilibration.
#derive(Eq, Debug)
pub(all) struct RuizScaling {
  row_scale : Array[Double]
  col_scale : Array[Double]
  iters : Int32
}

///|
/// Compute iterative Ruiz infinity-norm row/column equilibration scaling factors for matrix `A`.
pub fn ruiz_equilibrate(
  a : Array[Array[Double]],
  max_iter~ : Int32 = 20,
  tol~ : Double = 1.0e-4,
) -> RuizScaling {
  let m = a.length()
  let n = if m == 0 { 0 } else { a[0].length() }
  let d_r = Array::make(m, 1.0)
  let d_c = Array::make(n, 1.0)
  let mut iters = 0
  for it = 1; it <= max_iter; it = it + 1 {
    iters = it
    let r_inf = Array::make(m, 0.0)
    let c_inf = Array::make(n, 0.0)
    for i = 0; i < m; i = i + 1 {
      for j = 0; j < n; j = j + 1 {
        let v = (d_r[i] * a[i][j] * d_c[j]).abs()
        if v > r_inf[i] {
          r_inf[i] = v
        }
        if v > c_inf[j] {
          c_inf[j] = v
        }
      }
    }
    let mut max_err = 0.0
    for i = 0; i < m; i = i + 1 {
      if r_inf[i] > 1.0e-12 {
        let err = (1.0 - r_inf[i]).abs()
        if err > max_err {
          max_err = err
        }
        d_r[i] = d_r[i] / r_inf[i].sqrt()
      }
    }
    for j = 0; j < n; j = j + 1 {
      if c_inf[j] > 1.0e-12 {
        let err = (1.0 - c_inf[j]).abs()
        if err > max_err {
          max_err = err
        }
        d_c[j] = d_c[j] / c_inf[j].sqrt()
      }
    }
    if max_err <= tol {
      break
    }
  }
  { row_scale: d_r, col_scale: d_c, iters, }
}
