///|
/// Objective-coefficient sensitivity interval keeping the optimal basis/solution optimal.
#derive(Eq, Debug)
pub(all) struct SensitivityRange {
  var_id : Int32
  current : Double
  allow_decrease : Double
  allow_increase : Double
}

///|
/// Estimate allowable objective coefficient decrease/increase ranges via perturbation probing.
pub fn lp_ranging(
  model : @spec.OptModel,
  tol~ : Double = 1.0e-6,
) -> Array[SensitivityRange] {
  let base = solve_lp(model, tol~)
  let out : Array[SensitivityRange] = []
  if base.status != @spec.OptStatus::Optimal {
    return out
  }
  let probes = [1.0e-4, 1.0e-2, 0.1, 1.0, 10.0]
  for j = 0; j < model.vars.length(); j = j + 1 {
    let mut dec = 0.0
    let mut inc = 0.0
    for step in probes {
      let m_inc = model.copy()
      m_inc.set_obj_coeff(j, model.lin_obj[j] + step)
      let ri = solve_lp(m_inc, tol~)
      if ri.status == @spec.OptStatus::Optimal {
        let mut same = true
        for k = 0; k < base.x.length(); k = k + 1 {
          if (ri.x[k] - base.x[k]).abs() > 1.0e-5 {
            same = false
            break
          }
        }
        if same {
          inc = step
        }
      }
      let m_dec = model.copy()
      m_dec.set_obj_coeff(j, model.lin_obj[j] - step)
      let rd = solve_lp(m_dec, tol~)
      if rd.status == @spec.OptStatus::Optimal {
        let mut same = true
        for k = 0; k < base.x.length(); k = k + 1 {
          if (rd.x[k] - base.x[k]).abs() > 1.0e-5 {
            same = false
            break
          }
        }
        if same {
          dec = step
        }
      }
    }
    out.push({
      var_id: j,
      current: model.lin_obj[j],
      allow_decrease: dec,
      allow_increase: inc,
    })
  }
  out
}
