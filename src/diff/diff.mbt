///|
/// Forward implicit sensitivity `(dx, dlambda)` of an optimal QP solution.
#derive(Eq, Debug)
pub(all) struct KktDiffResult {
  dx : Array[Double]
  dlambda : Array[Double]
}

///|
/// Adjoint implicit sensitivity `(dL/dc, dL/db_active)` for downstream differentiable layers.
#derive(Eq, Debug)
pub(all) struct KktVjpResult {
  dc : Array[Double]
  db : Array[Double]
}

///|
/// Implicit forward sensitivity (JVP) of `min 0.5 x^T Q x + c^T x s.t. A_act x = b_act`
/// with respect to objective perturbation `dc` and active RHS perturbation `db`.
pub fn qp_kkt_jvp(
  q : Array[Array[Double]],
  a_active : Array[Array[Double]],
  dc : ArrayView[Double],
  db : ArrayView[Double],
  reg~ : Double = 1.0e-10,
) -> KktDiffResult raise @spec.Refused {
  // KKT: Q x + A^T lam + c = 0, A x - b = 0
  // Differentiating: [Q, A^T; A, 0] [dx; dlam] = [-dc; db]
  let neg_dc = Array::makei(dc.length(), fn(i) { -dc[i] })
  let (dx, dlambda) = @kkt.solve_sid(q, a_active, neg_dc[:], db, reg~)
  { dx, dlambda, }
}

///|
/// Implicit adjoint sensitivity (VJP) mapping upstream loss gradient `grad_x = dL/dx*`
/// back to `(dL/dc, dL/db_active)` for `moondl/sci.DiffOptLayer`.
pub fn qp_kkt_vjp(
  q : Array[Array[Double]],
  a_active : Array[Array[Double]],
  grad_x : ArrayView[Double],
  reg~ : Double = 1.0e-10,
) -> KktVjpResult raise @spec.Refused {
  let m = a_active.length()
  let zero_r = Array::make(m, 0.0)
  // Solve symmetric KKT: [Q, A^T; A, 0] [u; v] = [-grad_x; 0]
  // Then dL/dc = u, dL/db = -v
  let neg_g = Array::makei(grad_x.length(), fn(i) { -grad_x[i] })
  let (u, v) = @kkt.solve_sid(q, a_active, neg_g[:], zero_r[:], reg~)
  let db = Array::makei(m, fn(i) { -v[i] })
  { dc: u, db, }
}
