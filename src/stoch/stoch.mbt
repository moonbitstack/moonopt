// Copyright 2026 Leo Cheng
// SPDX-License-Identifier: Apache-2.0

///|
/// One second-stage recourse scenario `min q^T y` s.t. `W y >= h - T x`, `y >= 0`.
#derive(Debug)
pub(all) struct Scenario {
  prob : Double
  q : Array[Double]
  t_mat : Array[Array[Double]]
  w_mat : Array[Array[Double]]
  h : Array[Double]
}

///|
/// Two-stage stochastic linear program with first-stage `min c^T x + E[Q(x, xi)]`.
#derive(Debug)
pub(all) struct TwoStageProblem {
  c : Array[Double]
  a : Array[Array[Double]]
  b : Array[Double]
  x_lb : Array[Double]
  x_ub : Array[Double]
  scenarios : Array[Scenario]
}

///|
/// Solution returned by both extensive-form and L-shaped stochastic LP solvers.
#derive(Debug)
pub(all) struct StochResult {
  status : @spec.OptStatus
  objective : Double
  x : Array[Double]
  y : Array[Array[Double]]
  cuts : Int32
  iterations : Int32
}

///|
/// Solve the two-stage stochastic LP by building and solving the full deterministic equivalent (extensive form).
pub fn solve_extensive_form(
  prob : TwoStageProblem,
  tol~ : Double = 1.0e-7,
) -> StochResult {
  let nx = prob.c.length()
  let m = @spec.OptModel::new(sense=Minimize)
  for j = 0; j < nx; j = j + 1 {
    let id = m.add_var("x_\{j}", prob.x_lb[j], prob.x_ub[j])
    m.set_obj_coeff(id, prob.c[j])
  }
  for ri = 0; ri < prob.a.length(); ri = ri + 1 {
    let terms : Array[(Int32, Double)] = []
    for j = 0; j < nx && j < prob.a[ri].length(); j = j + 1 {
      if prob.a[ri][j] != 0.0 {
        terms.push((j, prob.a[ri][j]))
      }
    }
    m.add_constraint("s1_\{ri}", terms, Le, prob.b[ri])
  }
  let y_offsets : Array[Int32] = []
  for si = 0; si < prob.scenarios.length(); si = si + 1 {
    let sc = prob.scenarios[si]
    let off = m.vars.length()
    y_offsets.push(off)
    for k = 0; k < sc.q.length(); k = k + 1 {
      let id = m.add_var("y_\{si}_\{k}", 0.0, 1.0e9)
      m.set_obj_coeff(id, sc.prob * sc.q[k])
    }
    for ri = 0; ri < sc.h.length(); ri = ri + 1 {
      let terms : Array[(Int32, Double)] = []
      for j = 0; j < nx && j < sc.t_mat[ri].length(); j = j + 1 {
        if sc.t_mat[ri][j] != 0.0 {
          terms.push((j, sc.t_mat[ri][j]))
        }
      }
      for k = 0; k < sc.q.length() && k < sc.w_mat[ri].length(); k = k + 1 {
        if sc.w_mat[ri][k] != 0.0 {
          terms.push((off + k, sc.w_mat[ri][k]))
        }
      }
      m.add_constraint("s2_\{si}_\{ri}", terms, Ge, sc.h[ri])
    }
  }
  let res = @simplex.solve_lp(m, tol~)
  if res.status != @spec.OptStatus::Optimal {
    return {
      status: res.status,
      objective: 0.0,
      x: [],
      y: [],
      cuts: 0,
      iterations: res.iterations,
    }
  }
  let x = Array::makei(nx, fn(j) { res.x[j] })
  let ys : Array[Array[Double]] = Array::makei(prob.scenarios.length(), fn(si) {
    let off = y_offsets[si]
    let ny = prob.scenarios[si].q.length()
    Array::makei(ny, fn(k) { res.x[off + k] })
  })
  {
    status: @spec.OptStatus::Optimal,
    objective: res.objective,
    x,
    y: ys,
    cuts: 0,
    iterations: res.iterations,
  }
}

///|
/// Solve the two-stage stochastic LP via the L-shaped Benders method with aggregated optimality cuts.
pub fn solve_l_shaped(
  prob : TwoStageProblem,
  max_iter~ : Int32 = 50,
  tol~ : Double = 1.0e-6,
) -> StochResult {
  let nx = prob.c.length()
  let ns = prob.scenarios.length()
  let master = @spec.OptModel::new(sense=Minimize)
  for j = 0; j < nx; j = j + 1 {
    let id = master.add_var("x_\{j}", prob.x_lb[j], prob.x_ub[j])
    master.set_obj_coeff(id, prob.c[j])
  }
  let theta = master.add_var("_theta", -1.0e6, 1.0e9)
  master.set_obj_coeff(theta, 1.0)
  for ri = 0; ri < prob.a.length(); ri = ri + 1 {
    let terms : Array[(Int32, Double)] = []
    for j = 0; j < nx && j < prob.a[ri].length(); j = j + 1 {
      if prob.a[ri][j] != 0.0 {
        terms.push((j, prob.a[ri][j]))
      }
    }
    master.add_constraint("s1_\{ri}", terms, Le, prob.b[ri])
  }

  let mut best_ub = 1.0e300
  let mut best_x = Array::make(nx, 0.0)
  let mut best_y : Array[Array[Double]] = []
  let mut cuts = 0
  let mut iters = 0
  let mut status = @spec.OptStatus::MaxIter

  for it = 1; it <= max_iter; it = it + 1 {
    iters = it
    let mres = @simplex.solve_lp(master, tol~)
    if mres.status != @spec.OptStatus::Optimal {
      status = mres.status
      break
    }
    let x = Array::makei(nx, fn(j) { mres.x[j] })
    let theta_val = mres.x[theta]
    let lb = mres.objective

    let e_vec = Array::make(nx, 0.0)
    let mut e_rhs = 0.0
    let mut exp_recourse = 0.0
    let ys : Array[Array[Double]] = []
    let mut infeas_cut = false

    for si = 0; si < ns; si = si + 1 {
      let sc = prob.scenarios[si]
      let m_s = sc.h.length()
      let ny = sc.q.length()
      let rhs_s = Array::makei(m_s, fn(ri) {
        let mut s = sc.h[ri]
        for j = 0; j < nx && j < sc.t_mat[ri].length(); j = j + 1 {
          s -= sc.t_mat[ri][j] * x[j]
        }
        s
      })
      // Dual subproblem: max pi^T rhs_s s.t. W^T pi <= q, pi >= 0
      let dm = @spec.OptModel::new(sense=Maximize)
      for ri = 0; ri < m_s; ri = ri + 1 {
        let id = dm.add_var("pi_\{ri}", 0.0, 1.0e6)
        dm.set_obj_coeff(id, rhs_s[ri])
      }
      for k = 0; k < ny; k = k + 1 {
        let terms : Array[(Int32, Double)] = []
        for ri = 0; ri < m_s; ri = ri + 1 {
          if k < sc.w_mat[ri].length() && sc.w_mat[ri][k] != 0.0 {
            terms.push((ri, sc.w_mat[ri][k]))
          }
        }
        dm.add_constraint("dc_\{k}", terms, Le, sc.q[k])
      }
      let dres = @simplex.solve_lp(dm, tol~)
      if dres.status == @spec.OptStatus::Unbounded {
        let pi = Array::makei(m_s, fn(ri) { dres.x[ri] })
        let fterms : Array[(Int32, Double)] = []
        let mut frhs = 0.0
        for ri = 0; ri < m_s; ri = ri + 1 {
          frhs += pi[ri] * sc.h[ri]
          for j = 0; j < nx && j < sc.t_mat[ri].length(); j = j + 1 {
            let v = pi[ri] * sc.t_mat[ri][j]
            if v != 0.0 {
              fterms.push((j, v))
            }
          }
        }
        master.add_constraint("feas_\{it}_\{si}", fterms, Ge, frhs)
        cuts += 1
        infeas_cut = true
        break
      }
      if dres.status != @spec.OptStatus::Optimal {
        status = @spec.OptStatus::Infeasible
        infeas_cut = true
        break
      }
      exp_recourse += sc.prob * dres.objective
      for ri = 0; ri < m_s; ri = ri + 1 {
        let p_pi = sc.prob * dres.x[ri]
        e_rhs += p_pi * sc.h[ri]
        for j = 0; j < nx && j < sc.t_mat[ri].length(); j = j + 1 {
          e_vec[j] += p_pi * sc.t_mat[ri][j]
        }
      }
      // Recover scenario primal y
      let pm = @spec.OptModel::new(sense=Minimize)
      for k = 0; k < ny; k = k + 1 {
        let id = pm.add_var("y_\{k}", 0.0, 1.0e9)
        pm.set_obj_coeff(id, sc.q[k])
      }
      for ri = 0; ri < m_s; ri = ri + 1 {
        let terms : Array[(Int32, Double)] = []
        for k = 0; k < ny && k < sc.w_mat[ri].length(); k = k + 1 {
          if sc.w_mat[ri][k] != 0.0 {
            terms.push((k, sc.w_mat[ri][k]))
          }
        }
        pm.add_constraint("pc_\{ri}", terms, Ge, rhs_s[ri])
      }
      let pres = @simplex.solve_lp(pm, tol~)
      if pres.status == @spec.OptStatus::Optimal {
        ys.push(Array::makei(ny, fn(k) { pres.x[k] }))
      } else {
        ys.push([])
      }
    }
    if infeas_cut {
      if status == @spec.OptStatus::Infeasible {
        break
      }
      continue
    }
    let mut cx = 0.0
    for j = 0; j < nx; j = j + 1 {
      cx += prob.c[j] * x[j]
    }
    let total = cx + exp_recourse
    if total < best_ub {
      best_ub = total
      best_x = x
      best_y = ys
    }
    if best_ub - lb <= tol * (1.0 + best_ub.abs()) ||
      exp_recourse <= theta_val + tol {
      status = @spec.OptStatus::Optimal
      break
    }
    // Single aggregated optimality cut: theta + sum_j e_j x_j >= e_rhs
    let cut_terms : Array[(Int32, Double)] = [(theta, 1.0)]
    for j = 0; j < nx; j = j + 1 {
      if e_vec[j].abs() > 1.0e-12 {
        cut_terms.push((j, e_vec[j]))
      }
    }
    master.add_constraint("opt_\{it}", cut_terms, Ge, e_rhs)
    cuts += 1
  }
  {
    status,
    objective: if best_ub < 1.0e299 {
      best_ub
    } else {
      0.0
    },
    x: best_x,
    y: best_y,
    cuts,
    iterations: iters,
  }
}
