///|
fn dot(a : Array[Double], b : Array[Double]) -> Double {
  let mut s = 0.0
  for i = 0; i < a.length(); i = i + 1 {
    s += a[i] * b[i]
  }
  s
}

///|
fn norm2(a : Array[Double]) -> Double {
  dot(a, a).sqrt()
}

///|
/// BFGS quasi-Newton solver with Armijo backtracking line search.
pub fn solve_bfgs(
  f : (Array[Double]) -> Double,
  grad : (Array[Double]) -> Array[Double],
  x0 : Array[Double],
  max_iter~ : Int32 = 500,
  tol~ : Double = 1.0e-8,
) -> @spec.SolveResult {
  let n = x0.length()
  let x = x0.copy()
  let h : Array[Array[Double]] = []
  for i = 0; i < n; i = i + 1 {
    let row = Array::make(n, 0.0)
    row[i] = 1.0
    h.push(row)
  }
  let mut fx = f(x)
  let mut g = grad(x)
  let mut iters = 0

  while iters < max_iter {
    if norm2(g) <= tol {
      return {
        status: @spec.OptStatus::Optimal,
        objective: fx,
        x,
        iterations: iters,
        nodes: 0,
      }
    }
    // Search direction p = -H * g
    let p = Array::make(n, 0.0)
    for i = 0; i < n; i = i + 1 {
      let mut s = 0.0
      for j = 0; j < n; j = j + 1 {
        s -= h[i][j] * g[j]
      }
      p[i] = s
    }
    let mut dg = dot(p, g)
    if dg >= 0.0 {
      // Reset to steepest descent
      for i = 0; i < n; i = i + 1 {
        p[i] = -g[i]
      }
      dg = dot(p, g)
    }

    // Armijo backtracking line search
    let mut alpha = 1.0
    let c1 = 1.0e-4
    let x_next = Array::make(n, 0.0)
    let mut f_next = fx
    for _ls = 0; _ls < 40; _ls = _ls + 1 {
      for i = 0; i < n; i = i + 1 {
        x_next[i] = x[i] + alpha * p[i]
      }
      f_next = f(x_next)
      if f_next <= fx + c1 * alpha * dg {
        break
      }
      alpha *= 0.5
    }

    let g_next = grad(x_next)
    let s_vec = Array::make(n, 0.0)
    let y_vec = Array::make(n, 0.0)
    for i = 0; i < n; i = i + 1 {
      s_vec[i] = x_next[i] - x[i]
      y_vec[i] = g_next[i] - g[i]
      x[i] = x_next[i]
    }
    fx = f_next
    g = g_next
    iters += 1

    let ys = dot(y_vec, s_vec)
    if ys > 1.0e-12 {
      let rho = 1.0 / ys
      let hy = Array::make(n, 0.0)
      for i = 0; i < n; i = i + 1 {
        let mut acc = 0.0
        for j = 0; j < n; j = j + 1 {
          acc += h[i][j] * y_vec[j]
        }
        hy[i] = acc
      }
      let yhy = dot(y_vec, hy)
      for i = 0; i < n; i = i + 1 {
        for j = 0; j < n; j = j + 1 {
          h[i][j] += (1.0 + rho * yhy) * rho * s_vec[i] * s_vec[j] -
            rho * (s_vec[i] * hy[j] + hy[i] * s_vec[j])
        }
      }
    }
  }
  {
    status: @spec.OptStatus::MaxIter,
    objective: fx,
    x,
    iterations: iters,
    nodes: 0,
  }
}

///|
/// Symbolic-autodiff NLP solver powered by `moonsym` (`SymArena` + `cas.diff`).
pub fn solve_symbolic_nlp(
  arena : @expr.SymArena,
  obj_id : @expr.ExprId,
  var_names : Array[String],
  x0 : Array[Double],
  max_iter~ : Int32 = 500,
  tol~ : Double = 1.0e-8,
) -> @spec.SolveResult {
  let grad_ids : Array[@expr.ExprId] = []
  for name in var_names {
    grad_ids.push(@cas.diff(arena, obj_id, name))
  }
  fn make_env(xv : Array[Double]) -> Map[String, Double] {
    let env : Map[String, Double] = Map([])
    for i = 0; i < var_names.length() && i < xv.length(); i = i + 1 {
      env[var_names[i]] = xv[i]
    }
    env
  }

  let f = fn(xv : Array[Double]) -> Double { arena.eval(obj_id, make_env(xv)) }
  let grad = fn(xv : Array[Double]) -> Array[Double] {
    let env = make_env(xv)
    let out = Array::make(var_names.length(), 0.0)
    for i = 0; i < grad_ids.length(); i = i + 1 {
      out[i] = arena.eval(grad_ids[i], env)
    }
    out
  }
  solve_bfgs(f, grad, x0, max_iter~, tol~)
}
