///|
priv struct Rng {
  mut state : UInt64
}

///|
fn Rng::new(seed : UInt64) -> Rng {
  { state: seed + 0x9E3779B97F4A7C15UL, }
}

///|
fn Rng::next_u64(self : Rng) -> UInt64 {
  self.state = self.state + 0x9E3779B97F4A7C15UL
  let mut z = self.state
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9UL
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBUL
  z ^ (z >> 31)
}

///|
fn Rng::uniform01(self : Rng) -> Double {
  let u = self.next_u64() >> 11
  u.to_double() / 9007199254740992.0
}

///|
fn clamp(v : Double, lo : Double, hi : Double) -> Double {
  if v < lo {
    lo
  } else if v > hi {
    hi
  } else {
    v
  }
}

///|
/// Particle Swarm Optimisation (PSO) for black-box box-constrained minimisation.
pub fn solve_pso(
  f : (Array[Double]) -> Double,
  lb : Array[Double],
  ub : Array[Double],
  n_particles~ : Int32 = 24,
  max_iter~ : Int32 = 120,
  seed~ : UInt64 = 42UL,
) -> @spec.SolveResult {
  let d = lb.length()
  let rng = Rng::new(seed)
  let pos : Array[Array[Double]] = []
  let vel : Array[Array[Double]] = []
  let pbest : Array[Array[Double]] = []
  let pbest_val : Array[Double] = []
  let gbest = Array::make(d, 0.0)
  let mut gbest_val = 1.0e300

  for i = 0; i < n_particles; i = i + 1 {
    let x = Array::make(d, 0.0)
    let v = Array::make(d, 0.0)
    for j = 0; j < d; j = j + 1 {
      let span = ub[j] - lb[j]
      x[j] = lb[j] + rng.uniform01() * span
      v[j] = (rng.uniform01() - 0.5) * 0.2 * span
    }
    let val = f(x)
    pos.push(x.copy())
    vel.push(v)
    pbest.push(x)
    pbest_val.push(val)
    if val < gbest_val {
      gbest_val = val
      for j = 0; j < d; j = j + 1 {
        gbest[j] = pos[i][j]
      }
    }
  }

  let w = 0.72
  let c1 = 1.49
  let c2 = 1.49
  for _iter = 0; _iter < max_iter; _iter = _iter + 1 {
    for i = 0; i < n_particles; i = i + 1 {
      for j = 0; j < d; j = j + 1 {
        let r1 = rng.uniform01()
        let r2 = rng.uniform01()
        vel[i][j] = w * vel[i][j] +
          c1 * r1 * (pbest[i][j] - pos[i][j]) +
          c2 * r2 * (gbest[j] - pos[i][j])
        pos[i][j] = clamp(pos[i][j] + vel[i][j], lb[j], ub[j])
      }
      let val = f(pos[i])
      if val < pbest_val[i] {
        pbest_val[i] = val
        for j = 0; j < d; j = j + 1 {
          pbest[i][j] = pos[i][j]
        }
        if val < gbest_val {
          gbest_val = val
          for j = 0; j < d; j = j + 1 {
            gbest[j] = pos[i][j]
          }
        }
      }
    }
  }
  {
    status: @spec.OptStatus::Optimal,
    objective: gbest_val,
    x: gbest,
    iterations: max_iter,
    nodes: 0,
  }
}
