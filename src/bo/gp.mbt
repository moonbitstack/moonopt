///|
/// Open covariance kernel contract shared across `moonopt/bo` and `moonml/linear`.
pub(open) trait GpKernel {
  fn eval(Self, ArrayView[Double], ArrayView[Double]) -> Double
}

///|
fn sq_dist(x : ArrayView[Double], y : ArrayView[Double]) -> Double {
  let n = if x.length() < y.length() { x.length() } else { y.length() }
  let mut s = 0.0
  for i = 0; i < n; i = i + 1 {
    let d = x[i] - y[i]
    s += d * d
  }
  s
}

///|
/// Radial Basis Function (squared exponential) kernel.
#derive(Eq, Debug)
pub(all) struct RbfKernel {
  length_scale : Double
  variance : Double
}

///|
/// Construct an RBF kernel with length scale and signal variance.
pub fn RbfKernel::new(
  length_scale~ : Double = 1.0,
  variance~ : Double = 1.0,
) -> RbfKernel {
  { length_scale, variance, }
}

///|
pub impl GpKernel for RbfKernel with fn eval(self, x, y) {
  let d2 = sq_dist(x, y)
  let l2 = self.length_scale * self.length_scale
  self.variance * @math.exp(-0.5 * d2 / l2)
}

///|
/// Matern 3/2 kernel for once-differentiable sample paths.
#derive(Eq, Debug)
pub(all) struct Matern32Kernel {
  length_scale : Double
  variance : Double
}

///|
/// Construct a Matern 3/2 kernel.
pub fn Matern32Kernel::new(
  length_scale~ : Double = 1.0,
  variance~ : Double = 1.0,
) -> Matern32Kernel {
  { length_scale, variance, }
}

///|
pub impl GpKernel for Matern32Kernel with fn eval(self, x, y) {
  let r = 3.0.sqrt() * sq_dist(x, y).sqrt() / self.length_scale
  self.variance * (1.0 + r) * @math.exp(-r)
}

///|
/// Matern 5/2 kernel (default Bayesian optimization kernel).
#derive(Eq, Debug)
pub(all) struct Matern52Kernel {
  length_scale : Double
  variance : Double
}

///|
/// Construct a Matern 5/2 kernel.
pub fn Matern52Kernel::new(
  length_scale~ : Double = 1.0,
  variance~ : Double = 1.0,
) -> Matern52Kernel {
  { length_scale, variance, }
}

///|
pub impl GpKernel for Matern52Kernel with fn eval(self, x, y) {
  let r = 5.0.sqrt() * sq_dist(x, y).sqrt() / self.length_scale
  self.variance * (1.0 + r + r * r / 3.0) * @math.exp(-r)
}

///|
/// Rational Quadratic kernel (scale mixture of RBF kernels).
#derive(Eq, Debug)
pub(all) struct RationalQuadraticKernel {
  length_scale : Double
  alpha : Double
  variance : Double
}

///|
/// Construct a Rational Quadratic kernel.
pub fn RationalQuadraticKernel::new(
  length_scale~ : Double = 1.0,
  alpha~ : Double = 1.0,
  variance~ : Double = 1.0,
) -> RationalQuadraticKernel {
  { length_scale, alpha, variance, }
}

///|
pub impl GpKernel for RationalQuadraticKernel with fn eval(self, x, y) {
  let d2 = sq_dist(x, y)
  let base = 1.0 +
    d2 / (2.0 * self.alpha * self.length_scale * self.length_scale)
  self.variance * @math.pow(base, -self.alpha)
}

///|
/// Periodic kernel modeling repeating structure with period `period`.
#derive(Eq, Debug)
pub(all) struct PeriodicKernel {
  length_scale : Double
  period : Double
  variance : Double
}

///|
/// Construct a Periodic kernel.
pub fn PeriodicKernel::new(
  length_scale~ : Double = 1.0,
  period~ : Double = 1.0,
  variance~ : Double = 1.0,
) -> PeriodicKernel {
  { length_scale, period, variance, }
}

///|
pub impl GpKernel for PeriodicKernel with fn eval(self, x, y) {
  let r = sq_dist(x, y).sqrt()
  let s = @math.sin(@math.PI * r / self.period)
  let l2 = self.length_scale * self.length_scale
  self.variance * @math.exp(-2.0 * s * s / l2)
}

///|
/// Additive combination `k1(x, y) + k2(x, y)` of two kernels.
pub struct SumKernel {
  k1 : &GpKernel
  k2 : &GpKernel
}

///|
/// Combine two kernels additively.
pub fn SumKernel::new(k1 : &GpKernel, k2 : &GpKernel) -> SumKernel {
  { k1, k2, }
}

///|
pub impl GpKernel for SumKernel with fn eval(self, x, y) {
  self.k1.eval(x, y) + self.k2.eval(x, y)
}

///|
/// Multiplicative combination `k1(x, y) * k2(x, y)` of two kernels.
pub struct ProdKernel {
  k1 : &GpKernel
  k2 : &GpKernel
}

///|
/// Combine two kernels multiplicatively.
pub fn ProdKernel::new(k1 : &GpKernel, k2 : &GpKernel) -> ProdKernel {
  { k1, k2, }
}

///|
pub impl GpKernel for ProdKernel with fn eval(self, x, y) {
  self.k1.eval(x, y) * self.k2.eval(x, y)
}

///|
/// Closure-backed custom GP kernel extension point.
pub struct CustomKernel {
  eval_fn : (ArrayView[Double], ArrayView[Double]) -> Double
}

///|
/// Wrap a custom covariance closure as a `GpKernel`.
pub fn CustomKernel::new(
  eval_fn : (ArrayView[Double], ArrayView[Double]) -> Double,
) -> CustomKernel {
  { eval_fn, }
}

///|
pub impl GpKernel for CustomKernel with fn eval(self, x, y) {
  (self.eval_fn)(x, y)
}

///|
/// Open surrogate model contract allowing external regressors (e.g. random forests) to plug into BO.
pub(open) trait Surrogate {
  fn fit(Self, Array[Array[Double]], ArrayView[Double]) -> Unit raise @spec.Refused
  fn predict(Self, ArrayView[Double]) -> (Double, Double) raise @spec.Refused
}

///|
/// Exact Cholesky Gaussian Process regression engine with posterior mean, std, and log marginal likelihood.
pub struct ExactGp {
  kernel : &GpKernel
  noise : Double
  mut x_train : Array[Array[Double]]
  mut y_mean : Double
  mut l_mat : Array[Array[Double]]
  mut alpha : Array[Double]
  mut fitted : Bool
}

///|
/// Create an unfitted `ExactGp` with observation noise variance `noise`.
pub fn ExactGp::new(kernel : &GpKernel, noise~ : Double = 1.0e-6) -> ExactGp {
  {
    kernel,
    noise,
    x_train: [],
    y_mean: 0.0,
    l_mat: [],
    alpha: [],
    fitted: false,
  }
}

///|
/// Fit the Gaussian Process by computing the Cholesky factor of `K(X, X) + noise * I`.
pub impl Surrogate for ExactGp with fn fit(self, xs, ys) {
  let n = xs.length()
  if n == 0 || ys.length() != n {
    raise @spec.ShapeMismatch("ExactGp fit requires matching non-empty X and y")
  }
  let mut ym = 0.0
  for v in ys {
    ym += v
  }
  ym = ym / n.to_double()
  let y_centered = Array::makei(n, fn(i) { ys[i] - ym })
  let k_mat : Array[Array[Double]] = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) {
      let base = self.kernel.eval(xs[i][:], xs[j][:])
      if i == j {
        base + self.noise
      } else {
        base
      }
    })
  })
  let l = @kkt.cholesky(k_mat)
  let a = @kkt.cholesky_solve(l, y_centered[:])
  self.x_train = xs.copy()
  self.y_mean = ym
  self.l_mat = l
  self.alpha = a
  self.fitted = true
}

///|
/// Predict posterior `(mean, std)` at query point `x`.
pub impl Surrogate for ExactGp with fn predict(self, x) {
  if !self.fitted {
    raise @spec.InvalidParam("ExactGp must be fitted before predict")
  }
  let n = self.x_train.length()
  let k_star = Array::makei(n, fn(i) { self.kernel.eval(self.x_train[i][:], x) })
  let mut mu = self.y_mean
  for i = 0; i < n; i = i + 1 {
    mu += k_star[i] * self.alpha[i]
  }
  // Forward solve L * v = k_star
  let v = Array::make(n, 0.0)
  let mut v_norm2 = 0.0
  for i = 0; i < n; i = i + 1 {
    let mut s = k_star[i]
    for j = 0; j < i; j = j + 1 {
      s -= self.l_mat[i][j] * v[j]
    }
    v[i] = s / self.l_mat[i][i]
    v_norm2 += v[i] * v[i]
  }
  let k_self = self.kernel.eval(x, x)
  let var_ = @cmp.maximum(0.0, k_self - v_norm2)
  (mu, var_.sqrt())
}

///|
/// Compute the exact log marginal likelihood of the fitted GP.
pub fn ExactGp::log_marginal_likelihood(
  self : ExactGp,
) -> Double raise @spec.Refused {
  if !self.fitted {
    raise @spec.InvalidParam(
      "ExactGp must be fitted before log_marginal_likelihood",
    )
  }
  let n = self.x_train.length()
  let mut log_det = 0.0
  for i = 0; i < n; i = i + 1 {
    log_det += @math.ln(self.l_mat[i][i])
  }
  // Recall y - y_mean = K * alpha, so (y - ym)^T * alpha = alpha^T * K * alpha
  let mut quad = 0.0
  for i = 0; i < n; i = i + 1 {
    let mut ka_i = 0.0
    for j = 0; j < n; j = j + 1 {
      let kv = self.kernel.eval(self.x_train[i][:], self.x_train[j][:]) +
        (if i == j { self.noise } else { 0.0 })
      ka_i += kv * self.alpha[j]
    }
    quad += self.alpha[i] * ka_i
  }
  -0.5 * quad - log_det - 0.5 * n.to_double() * @math.ln(2.0 * @math.PI)
}
