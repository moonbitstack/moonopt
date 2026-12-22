// Copyright 2026 Leo Cheng
// SPDX-License-Identifier: Apache-2.0

///|
test "drivers/wgpu compiles 5 PDHG WGSL kernels and matches CPU step" {
  let pipe = @wgpu.compile_pdhg_wgpu(2, 2)
  assert_eq(pipe.specs.length(), 5)
  assert_eq(pipe.wgsl.length(), 5)
  for shader in pipe.wgsl {
    assert_true(shader.contains("@compute"))
  }
  let a = [[1.0, 1.0], [2.0, 1.0]]
  let a_flat = [1.0, 1.0, 2.0, 1.0]
  let at_flat = [1.0, 2.0, 1.0, 1.0]
  let x = [0.5, 0.5]
  let y = [0.2, 0.3]
  let c = [-3.0, -2.0]
  let b = [4.0, 5.0]
  let lb = [0.0, 0.0]
  let ub = [10.0, 10.0]
  let tau = 0.2
  let sigma = 0.2
  let (xs, ys) = @wgpu.run_pdhg_sim_step(
    pipe,
    a_flat[:],
    at_flat[:],
    x[:],
    y[:],
    c[:],
    b[:],
    lb[:],
    ub[:],
    tau,
    sigma,
  )
  // Independent CPU step check
  for i = 0; i < 2; i = i + 1 {
    let ax_i = a[i][0] * x[0] + a[i][1] * x[1]
    let y_cpu = (y[i] + sigma * (ax_i - b[i])).max(0.0)
    assert_true((ys[i] - y_cpu).abs() < 1.0e-6)
  }
  for j = 0; j < 2; j = j + 1 {
    let aty_j = a[0][j] * ys[0] + a[1][j] * ys[1]
    let raw = x[j] - tau * (c[j] + aty_j)
    let x_cpu = if raw < lb[j] {
      lb[j]
    } else if raw > ub[j] {
      ub[j]
    } else {
      raw
    }
    assert_true((xs[j] - x_cpu).abs() < 1.0e-6)
  }
  let res = @wgpu.solve_via_cpu_fallback(c, a, b, lb, ub, tol=1.0e-4)
  assert_eq(res.status, @spec.OptStatus::Optimal)
}
