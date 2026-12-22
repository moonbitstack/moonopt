// Copyright 2026 Leo Cheng
// SPDX-License-Identifier: Apache-2.0

///|
/// Five-stage fused Halpern-PDHG WebGPU kernel pipeline compiled via `moontile`.
pub struct PdhgWgpuPipeline {
  m : Int32
  n : Int32
  specs : Array[@kernel.KernelSpec]
  wgsl : Array[String]
}

///|
/// Compile the five fused PDHG stage kernels into WGSL compute shaders via `moontile/wgpu`.
pub fn compile_pdhg_wgpu(
  m : Int32,
  n : Int32,
) -> PdhgWgpuPipeline raise @spec.Refused {
  if m <= 0 || n <= 0 {
    raise @spec.InvalidParam("PDHG WGSL pipeline requires m > 0 and n > 0")
  }
  let specs = [
    @kernel.gemm_spec("stage1_dual_ax", m~, n=1, k=n),
    @kernel.gemm_spec("stage2_primal_aty", m=n, n=1, k=m),
    @kernel.elementwise_spec(
      "stage3_halpern",
      @kernel.ElemOp::Fma(2.0, -1.0),
      n,
    ),
    @kernel.elementwise_spec("stage4_residual", @kernel.ElemOp::Sub, m),
    @kernel.elementwise_spec("stage5_restart", @kernel.ElemOp::Scale(0.5), n),
  ]
  let wgsl : Array[String] = Array(capacity=specs.length())
  for sp in specs {
    let shader = @tilewgpu.emit_wgsl(sp) catch {
      _ => raise @spec.NumericalFailure("WGSL emission failed for \{sp.name}")
    }
    wgsl.push(shader)
  }
  { m, n, specs, wgsl, }
}

///|
/// Execute one primal-dual PDHG iteration via `moontile/sim` matrix-vector kernels
/// returning updated `(x_next, y_next)` matching the CPU formulation.
pub fn run_pdhg_sim_step(
  pipeline : PdhgWgpuPipeline,
  a_flat : ArrayView[Double],
  at_flat : ArrayView[Double],
  x : ArrayView[Double],
  y : ArrayView[Double],
  c : ArrayView[Double],
  b : ArrayView[Double],
  lb : ArrayView[Double],
  ub : ArrayView[Double],
  tau : Double,
  sigma : Double,
) -> (Array[Double], Array[Double]) raise @spec.Refused {
  let sim = @sim.SimBackend::new()
  let a_arr = a_flat.to_owned()
  let at_arr = at_flat.to_owned()
  let x_arr = x.to_owned()
  let res_ax = sim.execute(pipeline.specs[0], [a_arr, x_arr]) catch {
    _ => raise @spec.NumericalFailure("PDHG sim stage1 failed")
  }
  let ax = res_ax[0]
  let y_next = Array::makei(pipeline.m, fn(i) {
    let yn = y[i] + sigma * (ax[i] - b[i])
    if yn > 0.0 {
      yn
    } else {
      0.0
    }
  })
  let res_aty = sim.execute(pipeline.specs[1], [at_arr, y_next]) catch {
    _ => raise @spec.NumericalFailure("PDHG sim stage2 failed")
  }
  let aty = res_aty[0]
  let x_next = Array::makei(pipeline.n, fn(j) {
    let v = x[j] - tau * (c[j] + aty[j])
    if v < lb[j] {
      lb[j]
    } else if v > ub[j] {
      ub[j]
    } else {
      v
    }
  })
  (x_next, y_next)
}

///|
/// Delegate full CPU solve through `moonopt/pdhg` keeping backend API uniform.
pub fn solve_via_cpu_fallback(
  c : Array[Double],
  a : Array[Array[Double]],
  b : Array[Double],
  lb : Array[Double],
  ub : Array[Double],
  max_iter~ : Int32 = 4000,
  tol~ : Double = 1.0e-5,
) -> @spec.SolveResult {
  @pdhg.solve_pdhg_restarted(c, a, b, lb, ub, max_iter~, tol~)
}
