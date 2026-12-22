// Copyright 2026 Leo Cheng
// SPDX-License-Identifier: Apache-2.0

///|
fn main {
  let sample =
    #|var x 0 10
    #|var y 0 10
    #|minimize -3*x - 2*y
    #|st c1: x + y <= 4
    #|st c2: 2*x + y <= 5
  let model = @form.parse_opt_dsl(sample) catch {
    e => {
      println("parse error: \{@spec.Refused::message(e)}")
      return
    }
  }
  let res = @lib.solve(model)
  let rep = @verify.verify_solution(model, res.x)
  let status_s = match res.status {
    @spec.OptStatus::Optimal => "Optimal"
    @spec.OptStatus::Infeasible => "Infeasible"
    @spec.OptStatus::Unbounded => "Unbounded"
    @spec.OptStatus::MaxIter => "MaxIter"
    @spec.OptStatus::TimeLimit => "TimeLimit"
    @spec.OptStatus::Numerical => "Numerical"
  }
  println("status=\{status_s} obj=\{res.objective} valid=\{rep.valid}")
}
