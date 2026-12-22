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
  let code = @form.emit_opt_model_code(sample) catch {
    e => {
      println("error: \{@spec.Refused::message(e)}")
      return
    }
  }
  println(code)
}
