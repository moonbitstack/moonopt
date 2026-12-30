///|
fn main {
  let sample =
    #|var x 0 10
    #|var y 0 10
    #|minimize -3*x - 2*y
    #|st c1: x + y <= 4
    #|st c2: 2*x + y <= 5
  let _scanned = scan_opt_decls("")
  let code = emit_model_source(sample) catch {
    e => {
      println("error: \{@spec.Refused::message(e)}")
      return
    }
  }
  println(code)
}
