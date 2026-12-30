///|
/// Build the `@mooncli.Spec` definition for the `moonopt` command-line tool.
fn cli_spec() -> @mooncli.Spec {
  let solve_cmd = @mooncli.Spec::of(
    "solve",
    about="Solve an optimization model from the embedded DSL or standard file.",
    flags=[
      @mooncli.FlagSpec::of(
        "verify",
        short='v',
        long="verify",
        about="Run independent original-model verification after solving.",
        default_val=true,
      ),
    ],
  )
  let verify_cmd = @mooncli.Spec::of(
    "verify",
    about="Verify a candidate solution against the untouched OptModel.",
  )
  let convert_cmd = @mooncli.Spec::of(
    "convert",
    about="Convert between LP, MPS, CBF, and FlatZinc interchange formats.",
  )
  @mooncli.Spec::of(
    "moonopt",
    about="Mathematical optimization, conic/IPM/ADMM/SDP/NLP/MIP/CP CLI.",
    subcommands=[solve_cmd, verify_cmd, convert_cmd],
  )
}

///|
fn status_label(status : @spec.OptStatus) -> String {
  match status {
    @spec.OptStatus::Optimal => "Optimal"
    @spec.OptStatus::Infeasible => "Infeasible"
    @spec.OptStatus::Unbounded => "Unbounded"
    @spec.OptStatus::MaxIter => "MaxIter"
    @spec.OptStatus::TimeLimit => "TimeLimit"
    @spec.OptStatus::Numerical => "Numerical"
  }
}

///|
fn main {
  let _spec = cli_spec()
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
  let cfg = @spec.SolverConfig::resolve(preset=@spec.SolverPreset::Balanced)
  let res = @lib.solve(model, options=cfg.to_options())
  let rep = @verify.verify_solution(model, res.x, tol=cfg.primal_tol)
  println(
    "status=\{status_label(res.status)} obj=\{res.objective} valid=\{rep.valid}",
  )
}
