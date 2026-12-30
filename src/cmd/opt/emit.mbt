///|
/// Emit generated MoonBit source for a parsed `#opt.model` DSL snippet.
fn emit_model_source(dsl : String) -> String raise @spec.Refused {
  @form.emit_opt_model_code(dsl)
}
