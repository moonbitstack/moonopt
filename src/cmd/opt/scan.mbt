///|
/// Scan a MoonBit source string via `@moonast.read` and return declarations carrying attributes.
fn scan_opt_decls(source : String, file~ : String = "<input>") -> Array[String] {
  let decls = @moonast.read(file, source) catch { _ => return [] }
  let names : Array[String] = []
  for d in decls {
    match d {
      Struct(name~, attrs~, ..)
      | Enum(name~, attrs~, ..)
      | Func(name~, attrs~, ..) => if !attrs.is_empty() { names.push(name) }
      Other(..) => ()
    }
  }
  names
}
