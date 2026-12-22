///|
fn read_frame(
  request : Request,
  read_file : (String) -> String raise,
) -> @data.DataFrame raise CliError {
  let { path, na_values, .. } = request
  let text = read_file(path) catch { _ => raise Usage("cannot read \{path}") }
  @data.parse_csv(text, na_values?, columns=request.csv_columns()) catch {
    // The file reader replaces bytes it cannot decode, which garbles names and
    // numbers. Name that cause instead of the symptom.
    _ if text.contains("\u{FFFD}") || text.contains("\u{0}") =>
      raise Usage(
        "\{path} is not UTF-8 text; in Excel, save it as \"CSV UTF-8 (Comma delimited)\"",
      )
    EmptyInput => raise Usage("\{path} is empty")
    e => raise Usage("\{e}")
  }
}
