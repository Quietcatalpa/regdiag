///|
fn read_frame(
  request : Request,
  read_file : (String) -> String raise,
) -> @data.DataFrame raise CliError {
  let { path, na_values, .. } = request
  let text = read_file(path) catch { _ => raise Usage("cannot read \{path}") }
  @data.parse_csv(text, na_values?, columns=request.csv_columns()) catch {
    @data.NotNumeric(line~, column~, text~) =>
      raise Usage(
        "line \{line}: \"\{text}\" in column \{column} is not a number",
      )
    @data.RaggedRow(line~, fields~, expected~) =>
      raise Usage("line \{line} has \{fields} fields, expected \{expected}")
    @data.EmptyInput => raise Usage("\{path} is empty")
    @data.DuplicateColumn(name) => raise Usage("column \{name} appears twice")
    @data.UnterminatedQuote(line~) =>
      raise Usage("unterminated quote starting on line \{line}")
    @data.UnknownColumn(name) => raise Usage("no column named \{name}")
  }
}
