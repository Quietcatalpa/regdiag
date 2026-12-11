///|
priv struct CsvReader {
  chars : Iter[Char]
  mut current : Char?
  mut line : Int32
  mut previous_cr : Bool
}

///|
fn CsvReader::advance(self : CsvReader) -> Unit {
  let cr = self.current == Some('\r')
  if cr || (self.current == Some('\n') && !self.previous_cr) {
    self.line += 1
  }
  self.previous_cr = cr
  self.current = self.chars.next()
}

///|
fn CsvReader::read_quoted(
  self : CsvReader,
  field : StringBuilder,
) -> Unit raise DataError {
  let line = self.line
  self.advance()
  while self.current is Some(ch) {
    self.advance()
    if ch == '"' {
      if self.current != Some('"') {
        return
      }
      self.advance()
    }
    field.write_char(ch)
  }
  raise UnterminatedQuote(line~)
}

///|
fn CsvReader::read_field(
  self : CsvReader,
  field : StringBuilder,
) -> Bool raise DataError {
  // Preserve the reader's handling of spaces before a field's opening quote.
  while self.current is Some(' ') {
    field.write_char(' ')
    self.advance()
  }
  let quoted = self.current == Some('"')
  if quoted {
    self.read_quoted(field)
  }
  while self.current is Some(ch) && !(ch is (',' | '\r' | '\n')) {
    field.write_char(ch)
    self.advance()
  }
  quoted
}

///|
fn CsvReader::read_record(
  self : CsvReader,
) -> (Int32, Array[String])? raise DataError {
  let line = self.line
  let fields : Array[String] = []
  let field = StringBuilder()
  let quoted = self.read_field(field)
  fields.push(field.to_string())
  while self.current is Some(',') {
    self.advance()
    field.reset()
    ignore(self.read_field(field))
    fields.push(field.to_string())
  }
  if self.current is Some('\r') {
    self.advance()
  }
  if self.current is Some('\n') {
    self.advance()
  }
  if fields.length() == 1 && !quoted && fields[0].trim().is_empty() {
    None
  } else {
    Some((line, fields))
  }
}

///|
/// Splits RFC 4180 CSV `text` into `(line, fields)` records, where `line` is
/// the 1-based physical line where each record begins.
///
/// Handles an initial UTF-8 BOM, doubled quotes (`""`), commas and line breaks
/// inside quoted fields, and `CRLF`, `LF`, or `CR` record endings. Skips
/// unquoted blank lines and preserves quoted empty fields.
/// Raises `DataError::UnterminatedQuote` at the opening physical line when a
/// quoted field is not closed before the end of input.
///
/// ```mbt check
/// test {
///   let rows = @data.split_csv("a,b\n\"x, y\",2\n")
///   inspect(rows.length(), content="2")
///   inspect(rows[1].0, content="2")
///   assert_eq(rows[1].1, ["x, y", "2"])
/// }
/// ```
pub fn split_csv(
  text : String,
) -> Array[(Int32, Array[String])] raise DataError {
  let chars = text.iter()
  let first = chars.next()
  let reader = {
    chars,
    current: if first == Some('\u{FEFF}') {
      chars.next()
    } else {
      first
    },
    line: 1,
    previous_cr: false,
  }
  let records : Array[(Int32, Array[String])] = []
  while reader.current is Some(_) {
    if reader.read_record() is Some(record) {
      records.push(record)
    }
  }
  records
}
