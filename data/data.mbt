// Reading numeric tables from CSV text with missing values kept explicit.
//
// Missing cells are never turned into zeros and rows are never dropped
// silently: a cell is either a finite number or missing, anything else is an
// error that names the line and column, and `complete_cases` reports exactly
// which rows were dropped and because of which variables.

///|
/// Problems with the input table.
#derive(Debug, Eq)
pub(all) suberror DataError {
  /// No header line.
  EmptyInput
  /// A line has a different number of fields than the header.
  RaggedRow(line~ : Int32, fields~ : Int32, expected~ : Int32)
  /// A cell is neither a number nor a recognised missing-value marker.
  NotNumeric(line~ : Int32, column~ : String, text~ : String)
  /// Two header fields have the same name.
  DuplicateColumn(String)
  /// A requested column does not exist.
  UnknownColumn(String)
  /// A quoted field is not closed before the end of the input.
  UnterminatedQuote(line~ : Int32)
}

///|
/// Cell texts treated as missing (after trimming spaces).
pub let default_na_values : Array[String] = [
  "", "NA", "N/A", "NaN", "nan", ".", "NULL", "null",
]

///|
/// A numeric table: `values[c][r]` is meaningful only when `missing[c][r]`
/// is false.
pub struct DataFrame {
  names : Array[String]
  values : Array[FixedArray[Double]]
  missing : Array[FixedArray[Bool]]
  rows : Int32
}

///|
/// Builds a table from columns without missing values.
pub fn DataFrame::from_columns(
  names : Array[String],
  columns : Array[FixedArray[Double]],
) -> DataFrame raise DataError {
  if names.length() != columns.length() {
    raise RaggedRow(line=0, fields=columns.length(), expected=names.length())
  }
  check_unique(names)
  let rows = if columns.length() == 0 { 0 } else { columns[0].length() }
  for c in 0..<columns.length() {
    if columns[c].length() != rows {
      raise RaggedRow(line=c, fields=columns[c].length(), expected=rows)
    }
  }
  {
    names,
    values: columns,
    missing: columns.map(col => FixedArray::make(col.length(), false)),
    rows,
  }
}

///|
fn check_unique(names : Array[String]) -> Unit raise DataError {
  for i in 0..<names.length() {
    for j in 0..<i {
      if names[i] == names[j] {
        raise DuplicateColumn(names[i])
      }
    }
  }
}

///|
/// Splits CSV text into records of fields. Handles quoted fields (with `""`
/// as an escaped quote), commas and line breaks inside quotes, and both
/// `\n` and `\r\n` line endings. Blank lines are skipped. Returns the fields
/// with the 1-based line number where each record starts.
pub fn split_csv(
  text : String,
) -> Array[(Int32, Array[String])] raise DataError {
  let records : Array[(Int32, Array[String])] = []
  let fields : Array[String] = []
  let field = StringBuilder()
  let mut in_quotes = false
  let mut quote_line = 0
  let mut line = 1
  let mut record_line = 1
  let mut field_started = false
  let mut prev_quote = false
  let chars = text.iter().collect()
  let n = chars.length()
  let mut k = 0
  while k < n {
    let ch = chars[k]
    if in_quotes {
      if ch == '"' {
        if k + 1 < n && chars[k + 1] == '"' {
          field.write_char('"')
          k = k + 1
        } else {
          in_quotes = false
          prev_quote = true
        }
      } else {
        if ch == '\n' {
          line = line + 1
        }
        field.write_char(ch)
      }
    } else if ch == '"' && !field_started {
      in_quotes = true
      quote_line = line
      field_started = true
    } else if ch == ',' {
      fields.push(field.to_string())
      field.reset()
      field_started = false
      prev_quote = false
    } else if ch == '\n' || ch == '\r' {
      if ch == '\r' && k + 1 < n && chars[k + 1] == '\n' {
        k = k + 1
      }
      fields.push(field.to_string())
      field.reset()
      if !(fields.length() == 1 && fields[0].trim().length() == 0) {
        records.push((record_line, fields.copy()))
      }
      fields.clear()
      field_started = false
      prev_quote = false
      line = line + 1
      record_line = line
    } else if prev_quote && ch != ' ' {
      // text after a closing quote is kept as part of the field
      field.write_char(ch)
    } else {
      field.write_char(ch)
      if ch != ' ' {
        field_started = true
      }
    }
    k = k + 1
  }
  if in_quotes {
    raise UnterminatedQuote(line=quote_line)
  }
  if field_started ||
    fields.length() > 0 ||
    field.to_string().trim().length() > 0 {
    fields.push(field.to_string())
    records.push((record_line, fields.copy()))
  }
  records
}

///|
/// Parses CSV text with a header line into a numeric table.
pub fn parse_csv(
  text : String,
  na_values~ : Array[String] = default_na_values,
) -> DataFrame raise DataError {
  let records = split_csv(text)
  if records.length() == 0 {
    raise EmptyInput
  }
  let names = records[0].1.map(s => s.trim().to_owned())
  check_unique(names)
  let ncol = names.length()
  let nrow = records.length() - 1
  let values = Array::makei(ncol, _ => FixedArray::make(nrow, 0.0))
  let missing = Array::makei(ncol, _ => FixedArray::make(nrow, false))
  for r in 0..<nrow {
    let (line, fields) = records[r + 1]
    if fields.length() != ncol {
      raise RaggedRow(line~, fields=fields.length(), expected=ncol)
    }
    for c in 0..<ncol {
      let cell = fields[c].trim().to_owned()
      if na_values.contains(cell) {
        missing[c][r] = true
        values[c][r] = @double.not_a_number
      } else {
        let v = parse_number(cell) catch {
          _ => raise NotNumeric(line~, column=names[c], text=cell)
        }
        values[c][r] = v
      }
    }
  }
  { names, values, missing, rows: nrow, }
}

///|
fn parse_number(cell : String) -> Double raise {
  let v = @string.parse_double(cell)
  if v.is_nan() || v.is_inf() {
    fail("not a finite number")
  }
  v
}

///|
/// Index of a column by name.
pub fn DataFrame::index_of(
  self : DataFrame,
  name : String,
) -> Int32 raise DataError {
  for c in 0..<self.names.length() {
    if self.names[c] == name {
      return c
    }
  }
  raise UnknownColumn(name)
}

///|
/// Number of missing cells in a column.
pub fn DataFrame::missing_count(
  self : DataFrame,
  name : String,
) -> Int32 raise DataError {
  let c = self.index_of(name)
  let mut k = 0
  for r in 0..<self.rows {
    if self.missing[c][r] {
      k = k + 1
    }
  }
  k
}

///|
/// The rows kept by listwise deletion and why the others were dropped.
pub struct CompleteCases {
  /// The selected variables, in the order requested.
  names : Array[String]
  /// `columns[v]` holds variable `v` on the kept rows only.
  columns : Array[FixedArray[Double]]
  /// 0-based row indices (in the original table) that were kept.
  kept : Array[Int32]
  /// 0-based row indices that were dropped.
  dropped : Array[Int32]
  /// For each variable, how many rows were missing it.
  missing_by_variable : Array[Int32]
}

///|
/// Listwise deletion: keeps the rows where every one of `names` is present
/// and records the rest.
pub fn DataFrame::complete_cases(
  self : DataFrame,
  names : Array[String],
) -> CompleteCases raise DataError {
  let idx = names.map(n => self.index_of(n))
  let kept : Array[Int32] = []
  let dropped : Array[Int32] = []
  let counts = Array::make(names.length(), 0)
  for r in 0..<self.rows {
    let mut ok = true
    for v in 0..<idx.length() {
      if self.missing[idx[v]][r] {
        counts[v] = counts[v] + 1
        ok = false
      }
    }
    if ok {
      kept.push(r)
    } else {
      dropped.push(r)
    }
  }
  let columns = idx.map(c => {
    FixedArray::makei(kept.length(), k => self.values[c][kept[k]])
  })
  { names, columns, kept, dropped, missing_by_variable: counts, }
}

///|
/// One line describing the dropped rows, e.g.
/// `"2 of 50 rows dropped for missing values (educ: 2, exper: 1)"`.
pub fn CompleteCases::summary(self : CompleteCases) -> String {
  let total = self.kept.length() + self.dropped.length()
  if self.dropped.length() == 0 {
    return "no rows dropped (\{total} complete)"
  }
  let parts : Array[String] = []
  for v in 0..<self.names.length() {
    if self.missing_by_variable[v] > 0 {
      parts.push("\{self.names[v]}: \{self.missing_by_variable[v]}")
    }
  }
  "\{self.dropped.length()} of \{total} rows dropped for missing values (\{parts.join(", ")})"
}
