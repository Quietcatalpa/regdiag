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
/// Formats the reason for display: `println("\{error}")`.
pub impl Show for DataError with fn output(self, logger) {
  let message = match self {
    EmptyInput => "the table is empty"
    RaggedRow(line~, fields~, expected~) =>
      "line \{line} has \{fields} fields, expected \{expected}"
    NotNumeric(line~, column~, text~) =>
      "line \{line}: \"\{text}\" in column \{column} is not a number"
    DuplicateColumn(name) => "column \{name} appears twice"
    UnknownColumn(name) => "no column named \{name}"
    UnterminatedQuote(line~) => "unterminated quote starting on line \{line}"
  }
  logger.write_string(message)
}

///|
/// Cell texts treated as missing (after trimming spaces) by `parse_csv`.
///
/// ```mbt check
/// test {
///   assert_true(@data.default_na_values.contains("NA"))
/// }
/// ```
pub let default_na_values : Array[String] = [
  "", "NA", "N/A", "NaN", "nan", ".", "NULL", "null",
]

///|
/// A numeric table: `values[c][r]` is meaningful only when `missing[c][r]`
/// is false.
pub struct DataFrame {
  /// Column names in table order.
  names : Array[String]
  /// Column-major numeric storage (`values[col][row]`); missing cells hold `NaN`.
  values : Array[FixedArray[Double]]
  /// Column-major missing-value flags (`missing[col][row]`).
  missing : Array[FixedArray[Bool]]
  /// Number of rows in each column.
  rows : Int32
}

///|
/// Builds a `DataFrame` from complete numeric columns without missing values.
///
/// `names` and `columns` must have the same length, all names must be unique,
/// and every column must have the same row count.
/// Raises `DataError::RaggedRow` when column counts or column lengths differ,
/// and `DataError::DuplicateColumn` when a name appears more than once.
///
/// ```mbt check
/// test {
///   let df = @data.DataFrame::from_columns(["y", "x"], [[1.0, 2.0], [3.0, 4.0]])
///   inspect(df.rows, content="2")
/// }
/// ```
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
/// Parses UTF-8 CSV text with a header line into a numeric `DataFrame`.
///
/// Pass the CSV contents as `text`. Read the file into a `String` first when
/// starting with a file path.
/// `na_values` replaces `default_na_values` and matches trimmed cell text.
/// By default every column is converted. Use `columns` to select numeric
/// columns in header order and skip unused text columns. Every row's field
/// count is still checked against the header width.
/// Raises `DataError::EmptyInput` when no header record exists,
/// `DataError::UnterminatedQuote` for an unclosed quote,
/// `DataError::DuplicateColumn` for repeated trimmed headers,
/// `DataError::RaggedRow` when a row has the wrong field count,
/// `DataError::NotNumeric` when a converted cell is neither finite nor in `na_values`,
/// and `DataError::UnknownColumn` when a requested name in `columns` is absent.
/// Catch `@data.NotNumeric(line~, column~, text~)` to display the one-based
/// physical line number, column name, and offending cell text.
///
/// ```mbt check
/// test {
///   let df = @data.parse_csv("y,x,note\n1,2,ok\nNA,4,skip\n", columns=["y", "x"])
///   inspect(df.rows, content="2")
///   inspect(df.missing_count("y"), content="1")
/// }
/// ```
pub fn parse_csv(
  text : String,
  na_values~ : Array[String] = default_na_values,
  columns? : Array[String],
) -> DataFrame raise DataError {
  let records = split_csv(text)
  if records.length() == 0 {
    raise EmptyInput
  }
  let header = records[0].1.map(s => s.trim().to_owned())
  check_unique(header)
  let indices : Array[Int32] = []
  for c in 0..<header.length() {
    if columns is Some(selected) && !selected.contains(header[c]) {
      continue
    }
    indices.push(c)
  }
  let names = indices.map(c => header[c])
  let rows = records.length() - 1
  let values = Array::makei(names.length(), _ => FixedArray::make(rows, 0.0))
  let missing = Array::makei(names.length(), _ => FixedArray::make(rows, false))
  for r in 0..<rows {
    let (line, fields) = records[r + 1]
    if fields.length() != header.length() {
      raise RaggedRow(line~, fields=fields.length(), expected=header.length())
    }
    for c in 0..<indices.length() {
      let cell = fields[indices[c]].trim().to_owned()
      if na_values.contains(cell) {
        missing[c][r] = true
        values[c][r] = @double.not_a_number
      } else {
        values[c][r] = parse_number(cell) catch {
          _ => raise NotNumeric(line~, column=names[c], text=cell)
        }
      }
    }
  }
  if columns is Some(requested) {
    for name in requested {
      if !names.contains(name) {
        raise UnknownColumn(name)
      }
    }
  }
  { names, values, missing, rows, }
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
/// Returns the zero-based column index for `name`.
///
/// Raises `DataError::UnknownColumn` if `name` is not in the table.
///
/// ```mbt check
/// test {
///   let df = @data.parse_csv("y,x\n1,2\n")
///   inspect(df.index_of("x"), content="1")
/// }
/// ```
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
/// Returns the number of missing cells in column `name`.
///
/// Raises `DataError::UnknownColumn` if `name` is not in the table.
///
/// ```mbt check
/// test {
///   let df = @data.parse_csv("y,x\n1,NA\n2,3\n")
///   inspect(df.missing_count("x"), content="1")
/// }
/// ```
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
/// Listwise deletion: keeps the rows where every variable in `names` is
/// present and records the dropped row indices and per-variable counts.
///
/// Raises `DataError::UnknownColumn` if any name in `names` is not in the table.
///
/// ```mbt check
/// test {
///   let df = @data.parse_csv("y,x\n1,2\nNA,4\n3,6\n")
///   let cc = df.complete_cases(["y", "x"])
///   inspect(cc.kept.length(), content="2")
///   inspect(cc.summary(), content="1 of 3 rows dropped for missing values (y: 1)")
/// }
/// ```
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
/// One-line summary describing dropped rows, e.g.
/// `"2 of 50 rows dropped for missing values (educ: 2, exper: 1)"` or
/// `"no rows dropped (50 complete)"`.
///
/// ```mbt check
/// test {
///   let df = @data.parse_csv("y,x\n1,2\n3,4\n")
///   inspect(
///     df.complete_cases(["y", "x"]).summary(),
///     content="no rows dropped (2 complete)",
///   )
/// }
/// ```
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
