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
/// Parses CSV text with a header line into a numeric table.
/// `na_values` replaces the default markers and matches trimmed cell text.
/// With `columns`, only those columns are converted, in header order.
/// Every record must still match the header width.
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
