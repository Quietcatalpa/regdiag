///|
test "parses a header and numeric columns" {
  let df = @data.parse_csv(
    "wage,educ,exper\n3.10,11,2\n3.24,12,22\n3.00,11,2\n",
  )
  debug_inspect(
    df.names,
    content=(
      #|["wage", "educ", "exper"]
    ),
  )
  inspect(df.rows, content="3")
  debug_inspect(
    df.values[0],
    content=(
      #|<FixedArray: [3.1, 3.24, 3]>
    ),
  )
  debug_inspect(
    df.values[2],
    content=(
      #|<FixedArray: [2, 22, 2]>
    ),
  )
  inspect(df.index_of("educ"), content="1")
}

///|
test "missing markers become explicit missing cells" {
  let df = @data.parse_csv("y,x\n1,NA\n2,\n.,3\n4, nan \n5,6\n")
  debug_inspect(
    df.missing[0],
    content=(
      #|<FixedArray: [false, false, true, false, false]>
    ),
  )
  debug_inspect(
    df.missing[1],
    content=(
      #|<FixedArray: [true, true, false, true, false]>
    ),
  )
  inspect(df.missing_count("x"), content="3")
  inspect(df.missing_count("y"), content="1")
  // a custom marker list replaces the default one
  let df2 = @data.parse_csv("y\n-999\n1\n", na_values=["-999"])
  debug_inspect(
    df2.missing[0],
    content=(
      #|<FixedArray: [true, false]>
    ),
  )
}

///|
test "quoted fields, CRLF line endings and blank lines" {
  let df = @data.parse_csv("\"a, b\",\"c\"\"d\"\r\n1,2\r\n\r\n\"3\",4\r\n")
  debug_inspect(
    df.names,
    content=(
      #|["a, b", "c\"d"]
    ),
  )
  inspect(df.rows, content="2")
  debug_inspect(
    df.values[0],
    content=(
      #|<FixedArray: [1, 3]>
    ),
  )
  let recs = @data.split_csv("x,\"line\nbreak\",z\n1,2,3")
  inspect(recs.length(), content="2")
  inspect(recs[1].0, content="3")
}

///|
test "bad cells are errors with a line and column" {
  let r1 = try {
    ignore(@data.parse_csv("y,x\n1,2\n3,abc\n"))
    "ok"
  } catch {
    NotNumeric(line~, column~, text~) =>
      "NotNumeric line \{line} column \{column} text \{text}"
    _ => "other"
  }
  inspect(r1, content="NotNumeric line 3 column x text abc")
  let r2 = try {
    ignore(@data.parse_csv("y,x\n1,2,3\n"))
    "ok"
  } catch {
    RaggedRow(line~, fields~, expected~) =>
      "RaggedRow \{line} \{fields} \{expected}"
    _ => "other"
  }
  inspect(r2, content="RaggedRow 2 3 2")
  let r3 = try {
    ignore(@data.parse_csv("y,y\n1,2\n"))
    "ok"
  } catch {
    DuplicateColumn(name) => "DuplicateColumn \{name}"
    _ => "other"
  }
  inspect(r3, content="DuplicateColumn y")
  let r4 = try {
    ignore(@data.parse_csv(""))
    "ok"
  } catch {
    EmptyInput => "EmptyInput"
    _ => "other"
  }
  inspect(r4, content="EmptyInput")
  let r5 = try {
    ignore(@data.parse_csv("y\n\"1\n"))
    "ok"
  } catch {
    UnterminatedQuote(line~) => "UnterminatedQuote \{line}"
    _ => "other"
  }
  inspect(r5, content="UnterminatedQuote 2")
  // infinities are not accepted as data
  let r6 = try {
    ignore(@data.parse_csv("y\ninf\n"))
    "ok"
  } catch {
    NotNumeric(..) => "NotNumeric"
    _ => "other"
  }
  inspect(r6, content="NotNumeric")
  let df = @data.parse_csv("y\n1\n")
  let r7 = try {
    ignore(df.index_of("nope"))
    "ok"
  } catch {
    UnknownColumn(name) => "UnknownColumn \{name}"
    _ => "other"
  }
  inspect(r7, content="UnknownColumn nope")
}

///|
test "listwise deletion reports what it dropped" {
  let df = @data.parse_csv(
    "y,x1,x2,unused\n1,2,3,NA\nNA,1,1,1\n2,NA,NA,1\n3,4,5,1\n",
  )
  let cc = df.complete_cases(["y", "x1", "x2"])
  debug_inspect(
    cc.kept,
    content=(
      #|[0, 3]
    ),
  )
  debug_inspect(
    cc.dropped,
    content=(
      #|[1, 2]
    ),
  )
  debug_inspect(
    cc.missing_by_variable,
    content=(
      #|[1, 1, 1]
    ),
  )
  debug_inspect(
    cc.columns[1],
    content=(
      #|<FixedArray: [2, 4]>
    ),
  )
  inspect(
    cc.summary(),
    content=(
      #|2 of 4 rows dropped for missing values (y: 1, x1: 1, x2: 1)
    ),
  )
  let none = df.complete_cases(["x1"])
  inspect(
    none.summary(),
    content=(
      #|1 of 4 rows dropped for missing values (x1: 1)
    ),
  )
  let full = @data.DataFrame::from_columns(["a", "b"], [[1.0, 2.0], [3.0, 4.0]])
  inspect(
    full.complete_cases(["a", "b"]).summary(),
    content=(
      #|no rows dropped (2 complete)
    ),
  )
}

///|
fn csv_error(
  text : String,
  columns? : Array[String],
  na_values? : Array[String],
) -> @data.DataError? {
  try {
    ignore(@data.parse_csv(text, columns?, na_values?))
    None
  } catch {
    e => Some(e)
  }
}

///|
test "trims spaces from quoted and unquoted header names" {
  let df = @data.parse_csv(" y ,\" x \"\n1,2\n")
  assert_eq(df.names, ["y", "x"])
  assert_eq(df.values[1], [2.0])
  assert_eq(csv_error(" x ,\"x \"\n1,2"), Some(@data.DuplicateColumn("x")))
}

///|
test "quoted empty fields are missing even in a one-column file" {
  let df = @data.parse_csv("y\n\"\"\n\n  \n1\n\"\"\n")
  assert_eq(df.rows, 3)
  assert_eq(df.missing[0], [true, false, true])
}

///|
test "custom missing markers match trimmed cells exactly and replace defaults" {
  let df = @data.parse_csv("y,x\r\n\" .a \",1\r\n2,-999\r\n3,\r\n", na_values=[
    ".a", "-999", "",
  ])
  assert_eq(df.missing[0], [true, false, false])
  assert_eq(df.missing[1], [false, true, true])
  assert_eq(
    csv_error("y\nNA\n", na_values=[".a"]),
    Some(@data.NotNumeric(line=2, column="y", text="NA")),
  )
  assert_eq(
    csv_error("y\n.A\n", na_values=[".a"]),
    Some(@data.NotNumeric(line=2, column="y", text=".A")),
  )
}

///|
test "parses selected columns in header order and skips conversion of labels" {
  let df = @data.parse_csv(
    "\u{FEFF}\" y \",\"x \",\"notes, text\"\r\n\"1.5\",\"2\",\"a \"\"quote\"\"\"\r\n3,-999,\"two\r\nlines\"\r\n\r\n",
    columns=["x", "y", "x"],
    na_values=["-999"],
  )
  assert_eq(df.names, ["y", "x"])
  assert_eq(df.values[0], [1.5, 3.0])
  assert_eq(df.values[1][0], 2.0)
  assert_eq(df.missing[1], [false, true])
}

///|
test "a requested name must exist in the CSV header" {
  assert_eq(
    csv_error("y,x\n1,2", columns=["z"]),
    Some(@data.UnknownColumn("z")),
  )
}

///|
test "parse_csv preserves RaggedRow and NotNumeric priority before UnknownColumn" {
  assert_eq(
    csv_error("y,x\nbad,1", columns=["y", "missing"]),
    Some(@data.NotNumeric(line=2, column="y", text="bad")),
  )
  assert_eq(
    csv_error("y,x\n1\n", columns=["missing"]),
    Some(@data.RaggedRow(line=2, fields=1, expected=2)),
  )
}

///|
test "a short record reports its physical line even with selected columns" {
  assert_eq(
    csv_error("y,x,note\r\n1,2,\"first\r\nsecond\"\r\n3,4", columns=["y"]),
    Some(@data.RaggedRow(line=4, fields=2, expected=3)),
  )
}

///|
test "an extra field reports its physical line after a blank record" {
  assert_eq(
    csv_error("y,x\r\n\r\n1,2,3", columns=["x"]),
    Some(@data.RaggedRow(line=3, fields=3, expected=2)),
  )
}

///|
test "a nonnumeric selected field names the trimmed column and record line" {
  assert_eq(
    csv_error("y, x ,note\r\n1,2,\"first\rsecond\"\r\n3,bad,ignored", columns=[
      "x",
    ]),
    Some(@data.NotNumeric(line=4, column="x", text="bad")),
  )
}

///|
test "unterminated quotes report the opening physical line" {
  assert_eq(
    csv_error("y,note\r\n1,\"first\r\nsecond\"\r\n2,\"incomplete\n"),
    Some(@data.UnterminatedQuote(line=4)),
  )
}

///|
test "from_columns validates dimensions and unique names" {
  let empty = @data.DataFrame::from_columns([], [])
  assert_eq((empty.rows, empty.names.length()), (0, 0))
  let bad_width = try {
    ignore(@data.DataFrame::from_columns(["a", "b"], [[1.0]]))
    None
  } catch {
    e => Some(e)
  }
  assert_eq(bad_width, Some(@data.RaggedRow(line=0, fields=1, expected=2)))
  let bad_len = try {
    ignore(@data.DataFrame::from_columns(["a", "b"], [[1.0, 2.0], [3.0]]))
    None
  } catch {
    e => Some(e)
  }
  assert_eq(bad_len, Some(@data.RaggedRow(line=1, fields=1, expected=2)))
  let dup = try {
    ignore(@data.DataFrame::from_columns(["a", "a"], [[1.0], [2.0]]))
    None
  } catch {
    e => Some(e)
  }
  assert_eq(dup, Some(@data.DuplicateColumn("a")))
}

///|
test "blank-only CSV, header-only CSV, unknown missing_count, and all-dropped cases" {
  assert_eq(csv_error("   \r\n  \n"), Some(@data.EmptyInput))
  let header_only = @data.parse_csv("y,x\n")
  assert_eq((header_only.rows, header_only.names), (0, ["y", "x"]))
  assert_eq(csv_error("y,x\n", columns=["z"]), Some(@data.UnknownColumn("z")))
  let missing_err = try {
    ignore(header_only.missing_count("nope"))
    None
  } catch {
    e => Some(e)
  }
  assert_eq(missing_err, Some(@data.UnknownColumn("nope")))
  let cc = @data.parse_csv("y,x\nNA,1\n2,NA\n").complete_cases(["y", "x"])
  assert_eq((cc.kept, cc.dropped), ([], [0, 1]))
  assert_eq(cc.summary(), "2 of 2 rows dropped for missing values (y: 1, x: 1)")
}

///|
test "CSV splitter handles spaces around quotes, bare CR at EOF, and CR before unterminated quotes" {
  assert_eq(@data.split_csv("a,b\n \"1,2\" , \"3\"\"4\"\r"), [
    (1, ["a", "b"]),
    (2, [" 1,2 ", " 3\"4"]),
  ])
  assert_eq(@data.split_csv("y\n1\n   "), [(1, ["y"]), (2, ["1"])])
  assert_eq(csv_error("y\r\"1\"\"2"), Some(@data.UnterminatedQuote(line=2)))
}
