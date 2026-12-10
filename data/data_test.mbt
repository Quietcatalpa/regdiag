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
