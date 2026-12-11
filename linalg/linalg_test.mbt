///|
fn close(a : Double, b : Double, tol : Double) -> Bool {
  (a - b).abs() <= tol * (1.0 + a.abs().max(b.abs()))
}

///|
test "QR least squares recovers an exact fit" {
  // y = 1 + 2 x1 - 3 x2 exactly
  let x = @linalg.Mat::from_rows([
    [1.0, 0.0, 1.0],
    [1.0, 1.0, 0.0],
    [1.0, 2.0, 5.0],
    [1.0, 3.0, 2.0],
    [1.0, 4.0, 4.0],
  ])
  let y : FixedArray[Double] = FixedArray::makei(5, i => {
    1.0 + 2.0 * x.at(i, 1) - 3.0 * x.at(i, 2)
  })
  let qr = @linalg.Qr::new(x)
  let b = qr.solve(y)
  assert_true(close(b[0], 1.0, 1.0e-13))
  assert_true(close(b[1], 2.0, 1.0e-13))
  assert_true(close(b[2], -3.0, 1.0e-13))
}

///|
test "perfectly collinear columns are reported, not solved" {
  // third column = first + second
  let x = @linalg.Mat::from_rows([
    [1.0, 2.0, 3.0],
    [1.0, 5.0, 6.0],
    [1.0, -1.0, 0.0],
    [1.0, 7.0, 8.0],
  ])
  let r = try {
    ignore(@linalg.Qr::new(x))
    "solved"
  } catch {
    RankDeficient(j) => "RankDeficient(\{j})"
    BadShape(_) => "BadShape"
  }
  inspect(r, content="RankDeficient(2)")
  let zero_col = @linalg.Mat::from_rows([[1.0, 0.0], [1.0, 0.0], [1.0, 0.0]])
  let r2 = try {
    ignore(@linalg.Qr::new(zero_col))
    "solved"
  } catch {
    RankDeficient(j) => "RankDeficient(\{j})"
    BadShape(_) => "BadShape"
  }
  inspect(r2, content="RankDeficient(1)")
  let wide = @linalg.Mat::from_rows([[1.0, 2.0, 3.0]])
  let r3 = try {
    ignore(@linalg.Qr::new(wide))
    "solved"
  } catch {
    RankDeficient(_) => "RankDeficient"
    BadShape(_) => "BadShape"
  }
  inspect(r3, content="BadShape")
}

///|
test "(X'X)^-1 from R agrees with a Cholesky inverse of X'X" {
  let x = @linalg.Mat::from_rows([
    [1.0, 0.5, 2.0],
    [1.0, -1.5, 0.3],
    [1.0, 2.5, -1.0],
    [1.0, 0.1, 0.7],
    [1.0, 3.0, 4.0],
    [1.0, -2.0, 1.0],
  ])
  let a = @linalg.Qr::new(x).xtx_inverse()
  let b = @linalg.spd_inverse(x.gram())
  for i in 0..<3 {
    for j in 0..<3 {
      assert_true(close(a.at(i, j), b.at(i, j), 1.0e-12))
    }
  }
  // and (X'X)(X'X)^-1 = I
  let p = x.gram().mul(a)
  for i in 0..<3 {
    for j in 0..<3 {
      let expect = if i == j { 1.0 } else { 0.0 }
      assert_true(close(p.at(i, j), expect, 1.0e-12))
    }
  }
}

///|
test "thin Q has orthonormal columns and reproduces X" {
  let x = @linalg.Mat::from_rows([
    [1.0, 2.0],
    [1.0, 3.0],
    [1.0, 5.0],
    [1.0, 7.0],
  ])
  let qr = @linalg.Qr::new(x)
  let q = qr.thin_q()
  let qtq = q.transpose().mul(q)
  for i in 0..<2 {
    for j in 0..<2 {
      let expect = if i == j { 1.0 } else { 0.0 }
      assert_true(close(qtq.at(i, j), expect, 1.0e-14))
    }
  }
  let back = q.mul(qr.r)
  for i in 0..<4 {
    for j in 0..<2 {
      assert_true(close(back.at(i, j), x.at(i, j), 1.0e-13))
    }
  }
}

///|
test "symmetric eigenvalues" {
  let a = @linalg.Mat::from_rows([
    [2.0, 1.0, 0.0],
    [1.0, 2.0, 1.0],
    [0.0, 1.0, 2.0],
  ])
  let ev = @linalg.symmetric_eigenvalues(a)
  // 2 - sqrt(2), 2, 2 + sqrt(2)
  assert_true(close(ev[0], 2.0 - 2.0.sqrt(), 1.0e-14))
  assert_true(close(ev[1], 2.0, 1.0e-14))
  assert_true(close(ev[2], 2.0 + 2.0.sqrt(), 1.0e-14))
  let d = @linalg.symmetric_eigenvalues(@linalg.Mat::identity(3))
  debug_inspect(
    d,
    content=(
      #|<FixedArray: [1, 1, 1]>
    ),
  )
}

///|
test "products and shapes" {
  let a = @linalg.Mat::from_rows([[1.0, 2.0], [3.0, 4.0]])
  let b = a.mul(@linalg.Mat::identity(2))
  debug_inspect(
    b.data,
    content=(
      #|<FixedArray: [1, 2, 3, 4]>
    ),
  )
  debug_inspect(
    a.mul_vec([1.0, -1.0]),
    content=(
      #|<FixedArray: [-1, -1]>
    ),
  )
  debug_inspect(
    a.transpose().data,
    content=(
      #|<FixedArray: [1, 3, 2, 4]>
    ),
  )
  debug_inspect(
    a.gram().data,
    content=(
      #|<FixedArray: [10, 14, 14, 20]>
    ),
  )
  let cols = @linalg.Mat::from_columns([[1.0, 2.0], [3.0, 4.0]])
  debug_inspect(
    cols.data,
    content=(
      #|<FixedArray: [1, 3, 2, 4]>
    ),
  )
  debug_inspect(
    cols.column(1),
    content=(
      #|<FixedArray: [3, 4]>
    ),
  )
  debug_inspect(
    cols.row(1),
    content=(
      #|<FixedArray: [2, 4]>
    ),
  )
  inspect(@linalg.dot([1.0, 2.0, 3.0], [4.0, 5.0, 6.0]), content="32")
  let bad = try {
    ignore(a.mul(@linalg.Mat::zeros(3, 1)))
    "ok"
  } catch {
    BadShape(_) => "BadShape"
    _ => "other"
  }
  inspect(bad, content="BadShape")
}

///|
test "spd_inverse rejects non-positive-definite input" {
  let a = @linalg.Mat::from_rows([[1.0, 2.0], [2.0, 1.0]])
  let r = try {
    ignore(@linalg.spd_inverse(a))
    "ok"
  } catch {
    RankDeficient(j) => "RankDeficient(\{j})"
    _ => "other"
  }
  inspect(r, content="RankDeficient(1)")
}

///|
test "Mat constructors and mul_vec handle empty and mismatched shapes" {
  let empty_rows = @linalg.Mat::from_rows([])
  assert_eq((empty_rows.rows, empty_rows.cols), (0, 0))
  let empty_cols = @linalg.Mat::from_columns([])
  assert_eq((empty_cols.rows, empty_cols.cols), (0, 0))
  let bad_rows = try {
    ignore(@linalg.Mat::from_rows([[1.0, 2.0], [3.0]]))
    "ok"
  } catch {
    BadShape(_) => "BadShape"
    _ => "other"
  }
  inspect(bad_rows, content="BadShape")
  let bad_cols = try {
    ignore(@linalg.Mat::from_columns([[1.0, 2.0], [3.0]]))
    "ok"
  } catch {
    BadShape(_) => "BadShape"
    _ => "other"
  }
  inspect(bad_cols, content="BadShape")
  let a = @linalg.Mat::from_rows([[1.0, 2.0], [3.0, 4.0]])
  let bad_vec = try {
    ignore(a.mul_vec([1.0]))
    "ok"
  } catch {
    BadShape(_) => "BadShape"
    _ => "other"
  }
  inspect(bad_vec, content="BadShape")
}

///|
test "spd_inverse and symmetric_eigenvalues reject non-square and zero-pivot inputs" {
  let rect = @linalg.Mat::zeros(2, 3)
  let r1 = try {
    ignore(@linalg.spd_inverse(rect))
    "ok"
  } catch {
    BadShape(_) => "BadShape"
    _ => "other"
  }
  inspect(r1, content="BadShape")
  let r2 = try {
    ignore(
      @linalg.spd_inverse(@linalg.Mat::from_rows([[0.0, 0.0], [0.0, 1.0]])),
    )
    "ok"
  } catch {
    RankDeficient(j) => "RankDeficient(\{j})"
    _ => "other"
  }
  inspect(r2, content="RankDeficient(0)")
  let r3 = try {
    ignore(@linalg.symmetric_eigenvalues(rect))
    "ok"
  } catch {
    BadShape(_) => "BadShape"
    _ => "other"
  }
  inspect(r3, content="BadShape")
  let ev = @linalg.symmetric_eigenvalues(
    @linalg.Mat::from_rows([[-2.0, 1.0], [1.0, 2.0]]),
  )
  assert_true(close(ev[0], -5.0.sqrt(), 1.0e-14))
  assert_true(close(ev[1], 5.0.sqrt(), 1.0e-14))
}
