// The small dense linear algebra that regression diagnostics need:
// a row-major matrix, Householder QR with a rank check, and triangular solves.
// Written for this library (no external dependency), so every step that
// produces a reported number can be read and audited here.

///|
/// Raised when the design matrix does not have full column rank, or when
/// dimensions do not fit.
#derive(Debug, Eq)
pub(all) suberror LinalgError {
  /// Column `j` is (numerically) a linear combination of columns `0..<j`.
  RankDeficient(Int32)
  /// Fewer rows than columns, or arguments of incompatible sizes.
  BadShape(String)
}

///|
/// Formats the reason for display: `println("\{error}")`.
pub impl Show for LinalgError with fn output(self, logger) {
  match self {
    RankDeficient(j) =>
      logger.write_string("column \{j} depends linearly on earlier columns")
    BadShape(message) => logger.write_string(message)
  }
}

///|
/// A dense `rows x cols` matrix stored in row-major order.
pub struct Mat {
  /// Number of rows.
  rows : Int32
  /// Number of columns.
  cols : Int32
  /// Row-major entries (`data[i * cols + j]`).
  data : FixedArray[Double]
}

///|
/// Returns a `rows x cols` matrix filled with zeros.
///
/// ```mbt check
/// test {
///   let m = @linalg.Mat::zeros(2, 3)
///   inspect(m.at(1, 2), content="0")
/// }
/// ```
pub fn Mat::zeros(rows : Int32, cols : Int32) -> Mat {
  { rows, cols, data: FixedArray::make(rows * cols, 0.0), }
}

///|
/// Builds a matrix from `rows` of equal length.
///
/// Raises `LinalgError::BadShape` if any row has a different length from the
/// first row.
///
/// ```mbt check
/// test {
///   let m = @linalg.Mat::from_rows([[1.0, 2.0], [3.0, 4.0]])
///   inspect(m.at(1, 0), content="3")
/// }
/// ```
pub fn Mat::from_rows(rows : Array[Array[Double]]) -> Mat raise LinalgError {
  let r = rows.length()
  let c = if r == 0 { 0 } else { rows[0].length() }
  let m = Mat::zeros(r, c)
  for i in 0..<r {
    if rows[i].length() != c {
      raise BadShape("row \{i} has \{rows[i].length()} entries, expected \{c}")
    }
    for j in 0..<c {
      m.data[i * c + j] = rows[i][j]
    }
  }
  m
}

///|
/// Builds a matrix whose columns are `cols` (all of equal length).
///
/// Raises `LinalgError::BadShape` if any column has a different length from the
/// first column.
///
/// ```mbt check
/// test {
///   let m = @linalg.Mat::from_columns([[1.0, 2.0], [3.0, 4.0]])
///   inspect(m.at(0, 1), content="3")
/// }
/// ```
pub fn Mat::from_columns(
  cols : Array[FixedArray[Double]],
) -> Mat raise LinalgError {
  let c = cols.length()
  let r = if c == 0 { 0 } else { cols[0].length() }
  for j in 0..<c {
    if cols[j].length() != r {
      raise BadShape(
        "column \{j} has \{cols[j].length()} entries, expected \{r}",
      )
    }
  }
  let m = Mat::zeros(r, c)
  for i in 0..<r {
    for j in 0..<c {
      m.data[i * c + j] = cols[j][i]
    }
  }
  m
}

///|
/// Returns the `n x n` identity matrix.
///
/// ```mbt check
/// test {
///   let id = @linalg.Mat::identity(2)
///   inspect(id.at(0, 0), content="1")
///   inspect(id.at(0, 1), content="0")
/// }
/// ```
pub fn Mat::identity(n : Int32) -> Mat {
  let m = Mat::zeros(n, n)
  for i in 0..<n {
    m.data[i * n + i] = 1.0
  }
  m
}

///|
/// Entry `(i, j)`.
pub fn Mat::at(self : Mat, i : Int32, j : Int32) -> Double {
  self.data[i * self.cols + j]
}

///|
/// Sets entry `(i, j)`.
pub fn Mat::set(self : Mat, i : Int32, j : Int32, v : Double) -> Unit {
  self.data[i * self.cols + j] = v
}

///|
/// Column `j` as a new vector.
pub fn Mat::column(self : Mat, j : Int32) -> FixedArray[Double] {
  FixedArray::makei(self.rows, i => self.data[i * self.cols + j])
}

///|
/// Row `i` as a new vector.
pub fn Mat::row(self : Mat, i : Int32) -> FixedArray[Double] {
  FixedArray::makei(self.cols, j => self.data[i * self.cols + j])
}

///|
/// An independent copy.
pub fn Mat::copy(self : Mat) -> Mat {
  { rows: self.rows, cols: self.cols, data: self.data.copy(), }
}

///|
/// The transpose.
pub fn Mat::transpose(self : Mat) -> Mat {
  let t = Mat::zeros(self.cols, self.rows)
  for i in 0..<self.rows {
    for j in 0..<self.cols {
      t.data[j * self.rows + i] = self.data[i * self.cols + j]
    }
  }
  t
}

///|
/// Matrix product `self * other`.
///
/// Raises `LinalgError::BadShape` if `self.cols != other.rows`.
///
/// ```mbt check
/// test {
///   let a = @linalg.Mat::from_rows([[1.0, 2.0], [3.0, 4.0]])
///   let b = a.mul(@linalg.Mat::identity(2))
///   inspect(b.at(1, 0), content="3")
/// }
/// ```
pub fn Mat::mul(self : Mat, other : Mat) -> Mat raise LinalgError {
  if self.cols != other.rows {
    raise BadShape(
      "cannot multiply \{self.rows}x\{self.cols} by \{other.rows}x\{other.cols}",
    )
  }
  let out = Mat::zeros(self.rows, other.cols)
  for i in 0..<self.rows {
    for k in 0..<self.cols {
      let a = self.data[i * self.cols + k]
      if a != 0.0 {
        for j in 0..<other.cols {
          out.data[i * other.cols + j] = out.data[i * other.cols + j] +
            a * other.data[k * other.cols + j]
        }
      }
    }
  }
  out
}

///|
/// Matrix-vector product `self * x`.
///
/// Raises `LinalgError::BadShape` if `x.length() != self.cols`.
///
/// ```mbt check
/// test {
///   let a = @linalg.Mat::from_rows([[1.0, 2.0], [3.0, 4.0]])
///   let v = a.mul_vec([1.0, 1.0])
///   inspect(v[0], content="3")
///   inspect(v[1], content="7")
/// }
/// ```
pub fn Mat::mul_vec(
  self : Mat,
  x : FixedArray[Double],
) -> FixedArray[Double] raise LinalgError {
  if self.cols != x.length() {
    raise BadShape(
      "cannot multiply \{self.rows}x\{self.cols} by a \{x.length()}-vector",
    )
  }
  FixedArray::makei(self.rows, i => {
    let mut s = 0.0
    for j in 0..<self.cols {
      s = s + self.data[i * self.cols + j] * x[j]
    }
    s
  })
}

///|
/// `X' X` (symmetric, computed directly).
pub fn Mat::gram(self : Mat) -> Mat {
  let n = self.cols
  let g = Mat::zeros(n, n)
  for i in 0..<self.rows {
    for a in 0..<n {
      let xa = self.data[i * n + a]
      for b in a..<n {
        g.data[a * n + b] = g.data[a * n + b] + xa * self.data[i * n + b]
      }
    }
  }
  for a in 0..<n {
    for b in 0..<a {
      g.data[a * n + b] = g.data[b * n + a]
    }
  }
  g
}

///|
/// Dot product of equal-length vectors `a` and `b`.
///
/// ```mbt check
/// test {
///   inspect(@linalg.dot([1.0, 2.0, 3.0], [4.0, 5.0, 6.0]), content="32")
/// }
/// ```
pub fn dot(a : FixedArray[Double], b : FixedArray[Double]) -> Double {
  let mut s = 0.0
  for i in 0..<a.length() {
    s = s + a[i] * b[i]
  }
  s
}

///|
/// Householder QR factorisation `X = Q R` of a tall matrix (`rows >= cols`).
///
/// `r` is the `cols x cols` upper triangle; the Householder vectors are kept
/// so that `Q` can be applied without being formed.
pub struct Qr {
  /// Number of rows of the factorised matrix.
  rows : Int32
  /// Number of columns of the factorised matrix.
  cols : Int32
  /// Householder vectors, one after the other: `v_k` is zero above row `k` and
  /// its entry for row `i` is `v[k * rows + i]`.
  priv v : FixedArray[Double]
  /// `beta_k = 2 / (v_k' v_k)` (zero when the column was already reduced).
  priv beta : FixedArray[Double]
  /// `cols x cols` upper-triangular factor `R`.
  r : Mat
}

///|
/// Relative threshold on `|R[j][j]|` below which column `j` is treated as a
/// linear combination of the previous ones.
pub let rank_tolerance : Double = 1.0e-10

///|
/// Factorises `x` and checks that it has full column rank: column `j` is
/// rejected when `|R[j][j]| <= rank_tolerance * ||x_j||`.
///
/// Raises `LinalgError::BadShape` if `x.rows < x.cols`, and
/// `LinalgError::RankDeficient(j)` if column `j` is rank-deficient.
///
/// ```mbt check
/// test {
///   let x = @linalg.Mat::from_rows([[1.0, 1.0], [1.0, 2.0], [1.0, 3.0]])
///   let b = @linalg.Qr::new(x).solve([2.0, 4.0, 6.0])
///   assert_true((b[0] - 0.0).abs() < 1.0e-12)
///   assert_true((b[1] - 2.0).abs() < 1.0e-12)
/// }
/// ```
pub fn Qr::new(x : Mat) -> Qr raise LinalgError {
  let m = x.rows
  let n = x.cols
  if m < n {
    raise BadShape("\{m} observations for \{n} coefficients")
  }
  // The loops over `a` go row by row, the order it is stored in. A tall design
  // does not fit in the cache, and going down one column at a time would miss
  // it on nearly every entry.
  let a = x.data.copy()
  let v = FixedArray::make(m * n, 0.0)
  let beta = FixedArray::make(n, 0.0)
  let col_norm = FixedArray::make(n, 0.0)
  for i in 0..<m {
    for j in 0..<n {
      let e = a[i * n + j]
      col_norm[j] = col_norm[j] + e * e
    }
  }
  for j in 0..<n {
    col_norm[j] = col_norm[j].sqrt()
  }
  let s = FixedArray::make(n, 0.0)
  for k in 0..<n {
    // Householder vector for a[k.., k]
    let vk = k * m
    let mut norm2 = 0.0
    for i in k..<m {
      let e = a[i * n + k]
      v[vk + i] = e
      norm2 = norm2 + e * e
    }
    let norm = norm2.sqrt()
    if norm > 0.0 {
      let pivot = a[k * n + k]
      v[vk + k] = pivot - (if pivot > 0.0 { -norm } else { norm })
      let mut vv = 0.0
      for i in k..<m {
        vv = vv + v[vk + i] * v[vk + i]
      }
      if vv > 0.0 {
        beta[k] = 2.0 / vv
        // a -= v_k s' with s = beta_k a' v_k
        for j in k..<n {
          s[j] = 0.0
        }
        for i in k..<m {
          let vi = v[vk + i]
          for j in k..<n {
            s[j] = s[j] + vi * a[i * n + j]
          }
        }
        for j in k..<n {
          s[j] = s[j] * beta[k]
        }
        for i in k..<m {
          let vi = v[vk + i]
          for j in k..<n {
            a[i * n + j] = a[i * n + j] - s[j] * vi
          }
        }
      }
    }
    if a[k * n + k].abs() <= rank_tolerance * col_norm[k] || col_norm[k] == 0.0 {
      raise RankDeficient(k)
    }
  }
  let r = Mat::zeros(n, n)
  for i in 0..<n {
    for j in i..<n {
      r.set(i, j, a[i * n + j])
    }
  }
  { rows: m, cols: n, v, beta, r, }
}

///|
/// Applies reflector `k` to `y`: `y -= beta_k (v_k' y) v_k`.
fn Qr::reflect(self : Qr, k : Int32, y : FixedArray[Double]) -> Unit {
  if self.beta[k] != 0.0 {
    let vk = k * self.rows
    let mut s = 0.0
    for i in k..<self.rows {
      s = s + self.v[vk + i] * y[i]
    }
    s = s * self.beta[k]
    for i in k..<self.rows {
      y[i] = y[i] - s * self.v[vk + i]
    }
  }
}

///|
/// Overwrites `y` (length `rows`) with `Q' y`.
pub fn Qr::apply_qt(self : Qr, y : FixedArray[Double]) -> Unit {
  for k in 0..<self.cols {
    self.reflect(k, y)
  }
}

///|
/// Overwrites `y` (length `rows`) with `Q y`.
pub fn Qr::apply_q(self : Qr, y : FixedArray[Double]) -> Unit {
  for k = self.cols - 1; k >= 0; k = k - 1 {
    self.reflect(k, y)
  }
}

///|
/// Least-squares coefficients `argmin ||X b - y||`.
pub fn Qr::solve(self : Qr, y : FixedArray[Double]) -> FixedArray[Double] {
  let z = y.copy()
  self.apply_qt(z)
  let b = FixedArray::makei(self.cols, i => z[i])
  solve_upper(self.r, b)
  b
}

///|
/// The thin `Q` (`rows x cols`), whose rows give the leverages.
pub fn Qr::thin_q(self : Qr) -> Mat {
  let q = Mat::zeros(self.rows, self.cols)
  for j in 0..<self.cols {
    let e = FixedArray::make(self.rows, 0.0)
    e[j] = 1.0
    // Reflectors after `j` only touch rows below `j`, where `e` is still zero.
    for k = j; k >= 0; k = k - 1 {
      self.reflect(k, e)
    }
    for i in 0..<self.rows {
      q.set(i, j, e[i])
    }
  }
  q
}

///|
/// `(X' X)^-1 = R^-1 R^-T`.
pub fn Qr::xtx_inverse(self : Qr) -> Mat {
  let n = self.cols
  let rinv = upper_inverse(self.r)
  let out = Mat::zeros(n, n)
  for i in 0..<n {
    for j in i..<n {
      let mut s = 0.0
      for k in j..<n {
        s = s + rinv.at(i, k) * rinv.at(j, k)
      }
      out.set(i, j, s)
      out.set(j, i, s)
    }
  }
  out
}

///|
/// Solves `R x = b` in place for upper-triangular `R`.
pub fn solve_upper(r : Mat, b : FixedArray[Double]) -> Unit {
  let n = r.cols
  for i = n - 1; i >= 0; i = i - 1 {
    let mut s = b[i]
    for j in (i + 1)..<n {
      s = s - r.at(i, j) * b[j]
    }
    b[i] = s / r.at(i, i)
  }
}

///|
/// Inverse of an upper-triangular matrix (also upper triangular).
pub fn upper_inverse(r : Mat) -> Mat {
  let n = r.cols
  let inv = Mat::zeros(n, n)
  for j in 0..<n {
    let e = FixedArray::make(n, 0.0)
    e[j] = 1.0
    solve_upper(r, e)
    for i in 0..<n {
      inv.set(i, j, e[i])
    }
  }
  inv
}

///|
/// Inverse of a symmetric positive definite matrix `a` via Cholesky.
///
/// Raises `LinalgError::BadShape` if `a` is not square, and
/// `LinalgError::RankDeficient(j)` if a Cholesky pivot at column `j` is not
/// positive.
///
/// ```mbt check
/// test {
///   let a = @linalg.Mat::from_rows([[2.0, 0.0], [0.0, 4.0]])
///   let inv = @linalg.spd_inverse(a)
///   assert_true((inv.at(0, 0) - 0.5).abs() < 1.0e-14)
///   assert_true((inv.at(1, 1) - 0.25).abs() < 1.0e-14)
/// }
/// ```
pub fn spd_inverse(a : Mat) -> Mat raise LinalgError {
  let n = a.rows
  if a.cols != n {
    raise BadShape("matrix is \{a.rows}x\{a.cols}, not square")
  }
  let l = Mat::zeros(n, n)
  for j in 0..<n {
    let mut d = a.at(j, j)
    for k in 0..<j {
      d = d - l.at(j, k) * l.at(j, k)
    }
    if d <= 0.0 {
      raise RankDeficient(j)
    }
    let ljj = d.sqrt()
    l.set(j, j, ljj)
    for i in (j + 1)..<n {
      let mut s = a.at(i, j)
      for k in 0..<j {
        s = s - l.at(i, k) * l.at(j, k)
      }
      l.set(i, j, s / ljj)
    }
  }
  // inverse of L, then L^-T L^-1
  let linv = upper_inverse(l.transpose()).transpose()
  let out = Mat::zeros(n, n)
  for i in 0..<n {
    for j in i..<n {
      let mut s = 0.0
      for k in j..<n {
        s = s + linv.at(k, i) * linv.at(k, j)
      }
      out.set(i, j, s)
      out.set(j, i, s)
    }
  }
  out
}

///|
/// Eigenvalues of a symmetric matrix `a` (cyclic Jacobi), sorted ascending.
///
/// Raises `LinalgError::BadShape` if `a` is not square.
///
/// ```mbt check
/// test {
///   let ev = @linalg.symmetric_eigenvalues(@linalg.Mat::identity(2))
///   assert_eq(ev, [1.0, 1.0])
/// }
/// ```
pub fn symmetric_eigenvalues(a : Mat) -> FixedArray[Double] raise LinalgError {
  let n = a.rows
  if a.cols != n {
    raise BadShape("matrix is \{a.rows}x\{a.cols}, not square")
  }
  let m = a.copy()
  for _sweep in 0..<100 {
    let mut off = 0.0
    for i in 0..<n {
      for j in (i + 1)..<n {
        off = off + m.at(i, j) * m.at(i, j)
      }
    }
    if off == 0.0 {
      break
    }
    for p in 0..<n {
      for q in (p + 1)..<n {
        let apq = m.at(p, q)
        if apq == 0.0 {
          continue
        }
        let app = m.at(p, p)
        let aqq = m.at(q, q)
        let theta = (aqq - app) / (2.0 * apq)
        let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt())
        let t1 = if theta == 0.0 { 1.0 } else { t }
        let c = 1.0 / (t1 * t1 + 1.0).sqrt()
        let s = t1 * c
        for k in 0..<n {
          let mkp = m.at(k, p)
          let mkq = m.at(k, q)
          m.set(k, p, c * mkp - s * mkq)
          m.set(k, q, s * mkp + c * mkq)
        }
        for k in 0..<n {
          let mpk = m.at(p, k)
          let mqk = m.at(q, k)
          m.set(p, k, c * mpk - s * mqk)
          m.set(q, k, s * mpk + c * mqk)
        }
      }
    }
  }
  let ev = FixedArray::makei(n, i => m.at(i, i))
  ev.sort()
  ev
}
