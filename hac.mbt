///|
fn add_score_outer_product(
  meat : @linalg.Mat,
  score_sum : FixedArray[Double],
  weight : Double,
) -> Unit {
  for a in 0..<meat.rows {
    let scaled = weight * score_sum[a]
    for b in 0..<=a {
      let value = meat.at(a, b) + scaled * score_sum[b]
      meat.set(a, b, value)
      meat.set(b, a, value)
    }
  }
}

///|
fn Ols::hac_meat(self : Ols, maxlags : UInt32) -> @linalg.Mat {
  // Sum the outer products of zero-padded moving sums of x_i * e_i.
  // Two scores h rows apart share width - h windows, yielding Bartlett weights.
  let width = maxlags.to_double() + 1.0
  let window = width.min(self.nobs.to_double()).to_int()
  let weight = 1.0 / width
  let meat = @linalg.Mat::zeros(self.k, self.k)
  let score_sum = FixedArray::make(self.k, 0.0)
  for i in 0..<self.nobs {
    for j in 0..<self.k {
      if i >= window {
        let old = i - window
        score_sum[j] = score_sum[j] - self.x.at(old, j) * self.resid[old]
      }
      score_sum[j] = score_sum[j] + self.x.at(i, j) * self.resid[i]
    }
    add_score_outer_product(meat, score_sum, weight)
  }
  // If the window exceeds the sample, count identical full-sample windows once.
  if width > self.nobs.to_double() {
    add_score_outer_product(
      meat,
      score_sum,
      1.0 - self.nobs.to_double() * weight,
    )
  }
  for i in (self.nobs - window)..<(self.nobs - 1) {
    for j in 0..<self.k {
      score_sum[j] = score_sum[j] - self.x.at(i, j) * self.resid[i]
    }
    add_score_outer_product(meat, score_sum, weight)
  }
  meat
}
