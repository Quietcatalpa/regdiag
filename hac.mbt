///|
fn add_score_outer_product(
  covariance : @linalg.Mat,
  score_sum : FixedArray[Double],
  weight : Double,
) -> Unit {
  for a in 0..<covariance.rows {
    let scaled = weight * score_sum[a]
    for b in 0..<=a {
      let value = covariance.at(a, b) + scaled * score_sum[b]
      covariance.set(a, b, value)
      covariance.set(b, a, value)
    }
  }
}

///|
fn Ols::hac_covariance(self : Ols, maxlags : UInt32) -> @linalg.Mat {
  bartlett_covariance(self.nobs, self.k, maxlags, i => {
    self.covariance_score(i, self.resid[i])
  })
}

///|
fn bartlett_covariance(
  nobs : Int32,
  k : Int32,
  maxlags : UInt32,
  score_at : (Int32) -> FixedArray[Double],
) -> @linalg.Mat {
  // Sum the outer products of zero-padded moving sums of covariance scores.
  // Two scores h rows apart share width - h windows, yielding Bartlett weights.
  let width = maxlags.to_double() + 1.0
  let window = width.min(nobs.to_double()).to_int()
  let weight = 1.0 / width
  let covariance = @linalg.Mat::zeros(k, k)
  let history : Array[FixedArray[Double]] = []
  let score_sum = FixedArray::make(k, 0.0)
  for i in 0..<nobs {
    let slot = i % window
    let score = score_at(i)
    if i >= window {
      let leaving = history[slot]
      for j in 0..<k {
        score_sum[j] = score_sum[j] - leaving[j]
      }
      history[slot] = score
    } else {
      history.push(score)
    }
    for j in 0..<k {
      score_sum[j] = score_sum[j] + score[j]
    }
    add_score_outer_product(covariance, score_sum, weight)
  }
  // If the window exceeds the sample, count identical full-sample windows once.
  if width > nobs.to_double() {
    add_score_outer_product(
      covariance,
      score_sum,
      1.0 - nobs.to_double() * weight,
    )
  }
  for i in (nobs - window)..<(nobs - 1) {
    let leaving = history[i % window]
    for j in 0..<k {
      score_sum[j] = score_sum[j] - leaving[j]
    }
    add_score_outer_product(covariance, score_sum, weight)
  }
  covariance
}
