///|
test "default HAC lag is clamped below nobs" {
  assert_eq(
    CovarianceRequest::Hac(None).resolve(1),
    @regdiag.CovType::HAC(maxlags=0),
  )
  assert_eq(
    CovarianceRequest::Hac(None).resolve(2),
    @regdiag.CovType::HAC(maxlags=1),
  )
  assert_eq(
    CovarianceRequest::Hac(None).resolve(20),
    @regdiag.CovType::HAC(maxlags=2),
  )
}
