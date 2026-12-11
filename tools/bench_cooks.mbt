///|
extern "js" fn now() -> Double = "() => performance.now()"

///|
extern "js" fn runtime() -> String =
  #| () => `${process.platform} ${process.arch}, Node ${process.version}`

///|
fn old_screen(m : @regdiag.Ols) -> (Int32, Array[Int32]) {
  let inf = m.influence()
  let cutoff = 4.0 / m.nobs.to_double()
  let hits : Array[Int32] = []
  for i in 0..<m.nobs {
    if inf.cooks_d[i] > cutoff {
      hits.push(i)
    }
  }
  let limit = 8
  let first = if hits.length() > limit {
    hits[0:limit].to_owned()
  } else {
    hits
  }
  (hits.length(), first)
}

///|
fn fixture(n : Int32, k : Int32) -> @regdiag.Ols raise {
  let mut state : Int64 = 20261211
  let multiplier : Int64 = 48271
  let modulus : Int64 = 2147483647
  let x = @linalg.Mat::zeros(n, k)
  for i in 0..<n {
    for j in 0..<k {
      state = state * multiplier % modulus
      x.set(i, j, state.to_double() / modulus.to_double() - 0.5)
    }
  }
  let y = FixedArray::makei(n, i => {
    1.0 +
    0.75 * x.at(i, 0) -
    0.5 * x.at(i, 1) +
    (i * 17 % 23 - 11).to_double() / 9.0
  })
  @regdiag.Ols::fit(y, x, Array::makei(k, j => "x\{j}"))
}

///|
fn measure(
  m : @regdiag.Ols,
  screen : (@regdiag.Ols) -> (Int32, Array[Int32]),
  runs : Int32,
) -> (Double, Int32) {
  let mut checksum = 0
  let start = now()
  for _ in 0..<runs {
    let (count, first) = screen(m)
    checksum += count + first.length()
  }
  ((now() - start) / runs.to_double(), checksum)
}

///|
fn print_timings(old_ms : Array[Double], new_ms : Array[Double]) -> Unit {
  println("old ms/op: \{old_ms.map(ms => ms.to_string()).join(", ")}")
  println("new ms/op: \{new_ms.map(ms => ms.to_string()).join(", ")}")
  old_ms.sort()
  new_ms.sort()
  let middle = old_ms.length() / 2
  println("median old -> new: \{old_ms[middle]} -> \{new_ms[middle]} ms/op")
}

///|
fn bench_case(n : Int32, k : Int32, expected_count : Int32) -> Unit raise {
  let m = fixture(n, k)
  let (count, first) = old_screen(m)
  let (new_count, new_first) = @regdiag.bench_cooks_screen(m)
  guard !m.has_intercept &&
    count == expected_count &&
    new_count == count &&
    new_first == first else {
    abort("Cook's screening results differ")
  }
  @regdiag.bench_check_cooks_bits(m)
  let old_warmup = 10
  let new_warmup = 200
  let (_, warm_old) = measure(m, old_screen, old_warmup)
  let (_, warm_new) = measure(m, @regdiag.bench_cooks_screen, new_warmup)
  let old_runs = 8
  let new_runs = 200
  let groups = 9
  let old_ms = Array(capacity=groups)
  let new_ms = Array(capacity=groups)
  let mut old_checksum = 0
  let mut new_checksum = 0
  for i in 0..<groups {
    let ((old_ms_i, old_sum), (new_ms_i, new_sum)) = if i % 2 == 0 {
      let old = measure(m, old_screen, old_runs)
      (old, measure(m, @regdiag.bench_cooks_screen, new_runs))
    } else {
      let new = measure(m, @regdiag.bench_cooks_screen, new_runs)
      (measure(m, old_screen, old_runs), new)
    }
    old_ms.push(old_ms_i)
    new_ms.push(new_ms_i)
    old_checksum += old_sum
    new_checksum += new_sum
  }
  let per_run = count + first.length()
  guard warm_old == old_warmup * per_run &&
    warm_new == new_warmup * per_run &&
    old_checksum == groups * old_runs * per_run &&
    new_checksum == groups * new_runs * per_run else {
    abort("Cook's screening checksum differs")
  }
  let first_rows = first.map(i => i.to_string()).join(", ")
  println(
    "n=\{n} k=\{k}, hits=\{count}, first=[\{first_rows}], bits agree for all rows",
  )
  print_timings(old_ms, new_ms)
  println(
    "checksums warmup (old, new): \{warm_old}, \{warm_new} | timed (old, new): \{old_checksum}, \{new_checksum}",
  )
}

///|
fn main {
  println(runtime())
  bench_case(1000, 8, 13)
  bench_case(10000, 24, 62)
}
