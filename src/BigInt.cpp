#include "../include/BigInt.hpp"
#include "../include/maths.h"

#include <algorithm>
#include <array>
#include <limits>
#include <stdexcept>

namespace {

bool is_invalid_sign(SIGN s) { return s == UNDEFINED || s == _NULL; }

size_t first_nonzero_idx(const BigInt &x) {
  const size_t n = static_cast<size_t>(x.size());
  size_t i = 0;
  while (i < n && x[static_cast<int>(i)] == 0) {
    ++i;
  }
  return i;
}

bool is_zero_mag(const BigInt &x) {
  return first_nonzero_idx(x) == static_cast<size_t>(x.size());
}

int compare_abs(const BigInt &a, const BigInt &b) {
  const size_t na = static_cast<size_t>(a.size());
  const size_t nb = static_cast<size_t>(b.size());
  const size_t ia = first_nonzero_idx(a);
  const size_t ib = first_nonzero_idx(b);
  const size_t la = na - ia;
  const size_t lb = nb - ib;

  if (la != lb) {
    return la < lb ? -1 : 1;
  }
  for (size_t k = 0; k < la; ++k) {
    const int da = a[static_cast<int>(ia + k)];
    const int db = b[static_cast<int>(ib + k)];
    if (da != db) {
      return da < db ? -1 : 1;
    }
  }
  return 0;
}

int compare_valid(const BigInt &a, const BigInt &b) {
  const bool az = is_zero_mag(a);
  const bool bz = is_zero_mag(b);
  if (az && bz) {
    return 0;
  }
  if (az) {
    return b.get_sign() == NEG ? 1 : -1;
  }
  if (bz) {
    return a.get_sign() == NEG ? -1 : 1;
  }
  if (a.get_sign() != b.get_sign()) {
    return a.get_sign() == NEG ? -1 : 1;
  }
  const int cmp = compare_abs(a, b);
  return a.get_sign() == NEG ? -cmp : cmp;
}

BigInt schoolbook_mult_abs(const BigInt &a, const BigInt &b) {
  const size_t ia = first_nonzero_idx(a);
  const size_t ib = first_nonzero_idx(b);
  const size_t n = static_cast<size_t>(a.size()) - ia;
  const size_t m = static_cast<size_t>(b.size()) - ib;
  if (n == 0 || m == 0) {
    return BigInt(0L);
  }

  std::vector<uint64_t> acc(n + m, 0);
  for (size_t i = n; i-- > 0;) {
    const uint64_t ai = static_cast<uint64_t>(a[static_cast<int>(ia + i)]);
    for (size_t j = m; j-- > 0;) {
      acc[i + j + 1] += ai * static_cast<uint64_t>(b[static_cast<int>(ib + j)]);
    }
  }

  for (size_t k = n + m - 1; k > 0; --k) {
    acc[k - 1] += acc[k] / 10;
    acc[k] %= 10;
  }

  size_t start = 0;
  while (start + 1 < acc.size() && acc[start] == 0) {
    ++start;
  }

  std::vector<uint8_t> digits;
  digits.reserve(acc.size() - start);
  for (size_t k = start; k < acc.size(); ++k) {
    digits.push_back(static_cast<uint8_t>(acc[k]));
  }
  return BigInt(digits, POS);
}

bool parse_unsigned_digits(const std::string &s, bool &is_neg, size_t &start) {
  if (s.empty() || s == "NaN") {
    return false;
  }
  is_neg = false;
  start = 0;
  if (s[0] == '-') {
    is_neg = true;
    start = 1;
  } else if (s[0] == '+') {
    start = 1;
  }
  if (start >= s.size()) {
    return false;
  }
  for (size_t i = start; i < s.size(); ++i) {
    if (s[i] < '0' || s[i] > '9') {
      return false;
    }
  }
  while (start + 1 < s.size() && s[start] == '0') {
    ++start;
  }
  return true;
}

} // namespace

BigInt internal::BigIntHelper::Schonhage_Strassen(const std::string &num1,
                                                  const std::string &num2) {
  bool neg1 = false;
  bool neg2 = false;
  size_t start1 = 0;
  size_t start2 = 0;
  if (!parse_unsigned_digits(num1, neg1, start1) ||
      !parse_unsigned_digits(num2, neg2, start2)) {
    return BigInt("NaN");
  }

  const size_t len1 = num1.size() - start1;
  const size_t len2 = num2.size() - start2;

  if ((len1 == 1 && num1[start1] == '0') ||
      (len2 == 1 && num2[start2] == '0')) {
    return BigInt(0L);
  }

  // 1. Determine size (Power of 2)
  // Result can have at most len1 + len2 digits
  size_t n = 1;
  while (n < len1 + len2) {
    n <<= 1;
  }

  // MOD = 998244353 = 119 * 2^23 + 1 supports transforms up to 2^23 elements
  if (n > (1ULL << 23)) {
    throw std::overflow_error(
        "Schonhage_Strassen NTT length exceeds MOD = 998244353 limit (2^23)");
  }

  // 2. Precompute Roots
  std::vector<uint64_t> roots = precompute_roots(static_cast<int>(n));

  // 3. Convert Strings to Polynomials (Integer Vectors)
  // Process input in reverse order so index 0 is the 1s place
  std::vector<uint64_t> a(n, 0), b(n, 0);

#pragma omp parallel for if (len1 >= 16384)
  for (size_t i = 0; i < len1; i++) {
    a[i] = static_cast<uint64_t>(num1[num1.size() - 1 - i] - '0');
  }

#pragma omp parallel for if (len2 >= 16384)
  for (size_t i = 0; i < len2; i++) {
    b[i] = static_cast<uint64_t>(num2[num2.size() - 1 - i] - '0');
  }

// 4. Perform Forward NTT
#pragma omp parallel sections if (n >= 16384)
  {
#pragma omp section
    ntt(a, false, roots);

#pragma omp section
    ntt(b, false, roots);
  }

// 5. Pointwise Multiplication (Convolution Theorem)
#pragma omp parallel for schedule(static) if (n >= 16384)
  for (size_t i = 0; i < n; i++) {
    a[i] = mul(a[i], b[i]);
  }

  // 6. Perform Inverse NTT
  ntt(a, true, roots);

  // 7. Carry Propagation
  std::vector<uint8_t> rev_digits;
  rev_digits.reserve(len1 + len2 + 1);

  uint64_t carry = 0;
  for (size_t i = 0; i < n; i++) {
    uint64_t val = a[i] + carry;
    rev_digits.push_back(static_cast<uint8_t>(val % 10));
    carry = val / 10;
  }

  while (carry) {
    rev_digits.push_back(static_cast<uint8_t>(carry % 10));
    carry /= 10;
  }

  // 8. Format Output (remove trailing zeros in little-endian order)
  while (rev_digits.size() > 1 && rev_digits.back() == 0) {
    rev_digits.pop_back();
  }

  std::reverse(rev_digits.begin(), rev_digits.end());
  SIGN res_sign = (neg1 != neg2) ? NEG : POS;
  if (rev_digits.size() == 1 && rev_digits[0] == 0) {
    res_sign = POS;
  }
  return BigInt(rev_digits, res_sign);
}

BigInt operator/(const BigInt &a, const BigInt &b) { return a.div(b).quotient; }

BigInt operator%(const BigInt &a, const BigInt &b) {
  return a.div(b).remainder;
}

void BigInt::setNumerus(const std::vector<uint8_t> &source) {
  numerus = source;
}

BigInt BigInt::sqrt_bigint(const BigInt &n) {
  if (is_invalid_sign(n.get_sign()) || n.get_sign() == NEG) {
    return BigInt("NaN");
  }

  BigInt val = n.trim_zeros();
  if (is_zero_mag(val) || val == BigInt(1L)) {
    return val;
  }

  // Integer Newton's method starting from 10^ceil(digits/2) >= floor(sqrt(n))
  const int half_digits = (val.size() + 1) / 2;
  std::vector<uint8_t> init_digits(static_cast<size_t>(half_digits + 1), 0);
  init_digits[0] = 1;
  BigInt x(init_digits, POS);

  while (true) {
    BigInt next = (x + (val / x)) / 2L;
    if (next >= x) {
      return x;
    }
    x = std::move(next);
  }
}

std::vector<uint8_t> BigInt::getNumerus() const { return numerus; }

std::vector<int> BigInt::to_list() const {
  std::vector<int> result;
  result.reserve(numerus.size());
  for (uint8_t x : numerus) {
    result.push_back(static_cast<int>(x));
  }
  return result;
}

long BigInt::to_long() const {
  if (is_invalid_sign(sign) || numerus.empty()) {
    return 0;
  }
  unsigned long mag = 0;
  for (uint8_t digit : numerus) {
    mag = mag * 10UL + static_cast<unsigned long>(digit);
  }
  if (sign == NEG) {
    if (mag == 0) {
      return 0;
    }
    const unsigned long max_neg =
        static_cast<unsigned long>(std::numeric_limits<long>::max()) + 1UL;
    if (mag == max_neg) {
      return std::numeric_limits<long>::min();
    }
    return -static_cast<long>(mag);
  }
  return static_cast<long>(mag);
}

BigInt BigInt::slice(int i, int j) const {
  if (is_invalid_sign(sign) || numerus.empty()) {
    return BigInt("NaN");
  }

  const int ds = this->size() - 1;
  if (j > ds || i > j || j < 0) {
    return BigInt("NaN");
  }
  if (i < 0) {
    i = 0;
  }

  auto start = this->numerus.begin() + i;
  auto end = this->numerus.begin() + j + 1;

  std::vector<uint8_t> result(start, end);
  return BigInt(result, this->get_sign());
}

split BigInt::split_it(int m) const {
  int n = this->size();

  split z;
  if (is_invalid_sign(sign) || m <= 0 || n <= m) {
    z.xleft = BigInt("NaN");
    z.xright = BigInt("NaN");
    z.m = static_cast<size_t>(std::max(0, m));
    return z;
  }
  z.xright = this->slice(n - m, n - 1);
  z.xleft = this->slice(0, n - m - 1);
  z.m = static_cast<size_t>(m);
  return z;
}

BigInt internal::BigIntHelper::karatsuba(const BigInt &x, const BigInt &y) {
  if (is_invalid_sign(x.get_sign()) || is_invalid_sign(y.get_sign())) {
    return BigInt("NaN");
  }

  BigInt ax = x.abs().trim_zeros();
  BigInt ay = y.abs().trim_zeros();
  if (is_zero_mag(ax) || is_zero_mag(ay)) {
    return BigInt(0L);
  }

  const int n = ax.size();
  const int m = ay.size();
  if (n <= 4 || m <= 4) {
    BigInt prod = schoolbook_mult_abs(ax, ay);
    if (x.get_sign() != y.get_sign() && !is_zero_mag(prod)) {
      prod.set_sign(NEG);
    }
    return prod;
  }

  const int k = std::max(n, m);
  const int k2 = k / 2;

  divmod10 dx = ax.divmod(k2);
  divmod10 dy = ay.divmod(k2);
  BigInt &x_high = dx.quotient;
  BigInt &x_low = dx.remainder;
  BigInt &y_high = dy.quotient;
  BigInt &y_low = dy.remainder;

  BigInt z0 = internal::BigIntHelper::karatsuba(x_low, y_low);
  BigInt c1 = x_low + x_high;
  BigInt c2 = y_low + y_high;
  BigInt z1 = internal::BigIntHelper::karatsuba(c1, c2);
  BigInt z2 = internal::BigIntHelper::karatsuba(x_high, y_high);
  BigInt z3 = z1 - z2 - z0;

  BigInt result = z2.lshift(2 * k2) + z3.lshift(k2) + z0;
  if (x.get_sign() != y.get_sign() && !is_zero_mag(result)) {
    result.set_sign(NEG);
  }
  return result;
}

BigInt::BigInt(const std::vector<BigInt> &v, SIGN s) {
  std::vector<uint8_t> result;
  for (const auto &x : v) {
    const auto temp = x.getNumerus();
    result.insert(result.end(), temp.begin(), temp.end());
  }
  numerus = std::move(result);
  sign = s;
  if ((sign == NEG) && is_zero_mag(*this)) {
    sign = POS;
  }
}

BigInt::BigInt(const std::vector<int> &v, SIGN s) {
  numerus.reserve(v.size());
  for (int x : v) {
    numerus.push_back(static_cast<uint8_t>(x));
  }
  sign = s;
  if ((sign == NEG) && is_zero_mag(*this)) {
    sign = POS;
  }
}

BigInt::BigInt() : numerus(), sign(_NULL) {}

BigInt::BigInt(const std::vector<uint8_t> &num, SIGN s)
    : numerus(num), sign(s) {
  if ((sign == NEG) && is_zero_mag(*this)) {
    sign = POS;
  }
}

BigInt::BigInt(const long &num) {
  unsigned long x = 0;
  if (num < 0) {
    sign = NEG;
    // Avoid signed overflow UB on LONG_MIN
    x = static_cast<unsigned long>(-(num + 1L)) + 1UL;
  } else {
    sign = POS;
    x = static_cast<unsigned long>(num);
  }

  if (x == 0) {
    numerus.push_back(0);
    return;
  }

  while (x > 0) {
    numerus.push_back(static_cast<uint8_t>(x % 10UL));
    x /= 10UL;
  }
  std::reverse(numerus.begin(), numerus.end());
}

BigInt BigInt::trim_zeros() const {
  if (is_invalid_sign(sign) || numerus.empty()) {
    return *this;
  }
  const size_t n = numerus.size();
  size_t i = 0;
  while (i + 1 < n && numerus[i] == 0) {
    ++i;
  }

  BigInt z;
  z.numerus.assign(numerus.begin() + static_cast<std::ptrdiff_t>(i),
                   numerus.end());
  z.sign = sign;
  if (z.sign == NEG && z.numerus.size() == 1 && z.numerus[0] == 0) {
    z.sign = POS;
  }
  return z;
}

bool BigInt::is_digit(char ch) const { return ch >= '0' && ch <= '9'; }

BigInt::BigInt(const std::string &c) {
  bool is_neg = false;
  size_t start = 0;
  if (!parse_unsigned_digits(c, is_neg, start)) {
    numerus.clear();
    sign = UNDEFINED;
    return;
  }

  numerus.reserve(c.size() - start);
  for (size_t i = start; i < c.size(); ++i) {
    numerus.push_back(static_cast<uint8_t>(c[i] - '0'));
  }
  sign = is_neg ? NEG : POS;
  if (numerus.size() == 1 && numerus[0] == 0) {
    sign = POS;
  }
}

// Base-10^n digit split used by Karatsuba (returns {x / 10^n, x % 10^n})
divmod10 BigInt::divmod(const long n) const {
  if (is_invalid_sign(sign) || n < 0) {
    return divmod10{BigInt("NaN"), BigInt("NaN")};
  }

  BigInt z = this->trim_zeros();
  if (n == 0) {
    return divmod10{z, BigInt(0L)};
  }

  const long m = static_cast<long>(z.size());
  if (m <= n) {
    return divmod10{BigInt(0L), z};
  }

  const size_t d = static_cast<size_t>(m - n);
  std::vector<uint8_t> quotient(z.numerus.begin(),
                                z.numerus.begin() + static_cast<std::ptrdiff_t>(d));
  std::vector<uint8_t> remainder(z.numerus.begin() + static_cast<std::ptrdiff_t>(d),
                                 z.numerus.end());

  BigInt q(quotient, z.sign);
  BigInt r(remainder, z.sign);
  return divmod10{q.trim_zeros(), r.trim_zeros()};
}

BigInt BigInt::lshift(const int n) const {
  if (is_invalid_sign(sign) || n <= 0) {
    return *this;
  }
  BigInt z = this->trim_zeros();
  if (is_zero_mag(z)) {
    return z;
  }
  z.numerus.insert(z.numerus.end(), static_cast<size_t>(n), 0);
  return z;
}

std::unique_ptr<std::vector<uint8_t>> BigInt::numerus_ptr() const {
  return std::make_unique<std::vector<uint8_t>>(numerus);
}

int BigInt::operator[](const int i) const { return static_cast<int>(numerus[i]); }

void BigInt::set_sign(SIGN x) { sign = x; }

BigInt BigInt::abs() const {
  BigInt z = *this;
  if (z.get_sign() == NEG) {
    z.set_sign(POS);
  }
  return z;
}

SIGN BigInt::get_sign() const { return sign; }

int BigInt::size() const { return static_cast<int>(numerus.size()); }

std::ostream &operator<<(std::ostream &out, const BigInt &num) {
  if (num.sign == UNDEFINED) {
    out << "NaN";
    return out;
  }

  if (num.sign == _NULL) {
    out << "_NULL";
    return out;
  }

  const size_t n = num.numerus.size();
  if (n == 0) {
    out << '0';
    return out;
  }

  size_t i = 0;
  while (i < n && num.numerus[i] == 0) {
    ++i;
  }

  if (i == n) {
    out << '0';
    return out;
  }

  if (num.sign == NEG) {
    out << '-';
  }

  while (i < n) {
    out << static_cast<int>(num.numerus[i]);
    ++i;
  }

  return out;
}

void BigInt::insert(const uint8_t &val, const int &ix) {
  numerus.insert(numerus.begin() + ix, val);
}

BigInt internal::BigIntHelper::vadd(const BigInt &x, const BigInt &y) {
  const size_t ia = first_nonzero_idx(x);
  const size_t ib = first_nonzero_idx(y);
  const size_t la = static_cast<size_t>(x.size()) - ia;
  const size_t lb = static_cast<size_t>(y.size()) - ib;
  const size_t max_len = std::max(la, lb);

  if (max_len == 0) {
    return BigInt(0L);
  }

  std::vector<uint8_t> rev;
  rev.reserve(max_len + 1);

  int carry = 0;
  for (size_t k = 0; k < max_len; ++k) {
    const int da =
        (k < la) ? x[static_cast<int>(static_cast<size_t>(x.size()) - 1 - k)]
                 : 0;
    const int db =
        (k < lb) ? y[static_cast<int>(static_cast<size_t>(y.size()) - 1 - k)]
                 : 0;
    const int tot = da + db + carry;
    if (tot >= 10) {
      rev.push_back(static_cast<uint8_t>(tot - 10));
      carry = 1;
    } else {
      rev.push_back(static_cast<uint8_t>(tot));
      carry = 0;
    }
  }
  if (carry > 0) {
    rev.push_back(static_cast<uint8_t>(carry));
  }

  std::reverse(rev.begin(), rev.end());
  return BigInt(rev, POS);
}

std::string BigInt::to_string() const {
  if (sign == UNDEFINED) {
    return "NaN";
  }
  if (sign == _NULL) {
    return "_NULL";
  }
  const size_t n = numerus.size();
  size_t i = 0;
  while (i < n && numerus[i] == 0) {
    ++i;
  }
  if (i == n) {
    return "0";
  }

  std::string result;
  result.reserve((sign == NEG ? 1 : 0) + (n - i));
  if (sign == NEG) {
    result.push_back('-');
  }
  for (; i < n; ++i) {
    result.push_back(static_cast<char>('0' + numerus[i]));
  }
  return result;
}

void BigInt::print() const { std::cout << *this << "\n"; }

BigInt internal::BigIntHelper::vsub(const BigInt &x, const BigInt &y) {
  // Always subtract smaller magnitude from larger magnitude to prevent borrow
  // underflow even if called directly.
  const bool swapped = compare_abs(x, y) < 0;
  const BigInt &a = swapped ? y : x;
  const BigInt &b = swapped ? x : y;

  const size_t ia = first_nonzero_idx(a);
  const size_t ib = first_nonzero_idx(b);
  const size_t la = static_cast<size_t>(a.size()) - ia;
  const size_t lb = static_cast<size_t>(b.size()) - ib;

  if (la == 0) {
    return BigInt(0L);
  }

  std::vector<uint8_t> rev;
  rev.reserve(la);

  int borrow = 0;
  for (size_t k = 0; k < la; ++k) {
    const int da = a[static_cast<int>(static_cast<size_t>(a.size()) - 1 - k)];
    const int db =
        (k < lb) ? b[static_cast<int>(static_cast<size_t>(b.size()) - 1 - k)]
                 : 0;
    int diff = da - db - borrow;
    if (diff < 0) {
      diff += 10;
      borrow = 1;
    } else {
      borrow = 0;
    }
    rev.push_back(static_cast<uint8_t>(diff));
  }

  while (rev.size() > 1 && rev.back() == 0) {
    rev.pop_back();
  }
  std::reverse(rev.begin(), rev.end());
  return BigInt(rev, POS);
}

BigInt internal::BigIntHelper::vmult(const BigInt &x, const BigInt &y) {
  if (is_invalid_sign(x.get_sign()) || is_invalid_sign(y.get_sign())) {
    return BigInt("NaN");
  }

  BigInt ax = x.abs().trim_zeros();
  BigInt ay = y.abs().trim_zeros();
  if (is_zero_mag(ax) || is_zero_mag(ay)) {
    return BigInt(0L);
  }

  constexpr long gmp_threshold1 = 2000;
  constexpr long gmp_threshold2 = 100000;
  const long order = static_cast<long>(ax.size()) + static_cast<long>(ay.size());

  if (order > gmp_threshold1 && order < gmp_threshold2) {
    return internal::BigIntHelper::karatsuba(ax, ay);
  }

  if (order >= gmp_threshold2) {
    return Schonhage_Strassen(ax.to_string(), ay.to_string());
  }

  return schoolbook_mult_abs(ax, ay);
}

BigInt BigInt::operator*(const BigInt &num) const {
  if (is_invalid_sign(this->sign) || is_invalid_sign(num.sign)) {
    return BigInt("NaN");
  }

  if (is_zero_mag(*this) || is_zero_mag(num)) {
    return BigInt(0L);
  }

  BigInt z = (num.size() > this->size())
                 ? internal::BigIntHelper::vmult(num, *this)
                 : internal::BigIntHelper::vmult(*this, num);

  if (is_zero_mag(z)) {
    z.set_sign(POS);
  } else {
    z.set_sign(this->sign == num.sign ? POS : NEG);
  }
  return z;
}

bool BigInt::operator!=(const BigInt &num) const { return !(*this == num); }

BigInt &BigInt::operator++() {
  *this = *this + BigInt(1L);
  return *this;
}

BigInt BigInt::operator++(int) {
  BigInt prev = *this;
  ++(*this);
  return prev;
}

BigInt &BigInt::operator--() {
  *this = *this - BigInt(1L);
  return *this;
}

BigInt BigInt::operator--(int) {
  BigInt prev = *this;
  --(*this);
  return prev;
}

std::vector<BigInt> internal::BigIntHelper::split_number(const BigInt &x,
                                                         const int m) {
  std::vector<BigInt> result;
  if (is_invalid_sign(x.get_sign()) || m <= 0 || x.size() == 0) {
    return result;
  }

  for (int i = x.size(); i > 0; i -= m) {
    const int start = std::max(0, i - m);
    result.push_back(x.slice(start, i - 1));
  }
  std::reverse(result.begin(), result.end());
  return result;
}

divmod10 internal::BigIntHelper::burnikel_ziegler(const BigInt &x,
                                                  const BigInt &y) {
  if (is_invalid_sign(x.get_sign()) || is_invalid_sign(y.get_sign())) {
    return divmod10{BigInt("NaN"), BigInt("NaN")};
  }

  BigInt ay = y.abs().trim_zeros();
  if (is_zero_mag(ay)) {
    return divmod10{BigInt("NaN"), BigInt("NaN")};
  }

  BigInt ax = x.abs().trim_zeros();
  if (is_zero_mag(ax)) {
    return divmod10{BigInt(0L), BigInt(0L)};
  }

  if (compare_abs(ax, ay) < 0) {
    BigInt rem = ax;
    rem.set_sign(x.get_sign());
    return divmod10{BigInt(0L), rem};
  }

  // Precompute 0*ay .. 9*ay for exact, overflow-free arbitrary-precision division
  std::array<BigInt, 10> mults;
  mults[0] = BigInt(0L);
  for (int k = 1; k < 10; ++k) {
    mults[k] = vadd(mults[k - 1], ay);
  }

  BigInt rem(0L);
  std::vector<uint8_t> qdigits;
  qdigits.reserve(static_cast<size_t>(ax.size()));

  for (int i = 0; i < ax.size(); ++i) {
    const uint8_t digit = static_cast<uint8_t>(ax[i]);
    if (is_zero_mag(rem)) {
      rem = BigInt(static_cast<long>(digit));
    } else {
      std::vector<uint8_t> rdigs = rem.getNumerus();
      rdigs.push_back(digit);
      rem = BigInt(rdigs, POS);
    }

    int lo = 0;
    int hi = 9;
    int q = 0;
    while (lo <= hi) {
      const int mid = (lo + hi) / 2;
      if (compare_abs(mults[mid], rem) <= 0) {
        q = mid;
        lo = mid + 1;
      } else {
        hi = mid - 1;
      }
    }

    if (q > 0) {
      rem = vsub(rem, mults[q]);
    }
    if (!qdigits.empty() || q != 0) {
      qdigits.push_back(static_cast<uint8_t>(q));
    }
  }

  if (qdigits.empty()) {
    qdigits.push_back(0);
  }

  BigInt quot(qdigits, (x.get_sign() == y.get_sign()) ? POS : NEG);
  if (is_zero_mag(quot)) {
    quot.set_sign(POS);
  }
  if (is_zero_mag(rem)) {
    rem.set_sign(POS);
  } else {
    rem.set_sign(x.get_sign());
  }

  return divmod10{quot, rem};
}

BigInt BigInt::operator/(const long n) const {
  return this->div(BigInt(n)).quotient;
}

divmod10 BigInt::div(const BigInt &num) const {
  return internal::BigIntHelper::burnikel_ziegler(*this, num);
}

BigInt BigInt::operator-(const BigInt &num) const {
  if (this->sign == UNDEFINED || num.sign == UNDEFINED) {
    return BigInt("NaN");
  }
  if (this->sign == _NULL || num.sign == _NULL) {
    return BigInt();
  }

  BigInt neg_num = num;
  if (!is_zero_mag(neg_num)) {
    neg_num.set_sign(num.sign == POS ? NEG : POS);
  } else {
    neg_num.set_sign(POS);
  }
  return *this + neg_num;
}

BigInt BigInt::shift_n(int m, bool add_to_front) const {
  if (is_invalid_sign(sign) || m <= 0) {
    return *this;
  }
  BigInt z = *this;
  if (add_to_front) {
    z.numerus.insert(z.numerus.begin(), static_cast<size_t>(m), 0);
  } else {
    z.numerus.insert(z.numerus.end(), static_cast<size_t>(m), 0);
  }
  return z;
}

BigInt BigInt::operator+(const BigInt &num) const {
  if (this->sign == UNDEFINED || num.sign == UNDEFINED) {
    return BigInt("NaN");
  }
  if (this->sign == _NULL || num.sign == _NULL) {
    return BigInt();
  }

  const bool x_zero = is_zero_mag(*this);
  const bool y_zero = is_zero_mag(num);
  if (x_zero && y_zero) {
    return BigInt(0L);
  }
  if (x_zero) {
    return num.trim_zeros();
  }
  if (y_zero) {
    return this->trim_zeros();
  }

  if (this->sign == num.sign) {
    BigInt z = internal::BigIntHelper::vadd(*this, num);
    z.set_sign(this->sign);
    return z;
  }

  const int cmp = compare_abs(*this, num);
  if (cmp == 0) {
    return BigInt(0L);
  }
  if (cmp > 0) {
    BigInt z = internal::BigIntHelper::vsub(*this, num);
    z.set_sign(this->sign);
    return z;
  }
  BigInt z = internal::BigIntHelper::vsub(num, *this);
  z.set_sign(num.sign);
  return z;
}

bool BigInt::operator==(const BigInt &y) const {
  if (is_invalid_sign(this->sign) || is_invalid_sign(y.sign)) {
    return this->sign == y.sign;
  }
  return compare_valid(*this, y) == 0;
}

bool BigInt::operator<(const BigInt &y) const {
  if (is_invalid_sign(this->sign) || is_invalid_sign(y.sign)) {
    return false;
  }
  return compare_valid(*this, y) < 0;
}

bool BigInt::operator<=(const BigInt &y) const {
  if (is_invalid_sign(this->sign) || is_invalid_sign(y.sign)) {
    return false;
  }
  return compare_valid(*this, y) <= 0;
}

bool BigInt::operator>(const BigInt &y) const {
  if (is_invalid_sign(this->sign) || is_invalid_sign(y.sign)) {
    return false;
  }
  return compare_valid(*this, y) > 0;
}

bool BigInt::operator>=(const BigInt &y) const {
  if (is_invalid_sign(this->sign) || is_invalid_sign(y.sign)) {
    return false;
  }
  return compare_valid(*this, y) >= 0;
}
