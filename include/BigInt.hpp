#pragma once

#include <bitset>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <string>
#include <typeinfo>
#include <vector>

using cd = std::complex<double>;
inline const double PI = std::acos(-1.0);

enum SIGN { POS, NEG, UNDEFINED, _NULL };

struct split;
struct divmod10;

namespace internal {
struct BigIntHelper;
}

class BigInt {

private:
  // Little-endian base-2^64 magnitude: limbs[0] is least significant word.
  // Canonical invariants (enforced by normalize()):
  //   - UNDEFINED / _NULL always have empty limbs.
  //   - No trailing zero limbs (limbs.back() != 0 whenever non-empty).
  //   - Zero is represented as empty limbs with sign == POS.
  std::vector<uint64_t> limbs;

  SIGN sign;

  void normalize();

public:
  BigInt();
  BigInt trim_zeros() const;
  /// @brief
  /// @param c
  BigInt(const std::string &c);

  BigInt(const BigInt &num) = default;
  BigInt(BigInt &&num) noexcept = default;

  BigInt(const long &num);

  BigInt(const std::vector<int> &v, SIGN s = POS);
  BigInt(const std::vector<BigInt> &v, SIGN s = POS);
  void setNumerus(const std::vector<uint8_t> &source);
  BigInt(const std::vector<uint8_t> &num, SIGN s = POS);
  static BigInt sqrt_bigint(const BigInt &n);
  BigInt lshift(const int n) const;
  BigInt shift_n(const int n, bool add_to_front = false) const;
  divmod10 divmod(const long n) const;
  BigInt slice(int i, int j) const;
  int operator[](const int i) const;
  int size() const;
  size_t limb_count() const;
  size_t bit_length() const;
  const std::vector<uint64_t> &getLimbs() const;
  void print() const;
  std::string to_string() const;
  BigInt abs() const;
  SIGN get_sign() const;
  void set_sign(SIGN x);
  std::unique_ptr<std::vector<uint8_t>> numerus_ptr() const;
  std::vector<uint8_t> getNumerus() const;
  bool is_digit(char c) const;
  long to_long() const;
  std::vector<int> to_list() const;

  /// @brief
  void insert(const uint8_t &val, const int &ix);

  BigInt &operator+=(const BigInt &num);
  BigInt &operator-=(const BigInt &num);
  BigInt &operator*=(const BigInt &num);
  BigInt &operator/=(const BigInt &num);
  BigInt &operator%=(const BigInt &num);

  BigInt operator*(const BigInt &num) const;
  BigInt operator/(const long n) const;

  divmod10 div(const BigInt &num) const;

  BigInt operator+(const BigInt &num) const;

  BigInt operator-(const BigInt &num) const;

  bool operator<(const BigInt &num) const;

  bool operator<=(const BigInt &num) const;

  bool operator>=(const BigInt &num) const;

  bool operator>(const BigInt &num) const;

  bool operator!=(const BigInt &num) const;

  BigInt &operator=(const BigInt &other) = default;
  BigInt &operator=(BigInt &&other) noexcept = default;

  bool operator==(const BigInt &num) const;

  BigInt &operator++();
  BigInt operator++(int);

  BigInt &operator--();
  BigInt operator--(int);

  split split_it(int m) const;

  friend std::ostream &operator<<(std::ostream &out, const BigInt &num);
  friend struct internal::BigIntHelper;
};

BigInt operator/(const BigInt &a, const BigInt &b);
BigInt operator%(const BigInt &a, const BigInt &b);

struct split {
  BigInt xleft;
  BigInt xright;
  size_t m;
};

struct divmod10 {
  BigInt quotient;
  BigInt remainder;
};

inline std::ostream &operator<<(std::ostream &os, const divmod10 &d) {
  os << "(" << d.quotient << "," << d.remainder << ")";

  return os;
}

namespace internal {
struct BigIntHelper {
  static divmod10 burnikel_ziegler(const BigInt &x, const BigInt &y);
  static std::vector<BigInt> split_number(const BigInt &x, const int m);
  static BigInt vsub(const BigInt &x, const BigInt &y);
  static BigInt vadd(const BigInt &x, const BigInt &y);
  static BigInt vmult(const BigInt &x, const BigInt &y);
  static BigInt karatsuba(const BigInt &x, const BigInt &y);
  static BigInt Schonhage_Strassen(const std::string &x, const std::string &y);
};
} // namespace internal
