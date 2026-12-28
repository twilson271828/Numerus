/**
 * @file BigInt.hpp
 * @brief Arbitrary-precision signed integer library backed by base-2^64 limbs.
 *
 * Provides the BigInt arbitrary-precision integer type, supporting fast
 * multi-limb arithmetic (schoolbook, Karatsuba, and 2-prime Shoup NTT
 * multiplication; single-limb, Knuth Algorithm D, and recursive
 * Burnikel-Ziegler division; precision-doubling integer square root; and
 * divide-and-conquer decimal conversion) alongside legacy decimal helper APIs.
 */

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

/// @brief Complex double alias used by FFT utilities.
using cd = std::complex<double>;

/// @brief Mathematical constant pi.
inline const double PI = std::acos(-1.0);

/**
 * @brief Sign and sentinel state for a BigInt value.
 */
enum SIGN {
  POS,       ///< Non-negative integer (including canonical zero).
  NEG,       ///< Strictly negative integer (never used for zero after normalization).
  UNDEFINED, ///< Invalid / Not-a-Number (`NaN`) result (e.g., parse failure or division by zero).
  _NULL      ///< Default-constructed uninitialized sentinel state (`_NULL`).
};

struct split;
struct divmod10;

namespace internal {
struct BigIntHelper;
}

/**
 * @brief Arbitrary-precision signed integer using little-endian base-2^64 limbs.
 *
 * @details
 * Internally, the magnitude is stored as a `std::vector<uint64_t>` in
 * little-endian word order (`limbs[0]` is the least significant 64-bit word).
 * All mutating operations and constructors maintain three canonical invariants
 * via `normalize()`:
 *   1. `UNDEFINED` and `_NULL` instances always have empty `limbs`.
 *   2. No trailing zero limbs exist (`limbs.back() != 0` whenever non-empty).
 *   3. Zero is uniquely represented by empty `limbs` and `sign == POS` (no `-0`).
 *
 * Core algorithmic tiers (for @f$N@f$-limb operands):
 *   - **Addition / Subtraction**: Single-pass @f$O(N)@f$ carry/borrow propagation
 *     using 128-bit (`unsigned __int128`) intermediates.
 *   - **Multiplication**: Three-tier automatic dispatch:
 *       - Schoolbook (`mul_schoolbook`, @f$O(N \cdot M)@f$) for @f$\le 48@f$ limbs
 *         (~925 decimal digits).
 *       - Span-based Karatsuba (`mul_karatsuba`, @f$O(N^{1.585})@f$) with
 *         unbalanced chunking up to @f$1600@f$ limbs (~30,800 decimal digits).
 *       - 2-prime 16-bit DIF/DIT Shoup NTT with Garner CRT (`mul_ntt`,
 *         @f$O(N \log N)@f$, OpenMP-parallelized for @f$n \ge 16384@f$, with a
 *         single-forward-NTT squaring fast path) above @f$1600@f$ limbs.
 *   - **Division**: Three-tier automatic dispatch:
 *       - Single-limb @f$O(N)@f$ division (`div_u64`) for 64-bit divisors.
 *       - Knuth's Algorithm D (TAOCP Vol. 2, 4.3.1, @f$O(N \cdot M)@f$) in base
 *         @f$2^{64}@f$ using hardware `std::countl_zero` normalization.
 *       - Recursive Burnikel-Ziegler division (`divmod_burnikel_ziegler`) when
 *         the divisor has @f$\ge 80@f$ limbs (~1,540 digits) and the quotient
 *         has @f$\ge 40@f$ limbs, reducing division to multiplications.
 *   - **Square Root**: Mark Dickinson's precision-doubling `isqrt` algorithm
 *     seeded from an exact 64-bit `std::sqrt` base case.
 *   - **Decimal Conversion**: Balanced divide-and-conquer parsing and
 *     formatting using a thread-local cache of @f$10^{19 \cdot 2^k}@f$ powers.
 */
class BigInt {

private:
  /// Little-endian base-2^64 magnitude (`limbs[0]` is least significant word).
  std::vector<uint64_t> limbs;

  /// Current sign or sentinel state (`POS`, `NEG`, `UNDEFINED`, or `_NULL`).
  SIGN sign;

  /**
   * @brief Enforces the canonical representation invariants on `limbs` and `sign`.
   *
   * Clears `limbs` for invalid states (`UNDEFINED`, `_NULL`), pops trailing zero
   * limbs, and canonicalizes zero to `POS`. Runs in @f$O(k)@f$ where @f$k@f$ is
   * the number of trailing zero limbs removed.
   */
  void normalize();

public:
  /**
   * @brief Default-constructs a BigInt in the `_NULL` sentinel state with empty limbs.
   */
  BigInt();

  /**
   * @brief Returns a canonically normalized copy of this BigInt.
   *
   * @details Because base-@f$2^{64}@f$ limbs are always kept normalized, this
   * copies `*this` and ensures canonical invariants via `normalize()`.
   * @return Normalized copy of `*this`.
   */
  BigInt trim_zeros() const;

  /**
   * @brief Parses a base-10 ASCII string into a BigInt.
   *
   * @details Accepts an optional leading `'+'` or `'-'` followed by one or more
   * ASCII decimal digits. Leading zeros and `"-0"` are normalized canonically.
   * Small strings (@f$\le 608@f$ digits) are parsed iteratively in 19-digit
   * (@f$10^{19} < 2^{64}@f$) chunks via `mul_u64_add_inplace`; larger strings
   * use balanced divide-and-conquer splitting aligned to cached
   * @f$10^{19 \cdot 2^k}@f$ powers and `mul_limbs` (@f$O(N \log^2 N)@f$ with NTT).
   * Invalid strings (empty, `"NaN"`, or containing non-digits) yield `UNDEFINED`.
   *
   * @param c Decimal string representation (e.g., `"-12345678901234567890"`).
   */
  BigInt(const std::string &c);

  /**
   * @brief Copy constructor (defaulted, copies limb vector and sign).
   * @param num Source BigInt to copy.
   */
  BigInt(const BigInt &num) = default;

  /**
   * @brief Move constructor (defaulted `noexcept`, transfers limb storage in @f$O(1)@f$).
   * @param num Source BigInt to move from.
   */
  BigInt(BigInt &&num) noexcept = default;

  /**
   * @brief Constructs a BigInt from a signed `long` in @f$O(1)@f$ time.
   *
   * @details Stores the unsigned magnitude directly into a single 64-bit limb
   * (zero allocations for `0`). Safely handles `LONG_MIN` without signed
   * integer overflow by computing `-(num + 1L) + 1UL` in `unsigned long`.
   *
   * @param num Signed 64-bit integer value.
   */
  BigInt(const long &num);

  /**
   * @brief Legacy constructor from a big-endian vector of decimal digits (`int`).
   *
   * @details Converts each element to a base-10 digit and parses the resulting
   * decimal sequence into little-endian base-@f$2^{64}@f$ limbs using
   * divide-and-conquer conversion.
   *
   * @param v Big-endian decimal digit vector (each entry in `[0, 9]`).
   * @param s Sign to assign (defaults to `POS`; normalized to `POS` if zero).
   */
  BigInt(const std::vector<int> &v, SIGN s = POS);

  /**
   * @brief Legacy constructor concatenating the decimal digits of multiple BigInts.
   *
   * @details Extracts big-endian decimal digits from each element in `v` via
   * `getNumerus()`, concatenates them in order, and parses the combined decimal
   * digit stream into base-@f$2^{64}@f$ limbs.
   *
   * @param v Sequence of BigInt chunks whose decimal digits are concatenated.
   * @param s Sign to assign (defaults to `POS`; normalized to `POS` if zero).
   */
  BigInt(const std::vector<BigInt> &v, SIGN s = POS);

  /**
   * @brief Legacy setter that replaces the magnitude from big-endian decimal digits.
   *
   * @details Parses `source` into base-@f$2^{64}@f$ `limbs` while intentionally
   * leaving `sign` unmodified so legacy callers can invoke `setNumerus(...)`
   * followed by `set_sign(POS)`.
   *
   * @param source Big-endian vector of decimal digits (`0`–`9`).
   */
  void setNumerus(const std::vector<uint8_t> &source);

  /**
   * @brief Legacy constructor from a big-endian vector of decimal digits (`uint8_t`).
   *
   * @details Parses `num` into base-@f$2^{64}@f$ limbs and normalizes the result.
   *
   * @param num Big-endian decimal digit vector (`0`–`9`).
   * @param s Sign to assign (defaults to `POS`; normalized to `POS` if zero).
   */
  BigInt(const std::vector<uint8_t> &num, SIGN s = POS);

  /**
   * @brief Computes the exact integer square root @f$\lfloor \sqrt{n} \rfloor@f$.
   *
   * @details Uses two paths:
   *   - **Single-limb (`<= 64` bits)**: Hardware `std::sqrt(double)` corrected
   *     with `__uint128_t` squaring adjustments (exact for all `uint64_t` up to
   *     `UINT64_MAX`, including values above `double`'s 53-bit significand).
   *   - **Multi-limb**: Mark Dickinson's precision-doubling `isqrt` algorithm.
   *     Builds a halving precision schedule from @f$c = \lfloor(\text{bits}-1)/2\rfloor@f$
   *     down to @f$d \le 31@f$, solves the top @f$\le 64@f$ bits in `uint64_t`,
   *     and iteratively doubles precision via
   *     @f$a \leftarrow (a \ll (e - 1)) + \lfloor (n \gg (2c - d - d_{\text{prev}} + 1)) / a \rfloor@f$.
   *     Total work is @f$\approx \frac{4}{3}@f$ of a single half-size division
   *     (accelerated by Burnikel-Ziegler). After the final step, @f$a@f$ is
   *     guaranteed to lie in @f$\{\lfloor\sqrt{n}\rfloor, \lfloor\sqrt{n}\rfloor+1\}@f$,
   *     so at most one final decrement is performed after checking @f$a^2 > n@f$.
   *
   * @param n Non-negative BigInt radicand.
   * @return @f$\lfloor \sqrt{n} \rfloor@f$, or `UNDEFINED` (`NaN`) if `n < 0` or invalid.
   */
  static BigInt sqrt_bigint(const BigInt &n);

  /**
   * @brief Legacy decimal left shift: multiplies `*this` by @f$10^n@f$.
   *
   * @details Computes @f$10^n@f$ in base @f$2^{64}@f$ via binary exponentiation
   * over cached @f$10^{19 \cdot 2^k}@f$ powers and multiplies via `mul_limbs`.
   * Returns `*this` unchanged when `n <= 0`, zero, or invalid.
   *
   * @param n Number of base-10 places to shift left.
   * @return `*this` @f$\times 10^n@f$.
   */
  BigInt lshift(const int n) const;

  /**
   * @brief Legacy decimal digit padding/shift helper.
   *
   * @details When `add_to_front` is `false`, appends `n` trailing decimal zeros
   * by delegating to `lshift(n)` (multiplying by @f$10^n@f$). When `add_to_front`
   * is `true`, prepending leading decimal zeros does not change the canonical
   * numeric value, so `*this` is returned unchanged.
   *
   * @param n Number of decimal zero positions.
   * @param add_to_front If `true`, conceptual leading-zero pad (no-op); if `false`, multiply by @f$10^n@f$.
   * @return Shifted BigInt.
   */
  BigInt shift_n(const int n, bool add_to_front = false) const;

  /**
   * @brief Legacy base-@f$10^n@f$ split returning @f$(\lfloor x / 10^n \rfloor, x \bmod 10^n)@f$.
   *
   * @details Computes @f$10^n@f$ in base @f$2^{64}@f$ using `pow10_limbs(n)` and
   * divides `limbs` via `divmod_limbs`, preserving the sign on non-zero outputs.
   * Returns `{NaN, NaN}` if `*this` is invalid or `n < 0`.
   *
   * @note This is a decimal digit split by @f$10^n@f$, not division by `n`. For
   * integer division by a `long`, use `operator/(long)` or `div(BigInt)`.
   *
   * @param n Power-of-10 split position.
   * @return `divmod10` holding the high (`quotient`) and low (`remainder`) parts.
   */
  divmod10 divmod(const long n) const;

  /**
   * @brief Legacy decimal digit slice over big-endian indices `[i, j]` (inclusive).
   *
   * @details Converts `*this` to its big-endian decimal digit vector via
   * `getNumerus()`, clamps negative `i` to `0`, and constructs a new BigInt
   * from digits `[i, j]` with the same sign. Returns `NaN` if invalid, `j < 0`,
   * `i > j`, or `j >= size()`.
   *
   * @param i Inclusive start decimal index (clamped to `0` if negative).
   * @param j Inclusive end decimal index.
   * @return Sliced BigInt, or `NaN` on out-of-range indices.
   */
  BigInt slice(int i, int j) const;

  /**
   * @brief Legacy big-endian decimal digit accessor.
   *
   * @details Converts to decimal digits via `getNumerus()` and returns the digit
   * at index `i` (where `0` is the most significant decimal digit).
   *
   * @param i Zero-based big-endian decimal digit index.
   * @return Decimal digit in `[0, 9]`.
   */
  int operator[](const int i) const;

  /**
   * @brief Returns the number of base-10 digits in the canonical representation.
   *
   * @details Returns `0` for `UNDEFINED`/`_NULL`, `1` for zero, and otherwise
   * the length of the decimal string produced by divide-and-conquer formatting.
   * For @f$O(1)@f$ internal sizing, prefer `limb_count()` or `bit_length()`.
   *
   * @return Number of decimal digits.
   */
  int size() const;

  /**
   * @brief Returns the number of 64-bit limbs currently stored in @f$O(1)@f$ time.
   * @return `0` for zero/invalid values; otherwise the count of base-@f$2^{64}@f$ words.
   */
  size_t limb_count() const;

  /**
   * @brief Returns the exact bit length @f$\lfloor \log_2(|x|) \rfloor + 1@f$ in @f$O(1)@f$ time.
   *
   * @details Computed directly from the most significant non-zero limb using
   * C++20 `std::countl_zero(limbs.back())`.
   *
   * @return `0` for zero/invalid values; otherwise the minimum number of bits needed to represent `|x|`.
   */
  size_t bit_length() const;

  /**
   * @brief Read-only zero-copy access to the internal little-endian base-@f$2^{64}@f$ limb vector.
   * @return Const reference to `limbs` (`limbs[0]` is least significant).
   */
  const std::vector<uint64_t> &getLimbs() const;

  /**
   * @brief Writes `*this` followed by a newline to `std::cout` using `operator<<`.
   */
  void print() const;

  /**
   * @brief Converts `*this` to a signed base-10 ASCII string.
   *
   * @details Returns `"NaN"` for `UNDEFINED`, `"_NULL"` for `_NULL`, and `"0"`
   * for zero. For non-zero values:
   *   - Small magnitudes (@f$\le 48@f$ limbs, ~925 digits) repeatedly divide by
   *     @f$10^{19}@f$ via `div_u64` and format 19-digit chunks.
   *   - Large magnitudes use balanced divide-and-conquer splitting against
   *     cached @f$10^{19 \cdot 2^k}@f$ powers via `divmod_limbs` (accelerated by
   *     Burnikel-Ziegler division), zero-padding the low half to @f$19 \cdot 2^k@f$ digits.
   *
   * @return Base-10 string representation (with leading `'-'` if negative).
   */
  std::string to_string() const;

  /**
   * @brief Returns the absolute value @f$|x|@f$ in @f$O(N)@f$ time.
   *
   * @details Copies `*this` and flips `NEG` to `POS`; sentinel states (`UNDEFINED`,
   * `_NULL`) are preserved unchanged.
   *
   * @return Non-negative BigInt with the same magnitude.
   */
  BigInt abs() const;

  /**
   * @brief Returns the current `SIGN` state (`POS`, `NEG`, `UNDEFINED`, or `_NULL`).
   * @return Current sign state.
   */
  SIGN get_sign() const;

  /**
   * @brief Sets the `SIGN` state and re-enforces canonical invariants.
   *
   * @details Clears `limbs` if `x` is `UNDEFINED` or `_NULL`, and forces `sign`
   * back to `POS` if `limbs` is empty (preventing `-0`).
   *
   * @param x New sign state to assign.
   */
  void set_sign(SIGN x);

  /**
   * @brief Legacy helper returning a heap-allocated copy of the big-endian decimal digits.
   * @return `std::unique_ptr` owning the vector produced by `getNumerus()`.
   */
  std::unique_ptr<std::vector<uint8_t>> numerus_ptr() const;

  /**
   * @brief Legacy helper returning the magnitude as big-endian base-10 digits (`0`–`9`).
   *
   * @details Returns `{}` for `UNDEFINED`/`_NULL`, `{0}` for zero, and otherwise
   * converts `limbs` to decimal via `limbs_to_decimal` and maps each character
   * to `uint8_t`.
   *
   * @return Big-endian decimal digit vector.
   */
  std::vector<uint8_t> getNumerus() const;

  /**
   * @brief Checks whether a character is an ASCII decimal digit (`'0'`–`'9'`).
   * @param c Character to test.
   * @return `true` if `'0' <= c && c <= '9'`, `false` otherwise.
   */
  bool is_digit(char c) const;

  /**
   * @brief Extracts the value as a signed `long` in @f$O(1)@f$ time.
   *
   * @details Reads `limbs[0]` directly and applies `sign`, safely returning
   * `LONG_MIN` without signed-overflow UB when `sign == NEG` and
   * `limbs[0] == static_cast<unsigned long>(LONG_MAX) + 1`. Returns `0` for
   * zero or invalid states. Values exceeding `long` range truncate to the low 64 bits.
   *
   * @return Signed `long` value.
   */
  long to_long() const;

  /**
   * @brief Legacy helper returning the big-endian decimal digits as `std::vector<int>`.
   * @return Vector of `int` decimal digits (`0`–`9`).
   */
  std::vector<int> to_list() const;

  /**
   * @brief Legacy helper that inserts a single decimal digit at big-endian index `ix`.
   *
   * @details Converts to decimal digits via `getNumerus()`, inserts `val` at
   * `ix`, and writes back via `setNumerus()`.
   *
   * @param val Decimal digit (`0`–`9`) to insert.
   * @param ix Zero-based big-endian insertion index.
   */
  void insert(const uint8_t &val, const int &ix);

  /**
   * @brief In-place signed addition (`*this += num`) in @f$O(N)@f$ time.
   *
   * @details Propagates `UNDEFINED` and `_NULL` sentinels. For same-sign
   * operands, adds limbs in-place with 128-bit carry (`add_assign_limbs`); for
   * opposite-sign operands, compares magnitudes via `compare_limbs` and
   * subtracts the smaller from the larger (`sub_assign_limbs` / `sub_limbs`),
   * updating `sign` and normalizing. Safe under self-aliasing (`a += a`).
   *
   * @param num Addend.
   * @return Reference to `*this`.
   */
  BigInt &operator+=(const BigInt &num);

  /**
   * @brief In-place signed subtraction (`*this -= num`) in @f$O(N)@f$ time.
   *
   * @details Propagates `UNDEFINED` and `_NULL` sentinels. Logically negates
   * `num`'s sign without copying `num`, then dispatches to in-place
   * `add_assign_limbs` or `sub_assign_limbs`/`sub_limbs` based on sign and
   * magnitude comparison. Safe under self-aliasing (`a -= a` yields canonical `0`).
   *
   * @param num Subtrahend.
   * @return Reference to `*this`.
   */
  BigInt &operator-=(const BigInt &num);

  /**
   * @brief In-place signed multiplication (`*this *= num`).
   *
   * @details Multiplies magnitudes via `mul_limbs` (automatic schoolbook /
   * Karatsuba / 2-prime Shoup NTT dispatch) and sets `sign` to `POS` iff signs
   * match (or product is zero). Propagates invalid states to `UNDEFINED`.
   *
   * @param num Multiplier.
   * @return Reference to `*this`.
   */
  BigInt &operator*=(const BigInt &num);

  /**
   * @brief In-place truncated-toward-zero integer division (`*this /= num`).
   *
   * @details Delegates to `div(num).quotient` (single-limb / Knuth D /
   * Burnikel-Ziegler). Yields `UNDEFINED` on division by zero or invalid operands.
   *
   * @param num Divisor.
   * @return Reference to `*this`.
   */
  BigInt &operator/=(const BigInt &num);

  /**
   * @brief In-place truncated-toward-zero remainder (`*this %= num`).
   *
   * @details Delegates to `div(num).remainder` (remainder sign matches `*this`
   * when non-zero). Yields `UNDEFINED` on division by zero or invalid operands.
   *
   * @param num Divisor.
   * @return Reference to `*this`.
   */
  BigInt &operator%=(const BigInt &num);

  /**
   * @brief Signed multiplication (`*this * num`).
   *
   * @details Automatically selects the optimal limb-level algorithm based on
   * operand sizes:
   *   - Schoolbook (`mul_schoolbook`, `u128` accumulation) for @f$\le 48@f$ limbs.
   *   - Span-based Karatsuba (`mul_karatsuba`, with chunking when one operand is
   *     @f$> 2\times@f$ longer) up to @f$1600@f$ limbs.
   *   - 2-prime base-@f$2^{16}@f$ DIF/DIT Shoup NTT (`mul_ntt`) with Garner CRT
   *     (`P1 = 998244353`, `P2 = 469762049`, OpenMP for @f$n \ge 16384@f$) above
   *     @f$1600@f$ limbs, with a single-forward-NTT squaring optimization when
   *     multiplying identical spans.
   *
   * @param num Multiplier.
   * @return Product, or `NaN` if either operand is invalid.
   */
  BigInt operator*(const BigInt &num) const;

  /**
   * @brief Fast single-limb integer division by a signed `long` in @f$O(N)@f$ time.
   *
   * @details Avoids multi-limb division overhead by dividing `limbs` top-down
   * with `div_u64` using 128-bit `(rem << 64) | limb` division. Safely handles
   * `LONG_MIN` and truncates toward zero.
   *
   * @param n Non-zero signed 64-bit divisor.
   * @return Quotient, or `NaN` if `n == 0` or `*this` is invalid.
   */
  BigInt operator/(const long n) const;

  /**
   * @brief Computes truncated-toward-zero quotient and remainder simultaneously.
   *
   * @details Delegates to `internal::BigIntHelper::burnikel_ziegler(*this, num)`,
   * which dispatches among single-limb `div_u64` (@f$O(N)@f$), Knuth's
   * Algorithm D (@f$O(N \cdot M)@f$), and recursive Burnikel-Ziegler division
   * (for divisors @f$\ge 80@f$ limbs and quotients @f$\ge 40@f$ limbs). Satisfies
   * @f$a = q \cdot b + r@f$ with @f$|r| < |b|@f$ and `sign(r) == sign(a)` when
   * @f$r \ne 0@f$.
   *
   * @param num Divisor.
   * @return `divmod10{quotient, remainder}`, or `{NaN, NaN}` on division by zero or invalid operands.
   */
  divmod10 div(const BigInt &num) const;

  /**
   * @brief Signed addition (`*this + num`) in @f$O(N)@f$ time via `operator+=`.
   * @param num Addend.
   * @return Sum, or `NaN` / `_NULL` if either operand is invalid.
   */
  BigInt operator+(const BigInt &num) const;

  /**
   * @brief Signed subtraction (`*this - num`) in @f$O(N)@f$ time via `operator-=`.
   * @param num Subtrahend.
   * @return Difference, or `NaN` / `_NULL` if either operand is invalid.
   */
  BigInt operator-(const BigInt &num) const;

  /**
   * @brief Zero-copy strict less-than comparison (`*this < num`).
   *
   * @details Compares signs and limb counts in @f$O(1)@f$, falling back to a
   * top-down limb scan (`compare_limbs`, worst-case @f$O(N)@f$). Always returns
   * `false` if either operand is `UNDEFINED` or `_NULL`.
   *
   * @param num Right-hand operand.
   * @return `true` if both operands are valid and `*this < num`.
   */
  bool operator<(const BigInt &num) const;

  /**
   * @brief Zero-copy less-than-or-equal comparison (`*this <= num`).
   *
   * @details Uses `compare_valid`. Always returns `false` if either operand is
   * `UNDEFINED` or `_NULL`.
   *
   * @param num Right-hand operand.
   * @return `true` if both operands are valid and `*this <= num`.
   */
  bool operator<=(const BigInt &num) const;

  /**
   * @brief Zero-copy greater-than-or-equal comparison (`*this >= num`).
   *
   * @details Uses `compare_valid`. Always returns `false` if either operand is
   * `UNDEFINED` or `_NULL`.
   *
   * @param num Right-hand operand.
   * @return `true` if both operands are valid and `*this >= num`.
   */
  bool operator>=(const BigInt &num) const;

  /**
   * @brief Zero-copy strict greater-than comparison (`*this > num`).
   *
   * @details Uses `compare_valid`. Always returns `false` if either operand is
   * `UNDEFINED` or `_NULL`.
   *
   * @param num Right-hand operand.
   * @return `true` if both operands are valid and `*this > num`.
   */
  bool operator>(const BigInt &num) const;

  /**
   * @brief Inequality comparison (`!(*this == num)`).
   * @param num Right-hand operand.
   * @return `true` if `*this` and `num` are not equal.
   */
  bool operator!=(const BigInt &num) const;

  /**
   * @brief Copy assignment operator (defaulted).
   * @param other Source BigInt to copy.
   * @return Reference to `*this`.
   */
  BigInt &operator=(const BigInt &other) = default;

  /**
   * @brief Move assignment operator (defaulted `noexcept`, @f$O(1)@f$).
   * @param other Source BigInt to move from.
   * @return Reference to `*this`.
   */
  BigInt &operator=(BigInt &&other) noexcept = default;

  /**
   * @brief Zero-copy equality comparison (`*this == num`).
   *
   * @details If either operand is `UNDEFINED` or `_NULL`, returns `sign == num.sign`
   * (so `NaN == NaN` and `_NULL == _NULL`, matching test conventions). For valid
   * integers, compares canonical signs and limb vectors directly without copying.
   *
   * @param num Right-hand operand.
   * @return `true` if equal, `false` otherwise.
   */
  bool operator==(const BigInt &num) const;

  /**
   * @brief Prefix increment (`++(*this)`) in @f$O(1)@f$ amortized time.
   *
   * @details Directly increments `limbs[0]` via `add_u64_inplace` (or decrements
   * magnitude via `sub_u64_inplace` when negative), carrying across higher limbs
   * only on 64-bit word wraparound. No-op for `UNDEFINED` / `_NULL`.
   *
   * @return Reference to the incremented `*this`.
   */
  BigInt &operator++();

  /**
   * @brief Postfix increment (`(*this)++`).
   * @return Copy of the value prior to incrementing.
   */
  BigInt operator++(int);

  /**
   * @brief Prefix decrement (`--(*this)`) in @f$O(1)@f$ amortized time.
   *
   * @details Directly decrements `limbs[0]` via `sub_u64_inplace` (or increments
   * magnitude via `add_u64_inplace` when negative), borrowing across higher
   * limbs only on 64-bit word underflow. No-op for `UNDEFINED` / `_NULL`.
   *
   * @return Reference to the decremented `*this`.
   */
  BigInt &operator--();

  /**
   * @brief Postfix decrement (`(*this)--`).
   * @return Copy of the value prior to decrementing.
   */
  BigInt operator--(int);

  /**
   * @brief Legacy decimal digit splitter partitioning `*this` into high digits and low `m` digits.
   *
   * @details Extracts big-endian decimal digits via `getNumerus()` and splits
   * into `xleft = digits[0 .. n-m-1]` and `xright = digits[n-m .. n-1]`.
   * Returns `{NaN, NaN, m}` if invalid, `m <= 0`, or `n <= m`.
   *
   * @param m Number of least significant decimal digits placed in `xright`.
   * @return `split` structure containing `xleft`, `xright`, and `m`.
   */
  split split_it(int m) const;

  /**
   * @brief Streams the decimal representation of `num` (`"NaN"`, `"_NULL"`, or signed base-10 digits).
   *
   * @details Formats `num.limbs` via balanced divide-and-conquer decimal conversion.
   *
   * @param out Destination output stream.
   * @param num BigInt value to print.
   * @return Reference to `out`.
   */
  friend std::ostream &operator<<(std::ostream &out, const BigInt &num);

  friend struct internal::BigIntHelper;
};

/**
 * @brief Binary truncated-toward-zero integer division (`a / b`).
 *
 * @details Delegates to `a.div(b).quotient` (single-limb / Knuth D /
 * Burnikel-Ziegler). Returns `NaN` if `b == 0` or either operand is invalid.
 *
 * @param a Dividend.
 * @param b Divisor.
 * @return Quotient @f$\text{trunc}(a / b)@f$.
 */
BigInt operator/(const BigInt &a, const BigInt &b);

/**
 * @brief Binary truncated-toward-zero integer remainder (`a % b`).
 *
 * @details Delegates to `a.div(b).remainder`. Satisfies @f$a = (a/b)\cdot b + (a \bmod b)@f$
 * with the remainder's sign matching `a` when non-zero. Returns `NaN` if
 * `b == 0` or either operand is invalid.
 *
 * @param a Dividend.
 * @param b Divisor.
 * @return Remainder @f$a \bmod b@f$.
 */
BigInt operator%(const BigInt &a, const BigInt &b);

/**
 * @brief Result structure returned by `BigInt::split_it(int m)`.
 */
struct split {
  BigInt xleft;  ///< Most significant decimal digits (all digits above the low `m`).
  BigInt xright; ///< Least significant `m` decimal digits.
  size_t m;      ///< Split width in decimal digits.
};

/**
 * @brief Quotient-and-remainder pair returned by division and split operations.
 */
struct divmod10 {
  BigInt quotient;  ///< Integer quotient (or high part for `BigInt::divmod(long)`).
  BigInt remainder; ///< Integer remainder (or low part for `BigInt::divmod(long)`).
};

/**
 * @brief Formats a `divmod10` pair as `(quotient,remainder)`.
 * @param os Destination output stream.
 * @param d Quotient/remainder pair to format.
 * @return Reference to `os`.
 */
inline std::ostream &operator<<(std::ostream &os, const divmod10 &d) {
  os << "(" << d.quotient << "," << d.remainder << ")";

  return os;
}

namespace internal {

/**
 * @brief Low-level algorithmic entry points exposed for testing and explicit dispatch.
 */
struct BigIntHelper {
  /**
   * @brief Arbitrary-precision signed division returning quotient and remainder.
   *
   * @details Dispatches on divisor limb count @f$s@f$ and dividend limb count @f$r@f$:
   *   - @f$s = 1@f$: @f$O(r)@f$ single-limb division (`div_u64`).
   *   - @f$s \ge 80@f$ and @f$r - s \ge 40@f$: Recursive Burnikel-Ziegler
   *     division (`divmod_burnikel_ziegler`, Algorithms 1–3: `bz_div2n1n` and
   *     `bz_div3n2n`), bit-normalizing the divisor to @f$64n@f$ bits and
   *     computing sub-products via `mul_limbs` (Karatsuba / 2-prime Shoup NTT)
   *     with @f$\le 2@f$ overshoot add-backs.
   *   - Otherwise: Knuth's Algorithm D (`divmod_knuth`, TAOCP Vol. 2, 4.3.1) in
   *     base @f$2^{64}@f$ with `std::countl_zero` normalization and D6 add-back.
   *
   * @param x Dividend.
   * @param y Divisor.
   * @return `divmod10{quotient, remainder}`, or `{NaN, NaN}` on division by zero or invalid operands.
   */
  static divmod10 burnikel_ziegler(const BigInt &x, const BigInt &y);

  /**
   * @brief Legacy helper splitting `x` into big-endian decimal chunks of at most `m` digits.
   *
   * @details Extracts decimal digits via `getNumerus()` and partitions from
   * right to left in blocks of `m` digits, returning the chunks in big-endian
   * order. Returns an empty vector if `x` is invalid or `m <= 0`.
   *
   * @param x Source BigInt to split.
   * @param m Maximum number of decimal digits per chunk.
   * @return Vector of BigInt chunks in most-to-least-significant order.
   */
  static std::vector<BigInt> split_number(const BigInt &x, const int m);

  /**
   * @brief Unsigned magnitude difference @f$||x| - |y||@f$ on base-@f$2^{64}@f$ limbs.
   *
   * @details Compares limb magnitudes with `compare_limbs` and always subtracts
   * the smaller magnitude from the larger using `sub_limbs` (@f$O(N)@f$ with
   * 128-bit borrow propagation), preventing borrow underflow.
   *
   * @param x First operand.
   * @param y Second operand.
   * @return Non-negative BigInt equal to @f$||x| - |y||@f$.
   */
  static BigInt vsub(const BigInt &x, const BigInt &y);

  /**
   * @brief Unsigned magnitude sum @f$|x| + |y|@f$ on base-@f$2^{64}@f$ limbs.
   *
   * @details Single-pass @f$O(N)@f$ addition via `add_limbs` using `unsigned __int128`
   * carry propagation.
   *
   * @param x First operand.
   * @param y Second operand.
   * @return Non-negative BigInt equal to @f$|x| + |y|@f$.
   */
  static BigInt vadd(const BigInt &x, const BigInt &y);

  /**
   * @brief Unsigned magnitude product @f$|x| \cdot |y|@f$ using automatic tier dispatch.
   *
   * @details Delegates to `mul_limbs` (schoolbook @f$\le 48@f$ limbs, span-based
   * Karatsuba up to @f$1600@f$ limbs, 2-prime Shoup NTT above @f$1600@f$ limbs).
   *
   * @param x First operand.
   * @param y Second operand.
   * @return Non-negative BigInt equal to @f$|x| \cdot |y|@f$, or `NaN` if invalid.
   */
  static BigInt vmult(const BigInt &x, const BigInt &y);

  /**
   * @brief Explicit span-based Karatsuba multiplication (without NTT dispatch).
   *
   * @details Splits operands at `half = max(n, m) / 2` using zero-copy
   * `std::span<const uint64_t>` slices and computes the three recursive
   * sub-products @f$z_0 = a_0 b_0@f$, @f$z_2 = a_1 b_1@f$, and
   * @f$z_1 = (a_0+a_1)(b_0+b_1) - z_2 - z_0@f$ in @f$O(N^{\log_2 3})@f$ time,
   * chunking strongly unbalanced operands (@f$> 2\times@f$ ratio). Uses
   * `KARATSUBA_THRESHOLD` (`48` limbs) as the schoolbook cutoff for large
   * inputs, or `1` on tiny inputs so small unit tests still exercise recursion.
   *
   * @param x First signed factor.
   * @param y Second signed factor.
   * @return Signed product @f$x \cdot y@f$, or `NaN` if either operand is invalid.
   */
  static BigInt karatsuba(const BigInt &x, const BigInt &y);

  /**
   * @brief Multiplies two decimal strings using the direct limb-level 2-prime NTT.
   *
   * @details Parses `x` and `y` via divide-and-conquer base conversion, splits
   * base-@f$2^{64}@f$ limbs into base-@f$2^{16}@f$ chunks, and computes their
   * convolution modulo two 30-bit NTT primes (`P1 = 998244353`, `P2 = 469762049`,
   * primitive root `G = 3`) using bit-reversal-free DIF forward + DIT inverse
   * transforms with cached Shoup-precomputed twiddle factors and OpenMP
   * parallelization (for @f$n \ge 16384@f$). Recombines residues via Garner's
   * CRT (@f$P_1 P_2 \approx 4.69 \times 10^{17} < 2^{59}@f$) with exact
   * `uint64_t` carry propagation. Supports transforms up to @f$2^{23}@f$ chunks
   * (~20M decimal digits per operand) directly and falls back to Karatsuba
   * splitting above that length.
   *
   * @param x First signed decimal string.
   * @param y Second signed decimal string.
   * @return Signed product as a BigInt, or `NaN` if either string is invalid.
   */
  static BigInt Schonhage_Strassen(const std::string &x, const std::string &y);
};

} // namespace internal
