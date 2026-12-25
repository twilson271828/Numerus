/**
 * @file maths.h
 * @brief Standalone single-prime Number Theoretic Transform (NTT) utilities.
 *
 * Implements modular arithmetic and an OpenMP-parallelized radix-2 iterative
 * Cooley-Tukey NTT over the prime field @f$\mathbb{F}_{998244353}@f$
 * (@f$998244353 = 119 \cdot 2^{23} + 1@f$, primitive root @f$G = 3@f$),
 * supporting transform lengths up to @f$2^{23}@f$.
 */

#pragma once

#include <algorithm>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <omp.h>
#include <string>
#include <vector>

// --- Configuration ---

/// @brief NTT prime modulus @f$998244353 = 119 \cdot 2^{23} + 1@f$.
const uint64_t MOD = 998244353;

/// @brief Primitive root modulo `MOD` (@f$3@f$).
const uint64_t G = 3;

// --- Modular Arithmetic Helpers ---

/**
 * @brief Computes @f$(a + b) \bmod \text{MOD}@f$ assuming @f$a, b \in [0, \text{MOD})@f$.
 * @param a First residue in `[0, MOD)`.
 * @param b Second residue in `[0, MOD)`.
 * @return Reduced sum in `[0, MOD)`.
 */
inline uint64_t add(uint64_t a, uint64_t b) {
  return (a + b >= MOD) ? (a + b - MOD) : (a + b);
}

/**
 * @brief Computes @f$(a - b) \bmod \text{MOD}@f$ assuming @f$a, b \in [0, \text{MOD})@f$.
 * @param a Minuend residue in `[0, MOD)`.
 * @param b Subtrahend residue in `[0, MOD)`.
 * @return Reduced difference in `[0, MOD)`.
 */
inline uint64_t sub(uint64_t a, uint64_t b) {
  return (a >= b) ? (a - b) : (a - b + MOD);
}

/**
 * @brief Computes @f$(a \cdot b) \bmod \text{MOD}@f$ using 64-bit arithmetic.
 * @param a First residue in `[0, MOD)`.
 * @param b Second residue in `[0, MOD)`.
 * @return Reduced product in `[0, MOD)`.
 */
inline uint64_t mul(uint64_t a, uint64_t b) { return (a * b) % MOD; }

/**
 * @brief Modular exponentiation @f$\text{base}^{\text{exp}} \bmod \text{MOD}@f$ via binary squaring.
 *
 * @details Runs in @f$O(\log(\text{exp}))@f$ modular multiplications.
 *
 * @param base Base integer.
 * @param exp Non-negative exponent.
 * @return @f$\text{base}^{\text{exp}} \bmod \text{MOD}@f$.
 */
uint64_t power(uint64_t base, uint64_t exp);

/**
 * @brief Computes the multiplicative inverse @f$n^{-1} \bmod \text{MOD}@f$.
 *
 * @details Uses Fermat's Little Theorem (@f$n^{\text{MOD} - 2} \bmod \text{MOD}@f$)
 * via `power()` in @f$O(\log(\text{MOD}))@f$ time. Requires @f$n \not\equiv 0 \pmod{\text{MOD}}@f$.
 *
 * @param n Non-zero residue modulo `MOD`.
 * @return Multiplicative inverse in `[1, MOD)`.
 */
uint64_t modInverse(uint64_t n);

/**
 * @brief Precomputes the @f$n@f$-th roots of unity @f$[1, \omega, \omega^2, \dots, \omega^{n-1}]@f$ mod `MOD`.
 *
 * @details Computes the principal @f$n@f$-th root @f$\omega = G^{(\text{MOD}-1)/n} \bmod \text{MOD}@f$
 * and fills the table sequentially in @f$O(n)@f$ time. `n` must be a power of
 * two not exceeding @f$2^{23}@f$.
 *
 * @param n Power-of-two transform length (@f$1 \le n \le 2^{23}@f$).
 * @return Vector of length `n` holding powers of @f$\omega@f$ modulo `MOD`.
 */
std::vector<uint64_t> precompute_roots(int n);

/**
 * @brief Performs an in-place bit-reversal permutation on a power-of-two array.
 *
 * @details Swaps `a[i]` with `a[bit_reverse(i)]` for `i < bit_reverse(i)` in
 * @f$O(n \log n)@f$ time using an OpenMP static parallel loop.
 *
 * @param a Vector whose length is a power of two (modified in-place).
 */
void bit_reverse_permute(std::vector<uint64_t> &a);

/**
 * @brief Reserved declaration for OpenMP-specific NTT entrypoint.
 *
 * @param a Coefficient/evaluation vector of power-of-two length (modified in-place).
 * @param invert If `true`, performs the inverse NTT and scales by @f$n^{-1}@f$.
 * @param all_roots Precomputed @f$n@f$-th roots of unity from `precompute_roots(n)`.
 */
void ntt_openmp(std::vector<uint64_t> &a, bool invert,
                const std::vector<uint64_t> &all_roots);

/**
 * @brief Performs an in-place iterative radix-2 Cooley-Tukey NTT over @f$\mathbb{F}_{\text{MOD}}@f$.
 *
 * @details Applies `bit_reverse_permute(a)` followed by @f$\log_2 n@f$ butterfly
 * stages (`len = 2, 4, ..., n`). Uses an adaptive OpenMP strategy: parallelizes
 * across outer blocks when `num_blocks >= omp_get_max_threads()`, and across
 * inner butterfly offsets otherwise. When `invert` is `true`, uses conjugate
 * root indices `n - root_idx` and normalizes every element by `modInverse(n)`.
 * Total complexity is @f$O(n \log n)@f$.
 *
 * @param a Polynomial coefficients (forward) or evaluations (inverse), modified in-place.
 * @param invert `false` for forward NTT, `true` for inverse NTT.
 * @param all_roots Precomputed roots table of size `a.size()` from `precompute_roots()`.
 */
void ntt(std::vector<uint64_t> &a, bool invert,
         const std::vector<uint64_t> &all_roots);

/**
 * @brief Multiplies two unsigned base-10 integer strings using a single-prime NTT.
 *
 * @details Pads inputs to a power-of-two length @f$n \ge |s_1| + |s_2|@f$,
 * transforms both digit polynomials via `ntt()`, multiplies pointwise, applies
 * the inverse NTT, propagates base-10 carries sequentially, trims leading zeros,
 * and formats the result as a decimal string.
 *
 * @note Subject to the single-prime `MOD = 998244353` limits (@f$n \le 2^{23}@f$
 * and digit-product sums @f$< \text{MOD}@f$). For arbitrary-size signed
 * multiplication without single-prime wraparound, prefer `BigInt::operator*`.
 *
 * @param num1 First unsigned decimal digit string.
 * @param num2 Second unsigned decimal digit string.
 * @return Product as an unsigned decimal digit string.
 */
std::string multiply_large_numbers(const std::string &num1,
                                   const std::string &num2);
