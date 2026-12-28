#include "../include/BigInt.hpp"

#include <algorithm>
#include <bit>
#include <limits>
#include <omp.h>
#include <span>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace {

using u128 = unsigned __int128;

constexpr uint64_t POW10_19 = 10000000000000000000ULL; // 10^19 < 2^64
constexpr size_t DIGITS_PER_CHUNK = 19;
constexpr size_t KARATSUBA_THRESHOLD = 48; // limbs (~925 decimal digits)
constexpr size_t BZ_THRESHOLD = 80;        // limbs (~1,540 decimal digits)
constexpr size_t NTT_THRESHOLD = 1600;     // limbs (~30,800 decimal digits)
constexpr size_t NTT_MAX_LEN = size_t(1) << 23; // 2^23 chunks (~20M decimal digits/operand)

constexpr uint32_t NTT_P1 = 998244353U;      // 119 * 2^23 + 1, primitive root 3
constexpr uint32_t NTT_P2 = 469762049U;      //   7 * 2^26 + 1, primitive root 3
constexpr uint32_t NTT_G = 3U;
constexpr uint32_t INV_P1_MOD_P2 = 208783132U; // P1^-1 mod P2

bool is_invalid_sign(SIGN s) { return s == UNDEFINED || s == _NULL; }

void trim_limbs(std::vector<uint64_t> &v) {
  while (!v.empty() && v.back() == 0) {
    v.pop_back();
  }
}

std::span<const uint64_t> trim_span(std::span<const uint64_t> s) {
  while (!s.empty() && s.back() == 0) {
    s = s.subspan(0, s.size() - 1);
  }
  return s;
}

int compare_limbs(std::span<const uint64_t> a, std::span<const uint64_t> b) {
  a = trim_span(a);
  b = trim_span(b);
  if (a.size() != b.size()) {
    return a.size() < b.size() ? -1 : 1;
  }
  for (size_t i = a.size(); i-- > 0;) {
    if (a[i] != b[i]) {
      return a[i] < b[i] ? -1 : 1;
    }
  }
  return 0;
}

std::vector<uint64_t> add_limbs(std::span<const uint64_t> a,
                                std::span<const uint64_t> b) {
  const size_t n = std::max(a.size(), b.size());
  std::vector<uint64_t> res;
  res.reserve(n + 1);

  u128 carry = 0;
  for (size_t i = 0; i < n; ++i) {
    u128 sum = carry;
    if (i < a.size()) {
      sum += a[i];
    }
    if (i < b.size()) {
      sum += b[i];
    }
    res.push_back(static_cast<uint64_t>(sum));
    carry = sum >> 64;
  }
  if (carry != 0) {
    res.push_back(static_cast<uint64_t>(carry));
  }
  trim_limbs(res);
  return res;
}

void add_assign_limbs(std::vector<uint64_t> &a, std::span<const uint64_t> b) {
  const size_t n = std::max(a.size(), b.size());
  if (a.size() < n) {
    a.resize(n, 0);
  }
  u128 carry = 0;
  for (size_t i = 0; i < n; ++i) {
    u128 sum = static_cast<u128>(a[i]) + (i < b.size() ? b[i] : 0ULL) + carry;
    a[i] = static_cast<uint64_t>(sum);
    carry = sum >> 64;
  }
  if (carry != 0) {
    a.push_back(static_cast<uint64_t>(carry));
  }
  trim_limbs(a);
}

// Assumes a >= b
std::vector<uint64_t> sub_limbs(std::span<const uint64_t> a,
                                std::span<const uint64_t> b) {
  a = trim_span(a);
  b = trim_span(b);
  std::vector<uint64_t> res(a.size(), 0);

  uint64_t borrow = 0;
  for (size_t i = 0; i < a.size(); ++i) {
    const uint64_t av = a[i];
    const uint64_t bv = (i < b.size()) ? b[i] : 0;
    const u128 subtrahend = static_cast<u128>(bv) + borrow;
    if (av < subtrahend) {
      res[i] = static_cast<uint64_t>((u128(1) << 64) + av - subtrahend);
      borrow = 1;
    } else {
      res[i] = static_cast<uint64_t>(av - subtrahend);
      borrow = 0;
    }
  }
  trim_limbs(res);
  return res;
}

// Assumes a >= b
void sub_assign_limbs(std::vector<uint64_t> &a, std::span<const uint64_t> b) {
  uint64_t borrow = 0;
  for (size_t i = 0; i < a.size(); ++i) {
    const uint64_t av = a[i];
    const uint64_t bv = (i < b.size()) ? b[i] : 0;
    const u128 subtrahend = static_cast<u128>(bv) + borrow;
    if (av < subtrahend) {
      a[i] = static_cast<uint64_t>((u128(1) << 64) + av - subtrahend);
      borrow = 1;
    } else {
      a[i] = static_cast<uint64_t>(av - subtrahend);
      borrow = 0;
    }
    if (borrow == 0 && i + 1 >= b.size()) {
      break;
    }
  }
  trim_limbs(a);
}

void add_u64_inplace(std::vector<uint64_t> &a, uint64_t v) {
  if (v == 0) {
    return;
  }
  u128 carry = v;
  for (size_t i = 0; i < a.size() && carry != 0; ++i) {
    u128 sum = static_cast<u128>(a[i]) + carry;
    a[i] = static_cast<uint64_t>(sum);
    carry = sum >> 64;
  }
  if (carry != 0) {
    a.push_back(static_cast<uint64_t>(carry));
  }
}

// Assumes a >= v
void sub_u64_inplace(std::vector<uint64_t> &a, uint64_t v) {
  if (v == 0) {
    return;
  }
  uint64_t borrow = v;
  for (size_t i = 0; i < a.size() && borrow != 0; ++i) {
    if (a[i] >= borrow) {
      a[i] -= borrow;
      borrow = 0;
    } else {
      a[i] = static_cast<uint64_t>((u128(1) << 64) + a[i] - borrow);
      borrow = 1;
    }
  }
  trim_limbs(a);
}

void mul_u64_add_inplace(std::vector<uint64_t> &a, uint64_t factor,
                         uint64_t addend) {
  u128 carry = addend;
  for (uint64_t &limb : a) {
    u128 prod = static_cast<u128>(limb) * factor + carry;
    limb = static_cast<uint64_t>(prod);
    carry = prod >> 64;
  }
  if (carry != 0) {
    a.push_back(static_cast<uint64_t>(carry));
  }
  trim_limbs(a);
}

std::vector<uint64_t> div_u64(std::span<const uint64_t> a, uint64_t d,
                              uint64_t &rem_out) {
  a = trim_span(a);
  if (a.empty()) {
    rem_out = 0;
    return {};
  }
  std::vector<uint64_t> q(a.size(), 0);
  u128 rem = 0;
  for (size_t i = a.size(); i-- > 0;) {
    u128 cur = (rem << 64) | a[i];
    q[i] = static_cast<uint64_t>(cur / d);
    rem = cur % d;
  }
  rem_out = static_cast<uint64_t>(rem);
  trim_limbs(q);
  return q;
}

uint64_t isqrt_u64(uint64_t v) {
  if (v < 2) {
    return v;
  }
  uint64_t x = static_cast<uint64_t>(std::sqrt(static_cast<double>(v)));
  while (static_cast<u128>(x) * x > v) {
    --x;
  }
  while (static_cast<u128>(x + 1) * (x + 1) <= v) {
    ++x;
  }
  return x;
}

std::vector<uint64_t> shr_limbs_bits(std::span<const uint64_t> a,
                                     size_t bit_shift) {
  a = trim_span(a);
  if (a.empty()) {
    return {};
  }
  const size_t word_shift = bit_shift / 64;
  const int rem = static_cast<int>(bit_shift % 64);
  if (word_shift >= a.size()) {
    return {};
  }
  const size_t out_len = a.size() - word_shift;
  std::vector<uint64_t> res(out_len, 0);
  if (rem == 0) {
    std::copy(a.begin() + static_cast<std::ptrdiff_t>(word_shift), a.end(),
              res.begin());
  } else {
    const int lshift = 64 - rem;
    for (size_t i = 0; i + 1 < out_len; ++i) {
      res[i] = (a[word_shift + i] >> rem) | (a[word_shift + i + 1] << lshift);
    }
    res[out_len - 1] = a[a.size() - 1] >> rem;
  }
  trim_limbs(res);
  return res;
}

std::vector<uint64_t> shl_limbs_bits(std::span<const uint64_t> a,
                                     size_t bit_shift) {
  a = trim_span(a);
  if (a.empty()) {
    return {};
  }
  if (bit_shift == 0) {
    return std::vector<uint64_t>(a.begin(), a.end());
  }
  const size_t word_shift = bit_shift / 64;
  const int rem = static_cast<int>(bit_shift % 64);
  if (rem == 0) {
    std::vector<uint64_t> res(word_shift + a.size(), 0);
    std::copy(a.begin(), a.end(),
              res.begin() + static_cast<std::ptrdiff_t>(word_shift));
    return res;
  }
  const int rshift = 64 - rem;
  std::vector<uint64_t> res(word_shift + a.size() + 1, 0);
  uint64_t carry = 0;
  for (size_t i = 0; i < a.size(); ++i) {
    res[word_shift + i] = (a[i] << rem) | carry;
    carry = a[i] >> rshift;
  }
  res[word_shift + a.size()] = carry;
  trim_limbs(res);
  return res;
}

// Extracts (a >> bit_shift) assuming the shifted value fits in uint64_t.
uint64_t shr_limbs_to_u64(std::span<const uint64_t> a, size_t bit_shift) {
  const size_t word_shift = bit_shift / 64;
  const int rem = static_cast<int>(bit_shift % 64);
  if (word_shift >= a.size()) {
    return 0;
  }
  if (rem == 0) {
    return a[word_shift];
  }
  uint64_t lo = a[word_shift] >> rem;
  if (word_shift + 1 < a.size()) {
    lo |= a[word_shift + 1] << (64 - rem);
  }
  return lo;
}

std::vector<uint64_t> mul_schoolbook(std::span<const uint64_t> a,
                                     std::span<const uint64_t> b) {
  a = trim_span(a);
  b = trim_span(b);
  if (a.empty() || b.empty()) {
    return {};
  }

  const size_t n = a.size();
  const size_t m = b.size();
  std::vector<uint64_t> res(n + m, 0);

  for (size_t i = 0; i < n; ++i) {
    u128 carry = 0;
    const u128 ai = a[i];
    for (size_t j = 0; j < m; ++j) {
      u128 cur = static_cast<u128>(res[i + j]) + ai * b[j] + carry;
      res[i + j] = static_cast<uint64_t>(cur);
      carry = cur >> 64;
    }
    res[i + m] = static_cast<uint64_t>(carry);
  }
  trim_limbs(res);
  return res;
}

void add_shifted_inplace(std::vector<uint64_t> &dst,
                         std::span<const uint64_t> src, size_t limb_offset) {
  if (src.empty()) {
    return;
  }
  const size_t needed = limb_offset + src.size();
  if (dst.size() < needed) {
    dst.resize(needed, 0);
  }
  u128 carry = 0;
  size_t i = 0;
  for (; i < src.size(); ++i) {
    u128 sum = static_cast<u128>(dst[limb_offset + i]) + src[i] + carry;
    dst[limb_offset + i] = static_cast<uint64_t>(sum);
    carry = sum >> 64;
  }
  for (size_t idx = limb_offset + i; carry != 0; ++idx) {
    if (idx == dst.size()) {
      dst.push_back(static_cast<uint64_t>(carry));
      carry = 0;
    } else {
      u128 sum = static_cast<u128>(dst[idx]) + carry;
      dst[idx] = static_cast<uint64_t>(sum);
      carry = sum >> 64;
    }
  }
}

template <uint32_t MOD, uint32_t G> struct NttEngine {
  static constexpr uint32_t add_mod(uint32_t a, uint32_t b) {
    const uint32_t s = a + b;
    return (s >= MOD) ? (s - MOD) : s;
  }

  static constexpr uint32_t sub_mod(uint32_t a, uint32_t b) {
    return (a >= b) ? (a - b) : (a + MOD - b);
  }

  static constexpr uint32_t mul_mod(uint32_t a, uint32_t b) {
    return static_cast<uint32_t>((static_cast<uint64_t>(a) * b) % MOD);
  }

  // Shoup modular multiplication: computes (x * w) mod MOD without division
  // using w_prep = floor(w * 2^32 / MOD).
  static constexpr uint32_t shoup_mul(uint32_t x, uint32_t w, uint32_t w_prep) {
    const uint32_t q =
        static_cast<uint32_t>((static_cast<uint64_t>(x) * w_prep) >> 32);
    const uint32_t r = x * w - q * MOD;
    return (r >= MOD) ? (r - MOD) : r;
  }

  static constexpr uint32_t prep_shoup(uint32_t w) {
    return static_cast<uint32_t>((static_cast<uint64_t>(w) << 32) / MOD);
  }

  static uint32_t pow_mod(uint32_t base, uint64_t exp) {
    uint32_t res = 1;
    while (exp > 0) {
      if (exp & 1ULL) {
        res = mul_mod(res, base);
      }
      base = mul_mod(base, base);
      exp >>= 1ULL;
    }
    return res;
  }

  struct RootCache {
    std::vector<std::vector<uint32_t>> fwd;
    std::vector<std::vector<uint32_t>> fwd_prep;
    std::vector<std::vector<uint32_t>> inv;
    std::vector<std::vector<uint32_t>> inv_prep;
  };

  static const RootCache &get_roots(size_t max_stage) {
    thread_local RootCache cache;
    while (cache.fwd.size() < max_stage) {
      const size_t s = cache.fwd.size();
      const size_t half = size_t(1) << s;
      const uint64_t step = (MOD - 1) >> (s + 1);
      const uint32_t w_fwd = pow_mod(G, step);
      const uint32_t w_inv = pow_mod(G, (MOD - 1) - step);

      std::vector<uint32_t> rf(half);
      std::vector<uint32_t> rfp(half);
      std::vector<uint32_t> ri(half);
      std::vector<uint32_t> rip(half);
      rf[0] = 1;
      ri[0] = 1;
      for (size_t j = 1; j < half; ++j) {
        rf[j] = mul_mod(rf[j - 1], w_fwd);
        ri[j] = mul_mod(ri[j - 1], w_inv);
      }
      for (size_t j = 0; j < half; ++j) {
        rfp[j] = prep_shoup(rf[j]);
        rip[j] = prep_shoup(ri[j]);
      }
      cache.fwd.push_back(std::move(rf));
      cache.fwd_prep.push_back(std::move(rfp));
      cache.inv.push_back(std::move(ri));
      cache.inv_prep.push_back(std::move(rip));
    }
    return cache;
  }

  // Decimation-in-Frequency (DIF) forward NTT: no bit-reversal needed when
  // paired with DIT inverse.
  static void dif_forward(std::vector<uint32_t> &a) {
    const size_t n = a.size();
    const size_t log_n = static_cast<size_t>(std::countr_zero(n));
    const auto &cache = get_roots(log_n);

    for (size_t s = log_n; s-- > 0;) {
      const size_t half = size_t(1) << s;
      const size_t m = half << 1;
      const uint32_t *roots = cache.fwd[s].data();
      const uint32_t *roots_p = cache.fwd_prep[s].data();
      const size_t num_blocks = n >> (s + 1);

      if (n >= 16384 && num_blocks >= 8) {
#pragma omp parallel for schedule(static)
        for (size_t blk = 0; blk < num_blocks; ++blk) {
          const size_t i = blk * m;
          for (size_t j = 0; j < half; ++j) {
            const uint32_t u = a[i + j];
            const uint32_t v = a[i + j + half];
            a[i + j] = add_mod(u, v);
            a[i + j + half] = shoup_mul(sub_mod(u, v), roots[j], roots_p[j]);
          }
        }
      } else if (n >= 16384 && half >= 2048) {
#pragma omp parallel for schedule(static)
        for (size_t j = 0; j < half; ++j) {
          const uint32_t w = roots[j];
          const uint32_t wp = roots_p[j];
          for (size_t i = 0; i < n; i += m) {
            const uint32_t u = a[i + j];
            const uint32_t v = a[i + j + half];
            a[i + j] = add_mod(u, v);
            a[i + j + half] = shoup_mul(sub_mod(u, v), w, wp);
          }
        }
      } else {
        for (size_t i = 0; i < n; i += m) {
          for (size_t j = 0; j < half; ++j) {
            const uint32_t u = a[i + j];
            const uint32_t v = a[i + j + half];
            a[i + j] = add_mod(u, v);
            a[i + j + half] = shoup_mul(sub_mod(u, v), roots[j], roots_p[j]);
          }
        }
      }
    }
  }

  // Decimation-in-Time (DIT) inverse NTT: exact inverse of dif_forward.
  static void dit_inverse(std::vector<uint32_t> &a) {
    const size_t n = a.size();
    const size_t log_n = static_cast<size_t>(std::countr_zero(n));
    const auto &cache = get_roots(log_n);

    for (size_t s = 0; s < log_n; ++s) {
      const size_t half = size_t(1) << s;
      const size_t m = half << 1;
      const uint32_t *roots = cache.inv[s].data();
      const uint32_t *roots_p = cache.inv_prep[s].data();
      const size_t num_blocks = n >> (s + 1);

      if (n >= 16384 && num_blocks >= 8) {
#pragma omp parallel for schedule(static)
        for (size_t blk = 0; blk < num_blocks; ++blk) {
          const size_t i = blk * m;
          for (size_t j = 0; j < half; ++j) {
            const uint32_t u = a[i + j];
            const uint32_t v = shoup_mul(a[i + j + half], roots[j], roots_p[j]);
            a[i + j] = add_mod(u, v);
            a[i + j + half] = sub_mod(u, v);
          }
        }
      } else if (n >= 16384 && half >= 2048) {
#pragma omp parallel for schedule(static)
        for (size_t j = 0; j < half; ++j) {
          const uint32_t w = roots[j];
          const uint32_t wp = roots_p[j];
          for (size_t i = 0; i < n; i += m) {
            const uint32_t u = a[i + j];
            const uint32_t v = shoup_mul(a[i + j + half], w, wp);
            a[i + j] = add_mod(u, v);
            a[i + j + half] = sub_mod(u, v);
          }
        }
      } else {
        for (size_t i = 0; i < n; i += m) {
          for (size_t j = 0; j < half; ++j) {
            const uint32_t u = a[i + j];
            const uint32_t v = shoup_mul(a[i + j + half], roots[j], roots_p[j]);
            a[i + j] = add_mod(u, v);
            a[i + j + half] = sub_mod(u, v);
          }
        }
      }
    }

    const uint32_t inv_n = pow_mod(static_cast<uint32_t>(n), MOD - 2);
    const uint32_t inv_np = prep_shoup(inv_n);
#pragma omp parallel for schedule(static) if (n >= 16384)
    for (size_t i = 0; i < n; ++i) {
      a[i] = shoup_mul(a[i], inv_n, inv_np);
    }
  }

  static std::vector<uint32_t> convolve(std::span<const uint16_t> ca,
                                        std::span<const uint16_t> cb, size_t n,
                                        bool squaring) {
    std::vector<uint32_t> a(n, 0);
    for (size_t i = 0; i < ca.size(); ++i) {
      a[i] = ca[i];
    }
    dif_forward(a);

    if (squaring) {
#pragma omp parallel for schedule(static) if (n >= 16384)
      for (size_t i = 0; i < n; ++i) {
        a[i] = mul_mod(a[i], a[i]);
      }
    } else {
      std::vector<uint32_t> b(n, 0);
      for (size_t i = 0; i < cb.size(); ++i) {
        b[i] = cb[i];
      }
      dif_forward(b);
#pragma omp parallel for schedule(static) if (n >= 16384)
      for (size_t i = 0; i < n; ++i) {
        a[i] = mul_mod(a[i], b[i]);
      }
    }

    dit_inverse(a);
    return a;
  }
};

std::vector<uint16_t> limbs_to_u16_chunks(std::span<const uint64_t> a) {
  std::vector<uint16_t> out;
  out.reserve(a.size() * 4);
  for (uint64_t limb : a) {
    out.push_back(static_cast<uint16_t>(limb & 0xFFFFULL));
    out.push_back(static_cast<uint16_t>((limb >> 16) & 0xFFFFULL));
    out.push_back(static_cast<uint16_t>((limb >> 32) & 0xFFFFULL));
    out.push_back(static_cast<uint16_t>((limb >> 48) & 0xFFFFULL));
  }
  while (!out.empty() && out.back() == 0) {
    out.pop_back();
  }
  return out;
}

// Direct limb-level 2-prime NTT multiplication with Garner CRT.
// Uses base-2^16 chunks; exact up to NTT length 2^23 (~20M decimal digits/operand).
std::vector<uint64_t> mul_ntt(std::span<const uint64_t> a,
                              std::span<const uint64_t> b) {
  a = trim_span(a);
  b = trim_span(b);
  if (a.empty() || b.empty()) {
    return {};
  }

  const bool squaring = (a.data() == b.data() && a.size() == b.size());
  auto ca = limbs_to_u16_chunks(a);
  std::vector<uint16_t> cb;
  if (!squaring) {
    cb = limbs_to_u16_chunks(b);
  }
  const std::span<const uint16_t> sb =
      squaring ? std::span<const uint16_t>(ca) : std::span<const uint16_t>(cb);

  const size_t out_chunks = ca.size() + sb.size();
  size_t n = 1;
  while (n < out_chunks) {
    n <<= 1;
  }

  using Ntt1 = NttEngine<NTT_P1, NTT_G>;
  using Ntt2 = NttEngine<NTT_P2, NTT_G>;

  auto c1 = Ntt1::convolve(ca, sb, n, squaring);
  auto c2 = Ntt2::convolve(ca, sb, n, squaring);

  std::vector<uint64_t> res((out_chunks + 3) / 4 + 1, 0);
  uint64_t carry = 0;
  size_t idx = 0;
  for (; idx < out_chunks; ++idx) {
    const uint32_t r1 = c1[idx];
    const uint32_t r2 = c2[idx];
    const uint32_t r1_mod_p2 = r1 % NTT_P2;
    const uint32_t diff = (r2 >= r1_mod_p2) ? (r2 - r1_mod_p2)
                                            : (r2 + NTT_P2 - r1_mod_p2);
    const uint64_t k = (static_cast<uint64_t>(diff) * INV_P1_MOD_P2) % NTT_P2;
    const uint64_t val = static_cast<uint64_t>(r1) + k * NTT_P1 + carry;
    res[idx >> 2] |= (val & 0xFFFFULL) << ((idx & 3U) << 4);
    carry = val >> 16;
  }
  while (carry != 0) {
    if ((idx >> 2) >= res.size()) {
      res.push_back(0);
    }
    res[idx >> 2] |= (carry & 0xFFFFULL) << ((idx & 3U) << 4);
    carry >>= 16;
    ++idx;
  }
  trim_limbs(res);
  return res;
}

std::vector<uint64_t> mul_limbs(std::span<const uint64_t> a,
                                std::span<const uint64_t> b);

std::vector<uint64_t> mul_karatsuba(std::span<const uint64_t> a,
                                    std::span<const uint64_t> b,
                                    size_t threshold = KARATSUBA_THRESHOLD,
                                    bool allow_ntt = false) {
  a = trim_span(a);
  b = trim_span(b);
  if (a.empty() || b.empty()) {
    return {};
  }
  if (a.size() <= threshold || b.size() <= threshold) {
    return mul_schoolbook(a, b);
  }

  // Handle strongly unbalanced sizes by chunking the larger operand
  if (a.size() > 2 * b.size()) {
    std::vector<uint64_t> res(a.size() + b.size(), 0);
    const size_t step = b.size();
    for (size_t off = 0; off < a.size(); off += step) {
      const size_t len = std::min(step, a.size() - off);
      auto prod = mul_karatsuba(a.subspan(off, len), b, threshold, allow_ntt);
      add_shifted_inplace(res, prod, off);
    }
    trim_limbs(res);
    return res;
  }
  if (b.size() > 2 * a.size()) {
    return mul_karatsuba(b, a, threshold, allow_ntt);
  }

  // Use direct limb-level 2-prime NTT when both operands exceed NTT_THRESHOLD
  // and fit within the 2^23 transform length (~20M decimal digits/operand).
  // Larger operands naturally split via Karatsuba until subproblems fit.
  if (allow_ntt && a.size() >= NTT_THRESHOLD && b.size() >= NTT_THRESHOLD) {
    const size_t total_chunks = 4 * (a.size() + b.size());
    if (total_chunks <= NTT_MAX_LEN) {
      return mul_ntt(a, b);
    }
  }

  const size_t half = std::max(a.size(), b.size()) / 2;
  const size_t a_split = std::min(half, a.size());
  const size_t b_split = std::min(half, b.size());

  const auto a0 = a.subspan(0, a_split);
  const auto a1 = a.subspan(a_split);
  const auto b0 = b.subspan(0, b_split);
  const auto b1 = b.subspan(b_split);

  auto z0 = mul_karatsuba(a0, b0, threshold, allow_ntt);
  auto z2 = mul_karatsuba(a1, b1, threshold, allow_ntt);

  auto a01 = add_limbs(a0, a1);
  auto b01 = add_limbs(b0, b1);
  auto z1 = mul_karatsuba(a01, b01, threshold, allow_ntt);

  sub_assign_limbs(z1, z2);
  sub_assign_limbs(z1, z0);

  std::vector<uint64_t> res(a.size() + b.size(), 0);
  add_shifted_inplace(res, z0, 0);
  add_shifted_inplace(res, z1, half);
  add_shifted_inplace(res, z2, 2 * half);
  trim_limbs(res);
  return res;
}

std::vector<uint64_t> mul_limbs(std::span<const uint64_t> a,
                                std::span<const uint64_t> b) {
  return mul_karatsuba(a, b, KARATSUBA_THRESHOLD, /*allow_ntt=*/true);
}

// Knuth's Algorithm D (TAOCP Vol. 2, 4.3.1) in base 2^64.
// Assumes d is non-empty.
std::pair<std::vector<uint64_t>, std::vector<uint64_t>>
divmod_knuth(std::span<const uint64_t> u, std::span<const uint64_t> d) {
  u = trim_span(u);
  d = trim_span(d);

  if (u.empty()) {
    return {{}, {}};
  }
  const int cmp = compare_limbs(u, d);
  if (cmp < 0) {
    return {{}, std::vector<uint64_t>(u.begin(), u.end())};
  }
  if (cmp == 0) {
    return {{1ULL}, {}};
  }

  // Fast O(N) path for single-limb divisors
  if (d.size() == 1) {
    uint64_t rem = 0;
    auto q = div_u64(u, d[0], rem);
    std::vector<uint64_t> r;
    if (rem != 0) {
      r.push_back(rem);
    }
    return {std::move(q), std::move(r)};
  }

  const size_t n = d.size();
  const size_t m = u.size() - n;

  // D1: Normalize so the MSB of vn[n-1] is set
  const int shift = std::countl_zero(d.back());
  std::vector<uint64_t> vn(n, 0);
  std::vector<uint64_t> un(u.size() + 1, 0);

  if (shift > 0) {
    const int rshift = 64 - shift;
    for (size_t i = n - 1; i > 0; --i) {
      vn[i] = (d[i] << shift) | (d[i - 1] >> rshift);
    }
    vn[0] = d[0] << shift;

    un[u.size()] = u.back() >> rshift;
    for (size_t i = u.size() - 1; i > 0; --i) {
      un[i] = (u[i] << shift) | (u[i - 1] >> rshift);
    }
    un[0] = u[0] << shift;
  } else {
    std::copy(d.begin(), d.end(), vn.begin());
    std::copy(u.begin(), u.end(), un.begin());
    un[u.size()] = 0;
  }

  std::vector<uint64_t> q(m + 1, 0);
  const uint64_t vn1 = vn[n - 1];
  const uint64_t vn2 = vn[n - 2];

  // D2-D7: Main quotient-limb loop
  for (size_t j = m + 1; j-- > 0;) {
    // D3: Compute trial quotient qhat and remainder rhat
    const u128 num = (static_cast<u128>(un[j + n]) << 64) | un[j + n - 1];
    u128 qhat = 0;
    u128 rhat = 0;
    if (un[j + n] >= vn1) {
      qhat = std::numeric_limits<uint64_t>::max();
      rhat = num - qhat * static_cast<u128>(vn1);
    } else {
      qhat = num / vn1;
      rhat = num % vn1;
    }

    while (qhat > 0 && rhat < (u128(1) << 64) &&
           qhat * static_cast<u128>(vn2) >
               ((rhat << 64) | static_cast<u128>(un[j + n - 2]))) {
      --qhat;
      rhat += vn1;
    }

    // D4: Multiply and subtract un[j .. j+n] -= qhat * vn[0 .. n-1]
    u128 carry = 0;
    uint64_t borrow = 0;
    for (size_t i = 0; i < n; ++i) {
      const u128 p = qhat * static_cast<u128>(vn[i]) + carry;
      const uint64_t p_lo = static_cast<uint64_t>(p);
      carry = p >> 64;

      const u128 subtrahend = static_cast<u128>(p_lo) + borrow;
      if (un[j + i] < subtrahend) {
        un[j + i] = static_cast<uint64_t>((u128(1) << 64) + un[j + i] -
                                          subtrahend);
        borrow = 1;
      } else {
        un[j + i] = static_cast<uint64_t>(un[j + i] - subtrahend);
        borrow = 0;
      }
    }

    const u128 top_sub = carry + borrow;
    const bool neg = un[j + n] < top_sub;
    un[j + n] = static_cast<uint64_t>(
        neg ? ((u128(1) << 64) + un[j + n] - top_sub) : (un[j + n] - top_sub));

    // D5-D6: Store quotient limb; add back vn if trial quotient was 1 too high
    q[j] = static_cast<uint64_t>(qhat);
    if (neg) {
      --q[j];
      u128 c = 0;
      for (size_t i = 0; i < n; ++i) {
        const u128 sum = static_cast<u128>(un[j + i]) + vn[i] + c;
        un[j + i] = static_cast<uint64_t>(sum);
        c = sum >> 64;
      }
      un[j + n] = static_cast<uint64_t>(static_cast<u128>(un[j + n]) + c);
    }
  }

  // D8: Unnormalize remainder
  std::vector<uint64_t> r(n, 0);
  if (shift > 0) {
    const int lshift_bits = 64 - shift;
    for (size_t i = 0; i + 1 < n; ++i) {
      r[i] = (un[i] >> shift) | (un[i + 1] << lshift_bits);
    }
    r[n - 1] = un[n - 1] >> shift;
  } else {
    std::copy(un.begin(), un.begin() + static_cast<std::ptrdiff_t>(n),
              r.begin());
  }

  trim_limbs(q);
  trim_limbs(r);
  return {std::move(q), std::move(r)};
}

std::span<const uint64_t> slice_span(std::span<const uint64_t> a, size_t offset,
                                     size_t count) {
  if (offset >= a.size()) {
    return {};
  }
  const size_t avail = std::min(count, a.size() - offset);
  return trim_span(a.subspan(offset, avail));
}

// Computes (hi << (64 * shift_limbs)) | lo, assuming lo.size() <= shift_limbs.
std::vector<uint64_t> combine_limbs(std::span<const uint64_t> hi,
                                    std::span<const uint64_t> lo,
                                    size_t shift_limbs) {
  hi = trim_span(hi);
  lo = trim_span(lo);
  if (hi.empty()) {
    return std::vector<uint64_t>(lo.begin(), lo.end());
  }
  std::vector<uint64_t> res(shift_limbs + hi.size(), 0);
  if (!lo.empty()) {
    std::copy(lo.begin(), lo.end(), res.begin());
  }
  std::copy(hi.begin(), hi.end(),
            res.begin() + static_cast<std::ptrdiff_t>(shift_limbs));
  trim_limbs(res);
  return res;
}

size_t bit_length_limbs(std::span<const uint64_t> a) {
  a = trim_span(a);
  if (a.empty()) {
    return 0;
  }
  return (a.size() - 1) * 64 +
         (64 - static_cast<size_t>(std::countl_zero(a.back())));
}

std::pair<std::vector<uint64_t>, std::vector<uint64_t>>
bz_div3n2n(std::span<const uint64_t> a, std::span<const uint64_t> b, size_t n);

// Burnikel-Ziegler Algorithm 1 (D_{2n/1n}):
// b has exactly n limbs with MSB set; a < B^n * b.
std::pair<std::vector<uint64_t>, std::vector<uint64_t>>
bz_div2n1n(std::span<const uint64_t> a, std::span<const uint64_t> b, size_t n) {
  a = trim_span(a);
  if (a.empty()) {
    return {{}, {}};
  }
  if ((n & 1U) != 0 || n < BZ_THRESHOLD) {
    return divmod_knuth(a, b);
  }
  const size_t k = n >> 1;
  const auto a4 = slice_span(a, 0, k);
  const auto a123 = slice_span(a, k, 3 * k);

  auto [q1, r1] = bz_div3n2n(a123, b, k);
  auto r1_a4 = combine_limbs(r1, a4, k);
  auto [q2, r] = bz_div3n2n(r1_a4, b, k);

  return {combine_limbs(q1, q2, k), std::move(r)};
}

// Burnikel-Ziegler Algorithm 2 (D_{3n/2n}):
// b = [b1, b2] has exactly 2n limbs with MSB set; a = [a1, a2, a3] has <= 3n
// limbs with [a1, a2] < b.
std::pair<std::vector<uint64_t>, std::vector<uint64_t>>
bz_div3n2n(std::span<const uint64_t> a, std::span<const uint64_t> b, size_t n) {
  a = trim_span(a);
  if (a.empty()) {
    return {{}, {}};
  }
  const auto b1 = b.subspan(n, n);
  const auto b2 = trim_span(b.subspan(0, n));

  const auto a3 = slice_span(a, 0, n);
  const auto a12 = slice_span(a, n, 2 * n);
  const auto a1 = slice_span(a, 2 * n, n);

  std::vector<uint64_t> qhat;
  std::vector<uint64_t> r1;
  if (compare_limbs(a1, b1) < 0) {
    auto qr = bz_div2n1n(a12, b1, n);
    qhat = std::move(qr.first);
    r1 = std::move(qr.second);
  } else {
    // a1 == b1: qhat = B^n - 1, r1 = a2 + b1
    qhat.assign(n, std::numeric_limits<uint64_t>::max());
    const auto a2 = slice_span(a, n, n);
    r1 = add_limbs(a2, b1);
  }

  auto d_prod = mul_limbs(qhat, b2);
  auto r_pos = combine_limbs(r1, a3, n);

  std::vector<uint64_t> r;
  if (compare_limbs(r_pos, d_prod) >= 0) {
    r = sub_limbs(r_pos, d_prod);
  } else {
    // qhat overshot by 1 or 2; add back b until remainder is non-negative
    auto deficit = sub_limbs(d_prod, r_pos);
    while (true) {
      sub_u64_inplace(qhat, 1ULL);
      if (compare_limbs(b, deficit) >= 0) {
        r = sub_limbs(b, deficit);
        break;
      }
      sub_assign_limbs(deficit, b);
    }
  }
  trim_limbs(qhat);
  trim_limbs(r);
  return {std::move(qhat), std::move(r)};
}

// Burnikel-Ziegler Algorithm 3 (arbitrary r-by-s limb division).
// Assumes u >= d and d.size() >= BZ_THRESHOLD.
std::pair<std::vector<uint64_t>, std::vector<uint64_t>>
divmod_burnikel_ziegler(std::span<const uint64_t> u,
                        std::span<const uint64_t> d) {
  const size_t s = d.size();

  // Pick m = 2^k such that j = ceil(s / m) < BZ_THRESHOLD, then n = j * m.
  size_t m = 1;
  while ((s + m - 1) / m >= BZ_THRESHOLD) {
    m <<= 1;
  }
  const size_t j = (s + m - 1) / m;
  const size_t n = j * m;

  // Normalize divisor to exactly 64 * n bits (MSB of b_norm[n - 1] set).
  const size_t sigma = 64 * n - bit_length_limbs(d);
  auto b_norm = shl_limbs_bits(d, sigma);
  auto a_norm = shl_limbs_bits(u, sigma);

  size_t t = std::max<size_t>(2, (a_norm.size() + n - 1) / n);
  const auto top_block = slice_span(a_norm, (t - 1) * n, n);
  if (compare_limbs(top_block, b_norm) >= 0) {
    ++t;
  }

  // Initial Z = [A_{t-1}, A_{t-2}] < B^n * b_norm
  std::vector<uint64_t> z;
  const size_t z_off = (t - 2) * n;
  if (z_off < a_norm.size()) {
    z.assign(a_norm.begin() + static_cast<std::ptrdiff_t>(z_off), a_norm.end());
  }

  std::vector<uint64_t> q((t - 1) * n, 0);
  std::vector<uint64_t> r;

  for (size_t i = t - 1; i-- > 0;) {
    auto [qi, ri] = bz_div2n1n(z, b_norm, n);
    if (!qi.empty()) {
      std::copy(qi.begin(), qi.end(),
                q.begin() + static_cast<std::ptrdiff_t>(i * n));
    }
    if (i > 0) {
      const auto ai_prev = slice_span(a_norm, (i - 1) * n, n);
      z = combine_limbs(ri, ai_prev, n);
    } else {
      r = shr_limbs_bits(ri, sigma);
    }
  }

  trim_limbs(q);
  trim_limbs(r);
  return {std::move(q), std::move(r)};
}

std::pair<std::vector<uint64_t>, std::vector<uint64_t>>
divmod_limbs(std::span<const uint64_t> u, std::span<const uint64_t> d) {
  u = trim_span(u);
  d = trim_span(d);

  if (u.empty()) {
    return {{}, {}};
  }
  const int cmp = compare_limbs(u, d);
  if (cmp < 0) {
    return {{}, std::vector<uint64_t>(u.begin(), u.end())};
  }
  if (cmp == 0) {
    return {{1ULL}, {}};
  }
  if (d.size() == 1) {
    uint64_t rem = 0;
    auto q = div_u64(u, d[0], rem);
    std::vector<uint64_t> r;
    if (rem != 0) {
      r.push_back(rem);
    }
    return {std::move(q), std::move(r)};
  }
  if (d.size() >= BZ_THRESHOLD && (u.size() - d.size()) >= BZ_THRESHOLD / 2) {
    return divmod_burnikel_ziegler(u, d);
  }
  return divmod_knuth(u, d);
}

// Cached powers of 10^(19 * 2^k) for divide-and-conquer decimal conversion
const std::vector<uint64_t> &pow10_19_pow2(size_t k) {
  thread_local std::vector<std::vector<uint64_t>> cache = {{POW10_19}};
  while (cache.size() <= k) {
    const auto &prev = cache.back();
    cache.push_back(mul_limbs(prev, prev));
  }
  return cache[k];
}

std::vector<uint64_t> pow10_limbs(size_t exp) {
  if (exp == 0) {
    return {1ULL};
  }
  std::vector<uint64_t> result = {1ULL};
  size_t full_chunks = exp / DIGITS_PER_CHUNK;
  size_t rem_digits = exp % DIGITS_PER_CHUNK;

  size_t bit = 0;
  while (full_chunks > 0) {
    if (full_chunks & 1U) {
      result = mul_limbs(result, pow10_19_pow2(bit));
    }
    full_chunks >>= 1U;
    ++bit;
  }
  if (rem_digits > 0) {
    uint64_t p = 1;
    for (size_t i = 0; i < rem_digits; ++i) {
      p *= 10ULL;
    }
    mul_u64_add_inplace(result, p, 0);
  }
  return result;
}

std::vector<uint64_t> parse_decimal_limbs_small(std::string_view sv) {
  std::vector<uint64_t> res;
  size_t pos = 0;
  while (pos < sv.size()) {
    const size_t chunk_len = std::min(DIGITS_PER_CHUNK, sv.size() - pos);
    uint64_t val = 0;
    uint64_t mul = 1;
    for (size_t i = 0; i < chunk_len; ++i) {
      val = val * 10ULL + static_cast<uint64_t>(sv[pos + i] - '0');
      mul *= 10ULL;
    }
    mul_u64_add_inplace(res, mul, val);
    pos += chunk_len;
  }
  return res;
}

std::vector<uint64_t> parse_decimal_limbs(std::string_view sv) {
  while (!sv.empty() && sv.front() == '0') {
    sv.remove_prefix(1);
  }
  if (sv.empty()) {
    return {};
  }
  constexpr size_t PARSE_DC_THRESHOLD = DIGITS_PER_CHUNK * 32; // 608 digits
  if (sv.size() <= PARSE_DC_THRESHOLD) {
    return parse_decimal_limbs_small(sv);
  }

  // Balanced split: choose k so 19 * 2^k is roughly sv.size() / 2
  // (guaranteed between 1/3 and 2/3 of sv.size()).
  size_t k = 0;
  while ((DIGITS_PER_CHUNK << (k + 1)) * 3 <= sv.size() * 2) {
    ++k;
  }
  const size_t lo_len = DIGITS_PER_CHUNK << k;
  const size_t hi_len = sv.size() - lo_len;

  auto hi = parse_decimal_limbs(sv.substr(0, hi_len));
  auto lo = parse_decimal_limbs(sv.substr(hi_len));
  auto res = mul_limbs(hi, pow10_19_pow2(k));
  add_assign_limbs(res, lo);
  return res;
}

std::string limbs_to_decimal_small(std::span<const uint64_t> a) {
  a = trim_span(a);
  if (a.empty()) {
    return "0";
  }

  std::vector<uint64_t> cur(a.begin(), a.end());
  std::vector<uint64_t> chunks;
  chunks.reserve(cur.size() + 2);

  while (!cur.empty()) {
    uint64_t rem = 0;
    cur = div_u64(cur, POW10_19, rem);
    chunks.push_back(rem);
  }

  std::string out;
  out.reserve(chunks.size() * DIGITS_PER_CHUNK);

  // Most significant chunk without leading zeros
  out += std::to_string(chunks.back());

  // Remaining chunks zero-padded to 19 digits
  char buf[DIGITS_PER_CHUNK];
  for (size_t i = chunks.size() - 1; i-- > 0;) {
    uint64_t v = chunks[i];
    for (size_t d = DIGITS_PER_CHUNK; d-- > 0;) {
      buf[d] = static_cast<char>('0' + (v % 10ULL));
      v /= 10ULL;
    }
    out.append(buf, DIGITS_PER_CHUNK);
  }
  return out;
}

void limbs_to_decimal_dc(std::span<const uint64_t> a, std::string &out,
                         size_t min_width) {
  a = trim_span(a);
  constexpr size_t FORMAT_DC_THRESHOLD = 48; // limbs (~925 digits)
  if (a.size() <= FORMAT_DC_THRESHOLD) {
    std::string s = limbs_to_decimal_small(a);
    if (min_width > s.size()) {
      out.append(min_width - s.size(), '0');
    }
    out.append(s);
    return;
  }

  // Balanced split: pick largest k with pow10_19_pow2(k).size() <= a.size() / 2
  size_t k = 0;
  while (pow10_19_pow2(k + 1).size() * 2 <= a.size()) {
    ++k;
  }
  const size_t lo_digits = DIGITS_PER_CHUNK << k;
  auto [q, r] = divmod_limbs(a, pow10_19_pow2(k));

  const size_t hi_width = (min_width > lo_digits) ? (min_width - lo_digits) : 0;
  limbs_to_decimal_dc(q, out, hi_width);
  limbs_to_decimal_dc(r, out, lo_digits);
}

std::string limbs_to_decimal(std::span<const uint64_t> a) {
  a = trim_span(a);
  if (a.empty()) {
    return "0";
  }
  std::string out;
  out.reserve(a.size() * 20);
  limbs_to_decimal_dc(a, out, 0);
  return out;
}

std::vector<uint64_t> digits_to_limbs(const std::vector<uint8_t> &digits) {
  std::string s;
  s.reserve(digits.size());
  for (uint8_t d : digits) {
    s.push_back(static_cast<char>('0' + d));
  }
  return parse_decimal_limbs(s);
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

int compare_valid(const BigInt &a, const BigInt &b) {
  const auto &la = a.getLimbs();
  const auto &lb = b.getLimbs();
  const bool az = la.empty();
  const bool bz = lb.empty();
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
  const int cmp = compare_limbs(la, lb);
  return a.get_sign() == NEG ? -cmp : cmp;
}

} // namespace

void BigInt::normalize() {
  if (is_invalid_sign(sign)) {
    limbs.clear();
    return;
  }
  trim_limbs(limbs);
  if (limbs.empty()) {
    sign = POS;
  }
}

BigInt internal::BigIntHelper::Schonhage_Strassen(const std::string &num1,
                                                  const std::string &num2) {
  BigInt a(num1);
  BigInt b(num2);
  if (is_invalid_sign(a.sign) || is_invalid_sign(b.sign)) {
    return BigInt("NaN");
  }
  if (a.limbs.empty() || b.limbs.empty()) {
    return BigInt(0L);
  }

  // Always exercise the direct limb-level 2-prime NTT (falling back to
  // Karatsuba+NTT splitting only if operands exceed the 2^23 transform limit).
  BigInt res;
  if (4 * (a.limbs.size() + b.limbs.size()) <= NTT_MAX_LEN) {
    res.limbs = mul_ntt(a.limbs, b.limbs);
  } else {
    res.limbs = mul_limbs(a.limbs, b.limbs);
  }
  res.sign = (a.sign == b.sign) ? POS : NEG;
  res.normalize();
  return res;
}

BigInt operator/(const BigInt &a, const BigInt &b) { return a.div(b).quotient; }

BigInt operator%(const BigInt &a, const BigInt &b) {
  return a.div(b).remainder;
}

void BigInt::setNumerus(const std::vector<uint8_t> &source) {
  // Keep sign unchanged so legacy callers can do setNumerus(...) then
  // set_sign(POS).
  limbs = digits_to_limbs(source);
}

BigInt BigInt::sqrt_bigint(const BigInt &n) {
  if (is_invalid_sign(n.sign) || n.sign == NEG) {
    return BigInt("NaN");
  }
  if (n.limbs.empty()) {
    return BigInt(0L);
  }
  if (n.limbs.size() == 1) {
    BigInt res;
    res.sign = POS;
    res.limbs.push_back(isqrt_u64(n.limbs[0]));
    return res;
  }

  // Precision-doubling integer square root (Mark Dickinson / CPython isqrt):
  // Let c = floor((bit_length(n) - 1) / 2), so floor(sqrt(n)) has c + 1 bits.
  // Build a halving schedule down to d <= 31 (top <= 64 bits), solve the base
  // case in uint64_t, then double precision each step:
  //   a <- (a << (e - 1)) + floor((n >> (2*c - d - d_prev + 1)) / a)
  // After the final step, a is guaranteed to be either floor(sqrt(n)) or
  // floor(sqrt(n)) + 1, requiring at most one final decrement.
  const size_t L = n.bit_length();
  const size_t c = (L - 1) / 2;

  std::vector<size_t> sched;
  sched.reserve(64);
  size_t d = c;
  while (d > 31) {
    sched.push_back(d);
    d >>= 1;
  }

  std::vector<uint64_t> a = {isqrt_u64(shr_limbs_to_u64(n.limbs, 2 * (c - d)))};
  size_t d_prev = d;

  for (size_t idx = sched.size(); idx-- > 0;) {
    const size_t d_cur = sched[idx];
    const size_t e = d_cur - d_prev;
    const size_t shift = 2 * c - d_cur - d_prev + 1;

    auto num = shr_limbs_bits(n.limbs, shift);
    auto [q, rem] = divmod_limbs(num, a);
    (void)rem;

    a = shl_limbs_bits(a, e - 1);
    add_assign_limbs(a, q);
    d_prev = d_cur;
  }

  // Final single-step adjustment: a in {floor(sqrt(n)), floor(sqrt(n)) + 1}
  auto a_sq = mul_limbs(a, a);
  if (compare_limbs(a_sq, n.limbs) > 0) {
    sub_u64_inplace(a, 1ULL);
  }

  BigInt res;
  res.sign = POS;
  res.limbs = std::move(a);
  res.normalize();
  return res;
}

std::vector<uint8_t> BigInt::getNumerus() const {
  if (is_invalid_sign(sign)) {
    return {};
  }
  if (limbs.empty()) {
    return {0};
  }
  const std::string dec = limbs_to_decimal(limbs);
  std::vector<uint8_t> digits;
  digits.reserve(dec.size());
  for (char ch : dec) {
    digits.push_back(static_cast<uint8_t>(ch - '0'));
  }
  return digits;
}

std::vector<int> BigInt::to_list() const {
  const auto digits = getNumerus();
  std::vector<int> result;
  result.reserve(digits.size());
  for (uint8_t d : digits) {
    result.push_back(static_cast<int>(d));
  }
  return result;
}

long BigInt::to_long() const {
  if (is_invalid_sign(sign) || limbs.empty()) {
    return 0;
  }
  const unsigned long mag = static_cast<unsigned long>(limbs[0]);
  if (sign == NEG) {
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
  if (is_invalid_sign(sign)) {
    return BigInt("NaN");
  }
  const auto digits = getNumerus();
  if (digits.empty()) {
    return BigInt("NaN");
  }

  const int ds = static_cast<int>(digits.size()) - 1;
  if (j > ds || i > j || j < 0) {
    return BigInt("NaN");
  }
  if (i < 0) {
    i = 0;
  }

  std::vector<uint8_t> sub(digits.begin() + i, digits.begin() + j + 1);
  return BigInt(sub, sign);
}

split BigInt::split_it(int m) const {
  split z;
  if (is_invalid_sign(sign) || m <= 0) {
    z.xleft = BigInt("NaN");
    z.xright = BigInt("NaN");
    z.m = static_cast<size_t>(std::max(0, m));
    return z;
  }

  const auto digits = getNumerus();
  const int n = static_cast<int>(digits.size());
  if (n <= m) {
    z.xleft = BigInt("NaN");
    z.xright = BigInt("NaN");
    z.m = static_cast<size_t>(m);
    return z;
  }

  std::vector<uint8_t> left_digits(digits.begin(), digits.begin() + (n - m));
  std::vector<uint8_t> right_digits(digits.begin() + (n - m), digits.end());
  z.xleft = BigInt(left_digits, sign);
  z.xright = BigInt(right_digits, sign);
  z.m = static_cast<size_t>(m);
  return z;
}

BigInt internal::BigIntHelper::karatsuba(const BigInt &x, const BigInt &y) {
  if (is_invalid_sign(x.sign) || is_invalid_sign(y.sign)) {
    return BigInt("NaN");
  }
  if (x.limbs.empty() || y.limbs.empty()) {
    return BigInt(0L);
  }

  // Use the tuned KARATSUBA_THRESHOLD for large inputs, and fall back to
  // threshold = 1 only for small inputs so unit tests on 2-limb values still
  // exercise Karatsuba recursion.
  const size_t thr = (std::min(x.limbs.size(), y.limbs.size()) >
                      KARATSUBA_THRESHOLD)
                         ? KARATSUBA_THRESHOLD
                         : 1;
  BigInt res;
  res.limbs = mul_karatsuba(x.limbs, y.limbs, thr);
  res.sign = (x.sign == y.sign) ? POS : NEG;
  res.normalize();
  return res;
}

BigInt::BigInt(const std::vector<BigInt> &v, SIGN s) : limbs(), sign(s) {
  if (is_invalid_sign(s)) {
    return;
  }
  std::vector<uint8_t> digits;
  for (const auto &x : v) {
    const auto temp = x.getNumerus();
    digits.insert(digits.end(), temp.begin(), temp.end());
  }
  limbs = digits_to_limbs(digits);
  normalize();
}

BigInt::BigInt(const std::vector<int> &v, SIGN s) : limbs(), sign(s) {
  if (is_invalid_sign(s)) {
    return;
  }
  std::vector<uint8_t> digits;
  digits.reserve(v.size());
  for (int x : v) {
    digits.push_back(static_cast<uint8_t>(x));
  }
  limbs = digits_to_limbs(digits);
  normalize();
}

BigInt::BigInt() : limbs(), sign(_NULL) {}

BigInt::BigInt(const std::vector<uint8_t> &num, SIGN s) : limbs(), sign(s) {
  if (is_invalid_sign(s)) {
    return;
  }
  limbs = digits_to_limbs(num);
  normalize();
}

BigInt::BigInt(const long &num) : limbs(), sign(POS) {
  if (num == 0) {
    return;
  }
  unsigned long mag = 0;
  if (num < 0) {
    sign = NEG;
    // Avoid signed overflow UB on LONG_MIN
    mag = static_cast<unsigned long>(-(num + 1L)) + 1UL;
  } else {
    mag = static_cast<unsigned long>(num);
  }
  limbs.push_back(static_cast<uint64_t>(mag));
}

BigInt BigInt::trim_zeros() const {
  BigInt z = *this;
  z.normalize();
  return z;
}

bool BigInt::is_digit(char ch) const { return ch >= '0' && ch <= '9'; }

BigInt::BigInt(const std::string &c) : limbs(), sign(POS) {
  bool is_neg = false;
  size_t start = 0;
  if (!parse_unsigned_digits(c, is_neg, start)) {
    limbs.clear();
    sign = UNDEFINED;
    return;
  }
  limbs = parse_decimal_limbs(std::string_view(c).substr(start));
  sign = is_neg ? NEG : POS;
  normalize();
}

// Legacy base-10^n split: returns {x / 10^n, x % 10^n}
divmod10 BigInt::divmod(const long n) const {
  if (is_invalid_sign(sign) || n < 0) {
    return divmod10{BigInt("NaN"), BigInt("NaN")};
  }
  if (n == 0 || limbs.empty()) {
    return divmod10{*this, BigInt(0L)};
  }

  auto p10 = pow10_limbs(static_cast<size_t>(n));
  auto [q, r] = divmod_limbs(limbs, p10);

  BigInt quot;
  quot.limbs = std::move(q);
  quot.sign = sign;
  quot.normalize();

  BigInt rem;
  rem.limbs = std::move(r);
  rem.sign = sign;
  rem.normalize();

  return divmod10{std::move(quot), std::move(rem)};
}

// Legacy base-10 left shift: multiplies by 10^n
BigInt BigInt::lshift(const int n) const {
  if (is_invalid_sign(sign) || n <= 0 || limbs.empty()) {
    return *this;
  }
  BigInt z;
  z.limbs = mul_limbs(limbs, pow10_limbs(static_cast<size_t>(n)));
  z.sign = sign;
  z.normalize();
  return z;
}

std::unique_ptr<std::vector<uint8_t>> BigInt::numerus_ptr() const {
  return std::make_unique<std::vector<uint8_t>>(getNumerus());
}

int BigInt::operator[](const int i) const {
  return static_cast<int>(getNumerus()[static_cast<size_t>(i)]);
}

void BigInt::set_sign(SIGN x) {
  sign = x;
  if (is_invalid_sign(sign)) {
    limbs.clear();
  } else if (limbs.empty()) {
    sign = POS;
  }
}

BigInt BigInt::abs() const {
  BigInt z = *this;
  if (z.sign == NEG) {
    z.sign = POS;
  }
  return z;
}

SIGN BigInt::get_sign() const { return sign; }

int BigInt::size() const {
  if (is_invalid_sign(sign)) {
    return 0;
  }
  if (limbs.empty()) {
    return 1;
  }
  return static_cast<int>(limbs_to_decimal(limbs).size());
}

size_t BigInt::limb_count() const { return limbs.size(); }

size_t BigInt::bit_length() const {
  if (limbs.empty()) {
    return 0;
  }
  return (limbs.size() - 1) * 64 +
         (64 - static_cast<size_t>(std::countl_zero(limbs.back())));
}

const std::vector<uint64_t> &BigInt::getLimbs() const { return limbs; }

std::ostream &operator<<(std::ostream &out, const BigInt &num) {
  if (num.sign == UNDEFINED) {
    out << "NaN";
    return out;
  }
  if (num.sign == _NULL) {
    out << "_NULL";
    return out;
  }
  if (num.limbs.empty()) {
    out << '0';
    return out;
  }
  if (num.sign == NEG) {
    out << '-';
  }
  out << limbs_to_decimal(num.limbs);
  return out;
}

void BigInt::insert(const uint8_t &val, const int &ix) {
  auto digits = getNumerus();
  digits.insert(digits.begin() + ix, val);
  setNumerus(digits);
}

BigInt internal::BigIntHelper::vadd(const BigInt &x, const BigInt &y) {
  BigInt z;
  z.limbs = add_limbs(x.limbs, y.limbs);
  z.sign = POS;
  z.normalize();
  return z;
}

std::string BigInt::to_string() const {
  if (sign == UNDEFINED) {
    return "NaN";
  }
  if (sign == _NULL) {
    return "_NULL";
  }
  if (limbs.empty()) {
    return "0";
  }
  std::string dec = limbs_to_decimal(limbs);
  if (sign == NEG) {
    return "-" + dec;
  }
  return dec;
}

void BigInt::print() const { std::cout << *this << "\n"; }

BigInt internal::BigIntHelper::vsub(const BigInt &x, const BigInt &y) {
  BigInt z;
  if (compare_limbs(x.limbs, y.limbs) < 0) {
    z.limbs = sub_limbs(y.limbs, x.limbs);
  } else {
    z.limbs = sub_limbs(x.limbs, y.limbs);
  }
  z.sign = POS;
  z.normalize();
  return z;
}

BigInt internal::BigIntHelper::vmult(const BigInt &x, const BigInt &y) {
  if (is_invalid_sign(x.sign) || is_invalid_sign(y.sign)) {
    return BigInt("NaN");
  }
  if (x.limbs.empty() || y.limbs.empty()) {
    return BigInt(0L);
  }

  BigInt z;
  z.limbs = mul_limbs(x.limbs, y.limbs);
  z.sign = POS;
  z.normalize();
  return z;
}

BigInt &BigInt::operator+=(const BigInt &num) {
  if (this->sign == UNDEFINED || num.sign == UNDEFINED) {
    this->sign = UNDEFINED;
    this->limbs.clear();
    return *this;
  }
  if (this->sign == _NULL || num.sign == _NULL) {
    this->sign = _NULL;
    this->limbs.clear();
    return *this;
  }
  if (num.limbs.empty()) {
    return *this;
  }
  if (this->limbs.empty()) {
    *this = num;
    return *this;
  }

  if (this->sign == num.sign) {
    add_assign_limbs(this->limbs, num.limbs);
    normalize();
    return *this;
  }

  const int cmp = compare_limbs(this->limbs, num.limbs);
  if (cmp == 0) {
    this->limbs.clear();
    this->sign = POS;
    return *this;
  }
  if (cmp > 0) {
    sub_assign_limbs(this->limbs, num.limbs);
    normalize();
    return *this;
  }
  this->limbs = sub_limbs(num.limbs, this->limbs);
  this->sign = num.sign;
  normalize();
  return *this;
}

BigInt &BigInt::operator-=(const BigInt &num) {
  if (this->sign == UNDEFINED || num.sign == UNDEFINED) {
    this->sign = UNDEFINED;
    this->limbs.clear();
    return *this;
  }
  if (this->sign == _NULL || num.sign == _NULL) {
    this->sign = _NULL;
    this->limbs.clear();
    return *this;
  }
  if (num.limbs.empty()) {
    return *this;
  }
  if (this->limbs.empty()) {
    this->limbs = num.limbs;
    this->sign = (num.sign == POS) ? NEG : POS;
    normalize();
    return *this;
  }

  const SIGN eff_num_sign = (num.sign == POS) ? NEG : POS;
  if (this->sign == eff_num_sign) {
    add_assign_limbs(this->limbs, num.limbs);
    normalize();
    return *this;
  }

  const int cmp = compare_limbs(this->limbs, num.limbs);
  if (cmp == 0) {
    this->limbs.clear();
    this->sign = POS;
    return *this;
  }
  if (cmp > 0) {
    sub_assign_limbs(this->limbs, num.limbs);
    normalize();
    return *this;
  }
  this->limbs = sub_limbs(num.limbs, this->limbs);
  this->sign = eff_num_sign;
  normalize();
  return *this;
}

BigInt &BigInt::operator*=(const BigInt &num) {
  if (is_invalid_sign(this->sign) || is_invalid_sign(num.sign)) {
    this->sign = UNDEFINED;
    this->limbs.clear();
    return *this;
  }
  if (this->limbs.empty() || num.limbs.empty()) {
    this->limbs.clear();
    this->sign = POS;
    return *this;
  }
  this->limbs = mul_limbs(this->limbs, num.limbs);
  this->sign = (this->sign == num.sign) ? POS : NEG;
  normalize();
  return *this;
}

BigInt &BigInt::operator/=(const BigInt &num) {
  *this = this->div(num).quotient;
  return *this;
}

BigInt &BigInt::operator%=(const BigInt &num) {
  *this = this->div(num).remainder;
  return *this;
}

BigInt BigInt::operator*(const BigInt &num) const {
  if (is_invalid_sign(this->sign) || is_invalid_sign(num.sign)) {
    return BigInt("NaN");
  }
  if (this->limbs.empty() || num.limbs.empty()) {
    return BigInt(0L);
  }
  BigInt z;
  z.limbs = mul_limbs(this->limbs, num.limbs);
  z.sign = (this->sign == num.sign) ? POS : NEG;
  z.normalize();
  return z;
}

bool BigInt::operator!=(const BigInt &num) const { return !(*this == num); }

BigInt &BigInt::operator++() {
  if (is_invalid_sign(sign)) {
    return *this;
  }
  if (limbs.empty()) {
    limbs.push_back(1ULL);
    sign = POS;
    return *this;
  }
  if (sign == POS) {
    add_u64_inplace(limbs, 1ULL);
  } else {
    sub_u64_inplace(limbs, 1ULL);
    normalize();
  }
  return *this;
}

BigInt BigInt::operator++(int) {
  BigInt prev = *this;
  ++(*this);
  return prev;
}

BigInt &BigInt::operator--() {
  if (is_invalid_sign(sign)) {
    return *this;
  }
  if (limbs.empty()) {
    limbs.push_back(1ULL);
    sign = NEG;
    return *this;
  }
  if (sign == NEG) {
    add_u64_inplace(limbs, 1ULL);
  } else {
    sub_u64_inplace(limbs, 1ULL);
    normalize();
  }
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
  if (is_invalid_sign(x.sign) || m <= 0) {
    return result;
  }

  const auto digits = x.getNumerus();
  if (digits.empty()) {
    return result;
  }

  for (int i = static_cast<int>(digits.size()); i > 0; i -= m) {
    const int start = std::max(0, i - m);
    std::vector<uint8_t> part(digits.begin() + start, digits.begin() + i);
    result.emplace_back(part, x.sign);
  }
  std::reverse(result.begin(), result.end());
  return result;
}

divmod10 internal::BigIntHelper::burnikel_ziegler(const BigInt &x,
                                                  const BigInt &y) {
  if (is_invalid_sign(x.sign) || is_invalid_sign(y.sign) || y.limbs.empty()) {
    return divmod10{BigInt("NaN"), BigInt("NaN")};
  }
  if (x.limbs.empty()) {
    return divmod10{BigInt(0L), BigInt(0L)};
  }

  auto [q_limbs, r_limbs] = divmod_limbs(x.limbs, y.limbs);

  BigInt quot;
  quot.limbs = std::move(q_limbs);
  quot.sign = (x.sign == y.sign) ? POS : NEG;
  quot.normalize();

  BigInt rem;
  rem.limbs = std::move(r_limbs);
  rem.sign = x.sign;
  rem.normalize();

  return divmod10{std::move(quot), std::move(rem)};
}

BigInt BigInt::operator/(const long n) const {
  if (is_invalid_sign(sign) || n == 0) {
    return BigInt("NaN");
  }
  if (limbs.empty()) {
    return BigInt(0L);
  }
  const SIGN dsign = (n < 0) ? NEG : POS;
  const uint64_t dmag =
      (n < 0) ? (static_cast<uint64_t>(-(n + 1L)) + 1ULL)
              : static_cast<uint64_t>(n);

  uint64_t rem = 0;
  BigInt quot;
  quot.limbs = div_u64(limbs, dmag, rem);
  quot.sign = (sign == dsign) ? POS : NEG;
  quot.normalize();
  return quot;
}

divmod10 BigInt::div(const BigInt &num) const {
  return internal::BigIntHelper::burnikel_ziegler(*this, num);
}

BigInt BigInt::operator-(const BigInt &num) const {
  BigInt res = *this;
  res -= num;
  return res;
}

BigInt BigInt::shift_n(int m, bool add_to_front) const {
  if (is_invalid_sign(sign) || m <= 0 || add_to_front) {
    return *this;
  }
  return this->lshift(m);
}

BigInt BigInt::operator+(const BigInt &num) const {
  BigInt res = *this;
  res += num;
  return res;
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
