#include "../include/BigInt.hpp"

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <gmpxx.h>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>

namespace {

using Clock = std::chrono::steady_clock;

template <typename T> inline void do_not_optimize(const T &value) {
#if defined(__GNUC__) || defined(__clang__)
  asm volatile("" : : "g"(value) : "memory");
#else
  volatile const T *p = &value;
  (void)p;
#endif
}

std::string make_random_decimal(size_t digits, uint64_t seed) {
  std::mt19937_64 rng(seed);
  std::string s;
  s.reserve(digits);
  s.push_back(static_cast<char>('1' + (rng() % 9)));
  for (size_t i = 1; i < digits; ++i) {
    s.push_back(static_cast<char>('0' + (rng() % 10)));
  }
  return s;
}

// Bit-for-bit verification of BigInt against GMP mpz_class via 64-bit limbs.
void verify_equal(const std::string &name, const BigInt &bi,
                  const mpz_class &gz) {
  const int gsign = mpz_sgn(gz.get_mpz_t());
  if (gsign == 0) {
    if (bi.get_sign() != POS || bi.limb_count() != 0) {
      std::cerr << "MISMATCH in " << name << ": GMP is 0, Numerus has "
                << bi.limb_count() << " limbs\n";
      std::exit(1);
    }
    return;
  }

  const SIGN expected_sign = (gsign < 0) ? NEG : POS;
  if (bi.get_sign() != expected_sign) {
    std::cerr << "SIGN MISMATCH in " << name << "\n";
    std::exit(1);
  }

  const auto &bi_limbs = bi.getLimbs();
  size_t count = 0;
  std::vector<uint64_t> g_limbs(
      (mpz_sizeinbase(gz.get_mpz_t(), 2) + 63) / 64 + 1, 0);
  mpz_export(g_limbs.data(), &count, -1, sizeof(uint64_t), 0, 0,
             gz.get_mpz_t());
  g_limbs.resize(count);

  if (bi_limbs != g_limbs) {
    std::cerr << "VALUE MISMATCH in " << name << " (Numerus limbs="
              << bi_limbs.size() << ", GMP limbs=" << g_limbs.size() << ")\n";
    std::exit(1);
  }
}

struct BenchConfig {
  std::string filter;
  bool csv = false;
  double target_ms = 120.0;
  int min_samples = 5;
  int max_samples = 150;
};

struct TimingStats {
  int samples = 0;
  int iters = 1;
  double min_us = 0.0;
  double median_us = 0.0;
};

template <typename Fn>
TimingStats measure(const BenchConfig &cfg, Fn &&fn) {
  // Warmup
  fn();

  int iters = 1;
  while (true) {
    const auto t0 = Clock::now();
    for (int i = 0; i < iters; ++i) {
      fn();
    }
    const double elapsed_ms =
        std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
    if (elapsed_ms >= 2.0 || iters >= 1000000) {
      break;
    }
    iters *= 2;
  }

  std::vector<double> samples;
  samples.reserve(static_cast<size_t>(cfg.max_samples));
  double total_ms = 0.0;

  for (int s = 0; s < cfg.max_samples; ++s) {
    const auto t0 = Clock::now();
    for (int i = 0; i < iters; ++i) {
      fn();
    }
    const double dur_us =
        std::chrono::duration<double, std::micro>(Clock::now() - t0).count();
    samples.push_back(dur_us / static_cast<double>(iters));
    total_ms += dur_us / 1000.0;
    if (s + 1 >= cfg.min_samples && total_ms >= cfg.target_ms) {
      break;
    }
  }

  std::sort(samples.begin(), samples.end());
  TimingStats st;
  st.samples = static_cast<int>(samples.size());
  st.iters = iters;
  st.min_us = samples.front();
  const size_t mid = samples.size() / 2;
  st.median_us = (samples.size() % 2 == 1)
                     ? samples[mid]
                     : 0.5 * (samples[mid - 1] + samples[mid]);
  return st;
}

std::string format_duration(double us) {
  std::ostringstream oss;
  oss << std::fixed << std::setprecision(2);
  if (us < 1.0) {
    oss << (us * 1000.0) << " ns";
  } else if (us < 1000.0) {
    oss << us << " us";
  } else if (us < 1e6) {
    oss << (us / 1000.0) << " ms";
  } else {
    oss << (us / 1e6) << " s";
  }
  return oss.str();
}

std::string format_ratio(double numerus_us, double gmp_us) {
  std::ostringstream oss;
  oss << std::fixed << std::setprecision(2);
  if (numerus_us <= gmp_us) {
    oss << "Numerus " << (gmp_us / numerus_us) << "x faster";
  } else {
    oss << "GMP " << (numerus_us / gmp_us) << "x faster";
  }
  return oss.str();
}

void print_header(const BenchConfig &cfg) {
  if (cfg.csv) {
    std::cout << "benchmark,digits,numerus_median_us,gmp_median_us,"
                 "numerus_min_us,gmp_min_us,ratio_numerus_over_gmp\n";
    return;
  }
  std::cout << "Numerus (BigInt, base-2^64) vs GMP " << gmp_version << "\n";
  std::cout << std::left << std::setw(36) << "Benchmark" << std::right
            << std::setw(14) << "Numerus" << std::setw(14) << "GMP"
            << std::setw(10) << "N/G" << "   " << std::left << "Comparison\n";
  std::cout << std::string(96, '-') << "\n";
}

void print_section(const std::string &title, const BenchConfig &cfg) {
  if (!cfg.csv) {
    std::cout << "\n[" << title << "]\n";
  }
}

bool should_run(const std::string &name, const BenchConfig &cfg) {
  return cfg.filter.empty() || name.find(cfg.filter) != std::string::npos;
}

template <typename NumerusFn, typename GmpFn>
void run_pair(const std::string &name, size_t digits, const BenchConfig &cfg,
              NumerusFn &&nfn, GmpFn &&gfn) {
  if (!should_run(name, cfg)) {
    return;
  }
  const TimingStats nst = measure(cfg, std::forward<NumerusFn>(nfn));
  const TimingStats gst = measure(cfg, std::forward<GmpFn>(gfn));
  const double ratio = nst.median_us / gst.median_us;

  if (cfg.csv) {
    std::cout << name << "," << digits << "," << std::fixed
              << std::setprecision(3) << nst.median_us << "," << gst.median_us
              << "," << nst.min_us << "," << gst.min_us << "," << ratio << "\n";
    return;
  }

  std::ostringstream ratio_ss;
  ratio_ss << std::fixed << std::setprecision(2) << ratio << "x";

  std::cout << std::left << std::setw(36) << name << std::right
            << std::setw(14) << format_duration(nst.median_us) << std::setw(14)
            << format_duration(gst.median_us) << std::setw(10) << ratio_ss.str()
            << "   " << std::left << format_ratio(nst.median_us, gst.median_us)
            << "\n";
}

void print_usage(const char *prog) {
  std::cout << "Usage: " << prog << " [options]\n"
            << "  --filter <substr>  Run only benchmarks matching substring\n"
            << "  --quick            Shorter measurement window (~30 ms/bench)\n"
            << "  --csv              Output machine-readable CSV\n"
            << "  --help             Show this help message\n";
}

} // namespace

int main(int argc, char **argv) {
  BenchConfig cfg;
  for (int i = 1; i < argc; ++i) {
    std::string arg = argv[i];
    if (arg == "--filter" && i + 1 < argc) {
      cfg.filter = argv[++i];
    } else if (arg == "--quick") {
      cfg.target_ms = 30.0;
      cfg.min_samples = 3;
      cfg.max_samples = 40;
    } else if (arg == "--csv") {
      cfg.csv = true;
    } else if (arg == "--help" || arg == "-h") {
      print_usage(argv[0]);
      return 0;
    } else {
      std::cerr << "Unknown argument: " << arg << "\n";
      print_usage(argv[0]);
      return 1;
    }
  }

  print_header(cfg);

  // --------------------------------------------------------------------------
  // 1. Addition, Subtraction & Pre-increment
  // --------------------------------------------------------------------------
  print_section("Addition & Subtraction", cfg);
  for (size_t d : {100UL, 1000UL, 10000UL, 100000UL}) {
    const std::string sa = make_random_decimal(d, 101 + d);
    const std::string sb = make_random_decimal(d, 202 + d);
    const BigInt na(sa), nb(sb);
    const mpz_class ga(sa), gb(sb);

    verify_equal("add/" + std::to_string(d) + "d", na + nb, ga + gb);
    run_pair(
        "add/" + std::to_string(d) + "d", d, cfg,
        [&]() {
          BigInt c = na + nb;
          do_not_optimize(c);
        },
        [&]() {
          mpz_class c = ga + gb;
          do_not_optimize(c);
        });

    verify_equal("sub/" + std::to_string(d) + "d", na - nb, ga - gb);
    run_pair(
        "sub/" + std::to_string(d) + "d", d, cfg,
        [&]() {
          BigInt c = na - nb;
          do_not_optimize(c);
        },
        [&]() {
          mpz_class c = ga - gb;
          do_not_optimize(c);
        });
  }
  {
    const std::string sx = make_random_decimal(10000, 303);
    BigInt nx(sx);
    mpz_class gx(sx);
    run_pair(
        "pre_inc/10000d", 10000, cfg,
        [&]() {
          ++nx;
          do_not_optimize(nx);
        },
        [&]() {
          ++gx;
          do_not_optimize(gx);
        });
  }

  // --------------------------------------------------------------------------
  // 2. Comparisons (equal worst-case scan)
  // --------------------------------------------------------------------------
  print_section("Comparisons", cfg);
  {
    const std::string sa = make_random_decimal(10000, 401);
    const BigInt na(sa), nb = na;
    const mpz_class ga(sa), gb = ga;
    run_pair(
        "eq_equal/10000d", 10000, cfg,
        [&]() {
          bool eq = (na == nb);
          do_not_optimize(eq);
        },
        [&]() {
          bool eq = (ga == gb);
          do_not_optimize(eq);
        });
    run_pair(
        "lt_equal/10000d", 10000, cfg,
        [&]() {
          bool lt = (na < nb);
          do_not_optimize(lt);
        },
        [&]() {
          bool lt = (ga < gb);
          do_not_optimize(lt);
        });
  }

  // --------------------------------------------------------------------------
  // 3. Multiplication & Squaring
  // --------------------------------------------------------------------------
  print_section("Multiplication & Squaring", cfg);
  for (size_t d : {100UL, 500UL, 1000UL, 4000UL, 10000UL, 25000UL, 100000UL}) {
    const std::string sa = make_random_decimal(d, 501 + d);
    const std::string sb = make_random_decimal(d, 601 + d);
    const BigInt na(sa), nb(sb);
    const mpz_class ga(sa), gb(sb);

    verify_equal("mul/" + std::to_string(d) + "d", na * nb, ga * gb);
    run_pair(
        "mul/" + std::to_string(d) + "d", d, cfg,
        [&]() {
          BigInt c = na * nb;
          do_not_optimize(c);
        },
        [&]() {
          mpz_class c = ga * gb;
          do_not_optimize(c);
        });
  }

  for (size_t d : {40000UL, 100000UL}) {
    const std::string sa = make_random_decimal(d, 701 + d);
    const BigInt na(sa);
    const mpz_class ga(sa);

    verify_equal("sqr/" + std::to_string(d) + "d", na * na, ga * ga);
    run_pair(
        "sqr/" + std::to_string(d) + "d", d, cfg,
        [&]() {
          BigInt c = na * na;
          do_not_optimize(c);
        },
        [&]() {
          mpz_class c = ga * ga;
          do_not_optimize(c);
        });
  }

  {
    const std::string sa = make_random_decimal(100000, 801);
    const std::string sb = make_random_decimal(1000, 802);
    const BigInt na(sa), nb(sb);
    const mpz_class ga(sa), gb(sb);

    verify_equal("mul_unbal/100000d_x_1000d", na * nb, ga * gb);
    run_pair(
        "mul_unbal/100000d_x_1000d", 100000, cfg,
        [&]() {
          BigInt c = na * nb;
          do_not_optimize(c);
        },
        [&]() {
          mpz_class c = ga * gb;
          do_not_optimize(c);
        });
  }

  {
    BenchConfig huge_cfg = cfg;
    huge_cfg.min_samples = 3;
    huge_cfg.max_samples = 7;
    huge_cfg.target_ms = 400.0;

    const std::string sa = make_random_decimal(1000000, 901);
    const std::string sb = make_random_decimal(1000000, 902);
    const BigInt na(sa), nb(sb);
    const mpz_class ga(sa), gb(sb);

    verify_equal("mul/1000000d", na * nb, ga * gb);
    run_pair(
        "mul/1000000d", 1000000, huge_cfg,
        [&]() {
          BigInt c = na * nb;
          do_not_optimize(c);
        },
        [&]() {
          mpz_class c = ga * gb;
          do_not_optimize(c);
        });
  }

  // --------------------------------------------------------------------------
  // 4. Division & Modulo
  // --------------------------------------------------------------------------
  print_section("Division & Modulo", cfg);
  for (size_t d : {1000UL, 100000UL}) {
    const std::string sa = make_random_decimal(d, 1201 + d);
    const BigInt na(sa);
    const mpz_class ga(sa);
    constexpr long div_val = 999999937L;

    verify_equal("div_long/" + std::to_string(d) + "d", na / div_val,
                 ga / div_val);
    run_pair(
        "div_long/" + std::to_string(d) + "d", d, cfg,
        [&]() {
          BigInt q = na / div_val;
          do_not_optimize(q);
        },
        [&]() {
          mpz_class q = ga / div_val;
          do_not_optimize(q);
        });
  }

  for (size_t d : {1000UL, 5000UL, 20000UL, 100000UL}) {
    const std::string sa = make_random_decimal(d, 1301 + d);
    const std::string sb = make_random_decimal(d / 2, 1401 + d);
    const BigInt na(sa), nb(sb);
    const mpz_class ga(sa), gb(sb);

    {
      divmod10 dm = na.div(nb);
      mpz_class gq, gr;
      mpz_tdiv_qr(gq.get_mpz_t(), gr.get_mpz_t(), ga.get_mpz_t(),
                  gb.get_mpz_t());
      verify_equal("divmod_q/" + std::to_string(d) + "d", dm.quotient, gq);
      verify_equal("divmod_r/" + std::to_string(d) + "d", dm.remainder, gr);
    }

    BenchConfig dcfg = cfg;
    if (d >= 100000UL) {
      dcfg.min_samples = 3;
      dcfg.max_samples = 10;
    }

    run_pair(
        "divmod/" + std::to_string(d) + "d_by_" + std::to_string(d / 2) + "d",
        d, dcfg,
        [&]() {
          divmod10 dm = na.div(nb);
          do_not_optimize(dm);
        },
        [&]() {
          mpz_class gq, gr;
          mpz_tdiv_qr(gq.get_mpz_t(), gr.get_mpz_t(), ga.get_mpz_t(),
                      gb.get_mpz_t());
          do_not_optimize(gq);
          do_not_optimize(gr);
        });
  }

  // --------------------------------------------------------------------------
  // 5. Square Root
  // --------------------------------------------------------------------------
  print_section("Square Root", cfg);
  for (size_t d : {100UL, 1000UL, 5000UL, 20000UL, 100000UL}) {
    const std::string sa = make_random_decimal(d, 1501 + d);
    const BigInt na(sa);
    const mpz_class ga(sa);

    {
      BigInt nr = BigInt::sqrt_bigint(na);
      mpz_class gr = sqrt(ga);
      verify_equal("sqrt/" + std::to_string(d) + "d", nr, gr);
    }

    BenchConfig scfg = cfg;
    if (d >= 100000UL) {
      scfg.min_samples = 3;
      scfg.max_samples = 10;
    }

    run_pair(
        "sqrt/" + std::to_string(d) + "d", d, scfg,
        [&]() {
          BigInt r = BigInt::sqrt_bigint(na);
          do_not_optimize(r);
        },
        [&]() {
          mpz_class r = sqrt(ga);
          do_not_optimize(r);
        });
  }

  // --------------------------------------------------------------------------
  // 6. Decimal String Parsing & Formatting
  // --------------------------------------------------------------------------
  print_section("Decimal Conversion (Parse & Format)", cfg);
  for (size_t d : {100UL, 1000UL, 10000UL, 100000UL}) {
    const std::string s = make_random_decimal(d, 1601 + d);
    const BigInt na(s);
    const mpz_class ga(s);

    verify_equal("parse_str/" + std::to_string(d) + "d", na, ga);
    if (na.to_string() != ga.get_str(10)) {
      std::cerr << "TO_STRING MISMATCH at " << d << "d\n";
      return 1;
    }

    run_pair(
        "parse_str/" + std::to_string(d) + "d", d, cfg,
        [&]() {
          BigInt x(s);
          do_not_optimize(x);
        },
        [&]() {
          mpz_class x(s);
          do_not_optimize(x);
        });

    run_pair(
        "to_string/" + std::to_string(d) + "d", d, cfg,
        [&]() {
          std::string out = na.to_string();
          do_not_optimize(out);
        },
        [&]() {
          std::string out = ga.get_str(10);
          do_not_optimize(out);
        });
  }

  {
    BenchConfig huge_cfg = cfg;
    huge_cfg.min_samples = 3;
    huge_cfg.max_samples = 5;
    huge_cfg.target_ms = 400.0;
    const std::string s = make_random_decimal(1000000, 1701);
    run_pair(
        "parse_str/1000000d", 1000000, huge_cfg,
        [&]() {
          BigInt x(s);
          do_not_optimize(x);
        },
        [&]() {
          mpz_class x(s);
          do_not_optimize(x);
        });
  }

  return 0;
}
