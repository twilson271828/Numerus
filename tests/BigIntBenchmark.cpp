#include "../include/BigInt.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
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
  // First digit non-zero
  s.push_back(static_cast<char>('1' + (rng() % 9)));
  for (size_t i = 1; i < digits; ++i) {
    s.push_back(static_cast<char>('0' + (rng() % 10)));
  }
  return s;
}

struct BenchConfig {
  std::string filter;
  bool csv = false;
  double target_ms = 150.0;
  int min_samples = 5;
  int max_samples = 200;
};

struct BenchResult {
  std::string name;
  size_t digits = 0;
  int samples = 0;
  int iters_per_sample = 1;
  double min_us = 0.0;
  double median_us = 0.0;
  double mean_us = 0.0;
};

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

std::string format_throughput(double median_us) {
  if (median_us <= 0.0) {
    return "inf ops/s";
  }
  const double ops = 1e6 / median_us;
  std::ostringstream oss;
  oss << std::fixed << std::setprecision(2);
  if (ops >= 1e6) {
    oss << (ops / 1e6) << " Mops/s";
  } else if (ops >= 1e3) {
    oss << (ops / 1e3) << " Kops/s";
  } else {
    oss << ops << " ops/s";
  }
  return oss.str();
}

template <typename Fn>
BenchResult run_bench(const std::string &name, size_t digits,
                      const BenchConfig &cfg, Fn &&fn) {
  BenchResult r;
  r.name = name;
  r.digits = digits;

  // Warmup (also primes NTT root caches and pow10 caches)
  fn();

  // Calibrate iterations per sample so each sample takes >= ~2 ms (or 1 iter
  // for slow operations)
  int iters = 1;
  while (true) {
    const auto t0 = Clock::now();
    for (int i = 0; i < iters; ++i) {
      fn();
    }
    const auto t1 = Clock::now();
    const double elapsed_ms =
        std::chrono::duration<double, std::milli>(t1 - t0).count();
    if (elapsed_ms >= 2.0 || iters >= 1000000) {
      break;
    }
    iters *= 2;
  }

  std::vector<double> sample_us;
  sample_us.reserve(static_cast<size_t>(cfg.max_samples));
  double total_ms = 0.0;

  for (int s = 0; s < cfg.max_samples; ++s) {
    const auto t0 = Clock::now();
    for (int i = 0; i < iters; ++i) {
      fn();
    }
    const auto t1 = Clock::now();
    const double dur_us =
        std::chrono::duration<double, std::micro>(t1 - t0).count();
    sample_us.push_back(dur_us / static_cast<double>(iters));
    total_ms += dur_us / 1000.0;
    if (s + 1 >= cfg.min_samples && total_ms >= cfg.target_ms) {
      break;
    }
  }

  std::sort(sample_us.begin(), sample_us.end());
  r.samples = static_cast<int>(sample_us.size());
  r.iters_per_sample = iters;
  r.min_us = sample_us.front();
  const size_t mid = sample_us.size() / 2;
  r.median_us = (sample_us.size() % 2 == 1)
                    ? sample_us[mid]
                    : 0.5 * (sample_us[mid - 1] + sample_us[mid]);
  r.mean_us = std::accumulate(sample_us.begin(), sample_us.end(), 0.0) /
              static_cast<double>(sample_us.size());
  return r;
}

void print_header(const BenchConfig &cfg) {
  if (cfg.csv) {
    std::cout << "benchmark,digits,samples,iters,min_us,median_us,mean_us\n";
    return;
  }
  std::cout << std::left << std::setw(42) << "Benchmark" << std::right
            << std::setw(12) << "Median" << std::setw(12) << "Min"
            << std::setw(12) << "Mean" << std::setw(15) << "Throughput"
            << std::setw(10) << "Samples" << "\n";
  std::cout << std::string(103, '-') << "\n";
}

void print_section(const std::string &title, const BenchConfig &cfg) {
  if (!cfg.csv) {
    std::cout << "\n[" << title << "]\n";
  }
}

void print_result(const BenchResult &r, const BenchConfig &cfg) {
  if (cfg.csv) {
    std::cout << r.name << "," << r.digits << "," << r.samples << ","
              << r.iters_per_sample << "," << std::fixed << std::setprecision(3)
              << r.min_us << "," << r.median_us << "," << r.mean_us << "\n";
    return;
  }
  std::cout << std::left << std::setw(42) << r.name << std::right
            << std::setw(12) << format_duration(r.median_us) << std::setw(12)
            << format_duration(r.min_us) << std::setw(12)
            << format_duration(r.mean_us) << std::setw(15)
            << format_throughput(r.median_us) << std::setw(10) << r.samples
            << "\n";
}

bool should_run(const std::string &name, const BenchConfig &cfg) {
  return cfg.filter.empty() || name.find(cfg.filter) != std::string::npos;
}

template <typename Fn>
void maybe_run(const std::string &name, size_t digits, const BenchConfig &cfg,
               Fn &&fn) {
  if (!should_run(name, cfg)) {
    return;
  }
  BenchResult res = run_bench(name, digits, cfg, std::forward<Fn>(fn));
  print_result(res, cfg);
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
    BigInt a(make_random_decimal(d, 101 + d));
    BigInt b(make_random_decimal(d, 202 + d));

    maybe_run("add/" + std::to_string(d) + "d", d, cfg, [&]() {
      BigInt c = a + b;
      do_not_optimize(c);
    });
    maybe_run("add_assign/" + std::to_string(d) + "d", d, cfg, [&]() {
      BigInt c = a;
      c += b;
      do_not_optimize(c);
    });
    maybe_run("sub/" + std::to_string(d) + "d", d, cfg, [&]() {
      BigInt c = a - b;
      do_not_optimize(c);
    });
  }
  {
    BigInt x(make_random_decimal(10000, 303));
    maybe_run("pre_inc/10000d", 10000, cfg, [&]() {
      ++x;
      do_not_optimize(x);
    });
  }

  // --------------------------------------------------------------------------
  // 2. Comparisons (worst-case equal scan)
  // --------------------------------------------------------------------------
  print_section("Comparisons", cfg);
  {
    BigInt a(make_random_decimal(10000, 401));
    BigInt b = a;
    maybe_run("eq_equal/10000d", 10000, cfg, [&]() {
      bool eq = (a == b);
      do_not_optimize(eq);
    });
    maybe_run("lt_equal/10000d", 10000, cfg, [&]() {
      bool lt = (a < b);
      do_not_optimize(lt);
    });
  }

  // --------------------------------------------------------------------------
  // 3. Multiplication (Schoolbook -> Karatsuba -> 2-Prime NTT)
  // --------------------------------------------------------------------------
  print_section("Multiplication (Schoolbook -> Karatsuba -> NTT)", cfg);
  for (size_t d : {100UL, 500UL, 1000UL, 4000UL, 10000UL, 25000UL, 100000UL}) {
    BigInt a(make_random_decimal(d, 501 + d));
    BigInt b(make_random_decimal(d, 601 + d));

    maybe_run("mul/" + std::to_string(d) + "d", d, cfg, [&]() {
      BigInt c = a * b;
      do_not_optimize(c);
    });
  }

  // Squaring fast-path vs general multiply
  for (size_t d : {40000UL, 100000UL}) {
    BigInt a(make_random_decimal(d, 701 + d));
    maybe_run("sqr/" + std::to_string(d) + "d", d, cfg, [&]() {
      BigInt c = a * a;
      do_not_optimize(c);
    });
  }

  // Unbalanced multiply
  {
    BigInt a(make_random_decimal(100000, 801));
    BigInt b(make_random_decimal(1000, 802));
    maybe_run("mul_unbalanced/100000d_x_1000d", 100000, cfg, [&]() {
      BigInt c = a * b;
      do_not_optimize(c);
    });
  }

  // 1,000,000-digit multiplication (fewer samples so total suite stays fast)
  {
    BenchConfig huge_cfg = cfg;
    huge_cfg.min_samples = 3;
    huge_cfg.max_samples = 5;
    huge_cfg.target_ms = 500.0;
    BigInt a(make_random_decimal(1000000, 901));
    BigInt b(make_random_decimal(1000000, 902));
    maybe_run("mul/1000000d", 1000000, huge_cfg, [&]() {
      BigInt c = a * b;
      do_not_optimize(c);
    });
  }

  // Karatsuba vs NTT crossover inspection (around 30,800d / 1600 limbs)
  print_section("Karatsuba vs NTT Crossover", cfg);
  for (size_t d : {20000UL, 35000UL, 60000UL, 100000UL}) {
    BigInt a(make_random_decimal(d, 1001 + d));
    BigInt b(make_random_decimal(d, 1101 + d));
    maybe_run("karatsuba_only/" + std::to_string(d) + "d", d, cfg, [&]() {
      BigInt c = internal::BigIntHelper::karatsuba(a, b);
      do_not_optimize(c);
    });
    maybe_run("auto_dispatch/" + std::to_string(d) + "d", d, cfg, [&]() {
      BigInt c = a * b;
      do_not_optimize(c);
    });
  }

  // --------------------------------------------------------------------------
  // 4. Division & Modulo (Single-Limb + Knuth Algorithm D)
  // --------------------------------------------------------------------------
  print_section("Division & Modulo", cfg);
  for (size_t d : {1000UL, 100000UL}) {
    BigInt a(make_random_decimal(d, 1201 + d));
    maybe_run("div_long/" + std::to_string(d) + "d", d, cfg, [&]() {
      BigInt q = a / 999999937L;
      do_not_optimize(q);
    });
  }
  for (size_t d : {1000UL, 5000UL, 20000UL}) {
    BigInt a(make_random_decimal(d, 1301 + d));
    BigInt b(make_random_decimal(d / 2, 1401 + d));
    maybe_run("div_knuth/" + std::to_string(d) + "d_by_" +
                  std::to_string(d / 2) + "d",
              d, cfg, [&]() {
                divmod10 dm = a.div(b);
                do_not_optimize(dm);
              });
  }

  // --------------------------------------------------------------------------
  // 5. Square Root (Bit-Level Newton)
  // --------------------------------------------------------------------------
  print_section("Square Root (Newton)", cfg);
  for (size_t d : {100UL, 1000UL, 5000UL, 20000UL}) {
    BigInt a(make_random_decimal(d, 1501 + d));
    maybe_run("sqrt/" + std::to_string(d) + "d", d, cfg, [&]() {
      BigInt r = BigInt::sqrt_bigint(a);
      do_not_optimize(r);
    });
  }

  // --------------------------------------------------------------------------
  // 6. Decimal String Parsing & Formatting
  // --------------------------------------------------------------------------
  print_section("Decimal Conversion (Parse & Format)", cfg);
  for (size_t d : {100UL, 1000UL, 10000UL, 100000UL}) {
    std::string s = make_random_decimal(d, 1601 + d);
    BigInt a(s);
    maybe_run("parse_str/" + std::to_string(d) + "d", d, cfg, [&]() {
      BigInt x(s);
      do_not_optimize(x);
    });
    maybe_run("to_string/" + std::to_string(d) + "d", d, cfg, [&]() {
      std::string out = a.to_string();
      do_not_optimize(out);
    });
  }
  {
    BenchConfig huge_cfg = cfg;
    huge_cfg.min_samples = 3;
    huge_cfg.max_samples = 5;
    huge_cfg.target_ms = 500.0;
    std::string s = make_random_decimal(1000000, 1701);
    maybe_run("parse_str/1000000d", 1000000, huge_cfg, [&]() {
      BigInt x(s);
      do_not_optimize(x);
    });
  }

  return 0;
}
