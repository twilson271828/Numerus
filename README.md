# Numerus

A C++20 arbitrary-precision signed integer library backed by little-endian base-2^64 limbs (`std::vector<uint64_t>`), featuring automatic dispatch across schoolbook, Karatsuba, and 2-prime Shoup NTT multiplication, Knuth Algorithm D and recursive Burnikel-Ziegler division, precision-doubling integer square root, and divide-and-conquer decimal conversion.

## Internal Representation: What Is a Limb?

In arbitrary-precision arithmetic (terminology popularized by the GNU Multiple Precision library, GMP), a **limb** is a single machine-word "digit" of a multi-precision integer. The name is a playful pun: a large integer is built out of *limbs*, which are much larger than ordinary *digits* (fingers).

Just as an everyday decimal number is written in base 10 using digits `0`–`9`:

```text
12,345 = 5 * 10^0 + 4 * 10^1 + 3 * 10^2 + 2 * 10^3 + 1 * 10^4
```

a `BigInt` in Numerus stores its magnitude in **base 2^64** inside `std::vector<uint64_t> limbs` in **little-endian word order** (`limbs[0]` is the least significant 64-bit word, `limbs.back()` is the most significant):

```text
|x| = limbs[0] * (2^64)^0 + limbs[1] * (2^64)^1 + limbs[2] * (2^64)^2 + ...
```

Each limb holds an unsigned 64-bit value from `0` up to `2^64 - 1 = 18,446,744,073,709,551,615` (roughly `19.266` decimal digits):

* `0` is canonically stored as **0 limbs** (`limbs = {}`, `sign = POS`), requiring zero heap allocations and eliminating `-0`.
* `1` through `2^64 - 1` fit in **1 limb** (e.g., `42` -> `limbs = {42}`).
* `2^64` (`18,446,744,073,709,551,616`) takes **2 limbs**: `limbs = {0, 1}`.
* A 1,000-digit decimal integer takes **52 limbs** (`ceil(1000 / 19.266)`).
* A 1,000,000-digit decimal integer takes **51,905 limbs** (~415 KB).

Numerus enforces a canonical invariant via `normalize()`: trailing zero limbs are always popped (`limbs.back() != 0` whenever non-empty), and zero is always non-negative (`POS`).

### Why Base-2^64 Limbs Instead of Base-10 Digits?

1. **Higher density & fewer loop iterations**: Packing ~19.3 decimal digits into each 8-byte word uses less memory than storing 1 decimal digit per byte and cuts addition/subtraction loop counts by ~19x.
2. **Hardware 64×64 -> 128-bit arithmetic**: Modern 64-bit CPUs multiply two `uint64_t` limbs into a 128-bit product (`unsigned __int128`) in a single hardware instruction, with zero `/ 10` or `% 10` divisions in inner loops. For schoolbook multiplication, ~19.3x fewer words translates to ~370x fewer inner-loop products.
3. **O(1) carries, shifts, and bit sizing**: In little-endian base 2^64, carry propagation simply pushes a new limb onto the back of the vector in amortized `O(1)` time (avoiding `O(N)` front-insertions), `carry = sum >> 64` is a single shift, `BigInt(long)` and `to_long()` are `O(1)`, and `bit_length()` is `O(1)` via `std::countl_zero(limbs.back())`.

## 2-Prime Shoup NTT Multiplication

For very large operands (above `1,600` base-2^64 limbs, or ~30,800 decimal digits), `BigInt` switches from `O(N^1.585)` Karatsuba multiplication to an `O(N log N)` **2-prime Shoup Number Theoretic Transform (NTT)** operating directly on limbs:

1. **Base-2^16 Polynomial Decomposition**: Each 64-bit limb is split into four 16-bit coefficients (`uint16_t`) using bit shifts and masks (no divisions) and zero-padded to a power-of-two length `n`. Integer multiplication then becomes an exact polynomial convolution of these 16-bit sequences.
2. **Two 30-Bit NTT Primes + Garner CRT**: Because 16-bit chunk products can reach `(2^16 - 1)^2 ≈ 4.29e9`—exceeding any single 30-bit prime—the convolution is evaluated modulo two NTT-friendly primes (both with primitive root `G = 3`):
   * `P1 = 998,244,353 = 119 * 2^23 + 1`
   * `P2 = 469,762,049 = 7 * 2^26 + 1`

   Their product `P1 * P2 ≈ 4.69e17 < 2^59` fits inside a standard `uint64_t` and guarantees exact, overflow-free convolution up to transform length `n = 2^23` (~20 million decimal digits per operand; larger inputs recursively split via Karatsuba until subproblems fit). From the two residues `(r1, r2)`, each exact coefficient `c` is recovered via **Garner's Chinese Remainder Theorem (CRT)**:
   ```text
   k = ((r2 - (r1 mod P2)) * inv(P1, P2)) mod P2
   c = r1 + k * P1
   ```
   followed by a single linear `uint64_t` carry-propagation pass that reassembles base-2^64 limbs.
3. **Bit-Reversal-Free DIF + DIT Transforms**: Forward transforms use **Decimation-in-Frequency (DIF)**, pointwise multiplication runs directly in bit-reversed order, and the inverse uses **Decimation-in-Time (DIT)**—eliminating the bit-reversal permutation entirely. When squaring (`a * a`), a fast path skips the second forward transform.
4. **Shoup Modular Multiplication & Parallelism**: To avoid expensive hardware division (`% P`) inside every butterfly, each cached stage root `w` is paired with its precomputed Shoup multiplier `w_prep = floor(w * 2^32 / P)`. Computing `(x * w) mod P` then reduces to division-free integer multiplies, a shift, and a single conditional subtraction:
   ```text
   q = (uint64_t(x) * w_prep) >> 32
   r = uint32_t(x * w - q * P)
   if (r >= P) r -= P
   ```
   All transform buffers use `uint32_t` (halving memory bandwidth compared to `uint64_t`), stage roots are cached per thread, and OpenMP parallelizes butterfly loops when `n >= 16,384`.

## Dependencies

### Required

* **C++20 compiler** with 128-bit integer (`unsigned __int128`) support (GCC 10+ or Clang 10+ on 64-bit Linux).
* **CMake** >= 3.16.
* **Build tool**: Ninja (recommended, used by `buildit.sh`) or GNU Make.
* **OpenMP** (`OpenMP::OpenMP_CXX`) — included with GCC (`libgomp`); for Clang install `libomp-dev`. Used for parallel NTT transforms and `prime_boss`.
* **zlib** (`ZLIB::ZLIB`) — used for compressed prime storage in `prime_boss`.
* **GoogleTest** (`GTest::GTest`) — required to build the `BigIntUnitTest` target.

### Optional

* **Doxygen** (and **Graphviz** `dot` for class/dependency graphs) — required for the `docs` target.
* **GMP** (`libgmp-dev`, providing `gmp.h` and `gmpxx.h`) — optional; enables the `BigIntGmpBenchmark` (`benchmark-gmp`) comparison suite.
* **gcovr** — required only when `-DNUMERUS_ENABLE_COVERAGE=ON` is enabled for the `coverage` target.

### Installing Dependencies (Ubuntu / Debian)

```bash
# Required
sudo apt update
sudo apt install -y build-essential cmake ninja-build zlib1g-dev libgtest-dev

# Optional (documentation & code coverage)
sudo apt install -y doxygen graphviz gcovr
```

## Building

Release mode (`-O3`) is the default when `CMAKE_BUILD_TYPE` is not specified, and code coverage instrumentation is disabled by default.

```bash
cmake -S . -B build -GNinja -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

You can also run `./buildit.sh` for a clean Ninja build from scratch.

### Build Outputs

| Target | Output Path | Description |
|---|---|---|
| `BigInt` | `build/lib/libBigInt.so` | Shared library implementing `BigInt` and NTT utilities |
| `BigIntUnitTest` | `build/testbin/BigIntUnitTest` | GoogleTest unit and regression test suite |
| `BigIntBenchmark` | `build/testbin/BigIntBenchmark` | Standalone C++20 speed benchmark suite |
| `cryptome` | `build/bin/cryptome` | Experimental FFT/BigInt executable |
| `prime_boss` | `build/bin/prime_boss` | Multithreaded segmented prime sieve using `BigInt` and zlib |

## Running Tests

Run `BigIntUnitTest` from `build/testbin` so it can locate the copied `testdata/` directory:

```bash
cd build/testbin && ./BigIntUnitTest
```

## Running Speed Benchmarks

```bash
cmake --build build --target benchmark
```

Or invoke the benchmark binary directly with CLI options:

```bash
./build/testbin/BigIntBenchmark --filter mul/ --quick --csv
```

If `libgmp-dev` is installed, you can also run the side-by-side Numerus vs. GMP benchmark suite:

```bash
cmake --build build --target benchmark-gmp
# Or directly with CLI options:
./build/testbin/BigIntGmpBenchmark --filter mul/ --quick --csv
```

### Benchmark Results: Numerus vs. GMP 6.2.1

Measured in Release mode (`-O3`, OpenMP enabled for large NTTs) on x86-64 Linux with GCC 11.4.0 against GMP 6.2.1 (`mpz_class`). All outputs are verified bit-for-bit against GMP before timing.

| Category | Benchmark | Numerus (Median) | GMP 6.2.1 (Median) | Numerus / GMP |
|---|---|---:|---:|---:|
| **Add / Sub** | `add/100d` / `sub/100d` | 34.5 ns / 38.1 ns | 24.7 ns / 28.0 ns | 1.39x / 1.36x |
| | `add/10000d` / `sub/10000d` | 461 ns / 740 ns | 182 ns / 184 ns | 2.53x / 4.01x |
| | `add/100000d` / `sub/100000d` | 4.57 us / 8.72 us | 1.66 us / 1.61 us | 2.76x / 5.41x |
| | `pre_inc/10000d` (`++x`) | 3.65 ns | 3.19 ns | **1.15x** |
| **Compare** | `eq_equal/10000d` / `lt_equal/10000d` | 157.7 ns / 157.2 ns | 148.8 ns / 148.3 ns | **1.06x** |
| **Multiply** | `mul/100d` / `500d` / `1000d` | 64.1 ns / 619 ns / 2.23 us | 37.4 ns / 393 ns / 1.23 us | 1.57x–1.82x |
| | `mul/4000d` / `10000d` / `25000d` | 24.4 us / 126 us / 603 us | 9.91 us / 35.8 us / 130 us | 2.46x–4.64x |
| | `mul/100000d` | 2.20 ms | 869 us | 2.53x |
| | `sqr/100000d` | 1.25 ms | 614 us | 2.03x |
| | `mul_unbal` (100k x 1k) | 255 us | 118 us | 2.17x |
| | **`mul/1000000d`** | **14.23 ms** | **11.70 ms** | **1.22x** |
| **Division** | `div_long/1000d` / `100000d` | 625 ns / 61.7 us | 172 ns / 15.3 us | 3.63x / 4.04x |
| | `divmod/1000d_by_500d` | 1.56 us | 670 ns | 2.32x |
| | `divmod/5000d_by_2500d` | 36.3 us | 9.37 us | 3.87x |
| | `divmod/20000d_by_10000d` | 372 us | 85.3 us | 4.36x |
| | `divmod/100000d_by_50000d` | 3.86 ms | 864 us | 4.47x |
| **Sqrt** | `sqrt/100d` / `1000d` | 488 ns / 2.82 us | 119 ns / 509 ns | 4.09x / 5.53x |
| | `sqrt/5000d` / `20000d` / `100000d` | 64.2 us / 576 us / 5.17 ms | 4.32 us / 42.6 us / 499 us | 10.4x–14.9x |
| **Decimal** | `parse_str/100d` / `1000d` | 221 ns / 2.66 us | 176 ns / 2.19 us | **1.21x–1.26x** |
| | `parse_str/10000d` / `100000d` / `1000000d` | 95.9 us / 4.89 ms / 72.1 ms | 47.7 us / 1.33 ms / 29.8 ms | 2.01x–3.67x |
| | `to_string/100d` / `10000d` / `100000d` | 440 ns / 491 us / 15.4 ms | 277 ns / 83.6 us / 2.75 ms | 1.59x–5.87x |

## Generating API Documentation (Doxygen)

```bash
cmake --build build --target docs
```

HTML documentation (with MathJax formulas) is written to `build/docs/html/index.html`.

## Code Coverage (Optional)

Enable `NUMERUS_ENABLE_COVERAGE` in a Debug build, run the unit tests, and generate the HTML coverage report with `gcovr`:

```bash
cmake -S . -B build-cov -GNinja -DCMAKE_BUILD_TYPE=Debug -DNUMERUS_ENABLE_COVERAGE=ON
cmake --build build-cov
(cd build-cov/testbin && ./BigIntUnitTest)
cmake --build build-cov --target coverage
```

## References

### Multi-Precision Foundations and Classical Algorithms

- **Knuth Algorithm D and Classical Arithmetic**: Donald E. Knuth, *The Art of Computer Programming, Volume 2: Seminumerical Algorithms*, 3rd ed., Addison-Wesley, 1997 — Section 4.3.1 (The Classical Algorithms, including Algorithm M for schoolbook multiplication and Algorithm D for multi-limb division).
- **Comprehensive Integer Arithmetic and Radix Conversion**: Richard P. Brent and Paul Zimmermann, *Modern Computer Arithmetic*, Cambridge University Press, 2010 — Chapter 1 (Integer Arithmetic, including schoolbook, Karatsuba, FFT/NTT multiplication, recursive division, square root, and Section 1.7 Radix Conversion for divide-and-conquer decimal parsing and formatting).
- **Limb Representation Conventions**: Torbjörn Granlund and the GMP Development Team, *GNU Multiple Precision Arithmetic Library (GMP) Manual* — Nomenclature and Types / Algorithms, https://gmplib.org/manual/.

### Fast Multiplication (Karatsuba and 2-Prime Shoup NTT)

- **Karatsuba Multiplication**: Anatolii A. Karatsuba and Yuri P. Ofman, "Multiplication of Many-Digital Numbers by Automatic Computers", *Doklady Akademii Nauk SSSR*, 145(2):293–294, 1962.
- **Cooley-Tukey DIT and Gentleman-Sande DIF Transforms**:
  - James W. Cooley and John W. Tukey, "An Algorithm for the Machine Calculation of Complex Fourier Series", *Mathematics of Computation*, 19(90):297–301, 1965.
  - W. Morven Gentleman and Gordon Sande, "Fast Fourier Transforms: For Fun and Profit", *Proceedings of the AFIPS Fall Joint Computer Conference*, 29:563–578, 1966 (pairing DIF forward with DIT inverse eliminates bit-reversal permutation).
- **Number Theoretic Transform (NTT)**: John M. Pollard, "The Fast Fourier Transform in a Finite Field", *Mathematics of Computation*, 25(114):365–374, 1971.
- **FFT-Based Large-Integer Multiplication**: Arnold Schönhage and Volker Strassen, "Schnelle Multiplikation großer Zahlen", *Computing*, 7:281–292, 1971.
- **Shoup Modular Multiplication for NTT Butterflies**: David Harvey, "Faster Arithmetic for Number-Theoretic Transforms", *Journal of Symbolic Computation*, 60:113–119, 2014 (analyzing the precomputed modular multiplication technique introduced by Victor Shoup in NTL).
- **Garner Chinese Remainder Theorem (CRT)**: Harvey L. Garner, "The Residue Number System", *IRE Transactions on Electronic Computers*, EC-8(2):140–147, 1959.

### Sub-Quadratic Division & Square Root

- **Recursive Burnikel-Ziegler Division**: Christoph Burnikel and Joachim Ziegler, "Fast Recursive Division", *Research Report MPI-I-98-1-022*, Max-Planck-Institut für Informatik, October 1998 (Algorithms 1–3: `D_2n/1n`, `D_3n/2n`, and general `r`-by-`s` limb division).
- **Precision-Doubling Integer Square Root (`sqrt_bigint`)**:
  - Mark Dickinson, "Exact Integer Square Root" (CPython `math.isqrt` algorithm and correctness proof in CPython `Modules/mathmodule.c`, Python 3.8+).
  - Paul Zimmermann, "Karatsuba Square Root", *INRIA Research Report RR-3805*, November 1999.
