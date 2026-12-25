#include "../include/BigInt.hpp"
#include <fstream>
#include <gtest/gtest.h>
#include <limits>
#include <sstream>

class BigIntTest : public ::testing::Test {
public:
  void SetUp() override {
    // long constructors

    zero_long = BigInt(0);
    pi_long = BigInt(314159);
    mpi_long = BigInt(-314159);

    // string constructors
    nan1 = BigInt("NaN");
    nan2 = BigInt("32$$%");
    nan3 = BigInt("%");

    c0 = BigInt("0");
    e = BigInt("271828");
    pi = BigInt("314159");
    me = BigInt("-271828");
    mpi = BigInt("-314159");
  }
  void TearDown() override {}

  BigInt zero_long;
  BigInt pi_long;
  BigInt mpi_long;
  BigInt empty;
  BigInt nan1;
  BigInt nan2;
  BigInt nan3;
  BigInt c0;
  BigInt e;
  BigInt pi;
  BigInt me;
  BigInt mpi;
};

TEST_F(BigIntTest, LongConstructorTests) {
  EXPECT_EQ(zero_long, c0);
  EXPECT_EQ(pi_long, pi);
  EXPECT_EQ(mpi_long, mpi);
}
#if 0
TEST_F(BigIntTest, print_numerus) {
  BigInt z("271828");
  z.print();
}
#endif
TEST_F(BigIntTest, ConstructorTests) {

  BigInt z1("NaN");
  BigInt z2("32$$%");

  BigInt z3("271828");
  BigInt z4("-271828");

  BigInt z5("0");
  BigInt z6("+314159");
  BigInt z7("+-314159");
  BigInt z8("-+314159");
  BigInt z9("&");
  BigInt z10("&&3434324");

  EXPECT_EQ(z1, nan1);
  EXPECT_EQ(z2, nan1);
  EXPECT_EQ(z2.get_sign(), UNDEFINED);
  EXPECT_EQ(z1.get_sign(), UNDEFINED);
  EXPECT_EQ(z9, nan1);
  EXPECT_EQ(z9.get_sign(), UNDEFINED);

  EXPECT_EQ(z10, nan1);
  EXPECT_EQ(z10.get_sign(), UNDEFINED);

  EXPECT_EQ(z3, e);
  EXPECT_EQ(z4, me);
  EXPECT_EQ(z5, c0);
  EXPECT_EQ(z6, pi);
  EXPECT_EQ(z7, nan1);
  EXPECT_EQ(z8, nan1);
}

TEST_F(BigIntTest, Get_Numerus) {
  BigInt z1("271828");
  std::vector<uint8_t> v1 = {2, 7, 1, 8, 2, 8};
  EXPECT_EQ(z1.getNumerus(), v1);
}

TEST_F(BigIntTest, OstreamOperator) {

  std::ostringstream oss;
  BigInt z;
  std::vector<uint8_t> v1 = {0, 0, 0, 2, 7, 1, 8, 2, 8};
  z.setNumerus(v1);
  z.set_sign(POS);
  oss << z;
  EXPECT_EQ(oss.str(), "271828");

  oss.str(""); // Clear the stream
  BigInt zempty;
  std::vector<uint8_t> vempty;
  zempty.setNumerus(vempty);
  oss << zempty;
  EXPECT_EQ(oss.str(), "_NULL");

  oss.str(""); // Clear the stream
  oss << e;
  EXPECT_EQ(oss.str(), "271828");

  oss.str(""); // Clear the stream
  oss << pi;
  EXPECT_EQ(oss.str(), "314159");

  oss.str(""); // Clear the stream
  oss << me;
  EXPECT_EQ(oss.str(), "-271828");

  oss.str(""); // Clear the stream
  oss << mpi;
  EXPECT_EQ(oss.str(), "-314159");

  oss.str("");
  oss << nan1;
  EXPECT_EQ(oss.str(), "NaN");

  oss.str("");
  oss << nan2;
  EXPECT_EQ(oss.str(), "NaN");

  oss.str("");
  oss << empty;
  EXPECT_EQ(oss.str(), "_NULL");

  oss.str("");
  oss << BigInt("0");
  EXPECT_EQ(oss.str(), "0");
}

TEST_F(BigIntTest, TrimZerosTests) {
  BigInt z("000271828");
  BigInt z1("271828");
  BigInt z2 = z.trim_zeros();
  EXPECT_EQ(z1, z2);

  BigInt z3;
  BigInt z4 = z3.trim_zeros();
  EXPECT_EQ(z4, z3);

  BigInt z5("5");
  BigInt z6 = z5.trim_zeros();
  EXPECT_EQ(z5, z6);
}

class SSATest : public ::testing::Test {
protected:
  // Helper to read the 3-line format: A, B, Expected
  struct TestCase {
    std::string a_str;
    std::string b_str;
    std::string expected_str;
  };

  TestCase loadTestCase(const std::string &filename) {
    std::ifstream file(filename);
    if (!file.is_open()) {
      throw std::runtime_error("Could not open test file: " + filename);
    }

    TestCase tc;
    std::getline(file, tc.a_str);
    std::getline(file, tc.b_str);
    std::getline(file, tc.expected_str);
    return tc;
  }
};
TEST_F(SSATest, MultiplicationTests) {
  TestCase tc = loadTestCase("testdata/test1_ss_1000000_digits.txt");

  BigInt expected(tc.expected_str);
  BigInt result =
      internal::BigIntHelper::Schonhage_Strassen(tc.a_str, tc.b_str);
  EXPECT_EQ(result, expected);
}

TEST_F(BigIntTest, KaratsubaTest) {
  BigInt z1("271828453454345545545545");
  BigInt z2("314159453453523442343");

  BigInt truth1("85397478370333732998963744994908858288011935");
  BigInt result = internal::BigIntHelper::karatsuba(z1, z2);
  EXPECT_EQ(result, truth1);
}

TEST_F(BigIntTest, vmultTest) {
  BigInt z1("271828453454345545545545");
  BigInt z2("314159453453523442343");

  BigInt z3 = internal::BigIntHelper::vmult(z1, z2);
  BigInt truth1("85397478370333732998963744994908858288011935");
  EXPECT_EQ(z3, truth1);
}

TEST_F(BigIntTest, MultiplicationTests) {

  BigInt z4("342324327857925787589237572785283797852743784278437472438234432472"
            "24378437892347984378947894378439423789423789423789");
  BigInt z5("234893209423904767780099988797989666766767876767768768");
  BigInt z6 = z4 * z5;
  BigInt truth2("80409660034429199036781231753460873169288338489255348146549014"
                "57889010849276590692709724780423965243729299801473633750753659"
                "491030666477046084629010259749637957910421952");

  EXPECT_EQ(z6, truth2);

  BigInt z7("271828453454345545545545");
  BigInt z8("314159453453523442343");
  BigInt z9 = z7 * z8;
  BigInt truth3("85397478370333732998963744994908858288011935");
  EXPECT_EQ(z9, truth3);

  BigInt z10("-271828453454345545545545");
  BigInt z11("314159453453523442343");
  BigInt z12 = z10 * z11;
  BigInt truth4("-85397478370333732998963744994908858288011935");
  EXPECT_EQ(z12, truth4);

  BigInt z13("-271828453454345545545545");
  BigInt z14("-314159453453523442343");
  BigInt z15 = z13 * z14;
  BigInt truth5("85397478370333732998963744994908858288011935");
  EXPECT_EQ(z15, truth5);

  BigInt z16("535344");
  BigInt z17("42323");
  BigInt truth6("22657364112");
  BigInt z18 = z16 * z17;
  EXPECT_EQ(z18, truth6);

  BigInt z19;
  BigInt z20;
  BigInt z21 = z19 * z20;
  EXPECT_EQ(z21, nan1);

  BigInt z22("0");
  BigInt z23("0");
  BigInt z24 = z22 * z23;
  EXPECT_EQ(z24, c0);

  BigInt z25(0);
  BigInt z26(5);
  BigInt z27 = z25 * z26;
  EXPECT_EQ(z27, c0);

  BigInt z28(34242);
  BigInt z29(432546366);
  BigInt z30 = z28 * z29;
  EXPECT_EQ(z30, BigInt("14811252664572"));
}

TEST_F(BigIntTest, DivisionTests) {
  BigInt x("7294372378472835723758");
  BigInt y("2568");

  divmod10 z = x.div(y);
  BigInt truth_quotient("2840487686321197711");
  BigInt truth_remainder("1910");

  EXPECT_EQ(z.quotient, truth_quotient);
  EXPECT_EQ(z.remainder, truth_remainder);
}

TEST_F(BigIntTest, LEQ) {
  // n == m
  BigInt e("271828");
  BigInt pi("314159");

  BigInt me("-271828");
  BigInt mpi("-314159");

  bool t1 = e <= pi;
  EXPECT_EQ(t1, 1);

  bool t2 = pi <= e;
  EXPECT_EQ(t2, 0);

  bool t3 = me <= mpi;
  EXPECT_EQ(t3, 0);

  bool t4 = mpi <= me;
  EXPECT_EQ(t4, 1);

  bool t5 = e <= e;
  EXPECT_EQ(t5, 1);

  bool t6 = e <= me;
  EXPECT_EQ(t6, 0);

  bool t7 = me <= e;
  EXPECT_EQ(t7, 1);

  // n > m
  BigInt pipi("-314159654");

  bool t8 = pipi <= mpi;
  EXPECT_EQ(t8, 1);

  bool t9 = pi <= e;
  EXPECT_EQ(t9, 0);

  bool t10 = e <= pi;
  EXPECT_EQ(t10, 1);
}

TEST_F(BigIntTest, GEQ) {
  // n == m
  BigInt e("271828");
  BigInt pi("314159");

  BigInt me("-271828");
  BigInt mpi("-314159");

  bool t1 = e >= pi;
  EXPECT_EQ(t1, 0);

  bool t2 = pi >= e;
  EXPECT_EQ(t2, 1);

  bool t3 = me >= mpi;
  EXPECT_EQ(t3, 1);

  bool t4 = mpi >= me;
  EXPECT_EQ(t4, 0);

  bool t5 = e >= e;
  EXPECT_EQ(t5, 1);

  bool t6 = e >= me;
  EXPECT_EQ(t6, 1);

  bool t7 = me >= e;
  EXPECT_EQ(t7, 0);

  // n > m
  BigInt pipi("-314159654");

  bool t8 = pipi >= mpi;
  EXPECT_EQ(t8, 0);

  bool t9 = pi >= e;
  EXPECT_EQ(t9, 1);

  bool t10 = e >= pi;
  EXPECT_EQ(t10, 0);

  BigInt z1("0");
  z1.set_sign(NEG);
  BigInt z2(0);
  z2.set_sign(NEG);
  bool t11 = z1 >= z2;
  EXPECT_EQ(t11, 1);
}

TEST_F(BigIntTest, LT) {
  // n == m
  BigInt e("271828");
  BigInt pi("314159");

  BigInt me("-271828");
  BigInt mpi("-314159");

  bool t1 = e < pi;
  EXPECT_EQ(t1, 1);

  bool t2 = pi < e;
  EXPECT_EQ(t2, 0);

  bool t3 = me < mpi;
  EXPECT_EQ(t3, 0);

  bool t4 = mpi < me;
  EXPECT_EQ(t4, 1);

  bool t5 = e < e;
  EXPECT_EQ(t5, 0);

  bool t6 = e < me;
  EXPECT_EQ(t6, 0);

  bool t7 = me < e;
  EXPECT_EQ(t7, 1);

  // n > m
  BigInt pipi("-314159654");

  bool t8 = pipi < mpi;
  EXPECT_EQ(t8, 1);

  bool t9 = pi < e;
  EXPECT_EQ(t9, 0);

  bool t10 = e < pi;
  EXPECT_EQ(t10, 1);

  BigInt z1;
  BigInt z2("0");
  bool t11 = z1 < z2;
  EXPECT_EQ(t11, false);
}

TEST_F(BigIntTest, GT) {
  // n == m
  BigInt e("271828");
  BigInt pi("314159");

  BigInt me("-271828");
  BigInt mpi("-314159");

  bool t1 = e > pi;
  EXPECT_EQ(t1, 0);

  bool t2 = pi > e;
  EXPECT_EQ(t2, 1);

  bool t3 = me > mpi;
  EXPECT_EQ(t3, 1);

  bool t4 = mpi > me;
  EXPECT_EQ(t4, 0);

  bool t5 = e > e;
  EXPECT_EQ(t5, 0);

  bool t6 = e > me;
  EXPECT_EQ(t6, 1);

  bool t7 = me > e;
  EXPECT_EQ(t7, 0);

  // n > m
  BigInt pipi("-314159654");

  bool t8 = pipi > mpi;
  EXPECT_EQ(t8, 0);

  bool t9 = pi > e;
  EXPECT_EQ(t9, 1);

  bool t10 = e > pi;
  EXPECT_EQ(t10, 0);
}

TEST_F(BigIntTest, EqualityTests) {
  EXPECT_EQ(e, e);
  EXPECT_NE(e, pi);
}

TEST_F(BigIntTest, NotEqual) {

  BigInt pi("314159");
  BigInt e("271828");

  bool t1 = e != pi;
  EXPECT_EQ(t1, 1);

  bool t2 = e != e;
  EXPECT_EQ(t2, 0);
}
// Demonstrate some basic assertions.
TEST_F(BigIntTest, AdditionTests) {

  BigInt z1("4535435723");
  BigInt z2("34355");
  BigInt mz1("-4535435723");
  BigInt mz2("-34355");

  // x > 0, y > 0
  BigInt truth1("4535470078");
  EXPECT_EQ(z1 + z2, truth1);

  // x < 0, y < 0
  BigInt truth2("-4535470078");
  EXPECT_EQ(mz1 + mz2, truth2);

  // x > 0, y < 0
  BigInt truth3("4535401368");
  EXPECT_EQ(z1 + mz2, truth3);

  // x < 0, y > 0
  BigInt truth4("-4535401368");
  EXPECT_EQ(mz1 + z2, truth4);

  BigInt truth6("0");
  EXPECT_EQ(z1 + mz1, truth6);
}

TEST_F(BigIntTest, shift_n_Test) {

  BigInt z("271828");
  BigInt z3a("000271828");
  BigInt z3b("271828000");
  BigInt z_add_3_to_front = z.shift_n(3, true);
  BigInt z_add_3_to_rear = z.shift_n(3);
  EXPECT_EQ(z3a, z_add_3_to_front);
  EXPECT_EQ(z3b, z_add_3_to_rear);
}

TEST_F(BigIntTest, split_it_tests) {

  BigInt z("6789424643665457123213125523442134324234242352342380724234242");
  split c1 = z.split_it(6);
  BigInt zleft("6789424643665457123213125523442134324234242352342380724");
  BigInt zright("234242");
  BigInt nan("NaN");
  EXPECT_EQ(c1.xleft, zleft);
  EXPECT_EQ(c1.xright, zright);
  split c2 = z.split_it(62);
  EXPECT_EQ(c2.xleft, nan);
  EXPECT_EQ(c2.xright, nan);
}

TEST_F(BigIntTest, SliceTests) {

  BigInt z("6789353555355553535353553535");
  BigInt zslice1("67893535553");
  BigInt z1 = z.slice(0, 10);
  EXPECT_EQ(zslice1, z1);
  BigInt z2 = z.slice(-1, -1);
  EXPECT_EQ(z2.get_sign(), UNDEFINED);

  BigInt z3 = z.slice(5, 5);
  EXPECT_EQ(z3, BigInt("5"));

  BigInt z4 = z.slice(0, 1000);
  EXPECT_EQ(z4.get_sign(), UNDEFINED);

  BigInt z5 = z.slice(27, 34);
  EXPECT_EQ(z5.get_sign(), UNDEFINED);

  BigInt z6 = z.slice(27, 28);
  EXPECT_EQ(z6.get_sign(), UNDEFINED);

  BigInt z7 = z.slice(z.size() - 1, z.size() - 1);
  EXPECT_EQ(z7, BigInt("5"));

  BigInt z9 = z.slice(34, 27);
  EXPECT_EQ(z9.get_sign(), UNDEFINED);
  EXPECT_EQ(z9, BigInt("NaN"));
}

TEST_F(BigIntTest, SubtractionTests) {

  BigInt z1("4324432423432");
  BigInt mz1("-4324432423432");
  BigInt eight("8");
  BigInt three("3");
  BigInt mthree("-3");

  BigInt z2("23245");
  BigInt mz2("-23245");

  // x > y, x > 0, y>0
  BigInt truth1("4324432400187");
  EXPECT_EQ(z1 - z2, truth1);

  // x > y, x> 0,y < 0
  BigInt truth2("4324432446677");
  EXPECT_EQ(z1 - mz2, truth2);

  // x > y, x < 0,y < 0
  BigInt truth3("4324432400187");
  EXPECT_EQ(mz2 - mz1, truth3);

  // x < y, x < 0, y < 0
  BigInt truth4("-4324432400187");
  EXPECT_EQ(mz1 - mz2, truth4);

  // x < y, x > 0,y > 0
  BigInt truth5("-4324432400187");
  EXPECT_EQ(z2 - z1, truth5);

  BigInt truth6("0");
  EXPECT_EQ(z2 - z2, truth6);

  BigInt truth8("5");
  EXPECT_EQ(eight - three, truth8);

  BigInt truth9("11");
  EXPECT_EQ(eight - mthree, truth9);

  BigInt truth10;
  BigInt z3;
  EXPECT_EQ(z3 - BigInt("-11"), truth10);
}

TEST_F(BigIntTest, PreIncrementTest) {

  BigInt z("234324324234");
  ++z;
  BigInt truth("234324324235");
  EXPECT_EQ(z, truth);
}

TEST_F(BigIntTest, PreDecrementTest) {
  BigInt z("234324324234");
  --z;
  BigInt truth("234324324233");
  EXPECT_EQ(z, truth);
}

TEST_F(BigIntTest, GetNumerusPtrTest) {

  BigInt z("234324324234");
  std::unique_ptr<std::vector<uint8_t>> v = z.numerus_ptr();
  std::vector<uint8_t> v1 = {2, 3, 4, 3, 2, 4, 3, 2, 4, 2, 3, 4};
  EXPECT_EQ(*v, v1);
}

// ============================================================================
// Regression tests for Step 1 bug fixes
// ============================================================================

TEST_F(BigIntTest, RegressionMultiplicationSignsAndConst) {
  const BigInt pos("271828453454345545545545");
  const BigInt neg("-314159453453523442343");
  const BigInt expected_neg("-85397478370333732998963744994908858288011935");
  const BigInt expected_pos("85397478370333732998963744994908858288011935");

  // Previously POS * NEG returned POS due to duplicated condition in operator*
  EXPECT_EQ(pos * neg, expected_neg);
  EXPECT_EQ(neg * pos, expected_neg);
  EXPECT_EQ(neg * neg, BigInt("98696162194216562343991349512644445329649"));
  EXPECT_EQ(pos * BigInt("314159453453523442343"), expected_pos);
  EXPECT_EQ(pos * BigInt(0), BigInt(0));
  EXPECT_EQ(neg * BigInt(0), BigInt(0));
  EXPECT_EQ(BigInt(0) * neg, BigInt(0));
}

TEST_F(BigIntTest, RegressionSubtractionAllSignCombinations) {
  BigInt a("4324432423432");
  BigInt b("23245");
  BigInt ma("-4324432423432");
  BigInt mb("-23245");

  // Previously (-a) - (+b) fell through to an empty branch and returned _NULL
  EXPECT_EQ(ma - b, BigInt("-4324432446677"));
  EXPECT_EQ(mb - a, BigInt("-4324432446677"));
  EXPECT_EQ(BigInt("-5") - BigInt("3"), BigInt("-8"));
  EXPECT_EQ(BigInt("0") - BigInt("42"), BigInt("-42"));
  EXPECT_EQ(BigInt("0") - BigInt("-42"), BigInt("42"));
  EXPECT_EQ(BigInt("-42") - BigInt("0"), BigInt("-42"));
  EXPECT_EQ(BigInt("NaN") - BigInt("1"), BigInt("NaN"));
  EXPECT_EQ(BigInt("1") - BigInt("NaN"), BigInt("NaN"));
}

TEST_F(BigIntTest, RegressionAdditionEdgeCases) {
  EXPECT_EQ(BigInt("99999999999999999999") + BigInt("1"),
            BigInt("100000000000000000000"));
  EXPECT_EQ(BigInt("-99999999999999999999") + BigInt("-1"),
            BigInt("-100000000000000000000"));
  EXPECT_EQ(BigInt("0005") + BigInt("0003"), BigInt("8"));
  EXPECT_EQ(BigInt("-0") + BigInt("0"), BigInt("0"));
  EXPECT_EQ(BigInt("NaN") + BigInt("1"), BigInt("NaN"));
  EXPECT_EQ(BigInt() + BigInt("1"), BigInt());
}

TEST_F(BigIntTest, RegressionDivisionAndModulo) {
  // Previously operator/ called divmod(to_long()) (a base-10 shift!)
  EXPECT_EQ(BigInt(100) / BigInt(2), BigInt(50));
  EXPECT_EQ(BigInt(100) / 2L, BigInt(50));
  EXPECT_EQ(BigInt(100) / BigInt(50), BigInt(2));
  EXPECT_EQ(BigInt(999) / BigInt(10), BigInt(99));
  EXPECT_EQ(BigInt(999) % BigInt(10), BigInt(9));

  // Large divisor exceeding LONG_MAX (previously overflowed to_long())
  BigInt big_a("1234567890123456789012345678901234567890");
  BigInt big_b("98765432109876543210987654321");
  divmod10 dm = big_a.div(big_b);
  EXPECT_EQ(dm.quotient, BigInt("12499999886"));
  EXPECT_EQ(dm.remainder, BigInt("9259259400925925941327160484"));
  EXPECT_EQ(dm.quotient * big_b + dm.remainder, big_a);
  EXPECT_EQ(big_a / big_b, dm.quotient);
  EXPECT_EQ(big_a % big_b, dm.remainder);

  // Signed division & modulo (C++ truncate-toward-zero semantics)
  EXPECT_EQ(BigInt(-7) / BigInt(2), BigInt(-3));
  EXPECT_EQ(BigInt(-7) % BigInt(2), BigInt(-1));
  EXPECT_EQ(BigInt(7) / BigInt(-2), BigInt(-3));
  EXPECT_EQ(BigInt(7) % BigInt(-2), BigInt(1));
  EXPECT_EQ(BigInt(-7) / BigInt(-2), BigInt(3));
  EXPECT_EQ(BigInt(-7) % BigInt(-2), BigInt(-1));

  // Divisor > dividend
  EXPECT_EQ(BigInt(5) / BigInt(10), BigInt(0));
  EXPECT_EQ(BigInt(5) % BigInt(10), BigInt(5));
  EXPECT_EQ(BigInt(-5) / BigInt(10), BigInt(0));
  EXPECT_EQ(BigInt(-5) % BigInt(10), BigInt(-5));

  // Division by zero returns NaN instead of crashing
  EXPECT_EQ(BigInt(42) / BigInt(0), BigInt("NaN"));
  EXPECT_EQ(BigInt(42) % BigInt(0), BigInt("NaN"));
}

TEST_F(BigIntTest, RegressionSqrtBigInt) {
  EXPECT_EQ(BigInt::sqrt_bigint(BigInt(0)), BigInt(0));
  EXPECT_EQ(BigInt::sqrt_bigint(BigInt(1)), BigInt(1));
  EXPECT_EQ(BigInt::sqrt_bigint(BigInt(2)), BigInt(1));
  EXPECT_EQ(BigInt::sqrt_bigint(BigInt(3)), BigInt(1));
  EXPECT_EQ(BigInt::sqrt_bigint(BigInt(4)), BigInt(2));
  EXPECT_EQ(BigInt::sqrt_bigint(BigInt(8)), BigInt(2));
  EXPECT_EQ(BigInt::sqrt_bigint(BigInt(9)), BigInt(3));
  EXPECT_EQ(BigInt::sqrt_bigint(BigInt(99)), BigInt(9));
  EXPECT_EQ(BigInt::sqrt_bigint(BigInt(100)), BigInt(10));
  EXPECT_EQ(BigInt::sqrt_bigint(BigInt(101)), BigInt(10));
  EXPECT_EQ(BigInt::sqrt_bigint(BigInt("1000000000000000000000000")),
            BigInt("1000000000000"));

  BigInt big("1234567890123456789012345678901234567890");
  BigInt r = BigInt::sqrt_bigint(big);
  EXPECT_LE(r * r, big);
  EXPECT_GT((r + BigInt(1)) * (r + BigInt(1)), big);

  EXPECT_EQ(BigInt::sqrt_bigint(BigInt(-4)), BigInt("NaN"));
  EXPECT_EQ(BigInt::sqrt_bigint(BigInt("NaN")), BigInt("NaN"));
}

TEST_F(BigIntTest, RegressionZeroLeadingZerosAndNaNComparisons) {
  // Previously OOB reads in trim_zeros() and operator<<
  BigInt all_zeros;
  all_zeros.setNumerus({0, 0, 0});
  all_zeros.set_sign(POS);
  BigInt trimmed = all_zeros.trim_zeros();
  EXPECT_EQ(trimmed, BigInt(0));
  EXPECT_EQ(trimmed.size(), 1);

  std::ostringstream oss;
  oss << all_zeros;
  EXPECT_EQ(oss.str(), "0");

  // Negative zero normalization
  BigInt neg_zero("-0");
  EXPECT_EQ(neg_zero, BigInt(0));
  EXPECT_EQ(neg_zero.to_string(), "0");
  oss.str("");
  oss << neg_zero;
  EXPECT_EQ(oss.str(), "0");

  // Leading zeros must not break ordering
  EXPECT_TRUE(BigInt("0001") < BigInt("99"));
  EXPECT_TRUE(BigInt("000271828") == BigInt("271828"));

  // NaN comparisons must all be false
  BigInt nan("NaN");
  BigInt five("5");
  EXPECT_FALSE(nan < five);
  EXPECT_FALSE(nan <= five);
  EXPECT_FALSE(nan > five);
  EXPECT_FALSE(nan >= five);
  EXPECT_FALSE(five < nan);
  EXPECT_FALSE(five <= nan);
  EXPECT_FALSE(five > nan);
  EXPECT_FALSE(five >= nan);
}

TEST_F(BigIntTest, RegressionLongLimitsAndConversions) {
  const long lmin = std::numeric_limits<long>::min();
  const long lmax = std::numeric_limits<long>::max();

  BigInt bmin(lmin);
  BigInt bmax(lmax);

  EXPECT_EQ(bmin.to_long(), lmin);
  EXPECT_EQ(bmax.to_long(), lmax);
  EXPECT_EQ(bmin.to_string(), std::to_string(lmin));
  EXPECT_EQ(bmax.to_string(), std::to_string(lmax));

  BigInt neg("-123456789");
  EXPECT_EQ(neg.to_long(), -123456789L);
  EXPECT_EQ(neg.to_string(), "-123456789");

  EXPECT_EQ(BigInt("NaN").to_string(), "NaN");
  EXPECT_EQ(BigInt().to_string(), "_NULL");
}

TEST_F(BigIntTest, RegressionDivmodSplitKaratsubaAndSSA) {
  // Previously divmod wrote out-of-bounds at quotient[d]
  divmod10 s1 = BigInt("123456789").divmod(4);
  EXPECT_EQ(s1.quotient, BigInt("12345"));
  EXPECT_EQ(s1.remainder, BigInt("6789"));

  divmod10 s2 = BigInt("100005").divmod(4);
  EXPECT_EQ(s2.quotient, BigInt("10"));
  EXPECT_EQ(s2.remainder, BigInt("5"));

  // split_number when size is exact multiple of m (previously prepended NaN)
  auto parts = internal::BigIntHelper::split_number(BigInt("12345678"), 4);
  ASSERT_EQ(parts.size(), 2u);
  EXPECT_EQ(parts[0], BigInt("1234"));
  EXPECT_EQ(parts[1], BigInt("5678"));

  // Karatsuba with negative numbers and leading zeros
  EXPECT_EQ(internal::BigIntHelper::karatsuba(BigInt("-123456789012"),
                                              BigInt("987654321098")),
            BigInt("-121932631136585886175176"));
  EXPECT_EQ(internal::BigIntHelper::karatsuba(BigInt("0"), BigInt("999999999")),
            BigInt(0));

  // Schonhage_Strassen with signed & invalid strings
  EXPECT_EQ(internal::BigIntHelper::Schonhage_Strassen("-12345", "67890"),
            BigInt("-838102050"));
  EXPECT_EQ(internal::BigIntHelper::Schonhage_Strassen("-12345", "-67890"),
            BigInt("838102050"));
  EXPECT_EQ(internal::BigIntHelper::Schonhage_Strassen("0", "987654321"),
            BigInt(0));
  EXPECT_EQ(internal::BigIntHelper::Schonhage_Strassen("abc", "123"),
            BigInt("NaN"));
}

TEST_F(BigIntTest, RegressionIncrementDecrementChaining) {
  BigInt z(-1);
  EXPECT_EQ(++z, BigInt(0));
  EXPECT_EQ(++z, BigInt(1));
  EXPECT_EQ(z++, BigInt(1));
  EXPECT_EQ(z, BigInt(2));
  EXPECT_EQ(--z, BigInt(1));
  EXPECT_EQ(z--, BigInt(1));
  EXPECT_EQ(z, BigInt(0));
  EXPECT_EQ(--z, BigInt(-1));
}

// ============================================================================
// Step 2: Base-2^64 limb storage, Knuth D, Karatsuba, and D&C decimal tests
// ============================================================================

TEST_F(BigIntTest, Base64LimbBoundariesAndBitLength) {
  BigInt zero(0);
  EXPECT_EQ(zero.limb_count(), 0u);
  EXPECT_EQ(zero.bit_length(), 0u);

  BigInt one(1);
  EXPECT_EQ(one.limb_count(), 1u);
  EXPECT_EQ(one.bit_length(), 1u);

  // 2^64 - 1 and 2^64
  BigInt max64("18446744073709551615");
  BigInt pow64("18446744073709551616");
  EXPECT_EQ(max64.limb_count(), 1u);
  EXPECT_EQ(max64.bit_length(), 64u);
  EXPECT_EQ(pow64.limb_count(), 2u);
  EXPECT_EQ(pow64.bit_length(), 65u);

  // Carry & borrow across 64-bit limb boundary via ++ / --
  BigInt x = max64;
  EXPECT_EQ(++x, pow64);
  EXPECT_EQ(x.limb_count(), 2u);
  EXPECT_EQ(--x, max64);
  EXPECT_EQ(x.limb_count(), 1u);

  // Negative limb boundary carry & borrow
  BigInt neg_pow64("-18446744073709551616");
  BigInt neg_max64("-18446744073709551615");
  BigInt nx = neg_pow64;
  EXPECT_EQ(++nx, neg_max64);
  EXPECT_EQ(nx.limb_count(), 1u);
  EXPECT_EQ(--nx, neg_pow64);
  EXPECT_EQ(nx.limb_count(), 2u);

  // 2^128 - 1 + 1 == 2^128
  BigInt max128("340282366920938463463374607431768211455");
  BigInt pow128("340282366920938463463374607431768211456");
  EXPECT_EQ(max128.limb_count(), 2u);
  EXPECT_EQ(max128.bit_length(), 128u);
  EXPECT_EQ(max128 + BigInt(1), pow128);
  EXPECT_EQ(pow128.limb_count(), 3u);
  EXPECT_EQ(pow128.bit_length(), 129u);
  EXPECT_EQ(pow128 - BigInt(1), max128);
}

TEST_F(BigIntTest, CompoundAssignmentAndSelfAliasing) {
  BigInt a("123456789012345678901234567890");
  BigInt b("98765432109876543210");

  BigInt x = a;
  x += b;
  EXPECT_EQ(x, a + b);
  x -= b;
  EXPECT_EQ(x, a);

  x *= b;
  EXPECT_EQ(x, a * b);
  x /= b;
  EXPECT_EQ(x, a);

  BigInt y = a;
  y %= b;
  EXPECT_EQ(y, a % b);

  // Self-aliasing checks
  BigInt s("9876543210123456789012345");
  BigInt s2 = s;
  s2 += s2;
  EXPECT_EQ(s2, s * BigInt(2));

  BigInt s3 = s;
  s3 *= s3;
  EXPECT_EQ(s3, s * s);

  BigInt s4 = s;
  s4 /= s4;
  EXPECT_EQ(s4, BigInt(1));

  BigInt s5 = s;
  s5 %= s5;
  EXPECT_EQ(s5, BigInt(0));

  BigInt s6 = s;
  s6 -= s6;
  EXPECT_EQ(s6, BigInt(0));
}

TEST_F(BigIntTest, KnuthAlgorithmDAddBackAndEdgeCases) {
  // Exact Knuth D6 add-back trigger: v = 2^63 * B^2 + (B - 1), q_true = B - 2,
  // trial qhat = B - 1 overshoots by 1 and requires adding v back.
  BigInt u("57896044618658097708646941636650613545057379988137387275104095401008896671744");
  BigInt v("3138550867693340381917894711603833208069624466305726808063");
  divmod10 dm = u.div(v);
  EXPECT_EQ(dm.quotient, BigInt("18446744073709551614"));
  EXPECT_EQ(dm.remainder, BigInt("3138550867693340381917894711603833208069624466305726808062"));
  EXPECT_EQ(dm.quotient * v + dm.remainder, u);

  // Non-zero normalization shift (shift = 63: MSB of top limb is bit 0)
  BigInt v_shift63 = BigInt("340282366920938463463374607431768211456") + BigInt(123456789L);
  BigInt u_shift63 = v_shift63 * BigInt("99999999999999999999999999999") + BigInt(42L);
  divmod10 dm2 = u_shift63.div(v_shift63);
  EXPECT_EQ(dm2.quotient, BigInt("99999999999999999999999999999"));
  EXPECT_EQ(dm2.remainder, BigInt(42L));

  // Large 1500-digit / 700-digit division identity
  std::string sa(1500, '7');
  std::string sb(700, '3');
  sa[0] = '9';
  sb[0] = '4';
  BigInt big_u(sa);
  BigInt big_v(sb);
  divmod10 dm3 = big_u.div(big_v);
  EXPECT_EQ(dm3.quotient * big_v + dm3.remainder, big_u);
  EXPECT_GE(dm3.remainder, BigInt(0));
  EXPECT_LT(dm3.remainder, big_v);
}

TEST_F(BigIntTest, LargeKaratsubaUnbalancedAndDecimalRoundTrip) {
  // Exceeds the 32-limb (~615 decimal digits) Karatsuba threshold & D&C decimal threshold
  std::string s1 = "1" + std::string(1000, '0') + "9" + std::string(500, '0') + "7";
  BigInt b1(s1);
  EXPECT_EQ(b1.to_string(), s1);

  std::string s2;
  s2.reserve(1000);
  for (int i = 0; i < 1000; ++i) {
    s2.push_back(static_cast<char>('1' + (i % 9)));
  }
  BigInt b2(s2);
  EXPECT_EQ(b2.to_string(), s2);

  // Balanced Karatsuba (> 50 limbs x 50 limbs) verified by division round-trip
  BigInt prod_bal = b1 * b2;
  EXPECT_EQ(prod_bal / b2, b1);
  EXPECT_EQ(prod_bal % b2, BigInt(0));
  EXPECT_EQ(prod_bal / b1, b2);
  EXPECT_EQ(prod_bal % b1, BigInt(0));

  // Unbalanced Karatsuba (2000 digits x 700 digits)
  std::string s_long(2000, '8');
  std::string s_short(700, '6');
  BigInt blong(s_long);
  BigInt bshort(s_short);
  BigInt prod_unbal = blong * bshort;
  EXPECT_EQ(prod_unbal / bshort, blong);
  EXPECT_EQ(prod_unbal % bshort, BigInt(0));

  // Large Newton sqrt (> 400 digits)
  BigInt r = BigInt::sqrt_bigint(prod_bal);
  EXPECT_LE(r * r, prod_bal);
  EXPECT_GT((r + BigInt(1)) * (r + BigInt(1)), prod_bal);
}

TEST_F(BigIntTest, NttMultiplicationCrossCheckAndParallel) {
  // 35,000-digit operands (~1,816 base-2^64 limbs) exceed NTT_THRESHOLD (1600 limbs)
  constexpr size_t k_ntt = 35000;
  std::string sa, sb;
  sa.reserve(k_ntt);
  sb.reserve(k_ntt);
  for (size_t i = 0; i < k_ntt; ++i) {
    sa.push_back(static_cast<char>('1' + ((i * 7 + 3) % 9)));
    sb.push_back(static_cast<char>('1' + ((i * 5 + 1) % 9)));
  }

  BigInt a(sa);
  BigInt b(sb);

  // operator* uses 2-prime limb NTT; BigIntHelper::karatsuba uses pure Karatsuba
  BigInt prod_ntt = a * b;
  BigInt prod_karat = internal::BigIntHelper::karatsuba(a, b);
  EXPECT_EQ(prod_ntt, prod_karat);

  // Squaring fast-path (single forward NTT per prime)
  BigInt sq_ntt = a * a;
  BigInt sq_karat = internal::BigIntHelper::karatsuba(a, a);
  EXPECT_EQ(sq_ntt, sq_karat);

  // Signed NTT multiplication
  BigInt neg_a("-" + sa);
  EXPECT_EQ(neg_a * b, BigInt("-" + prod_ntt.to_string()));
  EXPECT_EQ(neg_a * BigInt("-" + sb), prod_ntt);

  // Worst-case all-9s carry propagation: (10^k - 1)^2 = 10^(2k) - 2*10^k + 1
  BigInt nines(std::string(k_ntt, '9'));
  BigInt expected_sq(std::string(k_ntt - 1, '9') + "8" +
                     std::string(k_ntt - 1, '0') + "1");
  EXPECT_EQ(nines * nines, expected_sq);

  // Unbalanced huge multiplication (80,000 digits x 35,000 digits)
  std::string sc(80000, '7');
  sc[0] = '9';
  BigInt c(sc);
  BigInt prod_unbal = c * a;
  EXPECT_EQ(prod_unbal / a, c);
  EXPECT_EQ(prod_unbal % a, BigInt(0));

  // Exercise OpenMP parallel NTT path (100k-digit all-9s)
  constexpr size_t k_big = 100000;
  BigInt big_nines(std::string(k_big, '9'));
  BigInt expected_big_sq(std::string(k_big - 1, '9') + "8" +
                         std::string(k_big - 1, '0') + "1");
  EXPECT_EQ(big_nines * big_nines, expected_big_sq);
}

TEST_F(BigIntTest, PrecisionDoublingSqrtAdversarialAndLarge) {
  auto verify_exact = [](const BigInt &r) {
    const BigInt sq = r * r;
    const BigInt one(1L);
    if (sq > BigInt(0L)) {
      EXPECT_EQ(BigInt::sqrt_bigint(sq - one), r - one);
    }
    EXPECT_EQ(BigInt::sqrt_bigint(sq), r);
    EXPECT_EQ(BigInt::sqrt_bigint(sq + one), r);
    const BigInt next_sq = (r + one) * (r + one);
    EXPECT_EQ(BigInt::sqrt_bigint(next_sq - one), r);
    EXPECT_EQ(BigInt::sqrt_bigint(next_sq), r + one);
  };

  // 64-bit boundary cases above double's 53-bit significand
  verify_exact(BigInt(134217728L));              // 2^27 (sq = 2^54)
  verify_exact(BigInt(4294967295L));             // 2^32 - 1 (sq = 2^64 - 2^33 + 1)
  verify_exact(BigInt(4294967296L));             // 2^32 (sq = 2^64, crosses to 2 limbs)
  EXPECT_EQ(BigInt::sqrt_bigint(BigInt("18446744073709551615")),
            BigInt(4294967295L));                // UINT64_MAX
  EXPECT_EQ(BigInt::sqrt_bigint(BigInt("18446744073709551616")),
            BigInt(4294967296L));                // 2^64

  // Powers of 2 across limb boundaries: 2^(2k) - 1, 2^(2k), 2^(2k) + 1
  BigInt pow2(1L);
  for (int k = 1; k <= 160; ++k) {
    pow2 = pow2 + pow2; // 2^k
    if (k <= 20 || (k % 16 == 0) || (k % 32 == 1) || (k % 32 == 31)) {
      verify_exact(pow2);
      verify_exact(pow2 - BigInt(1L));
    }
  }

  // Adversarial multi-limb roots (all-9s and structured digits) up to 10,000d (20,000d squares)
  for (size_t digits : {50UL, 200UL, 1000UL, 5000UL, 10000UL}) {
    BigInt all_nines(std::string(digits, '9'));
    verify_exact(all_nines);

    std::string pat;
    pat.reserve(digits);
    for (size_t i = 0; i < digits; ++i) {
      pat.push_back(static_cast<char>('1' + ((i * 7 + 2) % 9)));
    }
    verify_exact(BigInt(pat));
  }

  // Invalid inputs
  EXPECT_EQ(BigInt::sqrt_bigint(BigInt()), BigInt("NaN"));
  EXPECT_EQ(BigInt::sqrt_bigint(BigInt("NaN")), BigInt("NaN"));
  EXPECT_EQ(BigInt::sqrt_bigint(BigInt("-18446744073709551616")), BigInt("NaN"));
}

TEST_F(BigIntTest, BurnikelZieglerDivisionAdversarialAndLarge) {
  auto verify_div = [](const BigInt &u, const BigInt &d) {
    divmod10 dm = u.div(d);
    EXPECT_EQ(dm.quotient * d + dm.remainder, u);
    EXPECT_LT(dm.remainder.abs(), d.abs());
    if (dm.remainder != BigInt(0L)) {
      EXPECT_EQ(dm.remainder.get_sign(), u.get_sign());
    }
  };

  auto make_pat = [](size_t digits, int mult, int offset) {
    std::string s;
    s.reserve(digits);
    for (size_t i = 0; i < digits; ++i) {
      s.push_back(static_cast<char>('1' + ((i * mult + offset) % 9)));
    }
    return BigInt(s);
  };

  // Multi-level BZ recursion (1 level, multi-block t > 2, Karatsuba, and NTT-backed)
  verify_div(make_pat(4000, 7, 1), make_pat(2000, 3, 2));
  verify_div(make_pat(10000, 5, 3), make_pat(3500, 7, 4));
  verify_div(make_pat(40000, 3, 5), make_pat(20000, 5, 1));
  verify_div(make_pat(80000, 7, 2), make_pat(35000, 3, 6));

  // Adversarial all-9s / power-of-10 patterns triggering a1 == b1 and overshoot add-backs
  BigInt d_adv = BigInt("1" + std::string(2500, '0')) +
                 BigInt(std::string(1250, '9'));
  BigInt u_adv(std::string(5000, '9'));
  verify_div(u_adv, d_adv);

  // Exact multiple, multiple - 1, and multiple + 1 for > 2,000d divisor
  BigInt d_exact = make_pat(2500, 7, 3);
  BigInt q_exact = make_pat(2600, 5, 1);
  BigInt prod = d_exact * q_exact;
  {
    divmod10 dm = prod.div(d_exact);
    EXPECT_EQ(dm.quotient, q_exact);
    EXPECT_EQ(dm.remainder, BigInt(0L));
  }
  {
    divmod10 dm = (prod - BigInt(1L)).div(d_exact);
    EXPECT_EQ(dm.quotient, q_exact - BigInt(1L));
    EXPECT_EQ(dm.remainder, d_exact - BigInt(1L));
  }
  {
    divmod10 dm = (prod + BigInt(1L)).div(d_exact);
    EXPECT_EQ(dm.quotient, q_exact);
    EXPECT_EQ(dm.remainder, BigInt(1L));
  }

  // Signed Burnikel-Ziegler division
  BigInt pos_u = make_pat(6000, 7, 1);
  BigInt pos_d = make_pat(2500, 3, 4);
  BigInt neg_u = BigInt(0L) - pos_u;
  BigInt neg_d = BigInt(0L) - pos_d;
  verify_div(neg_u, pos_d);
  verify_div(pos_u, neg_d);
  verify_div(neg_u, neg_d);

  // 100,000-digit decimal round-trip (exercises Burnikel-Ziegler in to_string())
  std::string s100k = "9" + std::string(33333, '0') + "123456789" +
                      std::string(33333, '9') + "7" + std::string(33323, '0') +
                      "3";
  BigInt b100k(s100k);
  EXPECT_EQ(b100k.to_string(), s100k);
}

int main(int argc, char **argv) {

  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}
