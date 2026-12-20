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

int main(int argc, char **argv) {

  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}
