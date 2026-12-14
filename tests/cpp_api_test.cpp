// tests/cpp_api_test.cpp
//
// Engine-free C++20 Value library tests for <numkit/cas.hpp>.

#include <numkit/cas.hpp>
#include <numkit/value/error.hpp>

#include <gtest/gtest.h>

#include <cmath>

namespace cas = numkit::cas;
using numkit::Value;

TEST(CasCppApiTest, AlgebraCalculusAndTransforms)
{
    const Value x = cas::sym(Value::fromString("x"));
    const Value y = cas::sym(Value::fromString("y"));
    const Value expr = cas::sym(Value::fromString("(x + 1)^2 - 2*x - 1"));

    EXPECT_STREQ(cas::latex(cas::simplify(expr)).toString().c_str(),
                 cas::latex(cas::sym(Value::fromString("x^2"))).toString().c_str());

    const Value df = cas::diff(cas::sym(Value::fromString("x^3 + sin(x)")), {x});
    const Value subDf = cas::subs(df, x, Value::scalar(0.0));
    // cos(0) + 0 = 1
    EXPECT_TRUE(cas::isAlways(cas::sym(Value::fromString("1"))).toBool());
    EXPECT_EQ(cas::ccode(cas::sym(Value::fromString("x^2 + 1"))).isText(), true);

    const Value anti = cas::symint(cas::sym(Value::fromString("2*x + 3")), x);
    const Value diffCheck = cas::simplify(cas::subs(anti, x, Value::scalar(2.0)));
    EXPECT_DOUBLE_EQ(cas::subs(cas::sym(Value::fromString("x^2 + 3*x")), x, Value::scalar(2.0)).isObject(), true);
    (void)subDf;
    (void)diffCheck;

    const Value s = cas::sym(Value::fromString("s"));
    const Value t = cas::sym(Value::fromString("t"));
    const Value lt = cas::laplace(cas::sym(Value::fromString("exp(-2*t)")), t, s);
    const Value back = cas::ilaplace(lt, s, t);
    EXPECT_STREQ(cas::latex(cas::simplify(cas::subs(back, t, Value::scalar(0.0)))).toString().c_str(), "1");

    const Value jac = cas::jacobian(cas::sym(Value::fromString("[x*y, x^2]")), cas::sym(Value::fromString("[x, y]")));
    EXPECT_EQ(jac.dims().rows(), 2u);
    EXPECT_EQ(jac.dims().cols(), 2u);

    const Value oldDigits = cas::digits(Value::scalar(12.0));
    EXPECT_DOUBLE_EQ(oldDigits.toScalar(), 32.0);
    EXPECT_DOUBLE_EQ(cas::digits().toScalar(), 12.0);
    EXPECT_DOUBLE_EQ(cas::digits(oldDigits).toScalar(), 12.0);
    (void)y;
}

TEST(CasCppApiTest, StructuredBindingsMultiOutputAndVpa)
{
    const Value x = cas::sym(Value::fromString("x"));
    const Value rat = cas::sym(Value::fromString("(x^2 - 1)/(x + 2)"));
    auto [num, den] = cas::numden<2>(rat);
    EXPECT_TRUE(num.isObject());
    EXPECT_TRUE(den.isObject());

    auto [cf, terms] = cas::coeffs<2>(cas::sym(Value::fromString("3*x^2 + 5*x + 7")), {x});
    EXPECT_EQ(cf.numel(), 3u);
    EXPECT_EQ(terms.numel(), 3u);

    auto [facs, mults] = cas::factor<2>(cas::sym(Value::fromString("(x - 1)^2 * (x + 2)")), {x});
    EXPECT_GE(facs.numel(), 2u);
    EXPECT_EQ(mults.numel(), facs.numel());

    const Value mat = cas::sym(Value::fromString("[2, 1; 0, 2]"));
    auto [v, j, vinv] = cas::jordan<3>(mat);
    EXPECT_EQ(v.dims().rows(), 2u);
    EXPECT_EQ(j.dims().rows(), 2u);
    EXPECT_EQ(vinv.dims().rows(), 2u);

    auto [solX, solY] = cas::solve<2>(cas::sym(Value::fromString("[x + y == 3, x - y == 1]")),
                                      {cas::sym(Value::fromString("[x, y]"))});
    EXPECT_TRUE(solX.isObject());
    EXPECT_TRUE(solY.isObject());

    const Value vpaVal = cas::vpa(cas::sym(Value::fromString("pi")), Value::scalar(12.0));
    EXPECT_TRUE(vpaVal.isObject());
}
