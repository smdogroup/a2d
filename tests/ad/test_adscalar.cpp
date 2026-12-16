#include <gtest/gtest.h>

#include <cstddef>
#include <functional>
#include <iostream>
#include <new>
#include <vector>

#include "a2dcore.h"

using namespace A2D;

template <typename T>
class ADScalarTest : public A2D::Test::A2DTest<T, T, T> {
 public:
  using Input = VarTuple<T, T>;
  using Output = VarTuple<T, T>;

  std::string name() override { return "ADScalarTest"; }

  // Evaluate f(x) = x^2 using ADScalar
  Output eval(const Input& x) override {
    T val;
    x.get_values(val);
    ADScalar<T, 1> ad_x(val);
    ADScalar<T, 1> ad_y = ad_x * ad_x;
    return MakeVarTuple<T>(ad_y.value);
  }

  // Compute the derivative: df/dx = 2x using ADScalar
  void deriv(const Output& seed, const Input& x, Input& g) override {
    T val;
    x.get_values(val);
    T dy;
    seed.get_values(dy);
    ADScalar<T, 1> ad_x(val);
    ad_x.deriv[0] = dy;
    ADScalar<T, 1> ad_y = ad_x * ad_x;
    g.set_values(ad_y.deriv[0]);
  }

  // Compute the second derivative: d^2f/dx^2 = 2 using ADScalar
  void hprod(const Output& seed, const Output& hval, const Input& x,
             const Input& p, Input& h) override {
    T val, pval, dy, ddy;
    x.get_values(val);
    p.get_values(pval);
    seed.get_values(dy);
    hval.get_values(ddy);
    ADScalar<T, 1> ad_x(val);
    ad_x.deriv[0] = pval;
    ADScalar<T, 1> ad_y = ad_x * ad_x;
    // Second derivative: d^2f/dx^2 * p = 2 * pval
    h.set_values(2.0 * pval * dy + 2.0 * ddy * val);
  }
};

template <typename T>
class ADScalarNestedTest : public A2D::Test::A2DTest<T, T, T> {
 public:
  using Input = VarTuple<T, T>;
  using Output = VarTuple<T, T>;

  std::string name() override { return "ADScalarNestedTest"; }

  // Evaluate f(x) = x^2 using nested ADScalar
  Output eval(const Input& x) override {
    T val;
    x.get_values(val);
    ADScalar<T, 1> ad_x(val);
    ADScalar<ADScalar<T, 1>, 1> nested_x(ad_x);
    ADScalar<ADScalar<T, 1>, 1> nested_y = nested_x * nested_x;
    return MakeVarTuple<T>(nested_y.value.value);  // Unwrap both layers
  }

  // Compute the derivative: df/dx = 2x using nested ADScalar
  void deriv(const Output& seed, const Input& x, Input& g) override {
    T val;
    x.get_values(val);
    T dy;
    seed.get_values(dy);

    ADScalar<T, 1> ad_x(val);
    ad_x.deriv[0] = dy;

    ADScalar<ADScalar<T, 1>, 1> nested_x(ad_x);

    ADScalar<ADScalar<T, 1>, 1> nested_y = nested_x * nested_x;

    g.set_values(
        nested_y.value.deriv[0]);  // Unwrap derivative from inner ADScalar
  }

  // Compute the second derivative: d^2f/dx^2 = 2 using nested ADScalar
  void hprod(const Output& seed, const Output& hval, const Input& x,
             const Input& p, Input& h) override {
    T val, pval, dy, ddy;
    x.get_values(val);
    p.get_values(pval);
    seed.get_values(dy);
    hval.get_values(ddy);
    ADScalar<T, 1> ad_x(val);
    ad_x.deriv[0] = pval;
    ADScalar<ADScalar<T, 1>, 1> nested_x(ad_x);
    nested_x.deriv[0] = ADScalar<T, 1>(0.0);
    ADScalar<ADScalar<T, 1>, 1> nested_y = nested_x * nested_x;
    // Second derivative: d^2f/dx^2 * p = 2 * pval
    h.set_values(2.0 * pval * dy + 2.0 * ddy * val);
  }
};

bool ADScalarTestAll(bool component = false, bool write_output = true) {
  using Tc = A2D_complex_t<double>;

  bool passed = true;
  ADScalarTest<Tc> test;
  test.set_step_size(1e-30);

  ADScalarNestedTest<Tc> nested_test;
  nested_test.set_step_size(1e-30);

  passed = passed && Run(test, component, write_output);
  passed = passed && Run(nested_test, component, write_output);

  return passed;
}

TEST(test_adscalar, ADScalarTestAll) { EXPECT_TRUE(ADScalarTestAll()); }

// Given storage pre-filled with NaN bytes,
// when a nested ADScalar<ADScalar<double, 1>, N> with N > 1 is constructed
// from a scalar,
// then the value is set and every inner and outer derivative is zero.
TEST(test_adscalar, NestedValueConstructorZerosDerivs) {
  constexpr int NUM_DERIVS = 3;
  constexpr unsigned char NAN_BYTE = 0xFF;
  using Nested = ADScalar<ADScalar<double, 1>, NUM_DERIVS>;

  // Volatile writes so Release builds cannot drop the fill as a dead store
  alignas(Nested) unsigned char storage[sizeof(Nested)];
  volatile unsigned char* bytes = storage;
  for (std::size_t i = 0; i < sizeof(storage); i++) {
    bytes[i] = NAN_BYTE;
  }
  const Nested* x = new (storage) Nested(1.0);

  EXPECT_EQ(x->value.value, 1.0);
  EXPECT_EQ(x->value.deriv[0], 0.0);
  for (int i = 0; i < NUM_DERIVS; i++) {
    EXPECT_EQ(x->deriv[i].value, 0.0) << "deriv[" << i << "]";
    EXPECT_EQ(x->deriv[i].deriv[0], 0.0) << "deriv[" << i << "]";
  }
}
