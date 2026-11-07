#include <benchmark/benchmark.h>

#include <silex/element.hpp>
#include <silex/flint/fmpq.hpp>
#include <silex/flint/fmpq_poly.hpp>
#include <silex/flint/fmpz_poly.hpp>
#include <silex/number_field.hpp>

#include <flint/fmpq.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz_poly.h>

#include "../benchmark_contract.hpp"

// Quadratic element operations on Q(sqrt(-47)) under two defining
// polynomials: x^2 + 47 (generator sqrt(-47), the quadratic backend kind)
// and x^2 - x + 12 (generator (1 + sqrt(-47)) / 2, generic backend kind,
// quadratic family).  Both reach the quadratic formulas of Element::trace,
// norm, conjugate and is_square; the family rows add the exact change of
// basis to sqrt(-47).  Each row checks its result against an invariant
// that holds on both polynomials.

namespace {
namespace sflint = silex::flint;
namespace contract = silex::bench_contract;

enum class Shape { radicand, family };

bool make_field(silex::NumberField& field, Shape shape) noexcept {
    sflint::FmpzPoly polynomial;
    fmpz_poly_set_coeff_si(polynomial.raw(), 2, 1);
    if (shape == Shape::radicand) {
        fmpz_poly_set_coeff_si(polynomial.raw(), 0, 47);
    } else {
        fmpz_poly_set_coeff_si(polynomial.raw(), 1, -1);
        fmpz_poly_set_coeff_si(polynomial.raw(), 0, 12);
    }
    field = silex::NumberField::by_polynomial(
            sflint::FmpzPolyConstRef(polynomial));
    return field.is_defined() &&
           field.family() == silex::NumberFieldFamily::quadratic &&
           (field.backend_kind() == silex::NumberFieldBackendKind::quadratic) ==
                   (shape == Shape::radicand);
}

// x = 3/7 + (22/5) theta, with large enough coefficients that the rational
// arithmetic is not trivial.
bool make_input(silex::Element& x, const silex::NumberField& field) noexcept {
    sflint::FmpqPoly polynomial;
    sflint::Fmpq coefficient;
    fmpq_set_si(coefficient.raw(), 3, 7);
    fmpq_poly_set_coeff_fmpq(polynomial.raw(), 0, coefficient.raw());
    fmpq_set_si(coefficient.raw(), 22, 5);
    fmpq_poly_set_coeff_fmpq(polynomial.raw(), 1, coefficient.raw());
    x = silex::Element(field);
    return x.set_fmpq_poly(sflint::FmpqPolyConstRef(polynomial));
}

enum class Operation { trace, norm, conjugate, is_square };

void run(benchmark::State& state, Shape shape, Operation operation) {
    contract::initialize(state);
    silex::NumberField field;
    silex::Element x;
    silex::Element square;
    if (!make_field(field, shape) || !make_input(x, field)) {
        contract::fail(state, "quadratic field or element setup failed",
                       contract::FailureReason::setup);
        return;
    }
    square = silex::Element(field);
    if (!square.multiply(x, x)) {
        contract::fail(state, "square setup failed",
                       contract::FailureReason::setup);
        return;
    }

    sflint::Fmpq value;
    silex::Element out(field);
    bool flag = false;
    bool all_ok = true;
    for (auto _ : state) {
        bool ok = false;
        switch (operation) {
        case Operation::trace:
            ok = x.trace(sflint::FmpqRef(value));
            break;
        case Operation::norm:
            ok = x.norm(sflint::FmpqRef(value));
            break;
        case Operation::conjugate:
            ok = x.conjugate(out);
            break;
        case Operation::is_square:
            ok = square.is_square(flag, out) && flag;
            break;
        }
        all_ok = ok && all_ok;
        benchmark::DoNotOptimize(value);
    }
    benchmark::ClobberMemory();
    if (!all_ok) {
        contract::fail(state, "timed quadratic element operation failed",
                       contract::FailureReason::operation);
        return;
    }

    // Invariants independent of the defining polynomial: N(x) = 9/49 +
    // 47 * 484/25 * (1/4 or 1), checked through x conj(x) = N(x) and
    // Tr(x) = x + conj(x), and a square root that squares back.
    silex::Element conjugate(field);
    silex::Element check(field);
    silex::Element expected(field);
    sflint::Fmpq trace;
    sflint::Fmpq norm;
    sflint::FmpqPoly constant;
    bool invariant = x.conjugate(conjugate) && x.trace(sflint::FmpqRef(trace)) &&
                     x.norm(sflint::FmpqRef(norm)) &&
                     check.multiply(x, conjugate);
    fmpq_poly_set_fmpq(constant.raw(), norm.raw());
    invariant = invariant &&
                expected.set_fmpq_poly(sflint::FmpqPolyConstRef(constant)) &&
                check.equal(expected) && check.add(x, conjugate);
    fmpq_poly_set_fmpq(constant.raw(), trace.raw());
    invariant = invariant &&
                expected.set_fmpq_poly(sflint::FmpqPolyConstRef(constant)) &&
                check.equal(expected);
    if (operation == Operation::is_square) {
        invariant = invariant && square.is_square(flag, out) && flag &&
                    check.multiply(out, out) && check.equal(square);
    }
    if (!invariant) {
        contract::fail(state, "quadratic element invariant failed",
                       contract::FailureReason::invariant);
        return;
    }
    contract::succeed(state);
}

void BM_element_quadratic_trace_radicand(benchmark::State& state) {
    run(state, Shape::radicand, Operation::trace);
}
void BM_element_quadratic_trace_family(benchmark::State& state) {
    run(state, Shape::family, Operation::trace);
}
void BM_element_quadratic_norm_radicand(benchmark::State& state) {
    run(state, Shape::radicand, Operation::norm);
}
void BM_element_quadratic_norm_family(benchmark::State& state) {
    run(state, Shape::family, Operation::norm);
}
void BM_element_quadratic_conjugate_radicand(benchmark::State& state) {
    run(state, Shape::radicand, Operation::conjugate);
}
void BM_element_quadratic_conjugate_family(benchmark::State& state) {
    run(state, Shape::family, Operation::conjugate);
}
void BM_element_quadratic_is_square_radicand(benchmark::State& state) {
    run(state, Shape::radicand, Operation::is_square);
}
void BM_element_quadratic_is_square_family(benchmark::State& state) {
    run(state, Shape::family, Operation::is_square);
}

}  // namespace

BENCHMARK(BM_element_quadratic_trace_radicand);
BENCHMARK(BM_element_quadratic_trace_family);
BENCHMARK(BM_element_quadratic_norm_radicand);
BENCHMARK(BM_element_quadratic_norm_family);
BENCHMARK(BM_element_quadratic_conjugate_radicand);
BENCHMARK(BM_element_quadratic_conjugate_family);
BENCHMARK(BM_element_quadratic_is_square_radicand);
BENCHMARK(BM_element_quadratic_is_square_family);

BENCHMARK_MAIN();
