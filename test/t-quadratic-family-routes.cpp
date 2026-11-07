// Quadratic routes that follow the field family (NumberField::family() ==
// quadratic) rather than the backend kind, so that fields defined by any
// monic integral quadratic x^2 + b x + c reach them, not only x^2 - d.
//
// Element layer: trace, norm, conjugate and is_square use the quadratic
// formulas after the exact change of basis theta = (u + v sqrt(d)) / w
// (QuadraticField::generator_in_radicand).  Each result is compared with
// the generic route on the same field object: the trace of the
// multiplication matrix, FLINT's nf_elem_norm, Tr(x) - x for the
// conjugate, and the Hensel-lifting square root.  The existing accessors
// (backend_kind, quadratic_radicand, Order::quadratic_conductor) keep their
// values.

#include <silex/element.hpp>
#include <silex/flint/fmpq.hpp>
#include <silex/flint/fmpq_poly.hpp>
#include <silex/flint/fmpz.hpp>
#include <silex/flint/fmpz_poly.hpp>
#include <silex/number_field.hpp>
#include <silex/order.hpp>
#include <silex/quadratic_field.hpp>

#include <flint/fmpq.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>

#include "element/element_internal.hpp"

#include <cassert>
#include <cstdio>
#include <vector>

namespace {
namespace sflint = silex::flint;
using silex::Element;
using silex::NumberField;
using silex::NumberFieldBackendKind;
using silex::NumberFieldFamily;
using silex::Order;

struct QuadraticCase {
    slong c;  // x^2 + b x + c
    slong b;
    slong radicand;          // squarefree part d of b^2 - 4 c
    bool radicand_backend;   // x^2 - d with d squarefree: backend_kind quadratic
};

// Every residue of d mod 4, both signs, generators sqrt(d), (1 + sqrt(d))/2
// shifted, and multiples of sqrt(d) (non-squarefree b^2 - 4c).
const QuadraticCase kCases[] = {
        {2, -1, -7, false},      // x^2 - x + 2, D = -7
        {2, 1, -7, false},       // x^2 + x + 2
        {-1, -1, 5, false},      // x^2 - x - 1, D = 5
        {-3, -1, 13, false},     // x^2 - x - 3, D = 13
        {5, 3, -11, false},      // x^2 + 3x + 5, theta = omega - 2
        {7, -1, -3, false},      // x^2 - x + 7, theta = (1 + 3 sqrt(-3)) / 2
        {1, 1, -3, false},       // Phi_3
        {20, 0, -5, false},      // x^2 + 20, theta = 2 sqrt(-5)
        {-12, 0, 3, false},      // x^2 - 12, theta = 2 sqrt(3)
        {12, 2, -11, false},     // x^2 + 2x + 12, theta = -1 + sqrt(-11)
        {-104002, 2, 104003, false},
        {1, 0, -1, true},        // x^2 + 1
        {-7, 0, 7, true},
        {-2, 0, 2, true},
        {6, 0, -6, true},
        {5, 0, -5, true},
};

NumberField field_of(const QuadraticCase& row) {
    sflint::FmpzPoly polynomial;
    fmpz_poly_set_coeff_si(polynomial.raw(), 0, row.c);
    fmpz_poly_set_coeff_si(polynomial.raw(), 1, row.b);
    fmpz_poly_set_coeff_si(polynomial.raw(), 2, 1);
    NumberField field =
            NumberField::by_polynomial(sflint::FmpzPolyConstRef(polynomial));
    assert(field.is_defined());
    return field;
}

// Deterministic small rationals.
struct Lcg {
    ulong state = 12345;
    slong next(slong bound) {
        state = state * 6364136223846793005ULL + 1442695040888963407ULL;
        return static_cast<slong>((state >> 33) % static_cast<ulong>(2 * bound + 1)) -
               bound;
    }
};

bool set_rational(Element& out, const sflint::Fmpq& value) {
    sflint::FmpqPoly polynomial;
    fmpq_poly_set_fmpq(polynomial.raw(), value.raw());
    return out.set_fmpq_poly(sflint::FmpqPolyConstRef(polynomial));
}

Element random_element(const NumberField& field, Lcg& lcg) {
    sflint::FmpqPoly polynomial;
    for (slong i = 0; i < 2; ++i) {
        sflint::Fmpq coefficient;
        slong denominator = lcg.next(4);
        if (denominator <= 0) {
            denominator = 1 - denominator;
        }
        fmpq_set_si(coefficient.raw(), lcg.next(50), static_cast<ulong>(denominator));
        fmpq_poly_set_coeff_fmpq(polynomial.raw(), i, coefficient.raw());
    }
    Element out(field);
    assert(out.set_fmpq_poly(sflint::FmpqPolyConstRef(polynomial)));
    return out;
}

void test_accessors_keep_values(const QuadraticCase& row, const NumberField& field) {
    assert(field.family() == NumberFieldFamily::quadratic);
    sflint::Fmpz radicand;
    if (row.radicand_backend) {
        assert(field.backend_kind() == NumberFieldBackendKind::quadratic);
        assert(field.quadratic_radicand(sflint::FmpzRef(radicand)));
        assert(fmpz_equal_si(radicand.raw(), row.radicand));
    } else {
        assert(field.backend_kind() == NumberFieldBackendKind::generic);
        assert(!field.quadratic_radicand(sflint::FmpzRef(radicand)));
    }
    silex::QuadraticField handle = silex::QuadraticField::from_field(field);
    assert(handle.is_defined());
    handle.radicand(sflint::FmpzRef(radicand));
    assert(fmpz_equal_si(radicand.raw(), row.radicand));

    Order equation = Order::equation_order(field);
    Order maximal(field);
    assert(maximal.maximal_order(equation));
    sflint::Fmpz conductor;
    assert(maximal.quadratic_conductor(sflint::FmpzRef(conductor)) ==
           row.radicand_backend);
}

void test_element_layer(const NumberField& field) {
    Lcg lcg;
    const nf_struct* raw = field.raw_flint_field();
    for (int trial = 0; trial < 40; ++trial) {
        const Element x = random_element(field, lcg);

        sflint::Fmpq fast;
        sflint::Fmpq generic;
        assert(x.trace(sflint::FmpqRef(fast)));
        silex::detail::generic_trace(sflint::FmpqRef(generic), raw, 2,
                                     x.raw_flint_element());
        assert(fmpq_equal(fast.raw(), generic.raw()));

        assert(x.norm(sflint::FmpqRef(fast)));
        silex::detail::generic_norm(sflint::FmpqRef(generic), raw, 2,
                                    x.raw_flint_element());
        assert(fmpq_equal(fast.raw(), generic.raw()));

        // conjugate(x) = Tr(x) - x, an involution, and x conj(x) = N(x).
        Element conjugate(field);
        Element expected(field);
        Element twice(field);
        Element product(field);
        assert(x.trace(sflint::FmpqRef(fast)));
        assert(x.conjugate(conjugate));
        assert(set_rational(expected, fast));
        assert(expected.subtract(expected, x));
        assert(conjugate.equal(expected));
        assert(conjugate.conjugate(twice));
        assert(twice.equal(x));
        assert(product.multiply(x, conjugate));
        assert(x.norm(sflint::FmpqRef(fast)));
        assert(set_rational(expected, fast));
        assert(product.equal(expected));

        // is_square on a square and on a nonsquare, against the generic
        // Hensel route when that route decides.
        Element square(field);
        assert(square.multiply(x, x));
        Element nonsquare(field);
        Element scalar(field);
        assert(scalar.set_si(101));
        assert(nonsquare.multiply(square, scalar));
        for (const Element* input : {&square, &nonsquare}) {
            bool flag = false;
            Element root(field);
            assert(input->is_square(flag, root));
            assert(flag == (input == &square || x.equal_si(0)));
            if (flag) {
                Element check(field);
                assert(check.multiply(root, root));
                assert(check.equal(*input));
            }
            bool generic_flag = false;
            Element generic_root(field);
            if (!x.equal_si(0) &&
                silex::detail::pure_square_hensel_root(
                        generic_flag, generic_root, *input, nullptr)) {
                assert(generic_flag == flag);
            }
        }
    }
}

}  // namespace

int main() {
    for (const QuadraticCase& row : kCases) {
        const NumberField field = field_of(row);
        test_accessors_keep_values(row, field);
        test_element_layer(field);
    }
    std::printf("quadratic family routes: %zu fields\n",
                sizeof(kCases) / sizeof(kCases[0]));
    return 0;
}
