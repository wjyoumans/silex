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
//
// Class group layer: `proven` class/unit requests on imaginary quadratic
// fields of generic backend kind take the maximal imaginary quadratic form
// backend (asserted with profiling counters under the diagnostics preset)
// and publish what the generic route publishes on the same field object
// (the test-only route override), with an isomorphic class group
// presentation.  A form route that fails at run time falls back to the
// generic route within the request; a plan whose compact base stops short
// of the generation bound (it would lift the base or need the structure
// certificate) keeps the generic route, as does a radicand field with
// |D| >= 2^17 whose base up to the generation bound fits the relation
// module limit.

#include <silex/class_group.hpp>
#include <silex/diagnostics.hpp>
#include <silex/element.hpp>
#include <silex/factor_base.hpp>
#include <silex/flint/fmpz_mat.hpp>
#include <silex/flint/fmpz_vec.hpp>
#include <silex/ideal.hpp>
#include <silex/order_unit.hpp>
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
#include "test_hook_access.hpp"

#include <cassert>
#include <cstdio>
#include <cstring>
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
                // Each route returns an exact root; they may return opposite
                // roots (the family route is not sign-normalized).
                if (flag) {
                    Element negated(field);
                    assert(negated.negate(generic_root));
                    assert(root.equal(generic_root) || root.equal(negated));
                }
            }
        }
    }
}

struct RouteCounter {
    slong form_setups = 0;
    slong fallbacks = 0;
    slong grh_fallbacks = 0;
};

void route_callback(void* user,
                    silex::DiagnosticsModule,
                    silex::ProfileEvent event,
                    const char*,
                    const char* label) noexcept {
    if (label == nullptr) {
        return;
    }
    RouteCounter& counter = *static_cast<RouteCounter*>(user);
    if (event == silex::ProfileEvent::begin_scope &&
        std::strcmp(label,
                    "class_group.maximal_imaginary_quadratic_relations."
                    "form_setup") == 0) {
        ++counter.form_setups;
    }
    if (event == silex::ProfileEvent::event &&
        std::strcmp(label,
                    "class_unit.imaginary_quadratic_family_fallback") == 0) {
        ++counter.fallbacks;
    }
    if (event == silex::ProfileEvent::event &&
        std::strcmp(label,
                    "class_unit.imaginary_quadratic_grh_form_fallback") ==
                0) {
        ++counter.grh_fallbacks;
    }
}

// Asserts a route counter only where profiling is compiled in.
#if defined(SILEX_ENABLE_PROFILING) && SILEX_ENABLE_PROFILING
#define ASSERT_ROUTE(condition) assert(condition)
#else
#define ASSERT_ROUTE(condition) ((void) 0)
#endif

struct ClassUnitResult {
    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    RouteCounter routes;
};

void compute_in_mode(ClassUnitResult& out,
                     const Order& order,
                     silex::CertificationMode mode) {
    silex::DiagnosticsContext diagnostics;
    silex::diagnostics_context_init(diagnostics);
    silex::diagnostics_set_profiling(
            diagnostics, true,
            silex::diagnostics_module_bit(
                    silex::DiagnosticsModule::class_group),
            route_callback, &out.routes);
    sflint::Fmpz bound;
    assert(silex::factor_base_class_group_bound(sflint::FmpzRef(bound),
                                                order));
    silex::ClassGroupComputeOptions options;
    options.max_candidates = 100000;
    options.max_relations = 4000;
    options.requested_certification = mode;
    options.diagnostics = &diagnostics;
    assert(out.units.compute_with_class_group(
            out.class_group, order, sflint::FmpzConstRef(bound), options,
            128));
    assert(out.class_group.certification_status() == mode);
    assert(out.units.certification_status() == mode);
}

void compute_proven(ClassUnitResult& out, const Order& order) {
    compute_in_mode(out, order, silex::CertificationMode::proven);
}

// The family result agrees with the generic one on the same order: equal
// invariants and torsion, and the family's invariant generators map to a
// generating set of the generic class group (for the cyclic groups used
// here: the coordinate of the generator is a unit modulo h).
void assert_same_class_unit_group(const ClassUnitResult& family,
                                  const ClassUnitResult& generic) {
    const slong count = family.class_group.invariant_count();
    assert(count == generic.class_group.invariant_count());
    assert(count <= 1);
    sflint::Fmpz family_order;
    sflint::Fmpz generic_order;
    assert(family.class_group.order(sflint::FmpzRef(family_order)));
    assert(generic.class_group.order(sflint::FmpzRef(generic_order)));
    assert(fmpz_equal(family_order.raw(), generic_order.raw()));
    if (count == 1) {
        // The generator of one presentation, as a class of the other: a
        // generator ideal factors over the other base when its primes lie
        // in it, so at least one direction applies.  For a cyclic group of
        // order h, a coordinate prime to h shows both generate it.
        bool compared = false;
        for (int direction = 0; direction < 2; ++direction) {
            const silex::ClassGroupContext& from =
                    direction == 0 ? family.class_group : generic.class_group;
            const silex::ClassGroupContext& to =
                    direction == 0 ? generic.class_group : family.class_group;
            const Order* order = from.parent();
            assert(order != nullptr);
            silex::FractionalIdeal generator(*order);
            sflint::FmpzMat coordinates(1, 1);
            assert(from.invariant_generator(generator, 0));
            if (!to.ideal_class_coordinates(sflint::FmpzMatRef(coordinates),
                                            generator)) {
                continue;
            }
            sflint::Fmpz gcd;
            fmpz_gcd(gcd.raw(), fmpz_mat_entry(coordinates.raw(), 0, 0),
                     generic_order.raw());
            assert(fmpz_is_one(gcd.raw()));
            compared = true;
        }
        assert(compared);
    }
    sflint::Fmpz family_torsion;
    sflint::Fmpz generic_torsion;
    assert(family.units.torsion_order(sflint::FmpzRef(family_torsion)));
    assert(generic.units.torsion_order(sflint::FmpzRef(generic_torsion)));
    assert(fmpz_equal(family_torsion.raw(), generic_torsion.raw()));
}

struct ImaginaryCase {
    slong c;  // x^2 + b x + c, generic backend kind
    slong b;
    slong class_number;
};

// Every one is of generic backend kind; the equation order has index 1,
// 2 or 3 in O_K, so the order basis is (1, omega) or another Z-basis.
const ImaginaryCase kImaginaryCases[] = {
        {6, -1, 3},    // x^2 - x + 6, D = -23
        {15, 1, 3},    // x^2 + x + 15, D = -59
        {12, -1, 5},   // x^2 - x + 12, D = -47
        {24, 2, 3},    // x^2 + 2x + 24, D = -23, index 2
        {51, 4, 5},    // x^2 + 4x + 51, D = -47, index 2
        {52, 1, 3},    // x^2 + x + 52, D = -23, index 3
        {20, 0, 2},    // x^2 + 20, D = -20, index 2
        {1, 1, 1},     // Phi_3, D = -3
        {7, -1, 1},    // x^2 - x + 7, D = -3, index 3
};

Order maximal_order_of(const NumberField& field) {
    Order equation = Order::equation_order(field);
    Order maximal(field);
    assert(maximal.maximal_order(equation));
    return maximal;
}

void test_imaginary_form_route(const ImaginaryCase& row) {
    const NumberField field = field_of({row.c, row.b, 0, false});
    assert(field.backend_kind() == NumberFieldBackendKind::generic);
    const Order order = maximal_order_of(field);

    silex::detail::TestHookAccess::reset_imaginary_quadratic_family_fallbacks();
    ClassUnitResult family;
    compute_proven(family, order);
    ASSERT_ROUTE(family.routes.form_setups > 0);
    ASSERT_ROUTE(family.routes.fallbacks == 0);
    sflint::Fmpz class_number;
    assert(family.class_group.order(sflint::FmpzRef(class_number)));
    assert(fmpz_equal_si(class_number.raw(), row.class_number));

    silex::detail::TestHookAccess::set_imaginary_quadratic_form_route(true,
                                                                      false);
    ClassUnitResult generic;
    compute_proven(generic, order);
    silex::detail::TestHookAccess::set_imaginary_quadratic_form_route(false,
                                                                      false);
    assert(generic.routes.form_setups == 0);
    assert_same_class_unit_group(family, generic);

    // A form route failing at run time falls back to the generic route in
    // the same request and publishes its result.
    silex::detail::TestHookAccess::set_imaginary_quadratic_form_route(false,
                                                                      true);
    ClassUnitResult fallback;
    compute_proven(fallback, order);
    silex::detail::TestHookAccess::set_imaginary_quadratic_form_route(false,
                                                                      false);
    assert(silex::detail::TestHookAccess::
                   imaginary_quadratic_family_fallbacks() == 1);
    ASSERT_ROUTE(fallback.routes.fallbacks == 1);
    assert(fallback.routes.form_setups == 0);
    assert_same_class_unit_group(fallback, generic);
}

// A grh request takes the imaginary quadratic form route; when that route
// fails at run time the request reruns on today's grh LLL route (the route
// the override forces) and publishes its result, not the proven generic
// route of the F1 a fallback.
void test_grh_form_route_falls_back_to_lll(const ImaginaryCase& row) {
    const NumberField field = field_of({row.c, row.b, 0, false});
    const Order order = maximal_order_of(field);
    constexpr silex::CertificationMode grh = silex::CertificationMode::grh;

    silex::detail::TestHookAccess::reset_imaginary_quadratic_family_fallbacks();
    ClassUnitResult form;
    compute_in_mode(form, order, grh);
    ASSERT_ROUTE(form.routes.form_setups > 0);
    ASSERT_ROUTE(form.routes.grh_fallbacks == 0);
    sflint::Fmpz class_number;
    assert(form.class_group.order(sflint::FmpzRef(class_number)));
    assert(fmpz_equal_si(class_number.raw(), row.class_number));

    silex::detail::TestHookAccess::set_imaginary_quadratic_form_route(true,
                                                                      false);
    ClassUnitResult lll;
    compute_in_mode(lll, order, grh);
    silex::detail::TestHookAccess::set_imaginary_quadratic_form_route(false,
                                                                      false);
    assert(lll.routes.form_setups == 0);
    // The two routes publish on different bases, whose generators need not
    // factor over each other's base: compare the invariants and torsion, and
    // the generators (Section 5) in each direction where the generator
    // ideal factors over the other base.
    assert(form.class_group.invariant_count() ==
           lll.class_group.invariant_count());
    for (slong i = 0; i < form.class_group.invariant_count(); ++i) {
        sflint::Fmpz form_invariant;
        sflint::Fmpz lll_invariant;
        assert(form.class_group.invariant(sflint::FmpzRef(form_invariant), i));
        assert(lll.class_group.invariant(sflint::FmpzRef(lll_invariant), i));
        assert(fmpz_equal(form_invariant.raw(), lll_invariant.raw()));
    }
    if (form.class_group.invariant_count() == 1) {
        // Cyclic of order h: a coordinate prime to h shows the generator of
        // one presentation generates the group of the other.  Non-cyclic
        // groups are not checked here.
        sflint::Fmpz order_h;
        assert(form.class_group.order(sflint::FmpzRef(order_h)));
        for (int direction = 0; direction < 2; ++direction) {
            const silex::ClassGroupContext& from =
                    direction == 0 ? form.class_group : lll.class_group;
            const silex::ClassGroupContext& to =
                    direction == 0 ? lll.class_group : form.class_group;
            silex::FractionalIdeal generator(*from.parent());
            sflint::FmpzMat coordinates(1, 1);
            assert(from.invariant_generator(generator, 0));
            if (!to.ideal_class_coordinates(sflint::FmpzMatRef(coordinates),
                                            generator)) {
                continue;
            }
            sflint::Fmpz gcd;
            fmpz_gcd(gcd.raw(), fmpz_mat_entry(coordinates.raw(), 0, 0),
                     order_h.raw());
            assert(fmpz_is_one(gcd.raw()));
        }
    }
    sflint::Fmpz form_torsion;
    sflint::Fmpz lll_torsion;
    assert(form.units.torsion_order(sflint::FmpzRef(form_torsion)));
    assert(lll.units.torsion_order(sflint::FmpzRef(lll_torsion)));
    assert(fmpz_equal(form_torsion.raw(), lll_torsion.raw()));
    // Section 5: the labels, the completeness basis and the unit rank of the
    // two routes are equal.
    assert(form.units.free_rank() == lll.units.free_rank());
    assert(form.class_group.certification_status() ==
           lll.class_group.certification_status());
    assert(form.units.certification_status() ==
           lll.units.certification_status());
    assert(form.class_group.class_unit_completeness_certification() ==
           lll.class_group.class_unit_completeness_certification());
    assert(form.class_group.class_unit_completeness_basis() ==
           lll.class_group.class_unit_completeness_basis());
    assert(form.class_group.factor_base_generation_basis() ==
           lll.class_group.factor_base_generation_basis());

    silex::detail::TestHookAccess::set_imaginary_quadratic_form_route(false,
                                                                      true);
    ClassUnitResult fallback;
    compute_in_mode(fallback, order, grh);
    silex::detail::TestHookAccess::set_imaginary_quadratic_form_route(false,
                                                                      false);
    assert(silex::detail::TestHookAccess::
                   imaginary_quadratic_family_fallbacks() == 1);
    ASSERT_ROUTE(fallback.routes.grh_fallbacks == 1);
    ASSERT_ROUTE(fallback.routes.fallbacks == 0);
    assert(fallback.routes.form_setups == 0);
    assert_same_class_unit_group(fallback, lll);
}

// A field of quadratic backend kind keeps today's form route, ignores the
// test switches (no fallback), and keeps the structure-certificate route;
// a field of generic kind whose plan would need the structure certificate
// keeps the generic route.
void test_radicand_backend_and_structure_certificate() {
    // x^2 + d with -d = 2, 3 mod 4 (D = 4 (-d)): the maximal order has the
    // identity basis (1, theta), so these keep the cached-root path.
    for (slong c : {1, 2, 5, 14}) {
        const NumberField plain = field_of({c, 0, -c, true});
        const Order plain_order = maximal_order_of(plain);
        const auto plain_basis = plain_order.basis();
        assert(plain_basis.has_value());
        assert(fmpq_mat_is_one(plain_basis->raw()));
    }
    const NumberField radicand_field = field_of({47, 0, -47, true});
    assert(radicand_field.backend_kind() ==
           NumberFieldBackendKind::quadratic);
    const Order radicand_order = maximal_order_of(radicand_field);
    silex::detail::TestHookAccess::reset_imaginary_quadratic_family_fallbacks();
    silex::detail::TestHookAccess::set_imaginary_quadratic_form_route(true,
                                                                      true);
    ClassUnitResult radicand;
    compute_proven(radicand, radicand_order);
    silex::detail::TestHookAccess::set_imaginary_quadratic_form_route(false,
                                                                      false);
    ASSERT_ROUTE(radicand.routes.form_setups > 0);
    assert(silex::detail::TestHookAccess::
                   imaginary_quadratic_family_fallbacks() == 0);

    // x^2 - x + 1007 has the field of x^2 + 4027 (D = -4027).  A column
    // limit of 1 puts the base up to the generation bound past the limit,
    // as test_structure_certificate_skips_honesty (t-factor-base-honesty)
    // does on that field.
    const NumberField structure_field = field_of({4027, 0, -4027, true});
    const Order structure_order = maximal_order_of(structure_field);
    const NumberField family_field = field_of({1007, -1, 0, false});
    assert(family_field.backend_kind() == NumberFieldBackendKind::generic);
    const Order family_order = maximal_order_of(family_field);
    silex::detail::TestHookAccess::
            set_quadratic_structure_certificate_column_limit(1);
    ClassUnitResult structure;
    compute_proven(structure, structure_order);
    ClassUnitResult kept_generic;
    compute_proven(kept_generic, family_order);
    silex::detail::TestHookAccess::
            set_quadratic_structure_certificate_column_limit(0);
    ASSERT_ROUTE(structure.routes.form_setups > 0);
    assert(kept_generic.routes.form_setups == 0);
    assert(kept_generic.routes.fallbacks == 0);
    sflint::Fmpz structure_class_number;
    sflint::Fmpz kept_class_number;
    assert(structure.class_group.order(
            sflint::FmpzRef(structure_class_number)));
    assert(kept_generic.class_group.order(sflint::FmpzRef(kept_class_number)));
    assert(fmpz_equal(structure_class_number.raw(), kept_class_number.raw()));
}

// A field of generic kind whose compact base stops short of the generation
// bound keeps the generic route: the form plan would lift its base to the
// generation bound (5773 against the generic 50 for D = -100000031) and
// take seconds, or minutes for D = -10000000799, where the generic route
// takes milliseconds.  The published presentation is the generic one: the
// same factor base length and invariants as the forced generic route.
void test_family_compact_base_keeps_generic_route() {
    const slong family_c[] = {25000008, 2500000200};  // x^2 - x + c
    for (const slong c : family_c) {
        const NumberField field = field_of({c, -1, 0, false});
        assert(field.backend_kind() == NumberFieldBackendKind::generic);
        const Order order = maximal_order_of(field);
        ClassUnitResult family;
        compute_proven(family, order);
        silex::detail::TestHookAccess::set_imaginary_quadratic_form_route(
                true, false);
        ClassUnitResult generic;
        compute_proven(generic, order);
        silex::detail::TestHookAccess::set_imaginary_quadratic_form_route(
                false, false);
        assert(family.routes.form_setups == 0);
        assert(family.routes.fallbacks == 0);
        assert(family.class_group.generator_count() ==
               generic.class_group.generator_count());
        const slong count = family.class_group.invariant_count();
        assert(count == generic.class_group.invariant_count());
        for (slong i = 0; i < count; ++i) {
            sflint::Fmpz family_invariant;
            sflint::Fmpz generic_invariant;
            assert(family.class_group.invariant(
                    sflint::FmpzRef(family_invariant), i));
            assert(generic.class_group.invariant(
                    sflint::FmpzRef(generic_invariant), i));
            assert(fmpz_equal(family_invariant.raw(),
                              generic_invariant.raw()));
        }
    }
}

// A radicand field (x^2 + d) with |D| >= 2^17 whose base up to the
// generation bound fits the relation module limit keeps the generic route
// like x^2 - x + (d + 1) / 4, the same field: the form plan would lift its
// base to the generation bound (1825 against 68 for D = -10000019, 5773
// against 50 for D = -100000031) and take far longer.  The published
// presentation is the generic one: the same factor base length, invariants
// and generation basis as the x^2 - x + c field.  Below 2^17 (D = -100003)
// the radicand field keeps the form route.
void test_radicand_compact_base_keeps_generic_route() {
    const slong radicands[] = {10000019, 100000031};  // = 3 mod 4, prime
    for (const slong d : radicands) {
        const NumberField radicand_field = field_of({d, 0, -d, true});
        assert(radicand_field.backend_kind() ==
               NumberFieldBackendKind::quadratic);
        const NumberField family_field = field_of({(d + 1) / 4, -1, -d, false});
        assert(family_field.backend_kind() == NumberFieldBackendKind::generic);
        ClassUnitResult radicand;
        compute_proven(radicand, maximal_order_of(radicand_field));
        ClassUnitResult family;
        compute_proven(family, maximal_order_of(family_field));
        assert(radicand.routes.form_setups == 0);
        assert(family.routes.form_setups == 0);
        assert(radicand.class_group.factor_base_generation_basis() ==
               family.class_group.factor_base_generation_basis());
        assert(radicand.class_group.generator_count() ==
               family.class_group.generator_count());
        const slong count = radicand.class_group.invariant_count();
        assert(count == family.class_group.invariant_count());
        for (slong i = 0; i < count; ++i) {
            sflint::Fmpz radicand_invariant;
            sflint::Fmpz family_invariant;
            assert(radicand.class_group.invariant(
                    sflint::FmpzRef(radicand_invariant), i));
            assert(family.class_group.invariant(
                    sflint::FmpzRef(family_invariant), i));
            assert(fmpz_equal(radicand_invariant.raw(),
                              family_invariant.raw()));
        }
    }
    const NumberField small_field = field_of({100003, 0, -100003, true});
    ClassUnitResult small;
    compute_proven(small, maximal_order_of(small_field));
    ASSERT_ROUTE(small.routes.form_setups > 0);
    sflint::Fmpz small_class_number;
    assert(small.class_group.order(sflint::FmpzRef(small_class_number)));
    assert(fmpz_equal_si(small_class_number.raw(), 39));
}

}  // namespace

int main() {
    for (const QuadraticCase& row : kCases) {
        const NumberField field = field_of(row);
        test_accessors_keep_values(row, field);
        test_element_layer(field);
    }
    for (const ImaginaryCase& row : kImaginaryCases) {
        test_imaginary_form_route(row);
        test_grh_form_route_falls_back_to_lll(row);
    }
    test_radicand_backend_and_structure_certificate();
    test_family_compact_base_keeps_generic_route();
    test_radicand_compact_base_keeps_generic_route();
    std::printf("quadratic family routes: %zu fields\n",
                sizeof(kCases) / sizeof(kCases[0]));
    return 0;
}
