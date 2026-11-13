// Indefinite binary quadratic forms of real quadratic orders: exact
// reduction and rho (reduction), rho and composition multipliers checked
// against Ideal arithmetic (multipliers), and the distance once around the
// principal cycle against the continued-fraction fundamental unit
// (distance), and the relations of the form route's relation search checked
// exactly against their generators (relations), and the grh class/unit
// transaction on the form route against GP's class groups and regulators
// (route, route-large).  The first argument selects the part.
#include "class_group/maximal_real_quadratic_relation_backend_internal.hpp"
#include "class_group/maximal_real_quadratic_relation_route_internal.hpp"
#include "order_unit/class_unit_transaction_internal.hpp"

#include <silex/class_group.hpp>
#include <silex/diagnostics.hpp>
#include <silex/embedding.hpp>
#include <silex/factor_base.hpp>
#include <silex/flint/acb.hpp>
#include <silex/flint/fmpq.hpp>
#include <silex/flint/fmpq_mat.hpp>
#include <silex/flint/fmpq_poly.hpp>
#include <silex/ideal.hpp>
#include <silex/order_element.hpp>
#include <silex/order_unit.hpp>
#include <silex/relation.hpp>
#include <silex/unit.hpp>

#include "test_support.hpp"

#include <flint/acb.h>
#include <flint/arb.h>
#include <flint/fmpq.h>
#include <flint/fmpq_mat.h>
#include <flint/fmpz.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz_factor.h>
#include <flint/ulong_extras.h>

#include <cmath>
#include <cstdio>
#include <cstring>
#include <map>
#include <tuple>
#include <utility>
#include <vector>

namespace {
namespace sflint = silex::flint;
namespace detail = silex::detail;

using Form = detail::IndefiniteQuadraticForm;
using Context = detail::RealQuadraticFormContext;
using FormKey = std::tuple<slong, slong, slong>;

constexpr slong kDistancePrecision = 128;
constexpr slong kCheckPrecision = 256;

int failures = 0;

// Compositions in the multipliers part whose content d exceeds 1, the only
// case that exercises the factor d^(-1) and the -log d correction.
slong compositions_with_content = 0;

void check(bool condition, const char* message, slong index) noexcept {
    if (!condition) {
        std::fprintf(stderr, "FAIL [%ld]: %s\n", static_cast<long>(index),
                     message);
        ++failures;
    }
}

ulong next_random(ulong& state) noexcept {
    state = state * UWORD(6364136223846793005) + UWORD(1442695040888963407);
    return state >> 11;
}

void set_form_si(Form& out, slong a, slong b, slong c) noexcept {
    ::fmpz_set_si(out.a.raw(), a);
    ::fmpz_set_si(out.b.raw(), b);
    ::fmpz_set_si(out.c.raw(), c);
}

FormKey form_key(const Form& form) noexcept {
    return FormKey{::fmpz_get_si(form.a.raw()), ::fmpz_get_si(form.b.raw()),
                   ::fmpz_get_si(form.c.raw())};
}

bool form_equal(const Form& left, const Form& right) noexcept {
    return ::fmpz_equal(left.a.raw(), right.a.raw()) != 0 &&
           ::fmpz_equal(left.b.raw(), right.b.raw()) != 0 &&
           ::fmpz_equal(left.c.raw(), right.c.raw()) != 0;
}

// The radicand of the field of fundamental discriminant D > 1, or 0 when D
// is not fundamental.
slong fundamental_radicand(slong discriminant) noexcept {
    if (discriminant % 4 == 1) {
        return n_is_squarefree(static_cast<ulong>(discriminant)) != 0
                       ? discriminant
                       : 0;
    }
    if (discriminant % 4 != 0) {
        return 0;
    }
    const slong m = discriminant / 4;
    if (m % 4 != 2 && m % 4 != 3) {
        return 0;
    }
    return n_is_squarefree(static_cast<ulong>(m)) != 0 ? m : 0;
}

// The maximal order of `field`, from the equation order Z[theta] when
// theta is integral.  Otherwise, for a quadratic field whose defining
// polynomial has the monic form x^2 + b0 x + c0, it starts from
// Z[m theta], with m the least positive integer for which m b0 and m^2 c0
// are integers, so that m theta is integral.
bool maximal_order_of(silex::Order& out, const silex::NumberField& field) {
    silex::Order start = silex::Order::equation_order(field);
    if (!start.is_defined()) {
        if (field.degree() != 2 || field.raw_flint_field() == nullptr) {
            return false;
        }
        const fmpq_poly_struct* defining = field.raw_flint_field()->pol;
        sflint::Fmpq leading;
        sflint::Fmpq b0;
        sflint::Fmpq c0;
        sflint::Fmpq scaled;
        ::fmpq_poly_get_coeff_fmpq(leading.raw(), defining, 2);
        ::fmpq_poly_get_coeff_fmpq(b0.raw(), defining, 1);
        ::fmpq_poly_get_coeff_fmpq(c0.raw(), defining, 0);
        ::fmpq_div(b0.raw(), b0.raw(), leading.raw());
        ::fmpq_div(c0.raw(), c0.raw(), leading.raw());
        slong m = 1;
        for (; m <= 1000; ++m) {
            ::fmpq_mul_si(scaled.raw(), b0.raw(), m);
            if (!::fmpz_is_one(fmpq_denref(scaled.raw()))) {
                continue;
            }
            ::fmpq_mul_si(scaled.raw(), c0.raw(), m * m);
            if (::fmpz_is_one(fmpq_denref(scaled.raw()))) {
                break;
            }
        }
        if (m > 1000) {
            return false;
        }
        sflint::FmpqMat basis(2, 2);
        ::fmpq_mat_one(basis.raw());
        ::fmpz_set_si(fmpq_mat_entry_num(basis.raw(), 1, 1), m);
        start = silex::Order::from_basis(field,
                                         sflint::FmpqMatConstRef(basis));
    }
    silex::Order maximal(field);
    if (!start.is_defined() || !maximal.maximal_order(start)) {
        return false;
    }
    out = std::move(maximal);
    return true;
}

silex::NumberField monic_quadratic_field(slong b0, slong c0) noexcept {
    sflint::FmpqPoly polynomial;
    ::fmpq_poly_set_coeff_si(polynomial.raw(), 2, 1);
    ::fmpq_poly_set_coeff_si(polynomial.raw(), 1, b0);
    ::fmpq_poly_set_coeff_si(polynomial.raw(), 0, c0);
    return silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(polynomial.raw()));
}

// The field defined by (n2 / d2) x^2 + (n1 / d1) x + (n0 / d0).
silex::NumberField rational_quadratic_field(slong n2, ulong d2, slong n1,
                                            ulong d1, slong n0,
                                            ulong d0) noexcept {
    sflint::FmpqPoly polynomial;
    sflint::Fmpq coefficient;
    ::fmpq_set_si(coefficient.raw(), n2, d2);
    ::fmpq_poly_set_coeff_fmpq(polynomial.raw(), 2, coefficient.raw());
    ::fmpq_set_si(coefficient.raw(), n1, d1);
    ::fmpq_poly_set_coeff_fmpq(polynomial.raw(), 1, coefficient.raw());
    ::fmpq_set_si(coefficient.raw(), n0, d0);
    ::fmpq_poly_set_coeff_fmpq(polynomial.raw(), 0, coefficient.raw());
    return silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(polynomial.raw()));
}

// The class order of `order` from the paired class/unit transaction with a
// `proven` request.
bool proven_class_number(sflint::Fmpz& out, const silex::Order& order) {
    sflint::Fmpz bound;
    if (!silex::factor_base_class_group_bound(sflint::FmpzRef(bound),
                                              order)) {
        return false;
    }
    if (::fmpz_cmp_ui(bound.raw(), 2) < 0) {
        ::fmpz_set_ui(bound.raw(), 2);
    }
    silex::ClassGroupComputeOptions options;
    options.requested_certification = silex::CertificationMode::proven;
    options.zeta_bf_max_cutoff = 20000;
    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    return units.compute_with_class_group(class_group, order,
                                          sflint::FmpzConstRef(bound),
                                          options, 128) &&
           class_group.certification_status() ==
                   silex::CertificationMode::proven &&
           class_group.order(sflint::FmpzRef(out));
}

// The ideal |a| Z + (omega - (b + t) / 2) Z of `form`, built as the ideal
// generated by |a| and omega - (b + t) / 2; its norm is checked to be |a|,
// so it is that lattice.
bool form_ideal(silex::Ideal& out,
                const silex::Order& order,
                const Context& context,
                const Form& form) {
    sflint::Fmpz abs_a;
    sflint::Fmpz shift;
    ::fmpz_abs(abs_a.raw(), form.a.raw());
    ::fmpz_add(shift.raw(), form.b.raw(), context.omega_trace.raw());
    if (!::fmpz_is_even(shift.raw())) {
        return false;
    }
    ::fmpz_fdiv_q_2exp(shift.raw(), shift.raw(), 1);
    silex::Element shift_element(context.field);
    silex::Element generator(context.field);
    silex::Element scalar(context.field);
    silex::OrderElement order_generator(order);
    silex::OrderElement order_scalar(order);
    silex::Ideal first(order);
    silex::Ideal second(order);
    silex::Ideal result(order);
    sflint::Fmpz norm;
    if (!shift_element.set_fmpz(sflint::FmpzConstRef(shift)) ||
        !generator.subtract(context.omega, shift_element) ||
        !scalar.set_fmpz(sflint::FmpzConstRef(abs_a)) ||
        !order_generator.set_element(generator) ||
        !order_scalar.set_element(scalar) ||
        !first.set_principal(order_scalar) ||
        !second.set_principal(order_generator) ||
        !result.add(first, second) || !result.norm(sflint::FmpzRef(norm)) ||
        ::fmpz_equal(norm.raw(), abs_a.raw()) == 0) {
        return false;
    }
    out = std::move(result);
    return true;
}

// True when multiplier * I(source) = I(target), as fractional ideals.
bool multiplier_maps(const silex::Order& order,
                     const silex::Element& multiplier,
                     const silex::Ideal& source,
                     const silex::Ideal& target) {
    silex::FractionalIdeal principal(order);
    silex::FractionalIdeal integral(order);
    silex::FractionalIdeal product(order);
    silex::FractionalIdeal expected(order);
    return principal.set_principal(multiplier) &&
           integral.set_integral(source) &&
           product.multiply(principal, integral) &&
           expected.set_integral(target) && product.equal(expected);
}

// A precision at which sigma_1(value) is evaluated without losing the
// result to cancellation: kCheckPrecision plus the bit size of the
// coefficients of value in the power basis.
slong evaluation_precision(const silex::Element& value) {
    sflint::FmpqPoly polynomial;
    if (!value.get_fmpq_poly(sflint::FmpqPolyRef(polynomial.raw()))) {
        return kCheckPrecision;
    }
    slong bits = 0;
    for (slong i = 0; i < ::fmpq_poly_length(polynomial.raw()); ++i) {
        const slong coefficient_bits = static_cast<slong>(
                ::fmpz_bits(polynomial.raw()->coeffs + i));
        bits = coefficient_bits > bits ? coefficient_bits : bits;
    }
    return kCheckPrecision + bits +
           static_cast<slong>(::fmpz_bits(polynomial.raw()->den));
}

// True when `distance` overlaps log|sigma_1(value)|, sigma_1 the real
// embedding at index 0, and has radius below 2^-40.
bool distance_matches(const silex::NumberField& field,
                      const silex::Element& value,
                      const sflint::Arb& distance) {
    const slong precision = evaluation_precision(value);
    silex::EmbeddingContext embeddings(field);
    sflint::Acb image;
    sflint::Arb absolute;
    sflint::Arb logarithm;
    if (!embeddings.refine(precision) ||
        !embeddings.evaluate(sflint::AcbRef(image), value, 0, precision)) {
        return false;
    }
    ::acb_abs(absolute.raw(), image.raw(), precision);
    ::arb_log(logarithm.raw(), absolute.raw(), precision);
    return ::arb_is_finite(distance.raw()) != 0 &&
           ::arb_overlaps(logarithm.raw(), distance.raw()) != 0 &&
           ::mag_cmp_2exp_si(arb_radref(distance.raw()), -40) < 0;
}

// --- Test 1: reduction and rho ---------------------------------------------

int test_reduction() {
    slong field_count = 0;
    for (slong discriminant = 5; discriminant < 2000; ++discriminant) {
        const slong radicand = fundamental_radicand(discriminant);
        if (radicand == 0) {
            continue;
        }
        ++field_count;
        const silex::NumberField field =
                silex::test::quadratic_field(radicand);
        silex::Order order;
        Context context;
        if (!maximal_order_of(order, field) ||
            !detail::real_quadratic_form_context_define(context, order,
                                                        kDistancePrecision) ||
            ::fmpz_cmp_si(context.discriminant.raw(), discriminant) != 0) {
            check(false, "context", discriminant);
            continue;
        }

        // Brute force over every form with |a|, |b| <= floor(sqrt D) + 2,
        // which contains every reduced form (|a|, b < sqrt D), against the
        // criterion |sqrt D - 2|a|| < b < sqrt D in floating point, which is
        // decided far from rounding for D < 2000.
        const double root = std::sqrt(static_cast<double>(discriminant));
        const slong limit = static_cast<slong>(root) + 2;
        std::vector<FormKey> reduced;
        std::map<FormKey, slong> index;
        Form form;
        for (slong a = -limit; a <= limit; ++a) {
            if (a == 0) {
                continue;
            }
            for (slong b = -limit; b <= limit; ++b) {
                const slong numerator = b * b - discriminant;
                if (numerator % (4 * a) != 0) {
                    continue;
                }
                const slong c = numerator / (4 * a);
                set_form_si(form, a, b, c);
                const double twice_a = 2.0 * std::fabs(static_cast<double>(a));
                const bool expected =
                        std::fabs(root - twice_a) < static_cast<double>(b) &&
                        static_cast<double>(b) < root;
                const bool actual =
                        detail::indefinite_form_is_reduced(context, form);
                check(expected == actual, "reducedness criterion",
                      discriminant);
                if (expected) {
                    index.emplace(FormKey{a, b, c},
                                  static_cast<slong>(reduced.size()));
                    reduced.emplace_back(a, b, c);
                }
            }
        }
        check(!reduced.empty(), "no reduced form", discriminant);

        // rho is a permutation of the reduced forms.
        std::vector<slong> image(reduced.size(), -1);
        std::vector<bool> hit(reduced.size(), false);
        Form next;
        for (std::size_t i = 0; i < reduced.size(); ++i) {
            set_form_si(form, std::get<0>(reduced[i]), std::get<1>(reduced[i]),
                        std::get<2>(reduced[i]));
            if (!detail::indefinite_form_rho(next, context, form)) {
                check(false, "rho failed", discriminant);
                continue;
            }
            const auto found = index.find(form_key(next));
            if (found == index.end()) {
                check(false, "rho of a reduced form is not reduced",
                      discriminant);
                continue;
            }
            check(!hit[static_cast<std::size_t>(found->second)],
                  "rho is not injective on reduced forms", discriminant);
            hit[static_cast<std::size_t>(found->second)] = true;
            image[i] = found->second;
        }

        // Classes in the wide sense: orbits of rho together with
        // (a, b, c) -> (-a, b, -c).
        std::vector<slong> parent(reduced.size());
        for (std::size_t i = 0; i < parent.size(); ++i) {
            parent[i] = static_cast<slong>(i);
        }
        auto find_root = [&](slong x) {
            while (parent[static_cast<std::size_t>(x)] != x) {
                x = parent[static_cast<std::size_t>(x)];
            }
            return x;
        };
        auto unite = [&](slong x, slong y) {
            x = find_root(x);
            y = find_root(y);
            if (x != y) {
                parent[static_cast<std::size_t>(x)] = y;
            }
        };
        for (std::size_t i = 0; i < reduced.size(); ++i) {
            if (image[i] >= 0) {
                unite(static_cast<slong>(i), image[i]);
            }
            const auto opposite = index.find(FormKey{-std::get<0>(reduced[i]),
                                                     std::get<1>(reduced[i]),
                                                     -std::get<2>(reduced[i])});
            if (opposite == index.end()) {
                check(false, "(-a, b, -c) of a reduced form is not reduced",
                      discriminant);
                continue;
            }
            unite(static_cast<slong>(i), opposite->second);
        }
        slong wide_classes = 0;
        for (std::size_t i = 0; i < parent.size(); ++i) {
            if (find_root(static_cast<slong>(i)) == static_cast<slong>(i)) {
                ++wide_classes;
            }
        }

        sflint::Fmpz class_number;
        if (!proven_class_number(class_number, order)) {
            check(false, "proven class number", discriminant);
            continue;
        }
        check(::fmpz_cmp_si(class_number.raw(), wide_classes) == 0,
              "wide cycle count differs from the class number",
              discriminant);
    }
    check(field_count == 607, "fundamental discriminant count", field_count);
    return failures == 0 ? 0 : 1;
}

// --- Test 2: multipliers ---------------------------------------------------

// A random form of discriminant D: b random of the parity of D with
// |b| <= bound, a a random signed divisor of (b^2 - D) / 4.
void random_form(Form& out,
                 const Context& context,
                 slong bound,
                 ulong& state) {
    sflint::Fmpz quarter;
    do {
        slong b = static_cast<slong>(next_random(state) %
                                     static_cast<ulong>(2 * bound + 1)) -
                  bound;
        if ((b & 1) != static_cast<slong>(
                               ::fmpz_fdiv_ui(context.discriminant.raw(), 2))) {
            ++b;
        }
        ::fmpz_set_si(out.b.raw(), b);
        ::fmpz_mul(quarter.raw(), out.b.raw(), out.b.raw());
        ::fmpz_sub(quarter.raw(), quarter.raw(), context.discriminant.raw());
        ::fmpz_fdiv_q_2exp(quarter.raw(), quarter.raw(), 2);
    } while (::fmpz_is_zero(quarter.raw()));
    fmpz_factor_t factors;
    ::fmpz_factor_init(factors);
    ::fmpz_factor(factors, quarter.raw());
    ::fmpz_one(out.a.raw());
    for (slong i = 0; i < factors->num; ++i) {
        const ulong exponent =
                next_random(state) % (factors->exp[i] + UWORD(1));
        for (ulong k = 0; k < exponent; ++k) {
            ::fmpz_mul(out.a.raw(), out.a.raw(), factors->p + i);
        }
    }
    ::fmpz_factor_clear(factors);
    if ((next_random(state) & 1) != 0) {
        ::fmpz_neg(out.a.raw(), out.a.raw());
    }
    ::fmpz_divexact(out.c.raw(), quarter.raw(), out.a.raw());
}

bool check_multipliers_on_field(const silex::NumberField& field,
                                slong label,
                                ulong& state) {
    silex::Order order;
    Context context;
    if (!maximal_order_of(order, field)) {
        check(false, "maximal order", label);
        return false;
    }
    if (!detail::real_quadratic_form_context_define(context, order,
                                                    kDistancePrecision)) {
        check(false, "context", label);
        return false;
    }
    const slong bound =
            4 * ::fmpz_get_si(context.sqrt_floor.raw()) + 1000;

    std::vector<detail::DistancedIndefiniteForm> reduced_forms;
    for (int trial = 0; trial < 12; ++trial) {
        Form start;
        random_form(start, context, bound, state);
        check(detail::indefinite_form_has_discriminant(context, start),
              "random form discriminant", label);

        // Each rho step, through reduction and three steps on the cycle.
        Form current;
        Form next;
        ::fmpz_set(current.a.raw(), start.a.raw());
        ::fmpz_set(current.b.raw(), start.b.raw());
        ::fmpz_set(current.c.raw(), start.c.raw());
        int steps_after_reduced = 0;
        slong steps = 0;
        while (steps_after_reduced < 3 && steps < 10000) {
            if (detail::indefinite_form_is_reduced(context, current)) {
                ++steps_after_reduced;
            }
            silex::Element psi;
            silex::Ideal source;
            silex::Ideal target;
            if (!detail::indefinite_form_rho(next, context, current) ||
                !detail::indefinite_form_rho_multiplier(psi, context,
                                                        current) ||
                !form_ideal(source, order, context, current) ||
                !form_ideal(target, order, context, next)) {
                check(false, "rho step", label);
                break;
            }
            check(multiplier_maps(order, psi, source, target),
                  "psi I(f) != I(rho f)", label);
            sflint::Arb step;
            check(detail::indefinite_form_rho_distance(step, context,
                                                       current) &&
                          distance_matches(field, psi, step),
                  "rho distance", label);
            if (detail::indefinite_form_is_reduced(context, current)) {
                check(detail::indefinite_form_is_reduced(context, next),
                      "rho of a reduced form is not reduced", label);
            }
            ::fmpz_swap(current.a.raw(), next.a.raw());
            ::fmpz_swap(current.b.raw(), next.b.raw());
            ::fmpz_swap(current.c.raw(), next.c.raw());
            ++steps;
        }
        check(steps_after_reduced == 3, "reduction did not finish", label);

        // Reduction with distance: I(g) = mu I(f).
        detail::DistancedIndefiniteForm value;
        silex::Element mu(field);
        silex::Ideal source;
        silex::Ideal target;
        if (!detail::distanced_form_set(value, context, start) ||
            !detail::distanced_form_reduce(value, context) ||
            !mu.set(value.multiplier) ||
            !form_ideal(source, order, context, start) ||
            !form_ideal(target, order, context, value.form)) {
            check(false, "distanced reduction", label);
            continue;
        }
        check(detail::indefinite_form_is_reduced(context, value.form),
              "distanced reduction is not reduced", label);
        check(multiplier_maps(order, mu, source, target),
              "mu I(f) != I(reduced f)", label);
        check(distance_matches(field, mu, value.distance),
              "reduction distance", label);
        reduced_forms.push_back(std::move(value));
    }

    // Composition: I(f1) I(f2) = d I(f3), and with distance
    // I(g) = mu I(f1) I(f2).
    for (int trial = 0; trial < 12; ++trial) {
        Form first;
        Form second;
        random_form(first, context, bound, state);
        random_form(second, context, bound, state);
        Form composite;
        sflint::Fmpz content;
        silex::Ideal first_ideal;
        silex::Ideal second_ideal;
        silex::Ideal composite_ideal;
        if (!detail::indefinite_form_compose(composite, content, context,
                                             first, second) ||
            !form_ideal(first_ideal, order, context, first) ||
            !form_ideal(second_ideal, order, context, second) ||
            !form_ideal(composite_ideal, order, context, composite)) {
            check(false, "composition", label);
            continue;
        }
        if (!::fmpz_is_one(content.raw())) {
            ++compositions_with_content;
        }
        silex::Ideal product(order);
        silex::Ideal scaled(order);
        silex::Ideal content_ideal(order);
        silex::OrderElement content_element(order);
        silex::Element content_value(field);
        check(content_value.set_fmpz(sflint::FmpzConstRef(content)) &&
                      content_element.set_element(content_value) &&
                      content_ideal.set_principal(content_element) &&
                      product.multiply(first_ideal, second_ideal) &&
                      scaled.multiply(content_ideal, composite_ideal) &&
                      product.equal(scaled),
              "I(f1) I(f2) != d I(f3)", label);

        detail::DistancedIndefiniteForm left;
        detail::DistancedIndefiniteForm right;
        detail::DistancedIndefiniteForm result;
        silex::Element mu(field);
        silex::Ideal target;
        if (!detail::distanced_form_set(left, context, first) ||
            !detail::distanced_form_set(right, context, second) ||
            !detail::distanced_form_compose(result, context, left, right) ||
            !mu.set(result.multiplier) ||
            !form_ideal(target, order, context, result.form)) {
            check(false, "composition with distance", label);
            continue;
        }
        check(detail::indefinite_form_is_reduced(context, result.form),
              "composition result is not reduced", label);
        check(multiplier_maps(order, mu, product, target),
              "mu I(f1) I(f2) != I(g)", label);
        check(distance_matches(field, mu, result.distance),
              "composition distance", label);
    }

    // Composition of forms that already carry multipliers, in place:
    // I(g) = mu I(start1) I(start2), with mu accumulated across steps.
    for (std::size_t i = 0; i + 1 < reduced_forms.size(); i += 2) {
        detail::DistancedIndefiniteForm& left = reduced_forms[i];
        const detail::DistancedIndefiniteForm& right = reduced_forms[i + 1];
        silex::Element left_mu(field);
        silex::Element right_mu(field);
        silex::Ideal left_ideal;
        silex::Ideal right_ideal;
        if (!left_mu.set(left.multiplier) ||
            !right_mu.set(right.multiplier) ||
            !form_ideal(left_ideal, order, context, left.form) ||
            !form_ideal(right_ideal, order, context, right.form)) {
            check(false, "carried composition setup", label);
            continue;
        }
        silex::Ideal product(order);
        silex::Element carried(field);
        silex::Element total(field);
        silex::Ideal target;
        silex::Element base_inverse(field);
        silex::Element composition_multiplier(field);
        if (!product.multiply(left_ideal, right_ideal) ||
            !carried.multiply(left_mu, right_mu) ||
            !detail::distanced_form_compose(left, context, left, right) ||
            !total.set(left.multiplier) ||
            !form_ideal(target, order, context, left.form) ||
            !base_inverse.invert(carried) ||
            !composition_multiplier.multiply(base_inverse, total)) {
            check(false, "carried composition", label);
            continue;
        }
        // total = carried * (composition multiplier), and the composition
        // multiplier maps I(left) I(right) to I(g).
        check(multiplier_maps(order, composition_multiplier, product,
                              target),
              "carried composition multiplier", label);
        check(distance_matches(field, total, left.distance),
              "carried composition distance", label);
    }
    return true;
}

// A snapshot of a distanced form, to check that a failed operation leaves
// it unchanged.
struct DistancedSnapshot {
    Form form;
    silex::Element multiplier;
    sflint::Arb distance;
};

void copy_form(Form& out, const Form& input) noexcept {
    ::fmpz_set(out.a.raw(), input.a.raw());
    ::fmpz_set(out.b.raw(), input.b.raw());
    ::fmpz_set(out.c.raw(), input.c.raw());
}

bool take_snapshot(DistancedSnapshot& out,
                   const detail::DistancedIndefiniteForm& value,
                   const silex::NumberField& field) {
    copy_form(out.form, value.form);
    ::arb_set(out.distance.raw(), value.distance.raw());
    return out.multiplier.define(field) &&
           out.multiplier.set(value.multiplier);
}

bool matches_snapshot(const DistancedSnapshot& snapshot,
                      const detail::DistancedIndefiniteForm& value) {
    return form_equal(snapshot.form, value.form) &&
           value.multiplier.equal(snapshot.multiplier) &&
           ::arb_equal(value.distance.raw(), snapshot.distance.raw()) != 0;
}

// The failure contracts of the header: every operation declines a form of
// another discriminant and leaves its documented outputs unchanged, the
// context declines every order outside its scope, and rho may write over
// its input.
void check_failure_contracts() {
    const slong label = 0;
    const silex::NumberField field = silex::test::quadratic_field(13);
    silex::Order order;
    Context context;
    if (!maximal_order_of(order, field) ||
        !detail::real_quadratic_form_context_define(context, order,
                                                    kDistancePrecision)) {
        check(false, "failure contracts: context", label);
        return;
    }
    // D = 13: (1, 3, -1) is reduced, (3, 5, 1) and (3, 7, 3) are not;
    // (1, 1, -1) has discriminant 5.
    Form valid;
    Form unreduced;
    Form wide;
    Form wrong;
    set_form_si(valid, 1, 3, -1);
    set_form_si(unreduced, 3, 5, 1);
    set_form_si(wide, 3, 7, 3);
    set_form_si(wrong, 1, 1, -1);
    check(detail::indefinite_form_is_reduced(context, valid) &&
                  detail::indefinite_form_has_discriminant(context,
                                                           unreduced) &&
                  !detail::indefinite_form_is_reduced(context, unreduced) &&
                  detail::indefinite_form_has_discriminant(context, wide),
          "failure contracts: test forms", label);
    check(!detail::indefinite_form_has_discriminant(context, wrong) &&
                  !detail::indefinite_form_is_reduced(context, wrong),
          "wrong discriminant accepted", label);

    // rho leaves `out` unchanged.
    Form out;
    Form expected;
    set_form_si(out, 7, 8, 9);
    set_form_si(expected, 7, 8, 9);
    check(!detail::indefinite_form_rho(out, context, wrong) &&
                  form_equal(out, expected),
          "rho of a wrong form", label);

    // The rho multiplier and distance decline.
    silex::Element psi(field);
    sflint::Arb step;
    check(!detail::indefinite_form_rho_multiplier(psi, context, wrong),
          "rho multiplier of a wrong form", label);
    check(!detail::indefinite_form_rho_distance(step, context, wrong),
          "rho distance of a wrong form", label);

    // Composition leaves `out` and `content` unchanged, in either slot.
    sflint::Fmpz content;
    ::fmpz_set_si(content.raw(), 11);
    check(!detail::indefinite_form_compose(out, content, context, valid,
                                           wrong) &&
                  !detail::indefinite_form_compose(out, content, context,
                                                   wrong, valid) &&
                  form_equal(out, expected) &&
                  ::fmpz_equal_si(content.raw(), 11) != 0,
          "composition with a wrong form", label);

    // The distanced operations leave their values unchanged.  `value`
    // carries one rho step, so its multiplier and distance are not trivial;
    // `broken` carries a form of discriminant 5.
    detail::DistancedIndefiniteForm value;
    detail::DistancedIndefiniteForm other;
    detail::DistancedIndefiniteForm broken;
    if (!detail::distanced_form_set(value, context, unreduced) ||
        !detail::distanced_form_rho(value, context) ||
        !detail::distanced_form_set(other, context, valid) ||
        !detail::distanced_form_set(broken, context, valid)) {
        check(false, "failure contracts: distanced forms", label);
        return;
    }
    check(!detail::distanced_form_set(broken, context, wrong),
          "distanced set of a wrong form", label);
    copy_form(broken.form, wrong);
    DistancedSnapshot snapshot;
    DistancedSnapshot broken_snapshot;
    if (!take_snapshot(snapshot, value, field) ||
        !take_snapshot(broken_snapshot, broken, field)) {
        check(false, "failure contracts: snapshot", label);
        return;
    }
    check(!detail::distanced_form_rho(broken, context) &&
                  matches_snapshot(broken_snapshot, broken),
          "distanced rho of a wrong form", label);
    check(!detail::distanced_form_reduce(broken, context) &&
                  matches_snapshot(broken_snapshot, broken),
          "distanced reduction of a wrong form", label);
    check(!detail::distanced_form_compose(value, context, other, broken) &&
                  !detail::distanced_form_compose(value, context, broken,
                                                  other) &&
                  matches_snapshot(snapshot, value),
          "distanced composition with a wrong form", label);
    check(!detail::distanced_form_compose(value, context, value, broken) &&
                  matches_snapshot(snapshot, value),
          "aliased distanced composition with a wrong form", label);

    // rho with `out` aliasing `form`, on a reduced and two unreduced forms;
    // for (3, 7, 3) the modulus 2|c| = 6 makes r depend on b.
    for (const Form* input : {&valid, &unreduced, &wide}) {
        Form separate;
        Form aliased;
        copy_form(aliased, *input);
        check(detail::indefinite_form_rho(separate, context, *input) &&
                      detail::indefinite_form_rho(aliased, context,
                                                  aliased) &&
                      form_equal(separate, aliased),
              "rho with out aliasing form", label);
    }

    // The context declines orders outside its scope.
    Context declined;
    check(!detail::real_quadratic_form_context_define(declined, order, 0) &&
                  !detail::real_quadratic_form_context_define(declined,
                                                              order, -1),
          "context accepts precision <= 0", label);
    check(!detail::real_quadratic_form_context_define(
                  declined, silex::Order(), kDistancePrecision),
          "context accepts an undefined order", label);
    const silex::NumberField imaginary_field =
            silex::test::quadratic_field(-5);
    silex::Order imaginary;
    check(maximal_order_of(imaginary, imaginary_field) &&
                  !detail::real_quadratic_form_context_define(
                          declined, imaginary, kDistancePrecision),
          "context accepts an imaginary order", label);
    sflint::Fmpz conductor;
    ::fmpz_set_ui(conductor.raw(), 2);
    const silex::Order nonmaximal = silex::Order::quadratic_order(
            field, sflint::FmpzConstRef(conductor));
    check(nonmaximal.is_defined() && nonmaximal.maximality_known() &&
                  !nonmaximal.is_maximal() &&
                  !detail::real_quadratic_form_context_define(
                          declined, nonmaximal, kDistancePrecision),
          "context accepts a non-maximal order", label);
    sflint::FmpqPoly cubic;
    ::fmpq_poly_set_coeff_si(cubic.raw(), 3, 1);
    ::fmpq_poly_set_coeff_si(cubic.raw(), 0, -2);
    const silex::NumberField cubic_field = silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(cubic.raw()));
    silex::Order cubic_order;
    check(maximal_order_of(cubic_order, cubic_field) &&
                  !detail::real_quadratic_form_context_define(
                          declined, cubic_order, kDistancePrecision),
          "context accepts a cubic order", label);
}

int test_multipliers() {
    ulong state = UWORD(0x5eed1314);
    const slong radicands[] = {2, 3, 5, 6, 7, 10, 13, 15, 79, 82, 210, 10007};
    for (const slong radicand : radicands) {
        check_multipliers_on_field(silex::test::quadratic_field(radicand),
                                   radicand, state);
    }
    // Fields of the generic backend kind: omega is not the radicand's.
    check_multipliers_on_field(monic_quadratic_field(-1, -1), -5, state);
    check_multipliers_on_field(monic_quadratic_field(2, -104002), -416012,
                               state);
    check_multipliers_on_field(monic_quadratic_field(-1, -25000000),
                               -100000001, state);
    // Non-monic rational defining polynomials with theta = (-1 + sqrt D) / 4
    // (D = 5 and 10009), and the non-squarefree monic x^2 - 12 (D = 12): s
    // = 1/2, 1/2 and 2 in sqrt D = (2 theta + b0) / s.
    check_multipliers_on_field(rational_quadratic_field(3, 1, 3, 2, -3, 4),
                               -1005, state);
    check_multipliers_on_field(
            rational_quadratic_field(3, 5, 3, 10, -3753, 10), -10009, state);
    check_multipliers_on_field(monic_quadratic_field(0, -12), -2012, state);
    check(compositions_with_content > 0, "no composition with content d > 1",
          compositions_with_content);
    check_failure_contracts();
    return failures == 0 ? 0 : 1;
}

// --- Test 3: distance around the principal cycle ---------------------------

// The continued-fraction fundamental unit of `field`.
// quadratic_fundamental_unit accepts monic integral defining polynomials
// only, so for any other field it is computed on the field F' of
// x^2 - t x + (t^2 - D) / 4, the minimal polynomial of omega, and carried
// to `field` by the isomorphism theta' -> omega.
bool fundamental_unit_oracle(silex::Element& out,
                             const silex::NumberField& field,
                             const Context& context) {
    const fmpq_poly_struct* defining = field.raw_flint_field()->pol;
    if (::fmpq_poly_is_monic(defining) != 0 &&
        ::fmpz_is_one(fmpq_poly_denref(defining)) != 0) {
        return silex::quadratic_fundamental_unit(out, field);
    }
    sflint::Fmpz norm;
    ::fmpz_mul(norm.raw(), context.omega_trace.raw(),
               context.omega_trace.raw());
    ::fmpz_sub(norm.raw(), norm.raw(), context.discriminant.raw());
    ::fmpz_fdiv_q_2exp(norm.raw(), norm.raw(), 2);
    const silex::NumberField monic = monic_quadratic_field(
            -::fmpz_get_si(context.omega_trace.raw()),
            ::fmpz_get_si(norm.raw()));
    silex::Element unit(monic);
    sflint::FmpqPoly coefficients;
    if (!silex::quadratic_fundamental_unit(unit, monic) ||
        !unit.get_fmpq_poly(sflint::FmpqPolyRef(coefficients.raw()))) {
        return false;
    }
    sflint::Fmpq u;
    sflint::Fmpq v;
    ::fmpq_poly_get_coeff_fmpq(u.raw(), coefficients.raw(), 0);
    ::fmpq_poly_get_coeff_fmpq(v.raw(), coefficients.raw(), 1);
    sflint::FmpqPoly constant;
    sflint::FmpqPoly linear;
    ::fmpq_poly_set_fmpq(constant.raw(), u.raw());
    ::fmpq_poly_set_fmpq(linear.raw(), v.raw());
    silex::Element constant_element(field);
    silex::Element linear_element(field);
    silex::Element scaled(field);
    silex::Element result(field);
    if (!constant_element.set_fmpq_poly(
                sflint::FmpqPolyConstRef(constant.raw())) ||
        !linear_element.set_fmpq_poly(
                sflint::FmpqPolyConstRef(linear.raw())) ||
        !scaled.multiply(linear_element, context.omega) ||
        !result.add(constant_element, scaled)) {
        return false;
    }
    out = std::move(result);
    return true;
}

// Walks the principal cycle in the wide sense, from (1, b0, c0) to the first
// form (+-1, b0, +-c0), and checks that the product of the multipliers is
// +-epsilon_0 with |sigma_1(epsilon_0)| > 1 and that the distance encloses
// log|sigma_1(epsilon_0)|.
void check_principal_cycle(const silex::NumberField& field, slong label) {
    silex::Order order;
    Context context;
    if (!maximal_order_of(order, field)) {
        check(false, "maximal order", label);
        return;
    }
    if (!detail::real_quadratic_form_context_define(context, order,
                                                    kDistancePrecision)) {
        check(false, "context", label);
        return;
    }
    // b0 = the largest b <= floor(sqrt D) with b = D mod 2.
    Form principal;
    ::fmpz_set(principal.b.raw(), context.sqrt_floor.raw());
    if (::fmpz_fdiv_ui(principal.b.raw(), 2) !=
        ::fmpz_fdiv_ui(context.discriminant.raw(), 2)) {
        ::fmpz_sub_ui(principal.b.raw(), principal.b.raw(), 1);
    }
    ::fmpz_one(principal.a.raw());
    ::fmpz_mul(principal.c.raw(), principal.b.raw(), principal.b.raw());
    ::fmpz_sub(principal.c.raw(), principal.c.raw(),
               context.discriminant.raw());
    ::fmpz_fdiv_q_2exp(principal.c.raw(), principal.c.raw(), 2);
    Form opposite;
    ::fmpz_neg(opposite.a.raw(), principal.a.raw());
    ::fmpz_set(opposite.b.raw(), principal.b.raw());
    ::fmpz_neg(opposite.c.raw(), principal.c.raw());
    check(detail::indefinite_form_is_reduced(context, principal),
          "principal form is not reduced", label);

    detail::DistancedIndefiniteForm value;
    if (!detail::distanced_form_set(value, context, principal)) {
        check(false, "principal form", label);
        return;
    }
    slong steps = 0;
    do {
        if (!detail::distanced_form_rho(value, context)) {
            check(false, "rho step", label);
            return;
        }
        ++steps;
    } while (!form_equal(value.form, principal) &&
             !form_equal(value.form, opposite) && steps < 100000);
    check(steps < 100000, "principal cycle did not close", label);

    silex::Element product(field);
    silex::Element unit(field);
    silex::Element inverse(field);
    silex::Element negated(field);
    if (!product.set(value.multiplier) ||
        !fundamental_unit_oracle(unit, field, context)) {
        check(false, "fundamental unit", label);
        return;
    }
    // Normalize to |sigma_1(epsilon_0)| > 1.
    const slong precision = evaluation_precision(unit);
    silex::EmbeddingContext embeddings(field);
    sflint::Acb image;
    sflint::Arb absolute;
    if (!embeddings.refine(precision) ||
        !embeddings.evaluate(sflint::AcbRef(image), unit, 0, precision)) {
        check(false, "embedding", label);
        return;
    }
    ::acb_abs(absolute.raw(), image.raw(), precision);
    if (::arb_contains_si(absolute.raw(), 1) != 0) {
        check(false, "unit embedding", label);
        return;
    }
    sflint::Arb one;
    ::arb_one(one.raw());
    if (::arb_lt(absolute.raw(), one.raw()) != 0) {
        check(inverse.invert(unit), "invert", label);
        unit = std::move(inverse);
    }
    check(negated.negate(unit), "negate", label);
    check(product.equal(unit) || product.equal(negated),
          "cycle product is not +-epsilon_0", label);
    check(::arb_is_positive(value.distance.raw()) != 0,
          "cycle distance is not positive", label);
    check(distance_matches(field, unit, value.distance),
          "cycle distance does not enclose log epsilon_0", label);
}

int test_distance() {
    slong field_count = 0;
    for (slong discriminant = 5; discriminant < 2000; ++discriminant) {
        const slong radicand = fundamental_radicand(discriminant);
        if (radicand == 0) {
            continue;
        }
        ++field_count;
        check_principal_cycle(silex::test::quadratic_field(radicand),
                              discriminant);
    }
    check(field_count == 607, "fundamental discriminant count", field_count);
    check_principal_cycle(monic_quadratic_field(-1, -1), -5);
    check_principal_cycle(monic_quadratic_field(2, -104002), -416012);
    check_principal_cycle(monic_quadratic_field(-1, -25000000), -100000001);
    check_principal_cycle(rational_quadratic_field(3, 1, 3, 2, -3, 4), -1005);
    check_principal_cycle(rational_quadratic_field(3, 5, 3, 10, -3753, 10),
                          -10009);
    check_principal_cycle(monic_quadratic_field(0, -12), -2012);
    return failures == 0 ? 0 : 1;
}


// Test 4 of docs/specs/real-quadratic-forms.md Section 11.1 for one field:
// every relation of the form route (the rational ones, then random ones
// through both phases of real_relations) has the exponent row that
// Relation::set_generator computes from its generator by exact
// factorization, the route's own check accepts it, and the same generator
// with one exponent changed is rejected.  `bound` is the norm bound of the
// factor base.
void check_form_relations(const silex::NumberField& field, slong bound,
                          slong label) {
    silex::Order order(field);
    if (!maximal_order_of(order, field)) {
        check(false, "relations: maximal order", label);
        return;
    }
    check(detail::real_quadratic_form_route_eligible(order),
          "relations: route eligible", label);
    silex::FactorBase base(order);
    sflint::Fmpz norm_bound;
    ::fmpz_set_si(norm_bound.raw(), bound);
    if (!base.build_prime_ideal_norm_bounded(
                sflint::FmpzConstRef(norm_bound))) {
        check(false, "relations: factor base", label);
        return;
    }
    detail::RealQuadraticFormRouteState state;
    const ulong seed = UWORD(0x5eed) + static_cast<ulong>(label);
    if (!detail::real_quadratic_form_route_setup(state, order, base, seed,
                                                 nullptr)) {
        check(false, "relations: route setup", label);
        return;
    }
    std::vector<detail::RealQuadraticFormRelation> relations;
    if (!detail::real_quadratic_form_rational_relations(relations, state)) {
        check(false, "relations: rational relations", label);
        return;
    }
    const slong rational_count = static_cast<slong>(relations.size());
    // The first phase of real_relations stops after nsubFB + RELSUP
    // relations, as the route's driver sets it.
    state.first_phase_limit =
            static_cast<slong>(state.subfactor_base.size()) + 5;
    const slong random_target = state.first_phase_limit + 12;
    slong second_phase = 0;
    for (slong i = 0; i < random_target; ++i) {
        detail::RealQuadraticFormRelation relation;
        const bool first = state.first &&
                           state.first_phase_found < state.first_phase_limit;
        if (detail::real_quadratic_form_next_relation(relation, state,
                                                      100000) !=
            detail::RealQuadraticFormSearchStatus::found) {
            check(false, "relations: next relation", label);
            return;
        }
        if (!first) {
            ++second_phase;
        }
        relations.push_back(std::move(relation));
    }
    check(rational_count > 0, "relations: rational relations exist", label);
    check(second_phase > 0, "relations: second phase reached", label);

    const slong length = base.length();
    // The driver's form: one Relation defined once and reused for every
    // candidate, accepted and rejected ones interleaved.
    silex::Relation reused(base);
    check(reused.is_defined(), "relations: reused relation defined", label);
    for (std::size_t i = 0; i < relations.size(); ++i) {
        const detail::RealQuadraticFormRelation& relation = relations[i];
        const slong index = label * 1000 + static_cast<slong>(i);
        check(sflint::fmpz_mat_nrows(sflint::FmpzMatConstRef(relation.row)) ==
                              1 &&
                      sflint::fmpz_mat_ncols(
                              sflint::FmpzMatConstRef(relation.row)) ==
                              length,
              "relations: row shape", index);
        silex::Relation factored(base);
        if (!factored.set_generator(relation.generator)) {
            check(false, "relations: generator factors", index);
            continue;
        }
        check(::fmpz_mat_equal(factored.exponents_ref().raw(),
                               relation.row.raw()) != 0,
              "relations: row equals the generator's factorization", index);
        silex::Relation accepted;
        check(detail::real_quadratic_form_relation_checked(accepted, base,
                                                           relation),
              "relations: route check accepts", index);

        // One exponent changed by one: the generator no longer matches.
        detail::RealQuadraticFormRelation corrupted;
        corrupted.row = sflint::FmpzMat(1, length);
        ::fmpz_mat_set(corrupted.row.raw(), relation.row.raw());
        const slong column = static_cast<slong>(i) % length;
        ::fmpz_add_ui(fmpz_mat_entry(corrupted.row.raw(), 0, column),
                      fmpz_mat_entry(corrupted.row.raw(), 0, column), 1);
        corrupted.generator = silex::Element(field);
        if (!corrupted.generator.set(relation.generator)) {
            check(false, "relations: generator copy", index);
            continue;
        }
        silex::Relation rejected;
        check(!detail::real_quadratic_form_relation_checked(rejected, base,
                                                            corrupted),
              "relations: route check rejects a corrupted row", index);
        check(detail::real_quadratic_form_relation_matches(reused, relation),
              "relations: reused check accepts", index);
        check(::fmpz_mat_equal(reused.exponents_ref().raw(),
                               relation.row.raw()) != 0,
              "relations: reused relation holds the row", index);
        check(!detail::real_quadratic_form_relation_matches(reused,
                                                            corrupted),
              "relations: reused check rejects a corrupted row", index);
    }
}

// quadratic_subfactor_base_declines_at_bound on the maximal order of
// `field`, of discriminant `discriminant`, at `bound`: the expected answer,
// and the form route's setup on the norm-bounded base at that bound, which
// declines exactly when the precheck is certain of it.
void check_subfactor_base_decline(const silex::NumberField& field,
                                  slong discriminant, slong bound,
                                  bool declines) {
    const slong label = discriminant * 1000 + bound;
    silex::Order order(field);
    if (!maximal_order_of(order, field)) {
        check(false, "decline: maximal order", label);
        return;
    }
    sflint::Fmpz order_discriminant;
    check(order.discriminant(sflint::FmpzRef(order_discriminant)) &&
                  ::fmpz_equal_si(order_discriminant.raw(), discriminant),
          "decline: discriminant", label);
    sflint::Fmpz norm_bound;
    ::fmpz_set_si(norm_bound.raw(), bound);
    check(detail::quadratic_subfactor_base_declines_at_bound(
                  sflint::FmpzConstRef(order_discriminant),
                  sflint::FmpzConstRef(norm_bound)) == declines,
          declines ? "decline: precheck declines"
                   : "decline: precheck keeps the form route",
          label);
    silex::FactorBase base(order);
    if (!base.build_prime_ideal_norm_bounded(
                sflint::FmpzConstRef(norm_bound))) {
        check(false, "decline: factor base", label);
        return;
    }
    detail::RealQuadraticFormRouteState state;
    check(detail::real_quadratic_form_route_setup(
                  state, order, base, UWORD(0x5eed), nullptr) == !declines,
          declines ? "decline: route setup declines"
                   : "decline: route setup succeeds",
          label);
}

// The precheck counts the split primes p <= bound against the
// sub-factor-base minimum: 2 at D = 5, 12 and 31333 (at most 16 bits), 3
// at D = 416012 (19 bits).  The first split primes are 11, 19 (D = 5);
// 11, 13 (D = 12); 3, 7 (D = 31333); 7, 11, 13 (D = 416012).
int test_subfactor_base_decline() {
    const silex::NumberField q5 = silex::test::quadratic_field(5);
    check_subfactor_base_decline(q5, 5, 11, true);
    check_subfactor_base_decline(q5, 5, 18, true);
    check_subfactor_base_decline(q5, 5, 19, false);
    const silex::NumberField q3 = silex::test::quadratic_field(3);
    check_subfactor_base_decline(q3, 12, 12, true);
    check_subfactor_base_decline(q3, 12, 13, false);
    const silex::NumberField q31333 = silex::test::quadratic_field(31333);
    check_subfactor_base_decline(q31333, 31333, 6, true);
    check_subfactor_base_decline(q31333, 31333, 7, false);
    const silex::NumberField q104002 = monic_quadratic_field(2, -104002);
    check_subfactor_base_decline(q104002, 416012, 12, true);
    check_subfactor_base_decline(q104002, 416012, 13, false);
    // A bound that is not positive is never a certain decline.
    sflint::Fmpz five;
    sflint::Fmpz zero;
    ::fmpz_set_si(five.raw(), 5);
    check(!detail::quadratic_subfactor_base_declines_at_bound(
                  sflint::FmpzConstRef(five), sflint::FmpzConstRef(zero)),
          "decline: zero bound keeps the form route", 0);
    // A bound that does not fit a word is never a certain decline.
    sflint::Fmpz huge;
    ::fmpz_one(huge.raw());
    ::fmpz_mul_2exp(huge.raw(), huge.raw(), 63);
    check(!detail::quadratic_subfactor_base_declines_at_bound(
                  sflint::FmpzConstRef(five), sflint::FmpzConstRef(huge)),
          "decline: word-sized-overflow bound keeps the form route", 0);
    return failures == 0 ? 0 : 1;
}

int test_relations() {
    // Section 11.2 rows and the narrow/wide pair D = 12, D = 60.
    check_form_relations(silex::test::quadratic_field(3), 60, 12);
    check_form_relations(silex::test::quadratic_field(15), 60, 60);
    check_form_relations(silex::test::quadratic_field(210), 200, 840);
    check_form_relations(silex::test::quadratic_field(31333), 400, 31333);
    check_form_relations(monic_quadratic_field(2, -104002), 600, 416012);
    check_form_relations(monic_quadratic_field(-1, -25000000), 1500,
                         100000001);
    return failures == 0 ? 0 : 1;
}


// One row of test 7 (class part) of docs/specs/real-quadratic-forms.md
// Section 11.1: the field x^2 + b0 x + c0 and GP 2.17's bnfinit(f, 1)
// class group (cyc, in Silex's ascending order) and regulator.
struct RouteRow {
    slong b0;
    slong c0;
    slong class_order;
    std::vector<slong> invariants;
    const char* regulator;
    // False when the GRH factor base has fewer unramified prime forms than
    // the sub-factor-base needs (select_quadratic_subfactor_base: 2, or 3
    // above 16 bits of D): the route declines and the LLL relation route
    // runs the order (decision Q-U3 a), recorded in the audit.
    bool form_route = true;
    // True when the transaction asks the form route for more relations
    // (extend_real_quadratic_form_relations_).
    bool extends = false;
};

// Counts, on the class_group module, the form route's row_check_rejected
// events and its extension slices.
struct RouteEventCounts {
    slong rejected = 0;
    slong extensions = 0;
    slong form_attempts = 0;
};

void route_event_callback(void* user,
                          silex::DiagnosticsModule,
                          silex::ProfileEvent event,
                          const char*,
                          const char* label) noexcept {
    RouteEventCounts* counts = static_cast<RouteEventCounts*>(user);
    if (label == nullptr) {
        return;
    }
    if (event == silex::ProfileEvent::event &&
        std::strcmp(label,
                    "class_group.real_quadratic_form_relations."
                    "row_check_rejected") == 0) {
        ++counts->rejected;
    }
    if (event == silex::ProfileEvent::begin_scope &&
        std::strcmp(label,
                    "class_group.extend_real_quadratic_form_relations") ==
                0) {
        ++counts->extensions;
    }
    if (event == silex::ProfileEvent::begin_scope &&
        std::strcmp(label,
                    "class_group.compute_tentative_real_quadratic_form_"
                    "candidate") == 0) {
        ++counts->form_attempts;
    }
}

// The grh class/unit transaction on the maximal order of the row's field
// runs the real quadratic form route (audit.policy.relations) or, for a
// row marked so, declines it to the LLL relation route, and publishes
// the class group and units with labels grh and completeness basis
// belabas_friedman, and gives GP's class order, invariants, unit rank 1
// and a regulator overlapping GP's.  With profiling on, no form-route row
// fails its check against the generator (a wrong row convention would be
// dropped there, silently), and a row marked so runs the extension.
void check_route_row(const RouteRow& row) {
    const slong label = row.c0;
    silex::NumberField field = monic_quadratic_field(row.b0, row.c0);
    silex::Order order(field);
    if (!maximal_order_of(order, field)) {
        check(false, "route: maximal order", label);
        return;
    }
    sflint::Fmpz factor_base_bound;
    if (!silex::factor_base_class_group_bound(
                sflint::FmpzRef(factor_base_bound), order)) {
        check(false, "route: factor base bound", label);
        return;
    }
    silex::ClassGroupComputeOptions options;
    options.requested_certification = silex::CertificationMode::grh;
    options.zeta_bf_max_cutoff = 20000;
    silex::DiagnosticsContext diagnostics;
    silex::diagnostics_context_init(diagnostics);
    RouteEventCounts counts;
    silex::diagnostics_set_profiling(
            diagnostics, true,
            silex::diagnostics_module_bit(
                    silex::DiagnosticsModule::class_group),
            route_event_callback, &counts);
    options.diagnostics = &diagnostics;
    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    detail::ClassUnitTransactionReport audit;
    if (!detail::compute_class_unit_transaction(
                units, class_group, order,
                sflint::FmpzConstRef(factor_base_bound), options, 128,
                audit) ||
        !audit.final_result_published) {
        check(false, "route: transaction published", label);
        return;
    }
    check(audit.policy.relations ==
                  (row.form_route
                           ? detail::NativeRelationStrategy::
                                     real_quadratic_forms
                           : detail::NativeRelationStrategy::lll),
          row.form_route ? "route: the real quadratic form route ran"
                         : "route: the declined route left the LLL route",
          label);
    check(class_group.certification_status() ==
                          silex::CertificationMode::grh &&
                  units.certification_status() ==
                          silex::CertificationMode::grh,
          "route: labels grh", label);
    check(class_group.class_unit_completeness_basis() ==
                  silex::ClassUnitCompletenessBasis::belabas_friedman,
          "route: completeness basis belabas_friedman", label);
    sflint::Fmpz class_order;
    check(class_group.order(sflint::FmpzRef(class_order)) &&
                  ::fmpz_equal_si(class_order.raw(), row.class_order),
          "route: class order", label);
    const slong count = static_cast<slong>(row.invariants.size());
    bool invariants_match = class_group.invariant_count() == count;
    for (slong i = 0; invariants_match && i < count; ++i) {
        sflint::Fmpz invariant;
        invariants_match =
                class_group.invariant(sflint::FmpzRef(invariant), i) &&
                ::fmpz_equal_si(invariant.raw(),
                                row.invariants[static_cast<std::size_t>(i)]);
    }
    check(invariants_match, "route: SNF invariants", label);
    check(units.free_rank() == 1, "route: unit rank", label);
    sflint::Arb regulator;
    sflint::Arb expected;
    check(units.regulator(sflint::ArbRef(regulator)) &&
                  ::arb_set_str(expected.raw(), row.regulator, 128) == 0 &&
                  sflint::arb_overlaps(sflint::ArbConstRef(regulator),
                                       sflint::ArbConstRef(expected)),
          "route: regulator overlaps GP's", label);
#if defined(SILEX_ENABLE_PROFILING) && SILEX_ENABLE_PROFILING
    check(counts.rejected == 0, "route: no relation row rejected", label);
    check(!row.extends || counts.extensions > 0,
          "route: the extension ran", label);
    // A row that declines is decided at policy selection, from D and the
    // selected bound: the form route is never attempted.
    check(row.form_route ? counts.form_attempts > 0
                         : counts.form_attempts == 0,
          row.form_route ? "route: the form route was attempted"
                         : "route: the declined route was never attempted",
          label);
#endif
}

// GP 2.17 bnfinit(f, 1).cyc and .reg; the 11 rows of Section 11.2 (with
// h = 19 for x^2 - 31333), x^2 - 10 of test/t-class-unit-matrix.cpp,
// D = 12 and D = 60, and x^2 - 9699690 (h = 64), which runs the form
// route's extension.  The first five rows decline the route: their GRH
// bases hold at most one unramified prime form.  D = 12 and 60, whose
// narrow class numbers 2 and 4 differ from the wide ones, therefore check
// the wide group on the LLL route only; on the form route x^2 - 10007
// (narrow [2], wide h = 1) and the other rows with N(eps) = +1 check it.
int test_route() {
    const RouteRow rows[] = {
            {0, -3, 1, {},
             "[1.316957896924816708625046347 +/- 1e-25]", false},
            {0, -15, 2, {2},
             "[2.063437068895560546727281172 +/- 1e-25]", false},
            {0, -5, 1, {},
             "[0.4812118250596034474977589134 +/- 1e-25]", false},
            {0, -10, 2, {2},
             "[1.818446459232066823483698963 +/- 1e-25]", false},
            {0, -210, 4, {2, 2},
             "[4.060145612748403260024260143 +/- 1e-25]", false},
            {0, -10007, 1, {}, "[69.14968282293183192827068483 +/- 1e-25]"},
            {0, -31333, 19, {19},
             "[5.176181650353663604397814460 +/- 1e-25]"},
            {0, -100003, 1, {}, "[400.4241114784263635371377856 +/- 1e-25]"},
            {2, -104002, 1, {}, "[242.0117194172006911370834626 +/- 1e-25]"},
            {-1, -25000000, 720, {720},
             "[9.903487555036128036114197992 +/- 1e-25]"},
            {-1, -25000001, 212, {2, 106},
             "[18.19753721763815524762764956 +/- 1e-25]"},
            {-1, -2500000001, 1134, {1134},
             "[22.80270737887624708436674445 +/- 1e-25]"},
            {0, -9699690, 64, {2, 2, 2, 2, 2, 2},
             "[46.37608387749656492155591569 +/- 1e-25]", true, true},
    };
    for (const RouteRow& row : rows) {
        check_route_row(row);
    }
    return failures == 0 ? 0 : 1;
}

// The two largest rows of Section 11.2, in a part of their own.
int test_route_large() {
    const RouteRow rows[] = {
            {-1, -250000000002, 8, {2, 4},
             "[180537.3290318960130837448360 +/- 1e-20]"},
            {-1, -25000000000002, 120, {2, 2, 30},
             "[146087.8092940598765605310853 +/- 1e-20]"},
    };
    for (const RouteRow& row : rows) {
        check_route_row(row);
    }
    return failures == 0 ? 0 : 1;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        std::fprintf(stderr,
                     "usage: %s reduction|multipliers|distance|"
                     "subfactor-base-decline|relations|"
                     "route|route-large\n",
                     argv[0]);
        return 2;
    }
    if (std::strcmp(argv[1], "reduction") == 0) {
        return test_reduction();
    }
    if (std::strcmp(argv[1], "multipliers") == 0) {
        return test_multipliers();
    }
    if (std::strcmp(argv[1], "distance") == 0) {
        return test_distance();
    }
    if (std::strcmp(argv[1], "subfactor-base-decline") == 0) {
        return test_subfactor_base_decline();
    }
    if (std::strcmp(argv[1], "relations") == 0) {
        return test_relations();
    }
    if (std::strcmp(argv[1], "route") == 0) {
        return test_route();
    }
    if (std::strcmp(argv[1], "route-large") == 0) {
        return test_route_large();
    }
    std::fprintf(stderr, "unknown part %s\n", argv[1]);
    return 2;
}
