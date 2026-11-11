#include <silex/class_group.hpp>

#include <silex/flint/fmpq.hpp>
#include <silex/flint/fmpq_poly.hpp>
#include <silex/flint/qfb.hpp>
#include <silex/order_element.hpp>
#include <silex/signature.hpp>

#include "../ideal/ideal_access_internal.hpp"
#include "class_group_internal.hpp"
#include "class_group_certification_internal.hpp"
#include "factor_base_honesty_internal.hpp"
#include "maximal_imaginary_quadratic_row_hnf_internal.hpp"
#include "quadratic_form_reduction_internal.hpp"
#include "quadratic_form_prime_internal.hpp"
#include "../factor_base/factor_base_internal.hpp"
#include "../relation/relation_internal.hpp"
#include "relation_completion_scheduler_internal.hpp"
#include "relation_factor_base_plan_internal.hpp"
#include "relation_search_internal.hpp"
#include "../order_unit/class_unit_transaction_internal.hpp"
#include "../order_unit/compute_internal.hpp"
#include "../order_unit/order_unit_internal.hpp"

#include <flint/fmpz.h>
#include <flint/ulong_extras.h>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>
#include <vector>

namespace silex {
namespace {

constexpr ulong kQuadraticRelationPhase = UWORD(11);
constexpr ulong kQuadraticRelationModulePrime = UWORD(27449);
constexpr slong kQuadraticPrincipalReductionPrecision = 200;

using detail::QuadraticFormFactor;
using detail::QuadraticFormFactorization;
using detail::QuadraticFormPrime;
using detail::QuadraticOmegaBasis;
using detail::kQuadraticRandomExponentMax;

struct QuadraticLargePrimePartial {
    ulong residual = 0;
    std::vector<slong> exponents;
    slong pivot = -1;
};

bool element_scalar_div_fmpz(Element& out,
                             const Element& input,
                             flint::FmpzConstRef denominator) noexcept {
    if (!out.has_same_parent(input) || flint::fmpz_sgn(denominator) <= 0) {
        return false;
    }
    flint::FmpqPoly polynomial;
    if (!input.get_fmpq_poly(flint::FmpqPolyRef(polynomial))) {
        return false;
    }
    flint::fmpq_poly_scalar_div_fmpz(polynomial, polynomial, denominator);
    return out.set_fmpq_poly(flint::FmpqPolyConstRef(polynomial));
}

void quadratic_norm_form_value(flint::Fmpz& out,
                               flint::FmpzConstRef x,
                               flint::FmpzConstRef y,
                               flint::FmpzConstRef omega_trace,
                               flint::FmpzConstRef omega_norm) noexcept {
    flint::Fmpz product;
    flint::fmpz_mul(flint::FmpzRef(out), x, x);
    flint::fmpz_mul(flint::FmpzRef(product), x, y);
    flint::fmpz_mul(flint::FmpzRef(product),
                    flint::FmpzConstRef(product), omega_trace);
    flint::fmpz_add(flint::FmpzRef(out), flint::FmpzConstRef(out),
                    flint::FmpzConstRef(product));
    flint::fmpz_mul(flint::FmpzRef(product), y, y);
    flint::fmpz_mul(flint::FmpzRef(product),
                    flint::FmpzConstRef(product), omega_norm);
    flint::fmpz_add(flint::FmpzRef(out), flint::FmpzConstRef(out),
                    flint::FmpzConstRef(product));
}

void quadratic_norm_form_cross_coefficient(
        flint::Fmpz& out,
        flint::FmpzConstRef x1,
        flint::FmpzConstRef y1,
        flint::FmpzConstRef x2,
        flint::FmpzConstRef y2,
        flint::FmpzConstRef omega_trace,
        flint::FmpzConstRef omega_norm) noexcept {
    flint::Fmpz product;
    flint::fmpz_mul(flint::FmpzRef(out), x1, x2);
    flint::fmpz_mul_2exp(flint::FmpzRef(out),
                         flint::FmpzConstRef(out), 1);

    flint::fmpz_mul(flint::FmpzRef(product), x1, y2);
    flint::fmpz_addmul(flint::FmpzRef(product), x2, y1);
    flint::fmpz_mul(flint::FmpzRef(product),
                    flint::FmpzConstRef(product), omega_trace);
    flint::fmpz_add(flint::FmpzRef(out), flint::FmpzConstRef(out),
                    flint::FmpzConstRef(product));

    flint::fmpz_mul(flint::FmpzRef(product), y1, y2);
    flint::fmpz_mul(flint::FmpzRef(product),
                    flint::FmpzConstRef(product), omega_norm);
    flint::fmpz_mul_2exp(flint::FmpzRef(product),
                         flint::FmpzConstRef(product), 1);
    flint::fmpz_add(flint::FmpzRef(out), flint::FmpzConstRef(out),
                    flint::FmpzConstRef(product));
}

bool quadratic_order_trace_and_norm(flint::Fmpz& omega_trace,
                                    flint::Fmpz& omega_norm,
                                    flint::FmpzConstRef discriminant) noexcept {
    if (flint::fmpz_is_zero(discriminant)) {
        return false;
    }
    if (::fmpz_is_odd(discriminant.raw()) != 0) {
        flint::Fmpz numerator;
        flint::fmpz_one(flint::FmpzRef(omega_trace));
        flint::fmpz_neg(flint::FmpzRef(numerator), discriminant);
        flint::fmpz_add_ui(flint::FmpzRef(numerator),
                           flint::FmpzConstRef(numerator), 1);
        flint::fmpz_fdiv_q_2exp(flint::FmpzRef(omega_norm),
                                flint::FmpzConstRef(numerator), 2);
        return true;
    }
    flint::fmpz_zero(flint::FmpzRef(omega_trace));
    flint::fmpz_neg(flint::FmpzRef(omega_norm), discriminant);
    flint::fmpz_fdiv_q_2exp(flint::FmpzRef(omega_norm),
                            flint::FmpzConstRef(omega_norm), 2);
    return true;
}

bool integral_ideal_pow_ui(Ideal& out,
                           const Ideal& input,
                           ulong exponent) noexcept {
    if (out.parent() == nullptr || input.parent() == nullptr ||
        !out.parent()->has_same_data(*input.parent())) {
        return false;
    }
    if (exponent == 1) {
        return out.set(input);
    }

    Ideal result(*input.parent());
    Ideal power(*input.parent());
    if (!result.is_defined() || !power.is_defined() || !result.one() ||
        !power.set(input)) {
        return false;
    }
    while (exponent != 0) {
        if ((exponent & 1U) != 0) {
            Ideal next(*input.parent());
            if (!next.is_defined() || !next.multiply(result, power)) {
                return false;
            }
            result.swap(next);
        }
        exponent >>= 1U;
        if (exponent != 0) {
            Ideal square(*input.parent());
            if (!square.is_defined() || !square.multiply(power, power)) {
                return false;
            }
            power.swap(square);
        }
    }
    out.swap(result);
    return true;
}

bool quadratic_factor_base_row_integral_den(
        Ideal& numerator,
        flint::Fmpz& denominator,
        const FactorBase& base,
        const std::vector<QuadraticFormPrime>& form_primes,
        flint::FmpzMatConstRef row,
        const DiagnosticsContext* diagnostics) noexcept {
    const Order* order = base.parent();
    if (order == nullptr || numerator.parent() == nullptr ||
        !numerator.parent()->has_same_data(*order) ||
        flint::fmpz_mat_nrows(row) != 1 ||
        flint::fmpz_mat_ncols(row) != base.length()) {
        return false;
    }

    Ideal accumulator(*order);
    PrimeIdeal prime(*order);
    Ideal prime_ideal(*order);
    Ideal prime_power(*order);
    if (!accumulator.is_defined() || !prime.is_defined() ||
        !prime_ideal.is_defined() || !prime_power.is_defined() ||
        !accumulator.one()) {
        return false;
    }
    flint::fmpz_one(flint::FmpzRef(denominator));

    auto multiply_prime_power =
            [&](slong index, slong conjugate_index,
                const Ideal* conjugate_ideal,
                flint::FmpzConstRef rational_prime) noexcept {
        const flint::FmpzConstRef exponent_ref =
                flint::fmpz_mat_entry(row, 0, index);
        if (flint::fmpz_is_zero(exponent_ref)) {
            return true;
        }
        if (!flint::fmpz_fits_si(exponent_ref)) {
            return false;
        }
        const slong signed_exponent = flint::fmpz_get_si(exponent_ref);
        if (signed_exponent == std::numeric_limits<slong>::min()) {
            return false;
        }
        const ulong exponent = static_cast<ulong>(
                signed_exponent < 0 ? -signed_exponent : signed_exponent);
        const slong selected_index =
                signed_exponent < 0 ? conjugate_index : index;
        {
            SILEX_PROFILE_SCOPE(
                    diagnostics, DiagnosticsModule::class_group,
                    "class_group.maximal_imaginary_quadratic_relations."
                    "witness.row_ideal.prime");
            const bool selected_ideal_ok = signed_exponent < 0 &&
                                                   selected_index < 0
                    ? conjugate_ideal != nullptr &&
                              conjugate_ideal->is_defined() &&
                              prime_ideal.set(*conjugate_ideal)
                    : selected_index >= 0 &&
                              base.prime(prime, selected_index) &&
                              prime.get_ideal(prime_ideal);
            if (!selected_ideal_ok) {
                return false;
            }
        }
        {
            SILEX_PROFILE_SCOPE(
                    diagnostics, DiagnosticsModule::class_group,
                    "class_group.maximal_imaginary_quadratic_relations."
                    "witness.row_ideal.power");
            if (!integral_ideal_pow_ui(
                        prime_power, prime_ideal, exponent)) {
                return false;
            }
        }
        Ideal next(*order);
        {
            SILEX_PROFILE_SCOPE(
                    diagnostics, DiagnosticsModule::class_group,
                    "class_group.maximal_imaginary_quadratic_relations."
                    "witness.row_ideal.multiply");
            if (!next.is_defined() ||
                !next.multiply(accumulator, prime_power)) {
                return false;
            }
        }
        accumulator.swap(next);
        if (signed_exponent < 0) {
            flint::Fmpz denominator_power;
            flint::fmpz_pow_ui(flint::FmpzRef(denominator_power),
                               rational_prime, exponent);
            flint::fmpz_mul(flint::FmpzRef(denominator),
                            flint::FmpzConstRef(denominator),
                            flint::FmpzConstRef(denominator_power));
        }
        return true;
    };

    // For split primes P * conjugate(P) = (p); for ramified primes P^2 =
    // (p).  Thus a negative row exponent is represented integrally by the
    // conjugate prime and a rational p denominator.
    for (const QuadraticFormPrime& form_prime : form_primes) {
        const slong conjugate = form_prime.ramified
                ? form_prime.oriented_factor_base_index
                : form_prime.conjugate_factor_base_index;
        if (!multiply_prime_power(
                    form_prime.oriented_factor_base_index, conjugate,
                    &form_prime.conjugate_ideal,
                    flint::FmpzConstRef(form_prime.rational_prime)) ||
            (!form_prime.ramified &&
             form_prime.conjugate_factor_base_index >= 0 &&
             !multiply_prime_power(
                     form_prime.conjugate_factor_base_index,
                     form_prime.oriented_factor_base_index,
                     nullptr,
                     flint::FmpzConstRef(form_prime.rational_prime)))) {
            return false;
        }
    }
    numerator.swap(accumulator);
    return true;
}

// Lifts a simple root of f(x) = x^2 - t x + n modulo the prime p to the root
// out of f modulo p^exponent with out = root (mod p), by the quadratic
// (Newton) Hensel lift of the linear factor x - root (Cohen, GTM 138,
// Theorem 3.5.3 and Algorithms 3.5.5-3.5.6): from f(s) = 0 (mod p^e) and
// f'(s) = 2 s - t a unit modulo p, s - f(s) / f'(s) is a root modulo
// p^(2e).  Returns false when f'(s) is not invertible.
bool quadratic_root_hensel_lift(flint::Fmpz& out,
                                flint::FmpzConstRef root,
                                flint::FmpzConstRef prime,
                                ulong exponent,
                                flint::FmpzConstRef trace,
                                flint::FmpzConstRef norm) noexcept {
    ::fmpz_mod(out.raw(), root.raw(), prime.raw());
    if (exponent <= 1) {
        return exponent == 1;
    }
    std::vector<ulong> precisions;
    for (ulong precision = exponent; precision > 1;
         precision = precision / 2 + (precision & 1U)) {
        precisions.push_back(precision);
    }
    flint::Fmpz modulus;
    flint::Fmpz value;
    flint::Fmpz derivative;
    flint::Fmpz inverse;
    for (auto precision = precisions.rbegin();
         precision != precisions.rend(); ++precision) {
        flint::fmpz_pow_ui(flint::FmpzRef(modulus), prime, *precision);
        // value = s (s - t) + n, derivative = 2 s - t.
        ::fmpz_sub(derivative.raw(), out.raw(), trace.raw());
        ::fmpz_mul(value.raw(), out.raw(), derivative.raw());
        ::fmpz_add(value.raw(), value.raw(), norm.raw());
        ::fmpz_add(derivative.raw(), derivative.raw(), out.raw());
        if (::fmpz_invmod(inverse.raw(), derivative.raw(),
                          modulus.raw()) == 0) {
            return false;
        }
        ::fmpz_mul(value.raw(), value.raw(), inverse.raw());
        ::fmpz_sub(out.raw(), out.raw(), value.raw());
        ::fmpz_mod(out.raw(), out.raw(), modulus.raw());
    }
    return true;
}

// Builds the HNF of the integral ideal p^(-v) times the row ideal that
// quadratic_factor_base_row_integral_den builds as an Ideal, together with
// its norm and the same denominator, directly in the order basis
// (1, omega) of the maximal quadratic order (Cohen, GTM 138, Section 5.2).
// For P = p Z + (omega - r) Z and its conjugate P' (Proposition 5.1.4),
// P^a P'^b = p^min(a, b) Q with Q = P^(a - b) or P'^(b - a), and a ramified
// P^k = p^floor(k / 2) P^(k mod 2).  The product of the Q over coprime norms
// is the primitive ideal A Z + (omega - s) Z with s the CRT of the Hensel
// lifts of the selected roots (Lemma 5.4.5 with d = 1 for coprime norms;
// Lemma 5.5.1 for the factorization of a primitive ideal of norm A), so the
// row ideal is m (A Z + (omega - s) Z) with norm m^2 A (Proposition 5.2.1).
// Before the HNF is formed the result is checked: A divides
// N(omega - s) = s^2 - t s + n, so the lattice is an ideal, and s is the
// selected root modulo every prime p dividing A, so that ideal lies in the
// selected prime above each p; with the norm A this identifies it with the
// product.  The selected prime is the factor-base prime of the row's column
// only because identify_quadratic_form_primes checked, once per prime, that
// the column's prime is p Z + (omega - r) Z (roots_match_columns).  Returns
// false when an exponent does not fit an slong or equals LONG_MIN (as the
// Ideal route does), when the row needs the root of a prime that failed that
// check, and when a check fails; the caller then uses the Ideal route.
bool quadratic_factor_base_row_hnf(
        flint::FmpzMat& hnf,
        flint::Fmpz& norm,
        flint::Fmpz& denominator,
        const FactorBase& base,
        const std::vector<QuadraticFormPrime>& form_primes,
        flint::FmpzMatConstRef row,
        flint::FmpzConstRef omega_trace,
        flint::FmpzConstRef omega_norm) noexcept {
    if (flint::fmpz_mat_nrows(row) != 1 ||
        flint::fmpz_mat_ncols(row) != base.length()) {
        return false;
    }

    struct SelectedRoot {
        ulong prime = 0;
        ulong root = 0;
    };
    std::vector<SelectedRoot> selected_roots;
    flint::Fmpz content;
    flint::Fmpz modulus;
    flint::Fmpz residue;
    flint::Fmpz prime_power;
    flint::Fmpz root;
    flint::Fmpz lifted;
    flint::Fmpz correction;
    flint::fmpz_one(flint::FmpzRef(content));
    flint::fmpz_one(flint::FmpzRef(modulus));
    flint::fmpz_zero(flint::FmpzRef(residue));
    flint::fmpz_one(flint::FmpzRef(denominator));

    auto read_exponent = [&](slong& out, slong index) noexcept {
        out = 0;
        if (index < 0) {
            return true;
        }
        const flint::FmpzConstRef entry =
                flint::fmpz_mat_entry(row, 0, index);
        if (flint::fmpz_is_zero(entry)) {
            return true;
        }
        if (!flint::fmpz_fits_si(entry)) {
            return false;
        }
        out = flint::fmpz_get_si(entry);
        return out != std::numeric_limits<slong>::min();
    };
    auto absolute = [](slong value) noexcept {
        return static_cast<ulong>(value < 0 ? -value : value);
    };
    auto multiply_power = [&](flint::Fmpz& target,
                              flint::FmpzConstRef prime,
                              ulong exponent) noexcept {
        if (exponent == 0) {
            return;
        }
        flint::fmpz_pow_ui(flint::FmpzRef(prime_power), prime, exponent);
        ::fmpz_mul(target.raw(), target.raw(), prime_power.raw());
    };

    for (const QuadraticFormPrime& form_prime : form_primes) {
        const flint::FmpzConstRef prime(form_prime.rational_prime);
        slong oriented_exponent = 0;
        slong conjugate_exponent = 0;
        if (!read_exponent(oriented_exponent,
                           form_prime.oriented_factor_base_index) ||
            !read_exponent(conjugate_exponent,
                           form_prime.ramified
                                   ? -1
                                   : form_prime.conjugate_factor_base_index)) {
            return false;
        }
        if (oriented_exponent < 0) {
            multiply_power(denominator, prime, absolute(oriented_exponent));
        }
        if (conjugate_exponent < 0) {
            multiply_power(denominator, prime, absolute(conjugate_exponent));
        }

        ulong primitive_exponent = 0;
        if (form_prime.ramified) {
            const ulong exponent = absolute(oriented_exponent);
            multiply_power(content, prime, exponent / 2);
            primitive_exponent = exponent & 1U;
            ::fmpz_mod(root.raw(), form_prime.oriented_root.raw(),
                       prime.raw());
        } else {
            // a counts P = oriented, b counts its conjugate; a negative
            // exponent of one is the other over p (P P' = (p)).
            const ulong a = (oriented_exponent > 0
                                     ? absolute(oriented_exponent)
                                     : 0) +
                    (conjugate_exponent < 0 ? absolute(conjugate_exponent)
                                            : 0);
            const ulong b = (oriented_exponent < 0
                                     ? absolute(oriented_exponent)
                                     : 0) +
                    (conjugate_exponent > 0 ? absolute(conjugate_exponent)
                                            : 0);
            multiply_power(content, prime, a < b ? a : b);
            primitive_exponent = a < b ? b - a : a - b;
            if (a >= b) {
                ::fmpz_mod(root.raw(), form_prime.oriented_root.raw(),
                           prime.raw());
            } else {
                ::fmpz_sub(root.raw(), omega_trace.raw(),
                           form_prime.oriented_root.raw());
                ::fmpz_mod(root.raw(), root.raw(), prime.raw());
            }
        }
        if (primitive_exponent == 0) {
            continue;
        }
        if (!form_prime.roots_match_columns) {
            return false;
        }
        if (!quadratic_root_hensel_lift(lifted, flint::FmpzConstRef(root),
                                        prime, primitive_exponent,
                                        omega_trace, omega_norm)) {
            return false;
        }
        flint::fmpz_pow_ui(flint::FmpzRef(prime_power), prime,
                           primitive_exponent);
        // CRT: residue + modulus * ((lifted - residue) / modulus mod q).
        ::fmpz_sub(correction.raw(), lifted.raw(), residue.raw());
        ::fmpz_mod(correction.raw(), correction.raw(), prime_power.raw());
        if (!::fmpz_is_one(modulus.raw())) {
            ::fmpz_mod(lifted.raw(), modulus.raw(), prime_power.raw());
            if (::fmpz_invmod(lifted.raw(), lifted.raw(),
                              prime_power.raw()) == 0) {
                return false;
            }
            ::fmpz_mul(correction.raw(), correction.raw(), lifted.raw());
            ::fmpz_mod(correction.raw(), correction.raw(),
                       prime_power.raw());
        }
        ::fmpz_addmul(residue.raw(), modulus.raw(), correction.raw());
        ::fmpz_mul(modulus.raw(), modulus.raw(), prime_power.raw());
        selected_roots.push_back(
                {flint::fmpz_get_ui(prime), flint::fmpz_get_ui(
                                                    flint::FmpzConstRef(root))});
    }

    // Check (i): modulus divides N(omega - residue) = s^2 - t s + n.
    ::fmpz_sub(correction.raw(), residue.raw(), omega_trace.raw());
    ::fmpz_mul(correction.raw(), correction.raw(), residue.raw());
    ::fmpz_add(correction.raw(), correction.raw(), omega_norm.raw());
    if (::fmpz_divisible(correction.raw(), modulus.raw()) == 0) {
        return false;
    }
    // Check (ii): residue is the selected root modulo each prime of modulus.
    for (const SelectedRoot& selected : selected_roots) {
        if (::fmpz_fdiv_ui(residue.raw(), selected.prime) != selected.root) {
            return false;
        }
    }

    // HNF of the rows (A, 0) and (-s, 1) of the primitive part, times m.
    flint::FmpzMat rows(2, 2);
    ::fmpz_set(::fmpz_mat_entry(rows.raw(), 0, 0), modulus.raw());
    ::fmpz_neg(::fmpz_mat_entry(rows.raw(), 1, 0), residue.raw());
    ::fmpz_one(::fmpz_mat_entry(rows.raw(), 1, 1));
    if (flint::fmpz_mat_nrows(flint::FmpzMatConstRef(hnf)) != 2 ||
        flint::fmpz_mat_ncols(flint::FmpzMatConstRef(hnf)) != 2) {
        return false;
    }
    ::fmpz_mat_hnf_xgcd(hnf.raw(), rows.raw());
    ::fmpz_mat_scalar_mul_fmpz(hnf.raw(), hnf.raw(), content.raw());
    ::fmpz_mul(norm.raw(), ::fmpz_mat_entry(hnf.raw(), 0, 0),
               ::fmpz_mat_entry(hnf.raw(), 1, 1));
    ::fmpz_abs(norm.raw(), norm.raw());
    ::fmpz_mul(correction.raw(), content.raw(), content.raw());
    ::fmpz_mul(correction.raw(), correction.raw(), modulus.raw());
    return ::fmpz_mat_is_in_hnf(hnf.raw()) != 0 &&
           ::fmpz_equal(norm.raw(), correction.raw()) != 0;
}

// The basis (1, omega) of O_K the form backend works in, built from the
// order's discriminant D and the field's generator theta, never from the
// radicand (docs/specs/field-families.md C2, the move of
// docs/specs/real-quadratic-forms.md Section 8).  Both 2 theta - Tr(theta)
// and sqrt D generate K, so (2 theta - Tr(theta))^2 = Tr(theta)^2 -
// 4 N(theta) = s^2 D for a positive rational s, and sqrt D =
// (2 theta - Tr(theta)) / s; omega = (t + sqrt D) / 2 with t = D mod 2, of
// trace t and norm (t - D) / 4 (quadratic_order_trace_and_norm).  On x^2 - d
// with d squarefree this is theta for D = 4 d and (1 + theta) / 2 for D = d,
// the omega the backend built from the radicand before.  The order's own
// Z-basis of O_K may differ from (1, omega) (x^2 - x + 7, of index 3 over
// O_K = Z[(1 + sqrt(-3)) / 2], or x^2 + 2 x + 12); the two differ by an
// exact unimodular change of basis: the rows of `to_order` are the order
// coordinates of 1 and omega, `from_order` is its inverse, and `identity`
// says the order's basis is (1, omega).

bool quadratic_omega_basis(QuadraticOmegaBasis& out,
                           const Order& order,
                           flint::FmpzConstRef discriminant) noexcept {
    if (order.parent() == nullptr || order.degree() != 2 ||
        flint::fmpz_is_zero(discriminant)) {
        return false;
    }
    const NumberField& field = *order.parent();
    Element theta(field);
    flint::Fmpq theta_trace;
    flint::Fmpq theta_norm;
    flint::Fmpq ratio;
    flint::Fmpq scratch;
    if (!theta.is_defined() || !theta.gen() ||
        !theta.trace(flint::FmpqRef(theta_trace)) ||
        !theta.norm(flint::FmpqRef(theta_norm))) {
        return false;
    }
    // ratio = (Tr^2 - 4 N) / D = s^2.
    ::fmpq_mul(ratio.raw(), theta_trace.raw(), theta_trace.raw());
    ::fmpq_mul_2exp(scratch.raw(), theta_norm.raw(), 2);
    ::fmpq_sub(ratio.raw(), ratio.raw(), scratch.raw());
    ::fmpq_div_fmpz(ratio.raw(), ratio.raw(), discriminant.raw());
    if (::fmpq_sgn(ratio.raw()) <= 0 ||
        ::fmpz_is_square(fmpq_numref(ratio.raw())) == 0 ||
        ::fmpz_is_square(fmpq_denref(ratio.raw())) == 0) {
        return false;
    }
    // ratio = 1 / s.
    ::fmpz_sqrt(fmpq_numref(ratio.raw()), fmpq_numref(ratio.raw()));
    ::fmpz_sqrt(fmpq_denref(ratio.raw()), fmpq_denref(ratio.raw()));
    ::fmpq_inv(ratio.raw(), ratio.raw());

    // omega = (t - Tr(theta) / s) / 2 + theta / s.
    const slong t = ::fmpz_is_odd(discriminant.raw()) != 0 ? 1 : 0;
    flint::FmpqPoly omega_poly;
    ::fmpq_mul(scratch.raw(), theta_trace.raw(), ratio.raw());
    ::fmpq_neg(scratch.raw(), scratch.raw());
    ::fmpq_add_si(scratch.raw(), scratch.raw(), t);
    ::fmpq_div_2exp(scratch.raw(), scratch.raw(), 1);
    ::fmpq_poly_set_coeff_fmpq(omega_poly.raw(), 0, scratch.raw());
    ::fmpq_poly_set_coeff_fmpq(omega_poly.raw(), 1, ratio.raw());
    out.omega = Element(field);
    if (!out.omega.is_defined() ||
        !out.omega.set_fmpq_poly(flint::FmpqPolyConstRef(omega_poly))) {
        return false;
    }
    // Exact check: omega has trace t and norm (t - D) / 4.
    flint::Fmpq omega_trace;
    flint::Fmpq omega_norm;
    flint::Fmpz expected_norm;
    ::fmpz_sub_si(expected_norm.raw(), discriminant.raw(), t);
    ::fmpz_neg(expected_norm.raw(), expected_norm.raw());
    if (!out.omega.trace(flint::FmpqRef(omega_trace)) ||
        !out.omega.norm(flint::FmpqRef(omega_norm)) ||
        ::fmpq_equal_si(omega_trace.raw(), t) == 0 ||
        ::fmpz_fdiv_ui(expected_norm.raw(), 4) != 0) {
        return false;
    }
    ::fmpz_fdiv_q_2exp(expected_norm.raw(), expected_norm.raw(), 2);
    if (::fmpz_is_one(fmpq_denref(omega_norm.raw())) == 0 ||
        ::fmpz_equal(fmpq_numref(omega_norm.raw()), expected_norm.raw()) ==
                0) {
        return false;
    }

    // Order coordinates of 1 and omega, and the inverse change of basis.
    return quadratic_omega_basis_set_order_change(out, order);
}

}  // namespace

namespace detail {

bool quadratic_omega_basis_set_order_change(QuadraticOmegaBasis& out,
                                            const Order& order) noexcept {
    if (order.parent() == nullptr || order.degree() != 2 ||
        !out.omega.has_parent(*order.parent())) {
        return false;
    }
    const NumberField& field = *order.parent();
    Element one(field);
    OrderElement in_order(order);
    flint::FmpzMat coordinates(1, 2);
    if (!one.is_defined() || !in_order.is_defined() || !one.one()) {
        return false;
    }
    const Element* basis_elements[2] = {&one, &out.omega};
    for (slong i = 0; i < 2; ++i) {
        if (!in_order.set_element(*basis_elements[i]) ||
            !in_order.get_coordinates(flint::FmpzMatRef(coordinates))) {
            return false;
        }
        for (slong j = 0; j < 2; ++j) {
            ::fmpz_set(::fmpz_mat_entry(out.to_order.raw(), i, j),
                       ::fmpz_mat_entry(coordinates.raw(), 0, j));
        }
    }
    flint::Fmpz determinant;
    ::fmpz_mat_det(determinant.raw(), out.to_order.raw());
    if (!::fmpz_is_pm1(determinant.raw())) {
        return false;
    }
    // from_order = det * [[m11, -m01], [-m10, m00]].
    auto entry = [](flint::FmpzMat& matrix, slong i, slong j) noexcept {
        return ::fmpz_mat_entry(matrix.raw(), i, j);
    };
    ::fmpz_mul(entry(out.from_order, 0, 0), determinant.raw(),
               entry(out.to_order, 1, 1));
    ::fmpz_mul(entry(out.from_order, 1, 1), determinant.raw(),
               entry(out.to_order, 0, 0));
    ::fmpz_mul(entry(out.from_order, 0, 1), determinant.raw(),
               entry(out.to_order, 0, 1));
    ::fmpz_neg(entry(out.from_order, 0, 1), entry(out.from_order, 0, 1));
    ::fmpz_mul(entry(out.from_order, 1, 0), determinant.raw(),
               entry(out.to_order, 1, 0));
    ::fmpz_neg(entry(out.from_order, 1, 0), entry(out.from_order, 1, 0));
    out.identity = ::fmpz_mat_is_one(out.to_order.raw()) != 0;
    return true;
}

}  // namespace detail

namespace {

using detail::quadratic_omega_basis_set_order_change;


// Rewrites the rows of `rows`, coordinates in one Z-basis of O_K, into the
// other through `change` (to_order or from_order of a QuadraticOmegaBasis).
bool quadratic_change_basis(flint::FmpzMat& rows,
                            const flint::FmpzMat& change) noexcept {
    if (flint::fmpz_mat_ncols(flint::FmpzMatConstRef(rows)) != 2) {
        return false;
    }
    flint::FmpzMat product(flint::fmpz_mat_nrows(flint::FmpzMatConstRef(rows)),
                           2);
    ::fmpz_mat_mul(product.raw(), rows.raw(), change.raw());
    ::fmpz_mat_swap(product.raw(), rows.raw());
    return true;
}

bool quadratic_form_prime_shift(
        flint::Fmpz& out,
        flint::FmpzConstRef discriminant,
        flint::QfbConstRef form) noexcept {
    flint::fmpz_set(flint::FmpzRef(out), flint::qfb_b(form));
    if (::fmpz_is_odd(discriminant.raw()) != 0) {
        flint::fmpz_add_ui(flint::FmpzRef(out),
                           flint::FmpzConstRef(out), 1);
    }
    if (::fmpz_is_even(out.raw()) == 0) {
        return false;
    }
    flint::fmpz_fdiv_q_2exp(flint::FmpzRef(out),
                            flint::FmpzConstRef(out), 1);
    return true;
}

bool quadratic_form_prime_ideal(
        Ideal& out,
        const Order& order,
        const Element& omega,
        flint::FmpzConstRef discriminant,
        flint::FmpzConstRef rational_prime,
        flint::QfbConstRef form) noexcept {
    if (out.parent() == nullptr || !out.parent()->has_same_data(order) ||
        order.parent() == nullptr || !omega.has_parent(*order.parent())) {
        return false;
    }

    flint::Fmpz shift;
    if (!quadratic_form_prime_shift(shift, discriminant, form)) {
        return false;
    }

    Element shift_element(*order.parent());
    Element generator_element(*order.parent());
    OrderElement generator(order);
    if (!shift_element.is_defined() || !generator_element.is_defined() ||
        !generator.is_defined() ||
        !shift_element.set_fmpz(flint::FmpzConstRef(shift)) ||
        !generator_element.subtract(omega, shift_element) ||
        !generator.set_element(generator_element) ||
        !detail::set_known_two_generator_ideal(
                out, rational_prime, generator)) {
        return false;
    }
    return true;
}

bool quadratic_form_prime_orientation_matches(
        bool& matches,
        const PrimeIdeal& prime,
        flint::FmpzConstRef discriminant,
        flint::FmpzConstRef rational_prime,
        flint::QfbConstRef form) noexcept {
    matches = false;
    const flint::Fmpz* root = detail::linear_residue_root_ptr(prime);
    if (prime.residue_degree() != 1 || root == nullptr) {
        return false;
    }

    // reference `idealhnf_shallow` maps (p, b, c) to
    // p Z + (-b + sqrt(D))/2 Z.  With Silex's natural integral generator
    // omega this is (p, omega - shift), where shift is (b + 1)/2 for odd D
    // and b/2 for even D.  The quadratic decomposition path factors the
    // minimal polynomial of that same omega and caches omega mod p, so the
    // ideal orientations agree exactly when the cached root is shift mod p.
    flint::Fmpz shift;
    flint::Fmpz reduced_shift;
    if (!quadratic_form_prime_shift(shift, discriminant, form)) {
        return false;
    }
    ::fmpz_mod(reduced_shift.raw(), shift.raw(), rational_prime.raw());
    matches = flint::fmpz_equal(flint::FmpzConstRef(*root),
                                flint::FmpzConstRef(reduced_shift));
    return true;
}

// True when the factor-base prime at `index` is p Z + (omega - root) Z:
// its HNF in the order basis equals the HNF of the rows (p, 0) and
// (-root, 1) in the basis (1, omega), formed as
// quadratic_factor_base_row_hnf forms it and mapped to the order basis.
// This checks the prime itself rather than the convention under which its
// cached root was recorded.  False also when the prime or its HNF is
// unavailable.
bool quadratic_prime_column_has_root(const Order& order,
                                     const QuadraticOmegaBasis& basis,
                                     const FactorBase& base,
                                     slong index,
                                     flint::FmpzConstRef rational_prime,
                                     flint::FmpzConstRef root) noexcept {
    const PrimeIdeal* prime = base.prime_at(index);
    Ideal column(order);
    flint::FmpzMat column_hnf(2, 2);
    if (prime == nullptr || !column.is_defined() ||
        !prime->get_ideal(column) ||
        !column.get_hnf(flint::FmpzMatRef(column_hnf))) {
        return false;
    }
    flint::FmpzMat rows(2, 2);
    flint::FmpzMat expected(2, 2);
    ::fmpz_set(::fmpz_mat_entry(rows.raw(), 0, 0), rational_prime.raw());
    ::fmpz_mod(::fmpz_mat_entry(rows.raw(), 1, 0), root.raw(),
               rational_prime.raw());
    ::fmpz_neg(::fmpz_mat_entry(rows.raw(), 1, 0),
               ::fmpz_mat_entry(rows.raw(), 1, 0));
    ::fmpz_one(::fmpz_mat_entry(rows.raw(), 1, 1));
    if (!basis.identity && !quadratic_change_basis(rows, basis.to_order)) {
        return false;
    }
    ::fmpz_mat_hnf_xgcd(expected.raw(), rows.raw());
    return ::fmpz_mat_equal(expected.raw(), column_hnf.raw()) != 0;
}

}  // namespace

namespace detail {

bool identify_quadratic_form_primes(
        std::vector<QuadraticFormPrime>& out,
        const Order& order,
        const QuadraticOmegaBasis& basis,
        const FactorBase& base,
        flint::FmpzConstRef discriminant,
        const DiagnosticsContext* diagnostics,
        std::vector<slong>* inert_columns) noexcept {
    out.clear();
    if (inert_columns != nullptr) {
        inert_columns->clear();
    }
    if (order.parent() == nullptr || base.parent() == nullptr ||
        !base.parent()->has_same_data(order) ||
        !basis.omega.has_parent(*order.parent())) {
        return false;
    }

    flint::Fmpz omega_trace;
    flint::Fmpz omega_norm;
    const Element& omega = basis.omega;
    // A prime's cached residue root is omega modulo p only on the quadratic
    // backend, whose decomposition factors the minimal polynomial of this
    // omega (prime_ideal.cpp, residue_polynomial_uses_quadratic_integral_
    // generator), with the order basis (1, omega).  Elsewhere each prime is
    // identified by comparing it with p Z + (omega - r) Z for the two roots
    // r of x^2 - t x + n modulo p (quadratic_prime_column_has_root).
    const bool cached_roots_are_omega =
            basis.identity && order.parent()->backend_kind() ==
                                      NumberFieldBackendKind::quadratic;
    // Only the root check below uses the trace t; without it every prime is
    // left unchecked and the row HNF builder declines.
    const bool omega_trace_ready = quadratic_order_trace_and_norm(
            omega_trace, omega_norm, discriminant);

    out.reserve(static_cast<std::size_t>(base.rational_prime_block_count()));
    for (slong block = 0; block < base.rational_prime_block_count(); ++block) {
        flint::Fmpz rational_prime;
        slong start = 0;
        slong length = 0;
        bool complete = false;
        if (!detail::FactorBaseBlockAccess::
                    rational_prime_block_is_complete(
                            complete, base, block) ||
            !base.rational_prime_block(
                    flint::FmpzRef(rational_prime), start, length, block) ||
            (length != 1 && length != 2) ||
            !flint::fmpz_abs_fits_ui(
                    flint::FmpzConstRef(rational_prime))) {
            return false;
        }

        QuadraticFormPrime entry;
        flint::fmpz_set(flint::FmpzRef(entry.rational_prime),
                        flint::FmpzConstRef(rational_prime));
        {
            SILEX_PROFILE_SCOPE(
                    diagnostics, DiagnosticsModule::class_group,
                    "class_group.maximal_imaginary_quadratic_relations."
                    "form_setup.prime_form");
            flint::qfb_prime_form(
                    flint::QfbRef(entry.form), discriminant,
                    flint::FmpzConstRef(entry.rational_prime));
        }
        const int splitting = flint::fmpz_kronecker(
                discriminant,
                flint::FmpzConstRef(entry.rational_prime));
        entry.ramified = splitting == 0;
        if (splitting < 0 && inert_columns != nullptr && length == 1) {
            // An inert prime pO_K has no form of discriminant D; the caller
            // that asked for inert columns gives it the rational relation
            // (p) = pO_K itself.
            inert_columns->push_back(start);
            continue;
        }
        if (splitting < 0 || (entry.ramified && length != 1) ||
            (!entry.ramified && !complete && length != 1) ||
            (!entry.ramified && complete && length != 2)) {
            return false;
        }

        // Without cached omega roots: the root r of each prime, compared
        // as ideals, kept for the oriented prime below.
        flint::Fmpz oriented_shift;
        flint::Fmpz conjugate_shift;
        if (!cached_roots_are_omega) {
            if (!omega_trace_ready ||
                !quadratic_form_prime_shift(oriented_shift, discriminant,
                                            flint::QfbConstRef(entry.form))) {
                return false;
            }
            ::fmpz_mod(oriented_shift.raw(), oriented_shift.raw(),
                       entry.rational_prime.raw());
            ::fmpz_sub(conjugate_shift.raw(), omega_trace.raw(),
                       oriented_shift.raw());
            ::fmpz_mod(conjugate_shift.raw(), conjugate_shift.raw(),
                       entry.rational_prime.raw());
        }
        for (slong offset = 0; offset < length; ++offset) {
            slong factor_base_index = -1;
            bool orientation_matches = false;
            if (!base.rational_prime_block_index(
                        factor_base_index, block, offset)) {
                return false;
            }
            const PrimeIdeal* prime = base.prime_at(factor_base_index);
            if (prime == nullptr) {
                return false;
            }
            if (cached_roots_are_omega) {
                if (!quadratic_form_prime_orientation_matches(
                            orientation_matches, *prime, discriminant,
                            flint::FmpzConstRef(entry.rational_prime),
                            flint::QfbConstRef(entry.form))) {
                    return false;
                }
            } else if (quadratic_prime_column_has_root(
                               order, basis, base, factor_base_index,
                               flint::FmpzConstRef(entry.rational_prime),
                               flint::FmpzConstRef(oriented_shift))) {
                orientation_matches = true;
            } else if (!quadratic_prime_column_has_root(
                               order, basis, base, factor_base_index,
                               flint::FmpzConstRef(entry.rational_prime),
                               flint::FmpzConstRef(conjugate_shift))) {
                return false;
            }
            if (orientation_matches) {
                entry.oriented_factor_base_index = factor_base_index;
            } else {
                entry.conjugate_factor_base_index = factor_base_index;
            }
        }
        if (!entry.ramified && length == 1 &&
            entry.oriented_factor_base_index < 0) {
            if (entry.conjugate_factor_base_index != start) {
                return false;
            }
            entry.oriented_factor_base_index = start;
            entry.conjugate_factor_base_index = -1;
            entry.factor_base_orientation = -1;
        }
        if (!entry.ramified && length == 1) {
            // The conjugate prime corresponds to the opposite form
            // (a, -b, c).  Build it by negating b: qfb_inverse returns an
            // ambiguous form (a == c) unchanged, which would rebuild the
            // stored prime instead of its conjugate.
            flint::Qfb inverse;
            flint::qfb_set(flint::QfbRef(inverse),
                           flint::QfbConstRef(entry.form));
            if (entry.factor_base_orientation > 0) {
                flint::fmpz_neg(
                        flint::FmpzRef(flint::QfbRef(inverse).raw()->b),
                        flint::qfb_b(flint::QfbConstRef(inverse)));
            }
            bool conjugate_ideal_ok = false;
            {
                SILEX_PROFILE_SCOPE(
                        diagnostics, DiagnosticsModule::class_group,
                        "class_group.maximal_imaginary_quadratic_relations."
                        "form_setup.missing_conjugate_hnf");
                entry.conjugate_ideal = Ideal(order);
                conjugate_ideal_ok = entry.conjugate_ideal.is_defined() &&
                        quadratic_form_prime_ideal(
                                entry.conjugate_ideal, order, omega,
                                discriminant,
                                flint::FmpzConstRef(entry.rational_prime),
                                flint::QfbConstRef(inverse));
            }
            if (!conjugate_ideal_ok) {
                return false;
            }
        }
        if (entry.oriented_factor_base_index < 0 ||
            (!entry.ramified && length == 2 &&
             entry.conjugate_factor_base_index < 0)) {
            return false;
        }
        if (!cached_roots_are_omega) {
            // Each prime of the block was identified above as
            // p Z + (omega - r) Z with r its root, so the columns match.
            flint::fmpz_set(flint::FmpzRef(entry.oriented_root),
                            flint::FmpzConstRef(
                                    entry.factor_base_orientation > 0
                                            ? oriented_shift
                                            : conjugate_shift));
            entry.roots_match_columns = true;
            out.emplace_back(std::move(entry));
            continue;
        }
        const PrimeIdeal* oriented_prime =
                base.prime_at(entry.oriented_factor_base_index);
        const flint::Fmpz* oriented_root =
                oriented_prime == nullptr
                        ? nullptr
                        : detail::linear_residue_root_ptr(*oriented_prime);
        if (oriented_root == nullptr) {
            return false;
        }
        flint::fmpz_set(flint::FmpzRef(entry.oriented_root),
                        flint::FmpzConstRef(*oriented_root));
        {
            flint::Fmpz conjugate_root;
            ::fmpz_sub(conjugate_root.raw(), omega_trace.raw(),
                       entry.oriented_root.raw());
            entry.roots_match_columns =
                    omega_trace_ready &&
                    quadratic_prime_column_has_root(
                            order, basis, base,
                            entry.oriented_factor_base_index,
                            flint::FmpzConstRef(entry.rational_prime),
                            flint::FmpzConstRef(entry.oriented_root)) &&
                    (entry.ramified ||
                     entry.conjugate_factor_base_index < 0 ||
                     quadratic_prime_column_has_root(
                             order, basis, base,
                             entry.conjugate_factor_base_index,
                             flint::FmpzConstRef(entry.rational_prime),
                             flint::FmpzConstRef(conjugate_root)));
        }
        out.emplace_back(std::move(entry));
    }
    return !out.empty();
}

}  // namespace detail

namespace {

using detail::identify_quadratic_form_primes;

}  // namespace

namespace detail {

slong quadratic_subfactor_base_minimum(
        flint::FmpzConstRef discriminant) noexcept {
    return ::fmpz_bits(discriminant.raw()) > 16 ? 3 : 2;
}

bool quadratic_subfactor_base_declines_at_bound(
        flint::FmpzConstRef discriminant,
        flint::FmpzConstRef factor_base_bound) noexcept {
    if (flint::fmpz_sgn(factor_base_bound) <= 0 ||
        ::fmpz_bits(factor_base_bound.raw()) >= FLINT_BITS - 1) {
        return false;
    }
    const ulong bound = ::fmpz_get_ui(factor_base_bound.raw());
    const slong minimum = quadratic_subfactor_base_minimum(discriminant);
    slong split = 0;
    flint::Fmpz p;
    // The splitting test of identify_quadratic_form_primes: a prime with
    // (D/p) = 1 is unramified and has a form prime; (D/p) = 0 is ramified
    // and (D/p) = -1 inert, neither counted by the sub-factor-base.
    for (ulong prime = 2; prime <= bound; prime = ::n_nextprime(prime, 1)) {
        ::fmpz_set_ui(p.raw(), prime);
        if (flint::fmpz_kronecker(discriminant, flint::FmpzConstRef(p)) > 0 &&
            ++split >= minimum) {
            return false;
        }
    }
    return true;
}

bool select_quadratic_subfactor_base(
        std::vector<slong>& subfactor_base,
        const std::vector<QuadraticFormPrime>& form_primes,
        flint::FmpzConstRef discriminant,
        double reduction_bound) noexcept {
    subfactor_base.clear();
    if (!std::isfinite(reduction_bound)) {
        return false;
    }
    const slong minimum = quadratic_subfactor_base_minimum(discriminant);
    double product = 1.0;
    for (slong i = 0; i < static_cast<slong>(form_primes.size()); ++i) {
        const QuadraticFormPrime& prime =
                form_primes[static_cast<std::size_t>(i)];
        if (prime.ramified) {
            continue;
        }
        subfactor_base.push_back(i);
        product *= flint::fmpz_get_d(
                flint::FmpzConstRef(prime.rational_prime));
        if (static_cast<slong>(subfactor_base.size()) >= minimum &&
            product > reduction_bound) {
            break;
        }
    }
    if (static_cast<slong>(subfactor_base.size()) < minimum) {
        return false;
    }
    return true;
}

}  // namespace detail

namespace {

using detail::select_quadratic_subfactor_base;

bool build_quadratic_subfactor_base(
        std::vector<slong>& subfactor_base,
        std::vector<QuadraticFormPrime>& form_primes,
        flint::FmpzConstRef discriminant,
        flint::FmpzConstRef fourth_root,
        const DiagnosticsContext* diagnostics) noexcept {
    {
        SILEX_PROFILE_SCOPE(
                diagnostics, DiagnosticsModule::class_group,
                "class_group.maximal_imaginary_quadratic_relations."
                "form_setup.subfactor_base");
        subfactor_base.clear();
        flint::Fmpz abs_discriminant;
        flint::fmpz_abs(flint::FmpzRef(abs_discriminant), discriminant);
        const double reduction_bound =
                std::sqrt(flint::fmpz_get_d(
                                  flint::FmpzConstRef(abs_discriminant)) /
                          3.0) +
                0.5;
        if (!std::isfinite(reduction_bound)) {
            return false;
        }

        if (!select_quadratic_subfactor_base(subfactor_base, form_primes,
                                             discriminant, reduction_bound)) {
            return false;
        }
    }

    {
        SILEX_PROFILE_SCOPE(
                diagnostics, DiagnosticsModule::class_group,
                "class_group.maximal_imaginary_quadratic_relations."
                "form_setup.successive_powers");
        for (slong index : subfactor_base) {
            QuadraticFormPrime& prime =
                    form_primes[static_cast<std::size_t>(index)];
            prime.powers.clear();
            prime.powers.reserve(kQuadraticRandomExponentMax);
            // reference buch1.c:powsubFBquad builds F^j successively from F^(j-1)
            // and F instead of running an independent powering for every j.
            for (slong exponent = 1; exponent <= kQuadraticRandomExponentMax;
                 ++exponent) {
                flint::Qfb power;
                if (exponent == 1) {
                    flint::qfb_set(flint::QfbRef(power),
                                   flint::QfbConstRef(prime.form));
                } else {
                    flint::qfb_nucomp(
                            flint::QfbRef(power),
                            flint::QfbConstRef(prime.powers.back()),
                            flint::QfbConstRef(prime.form), discriminant,
                            fourth_root);
                    flint::qfb_reduce(flint::QfbRef(power),
                                      flint::QfbConstRef(power), discriminant);
                }
                prime.powers.emplace_back(std::move(power));
            }
        }
    }
    return true;
}

void compose_quadratic_forms(flint::Qfb& out,
                             const flint::Qfb& left,
                             const flint::Qfb& right,
                             flint::FmpzConstRef discriminant,
                             flint::FmpzConstRef fourth_root) noexcept {
    flint::Qfb composed;
    flint::qfb_nucomp(
            flint::QfbRef(composed), flint::QfbConstRef(left),
            flint::QfbConstRef(right), discriminant, fourth_root);
    flint::qfb_reduce(flint::QfbRef(out), flint::QfbConstRef(composed),
                      discriminant);
}

bool random_quadratic_form(
        flint::Qfb& out,
        std::vector<slong>& exponents,
        ulong& random_state,
        const std::vector<slong>& subfactor_base,
        const std::vector<QuadraticFormPrime>& form_primes,
        flint::FmpzConstRef discriminant,
        flint::FmpzConstRef fourth_root) noexcept {
    exponents.assign(subfactor_base.size(), 0);
    for (;;) {
        bool set = false;
        flint::Qfb product;
        for (std::size_t i = 0; i < subfactor_base.size(); ++i) {
            const slong exponent = static_cast<slong>(
                    detail::relation_search::next_relation_random_exponent(
                            random_state));
            exponents[i] = exponent;
            if (exponent == 0) {
                continue;
            }
            const QuadraticFormPrime& prime = form_primes[
                    static_cast<std::size_t>(subfactor_base[i])];
            const flint::Qfb& power =
                    prime.powers[static_cast<std::size_t>(exponent - 1)];
            if (!set) {
                flint::qfb_set(flint::QfbRef(product),
                               flint::QfbConstRef(power));
                set = true;
            } else {
                flint::Qfb next;
                compose_quadratic_forms(next, product, power, discriminant,
                                        fourth_root);
                product.swap(next);
            }
        }
        if (set) {
            out.swap(product);
            return true;
        }
    }
}

}  // namespace

namespace detail {

bool factor_quadratic_form(
        QuadraticFormFactorization& out,
        const flint::Qfb& form,
        const std::vector<QuadraticFormPrime>& form_primes,
        flint::FmpzConstRef large_prime_limit) noexcept {
    out = {};
    flint::Fmpz remaining;
    flint::fmpz_abs(flint::FmpzRef(remaining),
                    flint::qfb_a(flint::QfbConstRef(form)));
    if (flint::fmpz_is_zero(flint::FmpzConstRef(remaining))) {
        return false;
    }

    for (slong i = 0; i < static_cast<slong>(form_primes.size()); ++i) {
        const QuadraticFormPrime& prime =
                form_primes[static_cast<std::size_t>(i)];
        slong exponent = 0;
        while (flint::fmpz_divisible(
                flint::FmpzConstRef(remaining),
                flint::FmpzConstRef(prime.rational_prime))) {
            flint::fmpz_divexact(
                    flint::FmpzRef(remaining),
                    flint::FmpzConstRef(remaining),
                    flint::FmpzConstRef(prime.rational_prime));
            ++exponent;
        }
        if (exponent > 0) {
            out.factors.push_back({i, exponent});
        }
    }

    if (flint::fmpz_is_one(flint::FmpzConstRef(remaining))) {
        out.residual = 1;
        out.smooth_or_partial = true;
        return true;
    }
    if (flint::fmpz_cmp(flint::FmpzConstRef(remaining),
                        large_prime_limit) > 0 ||
        !flint::fmpz_abs_fits_ui(flint::FmpzConstRef(remaining))) {
        return true;
    }
    out.residual = flint::fmpz_get_ui(flint::FmpzConstRef(remaining));
    out.smooth_or_partial = out.residual > 1;
    return true;
}

}  // namespace detail

namespace {

using detail::factor_quadratic_form;

}  // namespace

namespace detail {

slong oriented_factor_exponent(
        const flint::Qfb& form,
        const QuadraticFormPrime& prime,
        slong exponent) noexcept {
    const ulong p = flint::fmpz_get_ui(
            flint::FmpzConstRef(prime.rational_prime));
    if (p > std::numeric_limits<ulong>::max() / 2) {
        return 0;
    }
    const ulong residue = ::fmpz_fdiv_ui(
            flint::qfb_b(flint::QfbConstRef(form)).raw(), p << 1);
    return residue > p ? -exponent : exponent;
}

void add_form_factorization_row(
        flint::FmpzMat& row,
        const flint::Qfb& form,
        const QuadraticFormFactorization& factorization,
        const std::vector<QuadraticFormPrime>& form_primes,
        slong multiplier) noexcept {
    for (const QuadraticFormFactor& factor : factorization.factors) {
        const QuadraticFormPrime& prime = form_primes[
                static_cast<std::size_t>(factor.form_prime_index)];
        const slong exponent = oriented_factor_exponent(
                form, prime, factor.exponent);
        const slong change =
                multiplier * exponent * prime.factor_base_orientation;
        flint::FmpzRef entry = flint::fmpz_mat_entry(
                row, 0, prime.oriented_factor_base_index);
        if (change >= 0) {
            flint::fmpz_add_ui(entry, flint::FmpzConstRef(entry.raw()),
                               static_cast<ulong>(change));
        } else {
            flint::fmpz_sub_ui(entry, flint::FmpzConstRef(entry.raw()),
                               static_cast<ulong>(-change));
        }
    }
}

}  // namespace detail

namespace {

using detail::add_form_factorization_row;

bool principal_generator_from_factor_base_row(
        Element& out,
        const Order& order,
        const QuadraticOmegaBasis& basis,
        const FactorBase& base,
        const std::vector<QuadraticFormPrime>& form_primes,
        flint::FmpzMatConstRef row,
        flint::FmpzConstRef discriminant,
        const DiagnosticsContext* diagnostics,
        bool use_row_hnf_builder = true) noexcept {
    SILEX_PROFILE_SCOPE(
            diagnostics, DiagnosticsModule::class_group,
            "class_group.maximal_imaginary_quadratic_relations.witness");
    if (order.parent() == nullptr || !out.has_parent(*order.parent())) {
        return false;
    }

    flint::Fmpz denominator;
    flint::Fmpz omega_trace;
    flint::Fmpz omega_norm;
    flint::FmpzMat hnf(2, 2);
    flint::Fmpz form_a;
    flint::Fmpz form_b;
    flint::Fmpz form_c;
    flint::Fmpz u1;
    flint::Fmpz v1;
    flint::Fmpz shortest_value;
    flint::Fmpz numerator_norm;
    flint::Fmpz product;
    flint::FmpzMat coordinates(1, 2);
    OrderElement integral_generator(order);
    Element generator(*order.parent());
    if (!integral_generator.is_defined() ||
        !generator.is_defined()) {
        SILEX_LOG(diagnostics, DiagnosticsModule::class_group,
                  LogLevel::detail,
                  "quadratic witness allocation failed");
        return false;
    }
    if (flint::fmpz_sgn(discriminant) >= 0 ||
        !quadratic_order_trace_and_norm(
                omega_trace, omega_norm, discriminant)) {
        SILEX_LOG(diagnostics, DiagnosticsModule::class_group,
                  LogLevel::detail,
                  "quadratic witness norm-form setup failed");
        return false;
    }
    // use_row_hnf_builder is false only through the test hook
    // MaximalImaginaryQuadraticRowTestEntry::row_generator.
    bool row_hnf_ready = false;
    if (use_row_hnf_builder) {
        SILEX_PROFILE_SCOPE(
                diagnostics, DiagnosticsModule::class_group,
                "class_group.maximal_imaginary_quadratic_relations."
                "witness.row_hnf");
        row_hnf_ready = quadratic_factor_base_row_hnf(
                hnf, numerator_norm, denominator, base, form_primes, row,
                flint::FmpzConstRef(omega_trace),
                flint::FmpzConstRef(omega_norm));
    }
    if (!row_hnf_ready) {
        SILEX_LOG(diagnostics, DiagnosticsModule::class_group,
                  LogLevel::detail,
                  "quadratic witness row HNF builder declined; using the "
                  "ideal product");
        Ideal numerator(order);
        {
            SILEX_PROFILE_SCOPE(
                    diagnostics, DiagnosticsModule::class_group,
                    "class_group.maximal_imaginary_quadratic_relations."
                    "witness.row_ideal");
            if (!numerator.is_defined() ||
                !quadratic_factor_base_row_integral_den(
                        numerator, denominator, base, form_primes, row,
                        diagnostics)) {
                SILEX_LOG(diagnostics, DiagnosticsModule::class_group,
                          LogLevel::detail,
                          "quadratic witness row ideal reconstruction "
                          "failed");
                return false;
            }
        }
        // The HNF is in the order basis; the norm form below reads a
        // Z-basis of the row ideal in the basis (1, omega).
        if (!numerator.get_hnf(flint::FmpzMatRef(hnf)) ||
            !numerator.norm(flint::FmpzRef(numerator_norm)) ||
            (!basis.identity &&
             !quadratic_change_basis(hnf, basis.from_order))) {
            SILEX_LOG(diagnostics, DiagnosticsModule::class_group,
                      LogLevel::detail,
                      "quadratic witness row ideal HNF or norm extraction "
                      "failed");
            return false;
        }
    }

    const flint::FmpzConstRef x1 = flint::fmpz_mat_entry(
            flint::FmpzMatConstRef(hnf), 0, 0);
    const flint::FmpzConstRef y1 = flint::fmpz_mat_entry(
            flint::FmpzMatConstRef(hnf), 0, 1);
    const flint::FmpzConstRef x2 = flint::fmpz_mat_entry(
            flint::FmpzMatConstRef(hnf), 1, 0);
    const flint::FmpzConstRef y2 = flint::fmpz_mat_entry(
            flint::FmpzMatConstRef(hnf), 1, 1);
    quadratic_norm_form_value(
            form_a, x1, y1, flint::FmpzConstRef(omega_trace),
            flint::FmpzConstRef(omega_norm));
    quadratic_norm_form_cross_coefficient(
            form_b, x1, y1, x2, y2,
            flint::FmpzConstRef(omega_trace),
            flint::FmpzConstRef(omega_norm));
    quadratic_norm_form_value(
            form_c, x2, y2, flint::FmpzConstRef(omega_trace),
            flint::FmpzConstRef(omega_norm));
    if (!detail::quadratic_form_shortest_vector(
                u1, v1, shortest_value, flint::FmpzConstRef(form_a),
                flint::FmpzConstRef(form_b),
                flint::FmpzConstRef(form_c))) {
        SILEX_LOG(diagnostics, DiagnosticsModule::class_group,
                  LogLevel::detail,
                  "quadratic witness binary-form reduction failed");
        return false;
    }

    flint::FmpzRef coordinate_x = flint::fmpz_mat_entry(coordinates, 0, 0);
    flint::FmpzRef coordinate_y = flint::fmpz_mat_entry(coordinates, 0, 1);
    flint::fmpz_mul(coordinate_x, flint::FmpzConstRef(u1), x1);
    flint::fmpz_mul(flint::FmpzRef(product), flint::FmpzConstRef(v1), x2);
    flint::fmpz_add(coordinate_x, flint::FmpzConstRef(coordinate_x.raw()),
                    flint::FmpzConstRef(product));
    flint::fmpz_mul(coordinate_y, flint::FmpzConstRef(u1), y1);
    flint::fmpz_mul(flint::FmpzRef(product), flint::FmpzConstRef(v1), y2);
    flint::fmpz_add(coordinate_y, flint::FmpzConstRef(coordinate_y.raw()),
                    flint::FmpzConstRef(product));

    Element integral_element(*order.parent());
    // The coordinates, in the basis (1, omega), prove membership in the row
    // ideal spanned by hnf.  Equal element and ideal norms then make
    // (integral_element) a contained ideal of index one.
    if (!integral_element.is_defined() ||
        (!basis.identity &&
         !quadratic_change_basis(coordinates, basis.to_order)) ||
        !integral_generator.set_coordinates(
                flint::FmpzMatConstRef(coordinates)) ||
        !integral_generator.get_element(integral_element) ||
        !flint::fmpz_equal(flint::FmpzConstRef(shortest_value),
                           flint::FmpzConstRef(numerator_norm)) ||
        !element_scalar_div_fmpz(
                generator, integral_element,
                flint::FmpzConstRef(denominator))) {
        SILEX_LOG(diagnostics, DiagnosticsModule::class_group,
                  LogLevel::detail,
                  "quadratic witness exact norm/index verification failed");
        return false;
    }
    return out.set(generator);
}

bool fmpz_mat_row_add_si(flint::FmpzMat& row,
                         slong column,
                         slong value) noexcept {
    if (column < 0 || column >= flint::fmpz_mat_ncols(row)) {
        return false;
    }
    flint::FmpzRef entry = flint::fmpz_mat_entry(row, 0, column);
    if (value >= 0) {
        flint::fmpz_add_ui(entry, flint::FmpzConstRef(entry.raw()),
                           static_cast<ulong>(value));
    } else {
        flint::fmpz_sub_ui(entry, flint::FmpzConstRef(entry.raw()),
                           static_cast<ulong>(-value));
    }
    return true;
}

const QuadraticLargePrimePartial* matching_large_prime_partial(
        const std::vector<QuadraticLargePrimePartial>& partials,
        ulong residual,
        const std::vector<slong>& exponents,
        slong pivot) noexcept {
    for (const QuadraticLargePrimePartial& partial : partials) {
        if (partial.residual != residual) {
            continue;
        }
        if (partial.exponents != exponents || partial.pivot != pivot) {
            return &partial;
        }
    }
    return nullptr;
}

bool same_or_opposite_middle_coefficient(bool& same,
                                         const flint::Qfb& left,
                                         const flint::Qfb& right,
                                         ulong residual) noexcept {
    if (residual == 0 ||
        residual > std::numeric_limits<ulong>::max() / 2) {
        return false;
    }
    const ulong modulus = residual << 1;
    const ulong left_b = ::fmpz_fdiv_ui(
            flint::qfb_b(flint::QfbConstRef(left)).raw(), modulus);
    const ulong right_b = ::fmpz_fdiv_ui(
            flint::qfb_b(flint::QfbConstRef(right)).raw(), modulus);
    same = left_b == right_b;
    return same || left_b + right_b == modulus;
}

}  // namespace

ClassGroupContext::SpecializedRelationBackendStatus
ClassGroupContext::run_maximal_imaginary_quadratic_relation_backend_(
        const Order& order,
        flint::FmpzConstRef factor_base_bound,
        const detail::ClassGroupRelationOptions& options) noexcept {
    const DiagnosticsContext* active_diagnostics =
            options.diagnostics != nullptr ? options.diagnostics : diagnostics_;
    SILEX_PROFILE_SCOPE(
            active_diagnostics, DiagnosticsModule::class_group,
            "class_group.maximal_imaginary_quadratic_relations");

    flint::Fmpz discriminant;
    if (!detail::maximal_imaginary_quadratic_form_order(discriminant,
                                                        order) ||
        !flint::fmpz_abs_fits_ui(factor_base_bound) ||
        options.target_relation_kernel_units != 0 ||
        options.max_candidates <= 0 || options.max_relations <= 0 ||
        base_.parent() == nullptr || !base_.parent()->has_same_data(order)) {
        return SpecializedRelationBackendStatus::unavailable;
    }
    // A field of another backend kind than quadratic (any quadratic
    // polynomial but x^2 - d with d squarefree) takes the form backend only
    // under the plan built for it in a `proven` class/unit transaction
    // (specialize_maximal_imaginary_quadratic_factor_base_plan), whose
    // failure the transaction answers with the generic route
    // (compute_class_unit_transaction, F1 a of docs/specs/field-families.md);
    // anywhere else it keeps the generic route.
    // A radicand field keeps the generic route as well where the `proven`
    // transaction built the generic plan for it: the form plan declined
    // because lifting its compact base to the generation bound costs more
    // than the generic route (kImaginaryQuadraticFormLiftMaxBits).  That is
    // the only valid plan without the form route that such a transaction
    // holds for a maximal imaginary quadratic order of quadratic backend
    // kind; a GRH form transaction holds its own plan
    // (`imaginary_quadratic_grh_generation`), not the generic one.
    const bool radicand_backend = order.parent()->backend_kind() ==
                                  NumberFieldBackendKind::quadratic;
    const detail::RelationFactorBasePlan* const plan =
            class_unit_transaction_context_ != nullptr
                    ? class_unit_transaction_context_
                              ->relation_factor_base_plan
                    : nullptr;
    if (radicand_backend && plan != nullptr && plan->valid &&
        !plan->maximal_imaginary_quadratic_form_route &&
        plan->order.has_same_data(order)) {
        return SpecializedRelationBackendStatus::unavailable;
    }
    if (!radicand_backend) {
        if (plan == nullptr || !plan->valid ||
            !plan->maximal_imaginary_quadratic_form_route ||
            !plan->order.has_same_data(order)) {
            return SpecializedRelationBackendStatus::unavailable;
        }
        if (detail::ImaginaryQuadraticFormRouteTestSeams::
                    fail_at_run_time()) {
            return SpecializedRelationBackendStatus::failed;
        }
    }
    QuadraticOmegaBasis omega_basis;
    if (!quadratic_omega_basis(omega_basis, order,
                               flint::FmpzConstRef(discriminant))) {
        return SpecializedRelationBackendStatus::unavailable;
    }

    flint::Fmpz abs_discriminant;
    flint::Fmpz fourth_root;
    flint::fmpz_abs(flint::FmpzRef(abs_discriminant),
                    flint::FmpzConstRef(discriminant));
    ::fmpz_root(fourth_root.raw(), abs_discriminant.raw(), 4);

    std::vector<QuadraticFormPrime> form_primes;
    std::vector<slong> subfactor_base;
    flint::Fmpz exact_exceptional_class_order;
    bool exact_discriminant_minus_three = false;
    bool form_setup_ok = false;
    {
        SILEX_PROFILE_SCOPE(
                active_diagnostics, DiagnosticsModule::class_group,
                "class_group.maximal_imaginary_quadratic_relations."
                "form_setup");
        const bool form_primes_ready = identify_quadratic_form_primes(
                form_primes, order, omega_basis, base_,
                flint::FmpzConstRef(discriminant), active_diagnostics);
        exact_discriminant_minus_three =
                form_primes_ready &&
                flint::fmpz_equal_si(
                        flint::FmpzConstRef(discriminant), -3) &&
                detail::ClassGroupCertificationAccess::
                        exact_imaginary_quadratic_class_order_for_run(
                                flint::FmpzRef(
                                        exact_exceptional_class_order),
                                *this,
                                flint::FmpzConstRef(discriminant)) &&
                flint::fmpz_is_one(
                        flint::FmpzConstRef(
                                exact_exceptional_class_order));
        form_setup_ok = form_primes_ready &&
                (exact_discriminant_minus_three ||
                 build_quadratic_subfactor_base(
                         subfactor_base, form_primes,
                         flint::FmpzConstRef(discriminant),
                         flint::FmpzConstRef(fourth_root),
                         active_diagnostics));
    }
    if (!form_setup_ok) {
        return SpecializedRelationBackendStatus::unavailable;
    }

    if (base_.length() > options.max_relations) {
        detail::note_relation_search_budget_cap(
                class_unit_transaction_context_,
                detail::RelationSearchBudgetCap::max_relations);
        return SpecializedRelationBackendStatus::failed;
    }

#ifndef NDEBUG
    {
        // Debug check of the step between the specialized plan and the
        // comparison below: the bound the transaction built the factor base
        // with is the plan's working bound.  Together with the assertion in
        // specialize_maximal_imaginary_quadratic_factor_base_plan, this keeps
        // the fail-closed branch below unreachable from a production plan.
        const detail::RelationFactorBasePlan* const plan =
                class_unit_transaction_context_ != nullptr
                        ? class_unit_transaction_context_
                                  ->relation_factor_base_plan
                        : nullptr;
        if (plan != nullptr && plan->valid &&
            plan->order.has_same_data(order)) {
            assert(flint::fmpz_equal(
                    factor_base_bound,
                    flint::FmpzConstRef(plan->working_bound)));
        }
    }
#endif

    // A `grh` transaction's plan (C3 of docs/specs/field-families.md) takes
    // the policy's GRH bound min(BDF, Bach) as its generation bound, and
    // generation is the GRH-conditional record written at the checkpoint
    // (record_grh_factor_base_generation_by_proof_targets).
    const bool grh_generation_plan =
            plan != nullptr && plan->valid &&
            plan->maximal_imaginary_quadratic_form_route &&
            plan->imaginary_quadratic_grh_generation &&
            plan->order.has_same_data(order) &&
            class_unit_transaction_context_->audit.policy.selected &&
            class_unit_transaction_context_->audit.policy.factor_base_bound ==
                    detail::NativeFactorBaseBoundStrategy::grh;
    flint::Fmpz required_generation_bound;
    if (grh_generation_plan) {
        flint::fmpz_set(
                flint::FmpzRef(required_generation_bound),
                flint::FmpzConstRef(class_unit_transaction_context_->audit
                                            .policy.grh_generation_bound));
    } else if (!factor_base_class_group_bound(
                       flint::FmpzRef(required_generation_bound), order)) {
        return SpecializedRelationBackendStatus::failed;
    }
    flint::Fmpz grh_abs_discriminant;
    flint::fmpz_abs(flint::FmpzRef(grh_abs_discriminant),
                    flint::FmpzConstRef(discriminant));
    const bool grh_lattice_class_number =
            grh_generation_plan &&
            ::fmpz_bits(grh_abs_discriminant.raw()) >=
                    detail::
                            grh_imaginary_quadratic_lattice_min_abs_discriminant_bits;
    auto verify_generation = [&]() noexcept {
        if (grh_generation_plan) {
            return detail::ClassGroupCertificationAccess::
                    record_grh_factor_base_generation_by_proof_targets(
                            *this,
                            flint::FmpzConstRef(required_generation_bound),
                            class_unit_transaction_context_->audit.policy
                                    .grh_generation_basis);
        }
        return check_factor_base_generation_bound(
                flint::FmpzConstRef(required_generation_bound));
    };
    const bool compact_base_needs_honesty =
            flint::fmpz_cmp(
                    factor_base_bound,
                    flint::FmpzConstRef(required_generation_bound)) < 0;
    // A `proven` transaction whose plan kept the compact base because the
    // base up to the generation bound exceeds the relation module size
    // limit: no honesty check, which would have to witness every prime
    // ideal up to that bound.  Generation is established by the structure
    // certificate instead, and a candidate that cannot pass it fails
    // closed.
    const bool structure_certificate_route =
            compact_base_needs_honesty &&
            detail::ClassGroupCertificationAccess::
                    imaginary_quadratic_structure_certificate_planned(*this);
    // A compact base without the structure-certificate plan has no
    // generation proof here, so it fails closed.  No production plan
    // produces one: this backend runs only in a `proven` class/unit
    // transaction whose relation strategy is relation_completion_table, and
    // the specialized plan of that transaction
    // (specialize_maximal_imaginary_quadratic_factor_base_plan) either lifts
    // its working bound to the generation bound or keeps the compact base
    // and sets the structure-certificate switch.  An assertion at the end of
    // that function checks this postcondition in builds with assertions.
    if (compact_base_needs_honesty && !structure_certificate_route) {
        return SpecializedRelationBackendStatus::failed;
    }

    if (exact_discriminant_minus_three) {
        // The reduced-form enumeration above proves class number one.  Build
        // the identity relation lattice directly, reconstructing and exactly
        // verifying a principal generator for every factor-base ideal.  This
        // is the deterministic exceptional-field analogue of the witnessed
        // HNF publication below; it does not relax the random-search restart
        // envelope used by nontrivial class groups.
        if (base_.length() > options.max_candidates) {
            detail::note_relation_search_budget_cap(
                    class_unit_transaction_context_,
                    detail::RelationSearchBudgetCap::max_candidates);
            return SpecializedRelationBackendStatus::failed;
        }
        for (slong i = 0; i < base_.length(); ++i) {
            flint::FmpzMat row(1, base_.length());
            flint::fmpz_one(flint::fmpz_mat_entry(row, 0, i));
            Element generator(*order.parent());
            Relation relation(base_);
            RelationAppendOutcome outcome = RelationAppendOutcome::none;
            if (!generator.is_defined() || !relation.is_defined() ||
                !principal_generator_from_factor_base_row(
                        generator, order, omega_basis, base_, form_primes,
                        flint::FmpzMatConstRef(row),
                        flint::FmpzConstRef(discriminant),
                        active_diagnostics) ||
                !detail::RelationAccess::set_relation_from_known_row(
                        relation, base_, generator,
                        flint::FmpzMatConstRef(row)) ||
                !append_relation_with_outcome_(
                        outcome, relation, ClassGroupRelationSource::Search,
                        DependentRelationPolicy::keep)) {
                return SpecializedRelationBackendStatus::failed;
            }
        }

        if (!publish_presentation()) {
            return SpecializedRelationBackendStatus::failed;
        }
        const bool generation_verified = compact_base_needs_honesty
                ? detail::ClassGroupCertificationAccess::
                          record_factor_base_honesty_proof(
                                  *this,
                                  flint::FmpzConstRef(
                                          required_generation_bound))
                : verify_generation();
        if (!generation_verified) {
            return SpecializedRelationBackendStatus::failed;
        }
        if (options.requested_certification == CertificationMode::proven &&
            !detail::ClassGroupCertificationAccess::
                    try_certify_imaginary_quadratic_from_exact_order(
                            *this, options.requested_certification,
                            flint::FmpzConstRef(discriminant),
                            flint::FmpzConstRef(
                                    exact_exceptional_class_order))) {
            return SpecializedRelationBackendStatus::failed;
        }
        return SpecializedRelationBackendStatus::succeeded;
    }

    flint::Fmpz large_prime_limit;
    flint::fmpz_mul(flint::FmpzRef(large_prime_limit), factor_base_bound,
                    factor_base_bound);

    relation_kernel_units_target_ = 0;
    configure_partial_relations_(options);

    fmpz_smat::HnfContext staged_relation_module;
    staged_relation_module.set_diagnostics(active_diagnostics);
    // Candidate form rows stay private until the checkpoint below admits
    // either the canonical HNF basis or, on the structure-certificate route,
    // the staged rows, each after reconstructing an exact public element
    // witness.
    std::vector<flint::FmpzMat> staged_relation_rows;
    std::vector<ClassGroupRelationSource> staged_relation_sources;
    if (!staged_relation_module.reset(
                base_.length(), kQuadraticRelationModulePrime)) {
        return SpecializedRelationBackendStatus::failed;
    }

    auto stage_relation =
            [&](flint::FmpzMatConstRef row,
                ClassGroupRelationSource source) noexcept {
        bool independent = false;
        bool index_refined = false;
        if (!staged_relation_module.add_fmpz_mat_row(
                    &independent, &index_refined, row, 0)) {
            return false;
        }
        flint::FmpzMat stored(1, base_.length());
        flint::fmpz_mat_set(flint::FmpzMatRef(stored), row);
        staged_relation_rows.emplace_back(std::move(stored));
        staged_relation_sources.push_back(source);
        return true;
    };

    auto append_verified_relation =
            [&](flint::FmpzMatConstRef row,
                const Element& generator,
                ClassGroupRelationSource source) noexcept {
        Relation relation(base_);
        RelationAppendOutcome outcome = RelationAppendOutcome::none;
        return relation.is_defined() &&
               detail::RelationAccess::set_relation_from_known_row(
                       relation, base_, generator, row) &&
               append_relation_with_outcome_(
                       outcome, relation, source, DependentRelationPolicy::keep);
    };

    {
        SILEX_PROFILE_SCOPE(
                active_diagnostics, DiagnosticsModule::class_group,
                "class_group.maximal_imaginary_quadratic_relations."
                "rational_relations");
        for (const QuadraticFormPrime& prime : form_primes) {
            if (!prime.ramified &&
                prime.conjugate_factor_base_index < 0) {
                continue;
            }
            flint::FmpzMat row(1, base_.length());
            if (!fmpz_mat_row_add_si(
                        row, prime.oriented_factor_base_index,
                                     prime.ramified ? 2 : 1) ||
                (!prime.ramified &&
                 !fmpz_mat_row_add_si(
                         row, prime.conjugate_factor_base_index, 1)) ||
                !stage_relation(
                        flint::FmpzMatConstRef(row),
                        ClassGroupRelationSource::Search)) {
                SILEX_LOG(active_diagnostics, DiagnosticsModule::class_group,
                          LogLevel::detail,
                          "quadratic rational-prime relation failed");
                return SpecializedRelationBackendStatus::failed;
            }
        }
    }

    slong target_relations = base_.length();
    slong candidates_tried = 0;
    slong current = 0;
    ulong random_state = detail::relation_search::relation_search_phase_seed(
            *this, base_.length(), kQuadraticRelationPhase, 0);
    std::vector<QuadraticLargePrimePartial> partials;
    std::vector<slong> exponents;
    flint::Fmpz exact_class_order;
    bool exact_class_order_ready = false;

    while (true) {
        const slong staged_relation_count = static_cast<slong>(
                staged_relation_rows.size());
        if (staged_relation_count >= target_relations) {
            const bool full_rank =
                    staged_relation_module.rank() >= generator_count();
            SILEX_LOG(active_diagnostics, DiagnosticsModule::class_group,
                      LogLevel::detail,
                      full_rank
                              ? "quadratic relation checkpoint has full rank"
                              : "quadratic relation checkpoint lacks full rank");
            bool exact_relation_lattice = false;
            if (full_rank) {
                flint::Fmpz candidate_order;
                bool candidate_order_ready = false;
                {
                    SILEX_PROFILE_SCOPE(
                            active_diagnostics,
                            DiagnosticsModule::class_group,
                            "class_group."
                            "maximal_imaginary_quadratic_relations."
                            "checkpoint.index");
                    candidate_order_ready =
                            staged_relation_module.full_rank_index(
                                    flint::FmpzRef(candidate_order));
                }
                if (candidate_order_ready && grh_lattice_class_number) {
                    // A grh request at |D| >= 2^34 takes h from the GRH
                    // relation lattice, and the transaction's validation
                    // applies the analytic index-one test against a
                    // Belabas-Friedman hR (rank_zero_quadratic_class_index_
                    // bound declines there, grh_imaginary_quadratic_lattice_
                    // min_abs_discriminant_bits).  No reduced forms are
                    // counted.  As in the reference (buch1.c, Buchquad: the
                    // tentative h is checked against the analytic hR by
                    // get_R, and a quotient outside its window asks for
                    // more relations), a full-rank lattice whose index the
                    // test does not show to be h is not published: the
                    // search goes on.  The test is the validation's own, on
                    // the value it reuses from the loop's cache, so a
                    // lattice published here passes it.  Without a value
                    // the lattice is published and the validation decides.
                    detail::ClassUnitTransactionContext* const run_context =
                            class_unit_transaction_context_;
                    if (run_context->analytic_cache == nullptr ||
                        !run_context->analytic_cache->ensure_index_one(
                                order, run_context->analytic_cache_precision,
                                active_diagnostics, &base_)) {
                        exact_relation_lattice = true;
                    } else {
                        SILEX_PROFILE_SCOPE(
                                active_diagnostics,
                                DiagnosticsModule::class_group,
                                "class_group."
                                "maximal_imaginary_quadratic_relations."
                                "checkpoint.index_one");
                        flint::Arb candidate_class_regulator_product;
                        flint::arb_set_fmpz(
                                candidate_class_regulator_product,
                                flint::FmpzConstRef(candidate_order));
                        exact_relation_lattice = detail::
                                class_regulator_index_is_one_from_candidate_product(
                                        flint::ArbConstRef(
                                                candidate_class_regulator_product),
                                        run_context->analytic_cache->value(),
                                        run_context->analytic_cache_precision,
                                        active_diagnostics);
                    }
                } else if (candidate_order_ready) {
                    if (!exact_class_order_ready) {
                        SILEX_PROFILE_SCOPE(
                                active_diagnostics,
                                DiagnosticsModule::class_group,
                                "class_group."
                                "maximal_imaginary_quadratic_relations."
                                "checkpoint.exact_order");
                        exact_class_order_ready = detail::
                                ClassGroupCertificationAccess::
                                        exact_imaginary_quadratic_class_order_for_run(
                                                flint::FmpzRef(
                                                        exact_class_order),
                                                *this,
                                                flint::FmpzConstRef(
                                                        discriminant));
                    }
                    exact_relation_lattice =
                            exact_class_order_ready &&
                            flint::fmpz_equal(
                                    flint::FmpzConstRef(candidate_order),
                                    flint::FmpzConstRef(exact_class_order));
                    // The relation lattice lies in the lattice of all
                    // relations of the base, whose index is the order of the
                    // subgroup the base generates.  An index below h proves
                    // that the compact base does not generate the class
                    // group, so the structure certificate cannot pass.
                    if (structure_certificate_route &&
                        exact_class_order_ready &&
                        flint::fmpz_cmp(
                                flint::FmpzConstRef(candidate_order),
                                flint::FmpzConstRef(exact_class_order)) < 0) {
                        return SpecializedRelationBackendStatus::failed;
                    }
                }
            }
            bool published = false;
            // The grh form route admits the staged rows as well: the HNF
            // rows carry entries up to h, and a witness for each costs
            // seconds at |D| = 1e10 against microseconds for a staged row.
            if (exact_relation_lattice &&
                (structure_certificate_route || grh_generation_plan)) {
                // On the structure-certificate route the staged rows
                // themselves are admitted, each with its exact witness.
                // They span the same lattice as the HNF basis, so the
                // presentation is the same.  The HNF rows of this compact
                // base carry entries up to h, so their row ideals have
                // norms of millions of bits and the witness reduction
                // below stalls on them; the staged rows have small
                // exponents.  The structure certificate and validation
                // read only the presentation and the factor base, not the
                // relation generators.
                SILEX_PROFILE_SCOPE(
                        active_diagnostics, DiagnosticsModule::class_group,
                        "class_group.maximal_imaginary_quadratic_relations."
                        "checkpoint.witness_staged");
                for (std::size_t staged_index = 0;
                     staged_index < staged_relation_rows.size();
                     ++staged_index) {
                    Element generator(*order.parent());
                    const flint::FmpzMatConstRef row(
                            staged_relation_rows[staged_index]);
                    if (!generator.is_defined() ||
                        !principal_generator_from_factor_base_row(
                                generator, order, omega_basis, base_,
                                form_primes, row,
                                flint::FmpzConstRef(discriminant),
                                active_diagnostics) ||
                        !append_verified_relation(
                                row, generator,
                                staged_relation_sources[staged_index])) {
                        return SpecializedRelationBackendStatus::failed;
                    }
                }
                published = publish_presentation();
            } else if (exact_relation_lattice) {
                SILEX_PROFILE_SCOPE(
                        active_diagnostics, DiagnosticsModule::class_group,
                        "class_group.maximal_imaginary_quadratic_relations."
                        "checkpoint.witness_hnf");
                flint::FmpzMat hnf_basis(
                        generator_count(), generator_count());
                if (!staged_relation_module.get_hnf_rows(
                            flint::FmpzMatRef(hnf_basis))) {
                    return SpecializedRelationBackendStatus::failed;
                }
                for (slong row_index = 0;
                     row_index < generator_count(); ++row_index) {
                    flint::FmpzMatConstWindow row_window(
                            hnf_basis, row_index, 0, row_index + 1,
                            generator_count());
                    ClassGroupRelationSource source =
                            ClassGroupRelationSource::RandomProduct;
                    for (std::size_t staged_index = 0;
                         staged_index < staged_relation_rows.size();
                         ++staged_index) {
                        if (flint::fmpz_mat_equal(
                                    row_window.const_ref(),
                                    flint::FmpzMatConstRef(
                                            staged_relation_rows[
                                                    staged_index]))) {
                            source = staged_relation_sources[staged_index];
                            break;
                        }
                    }
                    Element generator(*order.parent());
                    if (!generator.is_defined() ||
                        !principal_generator_from_factor_base_row(
                                generator, order, omega_basis, base_,
                                form_primes, row_window.const_ref(),
                                flint::FmpzConstRef(discriminant),
                                active_diagnostics) ||
                        !append_verified_relation(
                                row_window.const_ref(), generator, source)) {
                        return SpecializedRelationBackendStatus::failed;
                    }
                }
                published = publish_presentation();
            }
            if (published) {
                bool generation_verified = false;
                {
                    SILEX_PROFILE_SCOPE(
                            active_diagnostics,
                            DiagnosticsModule::class_group,
                            "class_group."
                            "maximal_imaginary_quadratic_relations."
                            "checkpoint.generation");
                    // Off the structure-certificate route the base
                    // reaches the generation bound (a compact base failed
                    // closed above).
                    generation_verified =
                            !structure_certificate_route &&
                            verify_generation();
                }
                bool exact_presentation = false;
                if (structure_certificate_route) {
                    SILEX_PROFILE_SCOPE(
                            active_diagnostics,
                            DiagnosticsModule::class_group,
                            "class_group."
                            "maximal_imaginary_quadratic_relations."
                            "checkpoint.structure_certificate");
                    // The relation index equals h here, so a failed
                    // certificate proves that the compact base does not
                    // generate the class group.  The transaction's
                    // validation records the certificate when it publishes
                    // the `proven` label.
                    if (!detail::ClassGroupCertificationAccess::
                                imaginary_quadratic_structure_certificate(
                                        *this,
                                        flint::FmpzConstRef(discriminant),
                                        flint::FmpzConstRef(
                                                exact_class_order),
                                        false)) {
                        return SpecializedRelationBackendStatus::failed;
                    }
                    exact_presentation = true;
                } else if (generation_verified &&
                    options.requested_certification ==
                            CertificationMode::proven) {
                    SILEX_PROFILE_SCOPE(
                            active_diagnostics,
                            DiagnosticsModule::class_group,
                            "class_group."
                            "maximal_imaginary_quadratic_relations."
                            "checkpoint.certification");
                    exact_presentation =
                            detail::ClassGroupCertificationAccess::
                                    try_certify_imaginary_quadratic_from_exact_order(
                                            *this,
                                            options.requested_certification,
                                            flint::FmpzConstRef(
                                                    discriminant),
                                            flint::FmpzConstRef(
                                                    exact_class_order));
                } else if (generation_verified) {
                    exact_presentation = true;
                }
                if (exact_presentation) {
                    SILEX_PROFILE_EVENT(
                            active_diagnostics,
                            DiagnosticsModule::class_group,
                            "class_group."
                            "maximal_imaginary_quadratic_relations.success");
                    return SpecializedRelationBackendStatus::succeeded;
                }
            }
            if (target_relations >= options.max_relations) {
                detail::note_relation_search_budget_cap(
                        class_unit_transaction_context_,
                        detail::RelationSearchBudgetCap::max_relations);
                return SpecializedRelationBackendStatus::failed;
            }
            ++target_relations;
            SILEX_LOG(active_diagnostics, DiagnosticsModule::class_group,
                      LogLevel::detail,
                      "quadratic relation checkpoint needs more relations");
        }

        SILEX_PROFILE_SCOPE(
                active_diagnostics, DiagnosticsModule::class_group,
                "class_group.maximal_imaginary_quadratic_relations."
                "candidate");

        if (candidates_tried >= options.max_candidates ||
            staged_relation_count >= options.max_relations) {
            detail::note_relation_search_budget_cap(
                    class_unit_transaction_context_,
                    detail::relation_search_budget_cap_reached(
                            candidates_tried, options.max_candidates,
                            staged_relation_count, options.max_relations));
            return SpecializedRelationBackendStatus::failed;
        }

        flint::Qfb random_form;
        if (!random_quadratic_form(
                    random_form, exponents, random_state, subfactor_base,
                    form_primes, flint::FmpzConstRef(discriminant),
                    flint::FmpzConstRef(fourth_root))) {
            return SpecializedRelationBackendStatus::failed;
        }
        flint::Qfb form;
        compose_quadratic_forms(
                form, random_form,
                form_primes[static_cast<std::size_t>(current)].form,
                flint::FmpzConstRef(discriminant),
                flint::FmpzConstRef(fourth_root));
        ++candidates_tried;

        QuadraticFormFactorization factorization;
        if (!factor_quadratic_form(
                    factorization, form, form_primes,
                    flint::FmpzConstRef(large_prime_limit))) {
            return SpecializedRelationBackendStatus::failed;
        }
        if (!factorization.smooth_or_partial) {
            if ((candidates_tried & 0xff) == 0) {
                current = (current + 1) %
                        static_cast<slong>(form_primes.size());
            }
            continue;
        }

        flint::FmpzMat row(1, base_.length());
        ClassGroupRelationSource source =
                ClassGroupRelationSource::RandomProduct;
        bool have_relation = factorization.residual == 1;
        if (have_relation) {
            for (std::size_t i = 0; i < subfactor_base.size(); ++i) {
                const QuadraticFormPrime& prime = form_primes[
                        static_cast<std::size_t>(subfactor_base[i])];
                if (!fmpz_mat_row_add_si(
                            row, prime.oriented_factor_base_index,
                            -exponents[i] *
                                    prime.factor_base_orientation)) {
                    return SpecializedRelationBackendStatus::failed;
                }
            }
            add_form_factorization_row(
                    row, form, factorization, form_primes, 1);
        } else {
            const QuadraticLargePrimePartial* match =
                    matching_large_prime_partial(
                            partials, factorization.residual, exponents,
                            current);
            if (match == nullptr) {
                partials.push_back(
                        {factorization.residual, exponents, current});
                continue;
            }

            flint::Qfb saved_random_form;
            std::vector<slong> saved_exponents = match->exponents;
            bool set = false;
            for (std::size_t i = 0; i < subfactor_base.size(); ++i) {
                const slong exponent = saved_exponents[i];
                if (exponent == 0) {
                    continue;
                }
                const QuadraticFormPrime& prime = form_primes[
                        static_cast<std::size_t>(subfactor_base[i])];
                const flint::Qfb& power =
                        prime.powers[static_cast<std::size_t>(exponent - 1)];
                if (!set) {
                    flint::qfb_set(
                            flint::QfbRef(saved_random_form),
                            flint::QfbConstRef(power));
                    set = true;
                } else {
                    flint::Qfb next;
                    compose_quadratic_forms(
                            next, saved_random_form, power,
                            flint::FmpzConstRef(discriminant),
                            flint::FmpzConstRef(fourth_root));
                    saved_random_form.swap(next);
                }
            }
            if (!set) {
                return SpecializedRelationBackendStatus::failed;
            }
            flint::Qfb form2;
            compose_quadratic_forms(
                    form2, saved_random_form,
                    form_primes[static_cast<std::size_t>(match->pivot)].form,
                    flint::FmpzConstRef(discriminant),
                    flint::FmpzConstRef(fourth_root));
            bool same = false;
            if (!same_or_opposite_middle_coefficient(
                        same, form2, form, factorization.residual)) {
                continue;
            }

            QuadraticFormFactorization factorization2;
            if (!factor_quadratic_form(
                        factorization2, form2, form_primes,
                        flint::FmpzConstRef(large_prime_limit)) ||
                !factorization2.smooth_or_partial ||
                factorization2.residual != factorization.residual) {
                return SpecializedRelationBackendStatus::failed;
            }

            add_form_factorization_row(
                    row, form, factorization, form_primes, 1);
            for (std::size_t i = 0; i < subfactor_base.size(); ++i) {
                const QuadraticFormPrime& prime = form_primes[
                        static_cast<std::size_t>(subfactor_base[i])];
                const slong exponent = same
                        ? saved_exponents[i] - exponents[i]
                        : -saved_exponents[i] - exponents[i];
                if (!fmpz_mat_row_add_si(
                            row, prime.oriented_factor_base_index,
                            exponent * prime.factor_base_orientation)) {
                    return SpecializedRelationBackendStatus::failed;
                }
            }
            add_form_factorization_row(
                    row, form2, factorization2, form_primes,
                    same ? -1 : 1);
            if (!fmpz_mat_row_add_si(
                        row,
                        form_primes[static_cast<std::size_t>(match->pivot)]
                                .oriented_factor_base_index,
                        (same ? 1 : -1) *
                                form_primes[static_cast<std::size_t>(
                                        match->pivot)]
                                        .factor_base_orientation)) {
                return SpecializedRelationBackendStatus::failed;
            }
            source = ClassGroupRelationSource::LargePrimeMatch;
            have_relation = true;
        }

        if (!have_relation ||
            !fmpz_mat_row_add_si(
                    row,
                    form_primes[static_cast<std::size_t>(current)]
                            .oriented_factor_base_index,
                    -form_primes[static_cast<std::size_t>(current)]
                             .factor_base_orientation)) {
            return SpecializedRelationBackendStatus::failed;
        }

        if (!stage_relation(flint::FmpzMatConstRef(row), source)) {
            SILEX_LOG(active_diagnostics, DiagnosticsModule::class_group,
                      LogLevel::detail,
                      "quadratic random relation staging failed");
            return SpecializedRelationBackendStatus::failed;
        }
        current = (current + 1) % static_cast<slong>(form_primes.size());
    }
}

namespace detail {

bool maximal_imaginary_quadratic_row_hnf(flint::FmpzMat& hnf,
                                         flint::Fmpz& norm,
                                         flint::Fmpz& denominator,
                                         const Order& order,
                                         const FactorBase& base,
                                         flint::FmpzMatConstRef row,
                                         QuadraticRowHnfRoute route) noexcept {
    flint::Fmpz discriminant;
    flint::Fmpz omega_trace;
    flint::Fmpz omega_norm;
    std::vector<QuadraticFormPrime> form_primes;
    QuadraticOmegaBasis omega_basis;
    if (order.degree() != 2 || !order.is_maximal() ||
        !order.discriminant(flint::FmpzRef(discriminant)) ||
        flint::fmpz_sgn(flint::FmpzConstRef(discriminant)) >= 0 ||
        !quadratic_order_trace_and_norm(
                omega_trace, omega_norm,
                flint::FmpzConstRef(discriminant)) ||
        !quadratic_omega_basis(omega_basis, order,
                               flint::FmpzConstRef(discriminant)) ||
        !identify_quadratic_form_primes(
                form_primes, order, omega_basis, base,
                flint::FmpzConstRef(discriminant), nullptr)) {
        return false;
    }
    if (route == QuadraticRowHnfRoute::binary_form) {
        // The builder's HNF is in the basis (1, omega); map it to the order
        // basis, where the Ideal route's HNF is.
        if (!quadratic_factor_base_row_hnf(
                    hnf, norm, denominator, base, form_primes, row,
                    flint::FmpzConstRef(omega_trace),
                    flint::FmpzConstRef(omega_norm))) {
            return false;
        }
        if (!omega_basis.identity) {
            if (!quadratic_change_basis(hnf, omega_basis.to_order)) {
                return false;
            }
            flint::FmpzMat mapped(2, 2);
            ::fmpz_mat_hnf_xgcd(mapped.raw(), hnf.raw());
            ::fmpz_mat_swap(mapped.raw(), hnf.raw());
        }
        return true;
    }
    Ideal numerator(order);
    return numerator.is_defined() &&
           quadratic_factor_base_row_integral_den(
                   numerator, denominator, base, form_primes, row,
                   nullptr) &&
           numerator.get_hnf(flint::FmpzMatRef(hnf)) &&
           numerator.norm(flint::FmpzRef(norm));
}

bool MaximalImaginaryQuadraticRowTestEntry::row_generator(
        Element& out,
        const Order& order,
        const FactorBase& base,
        flint::FmpzMatConstRef row,
        bool use_row_hnf_builder) noexcept {
    flint::Fmpz discriminant;
    std::vector<QuadraticFormPrime> form_primes;
    QuadraticOmegaBasis omega_basis;
    return order.degree() == 2 && order.is_maximal() &&
           order.discriminant(flint::FmpzRef(discriminant)) &&
           quadratic_omega_basis(omega_basis, order,
                                 flint::FmpzConstRef(discriminant)) &&
           identify_quadratic_form_primes(
                   form_primes, order, omega_basis, base,
                   flint::FmpzConstRef(discriminant), nullptr) &&
           principal_generator_from_factor_base_row(
                   out, order, omega_basis, base, form_primes, row,
                   flint::FmpzConstRef(discriminant), nullptr,
                   use_row_hnf_builder);
}

}  // namespace detail

}  // namespace silex
