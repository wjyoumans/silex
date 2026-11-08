#include <silex/unit.hpp>

#include "../element/element_internal.hpp"
#include "unit_internal.hpp"

#include <flint/arb_mat.h>
#include <flint/ulong_extras.h>

#include <silex/flint/arf.hpp>
#include <silex/flint/arb_vec.hpp>
#include <silex/flint/fmpq_poly.hpp>
#include <silex/flint/fmpz_factor.hpp>
#include <silex/signature.hpp>

#include <array>
#include <cstddef>
#include <utility>

namespace silex {
namespace {

bool divide_exact_checked(flint::FmpzRef out,
                          flint::FmpzConstRef numerator,
                          flint::FmpzConstRef denominator) noexcept {
    if (flint::fmpz_sgn(denominator) <= 0) {
        return false;
    }
    return ::fmpz_divides(out.raw(), numerator.raw(), denominator.raw()) != 0;
}

// Field-generator presentation of sqrt(d): sqrt(d) = (2*theta + shift) / scale,
// with theta the generator of the field's defining polynomial.
struct QuadraticRadicandMap {
    flint::Fmpz radicand;
    flint::Fmpz shift;
    flint::Fmpz scale;
};

// Writes (constant + linear*sqrt(d)) / (2 if half_integral else 1) in the
// field basis through sqrt(d) = (2*theta + shift) / scale.
bool set_quadratic_coefficients(Element& out,
                                flint::FmpzConstRef constant,
                                flint::FmpzConstRef linear,
                                bool half_integral,
                                const QuadraticRadicandMap& map) noexcept {
    flint::FmpqPoly polynomial;
    flint::Fmpq radical_coefficient;
    flint::Fmpq coeff;
    flint::Fmpq term;

    // B = linear (/2): the coefficient of sqrt(d).
    flint::fmpq_set_fmpz(radical_coefficient, linear);
    if (half_integral) {
        flint::fmpq_div_2exp(radical_coefficient, radical_coefficient, 1);
    }

    flint::fmpq_poly_zero(polynomial);
    // theta coefficient: 2*B/scale.
    ::fmpq_mul_2exp(coeff.raw(), radical_coefficient.raw(), 1);
    ::fmpq_div_fmpz(coeff.raw(), coeff.raw(), map.scale.raw());
    flint::fmpq_poly_set_coeff_fmpq(polynomial, 1, coeff);

    // constant coefficient: A + B*shift/scale with A = constant (/2).
    flint::fmpq_set_fmpz(coeff, constant);
    if (half_integral) {
        flint::fmpq_div_2exp(coeff, coeff, 1);
    }
    ::fmpq_mul_fmpz(term.raw(), radical_coefficient.raw(), map.shift.raw());
    ::fmpq_div_fmpz(term.raw(), term.raw(), map.scale.raw());
    ::fmpq_add(coeff.raw(), coeff.raw(), term.raw());
    flint::fmpq_poly_set_coeff_fmpq(polynomial, 0, coeff);

    return out.set_fmpq_poly(flint::FmpqPolyConstRef(polynomial));
}

bool monic_integral_quadratic_radicand_map(
        QuadraticRadicandMap& out,
        const NumberField& field) noexcept {
    // reference `quadunit` works from a discriminant and is
    // presentation-independent.  For a monic integral
    // defining polynomial x^2 + b*x + c with D = b^2 - 4*c = f^2*d, d
    // squarefree, the generator theta satisfies (2*theta + b)^2 = D, so
    // (2*theta + b)/f is a square root of d in the field: the positive one
    // at the real embedding sending theta to the larger root.  The x^2-d
    // presentation with d squarefree is the case b = 0, f = 2.  f is held
    // in `square_part`; it is not the conductor of Z[theta], which is f/2
    // when d = 2, 3 mod 4.
    const nf_struct* raw_field = field.raw_flint_field();
    if (raw_field == nullptr || field.degree() != 2) {
        return false;
    }

    const flint::FmpqPolyConstRef polynomial(raw_field->pol);
    flint::Fmpq constant;
    flint::Fmpq linear;
    flint::Fmpq leading;
    flint::fmpq_poly_get_coeff_fmpq(
            flint::FmpqRef(constant), polynomial, 0);
    flint::fmpq_poly_get_coeff_fmpq(
            flint::FmpqRef(linear), polynomial, 1);
    flint::fmpq_poly_get_coeff_fmpq(
            flint::FmpqRef(leading), polynomial, 2);
    if (!flint::fmpq_equal_si(leading, 1) ||
        !flint::fmpz_is_one(flint::fmpq_den_ref(linear)) ||
        !flint::fmpz_is_one(flint::fmpq_den_ref(constant))) {
        return false;
    }

    flint::Fmpz discriminant;
    flint::fmpz_mul(flint::FmpzRef(discriminant),
                    flint::fmpq_num_ref(linear),
                    flint::fmpq_num_ref(linear));
    flint::fmpz_submul_ui(flint::FmpzRef(discriminant),
                          flint::fmpq_num_ref(constant), 4);
    if (flint::fmpz_sgn(flint::FmpzConstRef(discriminant)) <= 0 ||
        flint::fmpz_is_square(flint::FmpzConstRef(discriminant))) {
        return false;
    }

    flint::FmpzFactor factorization;
    flint::fmpz_factor(flint::FmpzFactorRef(factorization),
                       flint::FmpzConstRef(discriminant));
    const flint::FmpzFactorConstRef factors(factorization);
    flint::Fmpz radicand;
    flint::Fmpz square_part;
    flint::Fmpz prime;
    flint::Fmpz prime_power;
    flint::fmpz_one(flint::FmpzRef(radicand));
    flint::fmpz_one(flint::FmpzRef(square_part));
    for (slong i = 0; i < flint::fmpz_factor_num(factors); ++i) {
        const ulong exponent = flint::fmpz_factor_exp(factors, i);
        flint::fmpz_factor_get_fmpz(flint::FmpzRef(prime), factors, i);
        if ((exponent & 1U) != 0) {
            flint::fmpz_mul(flint::FmpzRef(radicand),
                            flint::FmpzConstRef(radicand),
                            flint::FmpzConstRef(prime));
        }
        flint::fmpz_pow_ui(flint::FmpzRef(prime_power),
                           flint::FmpzConstRef(prime), exponent / 2);
        flint::fmpz_mul(flint::FmpzRef(square_part),
                        flint::FmpzConstRef(square_part),
                        flint::FmpzConstRef(prime_power));
    }
    flint::fmpz_set(flint::FmpzRef(out.radicand),
                    flint::FmpzConstRef(radicand));
    flint::fmpz_set(flint::FmpzRef(out.shift), flint::fmpq_num_ref(linear));
    flint::fmpz_set(flint::FmpzRef(out.scale),
                    flint::FmpzConstRef(square_part));
    return true;
}

bool fundamental_unit_radicand_map(QuadraticRadicandMap& out,
                                   const NumberField& field) noexcept {
    flint::Fmpz radicand;
    if (field.quadratic_radicand(flint::FmpzRef(radicand))) {
        // The explicit quadratic backend's generator is sqrt(d) itself.
        if (flint::fmpz_sgn(flint::FmpzConstRef(radicand)) <= 0) {
            return false;
        }
        flint::fmpz_set(flint::FmpzRef(out.radicand),
                        flint::FmpzConstRef(radicand));
        flint::fmpz_zero(flint::FmpzRef(out.shift));
        flint::fmpz_set_ui(flint::FmpzRef(out.scale), 2);
        return true;
    }
    return monic_integral_quadratic_radicand_map(out, field);
}

bool signature_from_embeddings(Signature& out,
                               const EmbeddingContext& embeddings) noexcept {
    if (embeddings.parent() == nullptr) {
        return false;
    }
    out = embeddings.signature();
    if (out.degree() == embeddings.degree()) {
        return true;
    }
    return out.compute(*embeddings.parent());
}

bool valid_unit_span(EmbeddingContext& embeddings,
                     ElementSpan units) noexcept {
    const NumberField* parent = embeddings.parent();
    if (parent == nullptr) {
        return false;
    }
    if (units.size() > 0 && units.data() == nullptr) {
        return false;
    }
    for (const Element& unit : units) {
        if (!unit.has_parent(*parent) || unit.equal_si(0)) {
            return false;
        }
    }
    return true;
}

}  // namespace

bool unit_rank(slong& rank, const NumberField& field) noexcept {
    Signature sig;
    if (!sig.compute(field)) {
        return false;
    }
    rank = sig.r1() + sig.r2() - 1;
    return true;
}

bool unit_lower_regulator_bound(flint::ArbRef out,
                                const NumberField& field,
                                slong precision) noexcept {
    return detail::field_lower_regulator_bound(out, field, nullptr, precision);
}

bool quadratic_fundamental_unit(Element& out,
                                const NumberField& field) noexcept {
    if (!field.is_defined() || !detail::ensure_parent(out, field)) {
        return false;
    }

    QuadraticRadicandMap radicand_map;
    if (!fundamental_unit_radicand_map(radicand_map, field)) {
        return false;
    }
    const flint::Fmpz& radicand = radicand_map.radicand;

    const bool odd_discriminant =
            flint::fmpz_fdiv_ui(flint::FmpzConstRef(radicand), 4) == 1;
    flint::Fmpz discriminant;
    if (odd_discriminant) {
        flint::fmpz_set(flint::FmpzRef(discriminant),
                        flint::FmpzConstRef(radicand));
    } else {
        flint::fmpz_mul_ui(flint::FmpzRef(discriminant),
                           flint::FmpzConstRef(radicand), 4);
    }

    flint::Fmpz root_floor;
    flint::Fmpz root_remainder;
    flint::fmpz_sqrtrem(flint::FmpzRef(root_floor),
                        flint::FmpzRef(root_remainder),
                        flint::FmpzConstRef(discriminant));
    if (flint::fmpz_sgn(flint::FmpzConstRef(root_floor)) <= 0 ||
        flint::fmpz_sgn(flint::FmpzConstRef(root_remainder)) <= 0) {
        return false;
    }

    flint::Fmpz reduced_numerator;
    flint::Fmpz previous_denominator;
    flint::Fmpz denominator;
    flint::Fmpz two;
    flint::fmpz_set(flint::FmpzRef(reduced_numerator),
                    flint::FmpzConstRef(root_floor));
    flint::fmpz_fdiv_q_2exp(flint::FmpzRef(previous_denominator),
                            flint::FmpzConstRef(root_remainder), 1);
    flint::fmpz_set_ui(flint::FmpzRef(two), 2);
    flint::fmpz_set(flint::FmpzRef(denominator),
                    flint::FmpzConstRef(two));

    const bool root_floor_is_odd =
            flint::fmpz_fdiv_ui(flint::FmpzConstRef(root_floor), 2) == 1;
    if (root_floor_is_odd != odd_discriminant) {
        flint::fmpz_sub_ui(flint::FmpzRef(reduced_numerator),
                           flint::FmpzConstRef(root_floor), 1);
        flint::fmpz_add(flint::FmpzRef(previous_denominator),
                        flint::FmpzConstRef(previous_denominator),
                        flint::FmpzConstRef(root_floor));
    }
    if (flint::fmpz_sgn(flint::FmpzConstRef(previous_denominator)) <= 0) {
        return false;
    }

    flint::Fmpz convergent_constant_previous;
    flint::Fmpz convergent_constant_current;
    flint::Fmpz convergent_linear_previous;
    flint::Fmpz convergent_linear_current;
    flint::fmpz_set_ui(flint::FmpzRef(convergent_constant_previous), 2);
    flint::fmpz_set(flint::FmpzRef(convergent_constant_current),
                    flint::FmpzConstRef(reduced_numerator));
    flint::fmpz_zero(flint::FmpzRef(convergent_linear_previous));
    flint::fmpz_one(flint::FmpzRef(convergent_linear_current));

    flint::Fmpz constant_product;
    flint::Fmpz linear_product;
    flint::Fmpz sum_product;
    flint::Fmpz denominator_snapshot;
    flint::Fmpz dividend;
    flint::Fmpz quotient;
    flint::Fmpz remainder;
    flint::Fmpz old_reduced_numerator;
    flint::Fmpz next_constant_convergent;
    flint::Fmpz next_linear_convergent;
    if (flint::fmpz_equal(flint::FmpzConstRef(previous_denominator),
                          flint::FmpzConstRef(denominator))) {
        flint::fmpz_mul(
                flint::FmpzRef(constant_product),
                flint::FmpzConstRef(convergent_constant_previous),
                flint::FmpzConstRef(convergent_constant_current));
        flint::fmpz_mul(
                flint::FmpzRef(linear_product),
                flint::FmpzConstRef(convergent_linear_previous),
                flint::FmpzConstRef(convergent_linear_current));
        flint::fmpz_add(
                flint::FmpzRef(dividend),
                flint::FmpzConstRef(convergent_constant_previous),
                flint::FmpzConstRef(convergent_linear_previous));
        flint::fmpz_add(
                flint::FmpzRef(remainder),
                flint::FmpzConstRef(convergent_constant_current),
                flint::FmpzConstRef(convergent_linear_current));
        flint::fmpz_mul(flint::FmpzRef(sum_product),
                         flint::FmpzConstRef(dividend),
                         flint::FmpzConstRef(remainder));
    } else {
        denominator.swap(previous_denominator);
        for (;;) {
            denominator.swap(denominator_snapshot);
            if (flint::fmpz_sgn(
                        flint::FmpzConstRef(denominator_snapshot)) <= 0) {
                return false;
            }

            flint::fmpz_add(flint::FmpzRef(dividend),
                            flint::FmpzConstRef(reduced_numerator),
                            flint::FmpzConstRef(root_floor));
            if (flint::fmpz_sgn(flint::FmpzConstRef(dividend)) < 0) {
                return false;
            }
            ::fmpz_fdiv_qr(quotient.raw(), remainder.raw(), dividend.raw(),
                           denominator_snapshot.raw());
            if (flint::fmpz_sgn(flint::FmpzConstRef(quotient)) < 0 ||
                flint::fmpz_sgn(flint::FmpzConstRef(remainder)) < 0 ||
                flint::fmpz_cmp(
                        flint::FmpzConstRef(remainder),
                        flint::FmpzConstRef(denominator_snapshot)) >= 0) {
                return false;
            }

            old_reduced_numerator.swap(reduced_numerator);
            flint::fmpz_sub(flint::FmpzRef(reduced_numerator),
                            flint::FmpzConstRef(root_floor),
                            flint::FmpzConstRef(remainder));
            if (flint::fmpz_equal(
                        flint::FmpzConstRef(old_reduced_numerator),
                        flint::FmpzConstRef(reduced_numerator))) {
                flint::fmpz_mul(
                        flint::FmpzRef(constant_product),
                        flint::FmpzConstRef(convergent_constant_current),
                        flint::FmpzConstRef(convergent_constant_current));
                flint::fmpz_mul(
                        flint::FmpzRef(linear_product),
                        flint::FmpzConstRef(convergent_linear_current),
                        flint::FmpzConstRef(convergent_linear_current));
                flint::fmpz_add(
                        flint::FmpzRef(dividend),
                        flint::FmpzConstRef(convergent_constant_current),
                        flint::FmpzConstRef(convergent_linear_current));
                flint::fmpz_mul(flint::FmpzRef(sum_product),
                                 flint::FmpzConstRef(dividend),
                                 flint::FmpzConstRef(dividend));
                denominator.swap(denominator_snapshot);
                break;
            }

            flint::fmpz_set(
                    flint::FmpzRef(next_constant_convergent),
                    flint::FmpzConstRef(convergent_constant_previous));
            flint::fmpz_addmul(
                    flint::FmpzRef(next_constant_convergent),
                    flint::FmpzConstRef(quotient),
                    flint::FmpzConstRef(convergent_constant_current));
            convergent_constant_previous.swap(
                    convergent_constant_current);
            convergent_constant_current.swap(next_constant_convergent);

            flint::fmpz_set(
                    flint::FmpzRef(next_linear_convergent),
                    flint::FmpzConstRef(convergent_linear_previous));
            flint::fmpz_addmul(
                    flint::FmpzRef(next_linear_convergent),
                    flint::FmpzConstRef(quotient),
                    flint::FmpzConstRef(convergent_linear_current));
            convergent_linear_previous.swap(convergent_linear_current);
            convergent_linear_current.swap(next_linear_convergent);

            flint::fmpz_sub(flint::FmpzRef(remainder),
                            flint::FmpzConstRef(reduced_numerator),
                            flint::FmpzConstRef(old_reduced_numerator));
            flint::fmpz_set(flint::FmpzRef(denominator),
                            flint::FmpzConstRef(previous_denominator));
            flint::fmpz_submul(flint::FmpzRef(denominator),
                               flint::FmpzConstRef(quotient),
                               flint::FmpzConstRef(remainder));
            previous_denominator.swap(denominator_snapshot);
            if (flint::fmpz_sgn(
                        flint::FmpzConstRef(denominator)) <= 0) {
                return false;
            }
            if (flint::fmpz_equal(
                        flint::FmpzConstRef(denominator),
                        flint::FmpzConstRef(previous_denominator))) {
                flint::fmpz_mul(
                        flint::FmpzRef(constant_product),
                        flint::FmpzConstRef(convergent_constant_previous),
                        flint::FmpzConstRef(convergent_constant_current));
                flint::fmpz_mul(
                        flint::FmpzRef(linear_product),
                        flint::FmpzConstRef(convergent_linear_previous),
                        flint::FmpzConstRef(convergent_linear_current));
                flint::fmpz_add(
                        flint::FmpzRef(dividend),
                        flint::FmpzConstRef(convergent_constant_previous),
                        flint::FmpzConstRef(convergent_linear_previous));
                flint::fmpz_add(
                        flint::FmpzRef(remainder),
                        flint::FmpzConstRef(convergent_constant_current),
                        flint::FmpzConstRef(convergent_linear_current));
                flint::fmpz_mul(flint::FmpzRef(sum_product),
                                 flint::FmpzConstRef(dividend),
                                 flint::FmpzConstRef(remainder));
                break;
            }
        }
    }

    flint::Fmpz constant_numerator;
    flint::Fmpz linear_numerator;
    flint::Fmpz constant;
    flint::Fmpz linear;
    flint::fmpz_set(flint::FmpzRef(constant_numerator),
                    flint::FmpzConstRef(constant_product));
    flint::fmpz_addmul(flint::FmpzRef(constant_numerator),
                       flint::FmpzConstRef(discriminant),
                       flint::FmpzConstRef(linear_product));
    if (!divide_exact_checked(flint::FmpzRef(constant),
                              flint::FmpzConstRef(constant_numerator),
                              flint::FmpzConstRef(denominator))) {
        return false;
    }

    flint::fmpz_sub(flint::FmpzRef(linear_numerator),
                    flint::FmpzConstRef(sum_product),
                    flint::FmpzConstRef(constant_product));
    flint::fmpz_sub(flint::FmpzRef(linear_numerator),
                    flint::FmpzConstRef(linear_numerator),
                    flint::FmpzConstRef(linear_product));
    if (!divide_exact_checked(flint::FmpzRef(linear),
                              flint::FmpzConstRef(linear_numerator),
                              flint::FmpzConstRef(denominator))) {
        return false;
    }
    if (odd_discriminant) {
        flint::fmpz_sub(flint::FmpzRef(constant),
                        flint::FmpzConstRef(constant),
                        flint::FmpzConstRef(linear));
    }

    flint::Fmpz power_basis_constant;
    if (!divide_exact_checked(flint::FmpzRef(power_basis_constant),
                              flint::FmpzConstRef(constant),
                              flint::FmpzConstRef(two))) {
        return false;
    }

    flint::Fmpz published_constant;
    if (odd_discriminant) {
        flint::fmpz_mul_ui(flint::FmpzRef(published_constant),
                           flint::FmpzConstRef(power_basis_constant), 2);
        flint::fmpz_add(flint::FmpzRef(published_constant),
                        flint::FmpzConstRef(published_constant),
                        flint::FmpzConstRef(linear));
    } else {
        flint::fmpz_set(flint::FmpzRef(published_constant),
                        flint::FmpzConstRef(power_basis_constant));
    }

    flint::fmpz_mul(flint::FmpzRef(constant_product),
                    flint::FmpzConstRef(published_constant),
                    flint::FmpzConstRef(published_constant));
    flint::fmpz_mul(flint::FmpzRef(linear_product),
                    flint::FmpzConstRef(linear),
                    flint::FmpzConstRef(linear));
    flint::fmpz_submul(flint::FmpzRef(constant_product),
                       flint::FmpzConstRef(radicand),
                       flint::FmpzConstRef(linear_product));
    const slong expected_norm_numerator = odd_discriminant ? 4 : 1;
    if (!flint::fmpz_equal_si(flint::FmpzConstRef(constant_product),
                              expected_norm_numerator) &&
        !flint::fmpz_equal_si(flint::FmpzConstRef(constant_product),
                              -expected_norm_numerator)) {
        return false;
    }
    return set_quadratic_coefficients(
            out, flint::FmpzConstRef(published_constant),
            flint::FmpzConstRef(linear), odd_discriminant, radicand_map);
}

bool unit_log_matrix(flint::ArbMatRef out,
                     EmbeddingContext& embeddings,
                     ElementSpan units,
                     LogEmbeddingMode mode,
                     slong precision) noexcept {
    if (precision <= 0 ||
        (mode != LogEmbeddingMode::plain &&
         mode != LogEmbeddingMode::product) ||
        !valid_unit_span(embeddings, units)) {
        return false;
    }

    Signature sig;
    if (!signature_from_embeddings(sig, embeddings)) {
        return false;
    }
    const slong places = sig.r1() + sig.r2();
    if (flint::arb_mat_nrows_value(out) !=
                static_cast<slong>(units.size()) ||
        flint::arb_mat_ncols_value(out) != places) {
        return false;
    }

    flint::ArbMat tmp(static_cast<slong>(units.size()), places);
    flint::ArbVec row(places);
    for (std::size_t i = 0; i < units.size(); ++i) {
        if (!logarithmic_embedding(flint::ArbVecRef(row), embeddings,
                                   units[i], mode, precision)) {
            return false;
        }
        for (slong j = 0; j < places; ++j) {
            arb_set(arb_mat_entry(tmp.raw(), static_cast<slong>(i), j),
                    row.data() + j);
        }
    }

    arb_mat_set(out.raw(), tmp.raw());
    return true;
}

bool unit_regulator(flint::ArbRef out,
                    EmbeddingContext& embeddings,
                    ElementSpan units,
                    slong precision) noexcept {
    if (precision <= 0) {
        return false;
    }

    Signature sig;
    if (!signature_from_embeddings(sig, embeddings)) {
        return false;
    }
    const slong places = sig.r1() + sig.r2();
    const slong rank = places - 1;
    if (static_cast<slong>(units.size()) != rank ||
        !valid_unit_span(embeddings, units)) {
        return false;
    }

    if (rank == 0) {
        arb_set_ui(out.raw(), 1);
        return true;
    }

    flint::ArbMat logs(rank, places);
    flint::ArbMat minor(rank, rank);
    flint::Arb determinant;
    if (!unit_log_matrix(flint::ArbMatRef(logs), embeddings, units,
                         LogEmbeddingMode::product, precision)) {
        return false;
    }

    for (slong i = 0; i < rank; ++i) {
        for (slong j = 0; j < rank; ++j) {
            arb_set(arb_mat_entry(minor.raw(), i, j),
                    arb_mat_entry(logs.raw(), i, j));
        }
    }

    arb_mat_det(determinant.raw(), minor.raw(), precision);
    arb_abs(determinant.raw(), determinant.raw());
    if (arb_is_finite(determinant.raw()) == 0 ||
        arb_contains_zero(determinant.raw()) != 0) {
        return false;
    }

    arb_set(out.raw(), determinant.raw());
    return true;
}

bool units_independent(bool& independent,
                       EmbeddingContext& embeddings,
                       ElementSpan units,
                       slong precision) noexcept {
    if (precision <= 0) {
        return false;
    }
    if (units.empty()) {
        independent = true;
        return true;
    }
    if (!valid_unit_span(embeddings, units)) {
        return false;
    }

    Signature sig;
    if (!signature_from_embeddings(sig, embeddings)) {
        return false;
    }
    const slong places = sig.r1() + sig.r2();
    const slong rank = places - 1;
    if (static_cast<slong>(units.size()) > rank) {
        independent = false;
        return true;
    }

    const slong len = static_cast<slong>(units.size());
    flint::ArbMat logs(len, places);
    flint::ArbMat transpose(places, len);
    flint::ArbMat gram(len, len);
    flint::Arb determinant;

    if (!unit_log_matrix(flint::ArbMatRef(logs), embeddings, units,
                         LogEmbeddingMode::product, precision)) {
        return false;
    }
    arb_mat_transpose(transpose.raw(), logs.raw());
    arb_mat_mul(gram.raw(), logs.raw(), transpose.raw(), precision);
    arb_mat_det(determinant.raw(), gram.raw(), precision);

    if (flint::arb_is_positive(determinant)) {
        independent = true;
        return true;
    }
    if (flint::arb_is_zero(determinant)) {
        independent = false;
        return true;
    }
    return false;
}

namespace detail {
namespace {

// Working precision for the signature bounds.  The bounds are lower bounds
// only, so a lower endpoint computed at 64 bits only weakens the bound
// and stays rigorous at any precision; capping it keeps the Satz 3
// special-function evaluations cheap for callers that ask for several hundred
// bits.
constexpr slong kRegulatorBoundPrecision = 64;

bool valid_signature_bound_input(slong r1,
                                 slong r2,
                                 flint::FmpzConstRef w,
                                 slong precision) noexcept {
    return r1 >= 0 && r2 >= 0 && r1 + r2 >= 1 && precision > 0 &&
           fmpz_sgn(w.raw()) > 0;
}

bool finish_bound(flint::ArbRef out, const flint::Arb& value) noexcept {
    if (arb_is_finite(value.raw()) == 0 || arb_is_positive(value.raw()) == 0) {
        return false;
    }
    arb_set(out.raw(), value.raw());
    return true;
}

// Friedman 1989, Table 6 "Lower bounds for the regulator" (p. 621), valid
// for all fields of the given signature.  Entries are in units of 10^-4 and
// are the rounded-down values printed in the table.  The table also lists
// (r1, r2) = (1, 0) and (0, 1) with value 1, the conventional regulator of Q
// and of imaginary quadratic fields; those have unit rank zero and are not
// used.  The (0, 3) entry is 0.27 "with the three exceptions
// D_K = -10051, -10571 and -12167" (note b), whose regulators are 0.2052,
// 0.2132 and 0.2372 (Theorem B, p. 599), so it is capped at 0.2052 here.
struct SignatureRegulatorBound {
    slong r1;
    slong r2;
    ulong ten_thousandths;
};

constexpr SignatureRegulatorBound kFriedmanTable6[] = {
        {0, 2, 3000},  {0, 3, 2052},  {0, 4, 2960},  {0, 5, 2500},
        {0, 6, 3000},  {0, 7, 4800},  {0, 8, 8200},  {0, 9, 4700},
        {1, 1, 2800},  {1, 2, 2600},  {1, 3, 3700},  {1, 4, 2600},
        {1, 5, 3900},  {1, 6, 6200},  {1, 7, 10500}, {1, 8, 6100},
        {2, 0, 4800},  {2, 1, 3600},  {2, 2, 4700},  {2, 3, 3600},
        {2, 4, 5200},  {2, 5, 3000},  {3, 0, 5200},  {3, 1, 6200},
        {3, 2, 8600},  {3, 3, 6500},  {3, 4, 3900},  {4, 0, 8200},
        {4, 1, 12300}, {4, 2, 3100},  {5, 0, 16000}, {5, 1, 4000},
        {6, 0, 32200}, {7, 0, 10800},
};

// Rational gamma values at which Zimmert Satz 3 is evaluated.  Every
// gamma > 0 gives a valid bound; this fixed set is within about 6% of the
// optimum over gamma for every signature of degree at most 20 (GP scan with
// step 0.02 on [0.05, 5]).
struct RationalGamma {
    slong numerator;
    slong denominator;
};

// test/t-unit.cpp keeps a hand-written copy of this list; update both together.
constexpr RationalGamma kZimmertSatz3Gammas[] = {
        {1, 10}, {3, 20}, {1, 5}, {3, 10}, {2, 5}, {1, 2}, {3, 5}, {4, 5},
        {1, 1},  {6, 5},  {7, 5}, {8, 5},  {2, 1}, {5, 2}, {3, 1},
};

void raise_lower_bound(flint::Arf& best,
                       bool& have_best,
                       const flint::Arb& candidate,
                       slong precision) noexcept {
    flint::Arf lower;
    arb_get_lbound_arf(lower.raw(), candidate.raw(), precision);
    if (arf_is_finite(lower.raw()) == 0 || arf_sgn(lower.raw()) <= 0) {
        return;
    }
    if (!have_best || arf_cmp(lower.raw(), best.raw()) > 0) {
        arf_set(best.raw(), lower.raw());
        have_best = true;
    }
}

}  // namespace

bool regulator_lower_bound_friedman_minimum(flint::ArbRef out,
                                            slong precision) noexcept {
    if (precision <= 0) {
        return false;
    }
    // Theorem B: the smallest regulator of all number fields is that of the
    // totally complex sextic field of discriminant -10051, 0.2052 to four
    // places (GP 2.17: 0.20521646...), so R >= 0.2052 for every field.
    flint::Arb value;
    arb_set_ui(value.raw(), 2052);
    arb_div_ui(value.raw(), value.raw(), 10000, precision);
    return finish_bound(out, value);
}

bool regulator_lower_bound_zimmert_corollary(flint::ArbRef out,
                                             slong r1,
                                             slong r2,
                                             flint::FmpzConstRef w,
                                             slong precision) noexcept {
    if (!valid_signature_bound_input(r1, r2, w, precision)) {
        return false;
    }
    flint::Arb exponent;
    flint::Arb term;
    arb_set_si(exponent.raw(), r1);
    arb_mul_ui(exponent.raw(), exponent.raw(), 46, precision);
    arb_set_si(term.raw(), r2);
    arb_mul_ui(term.raw(), term.raw(), 10, precision);
    arb_add(exponent.raw(), exponent.raw(), term.raw(), precision);
    arb_div_ui(exponent.raw(), exponent.raw(), 100, precision);

    flint::Arb value;
    arb_exp(value.raw(), exponent.raw(), precision);
    arb_mul_fmpz(value.raw(), value.raw(), w.raw(), precision);
    arb_div_ui(value.raw(), value.raw(), 50, precision);
    return finish_bound(out, value);
}

bool regulator_lower_bound_friedman_corollary(flint::ArbRef out,
                                              slong r1,
                                              slong r2,
                                              flint::FmpzConstRef w,
                                              slong precision) noexcept {
    if (!valid_signature_bound_input(r1, r2, w, precision)) {
        return false;
    }
    flint::Arb exponent;
    flint::Arb term;
    arb_set_si(exponent.raw(), r1);
    arb_mul_ui(exponent.raw(), exponent.raw(), 241 + 497, precision);
    arb_set_si(term.raw(), r2);
    arb_mul_ui(term.raw(), term.raw(), 2 * 241, precision);
    arb_add(exponent.raw(), exponent.raw(), term.raw(), precision);
    arb_div_ui(exponent.raw(), exponent.raw(), 1000, precision);

    flint::Arb value;
    arb_exp(value.raw(), exponent.raw(), precision);
    arb_mul_fmpz(value.raw(), value.raw(), w.raw(), precision);
    arb_mul_ui(value.raw(), value.raw(), 31, precision);
    arb_div_ui(value.raw(), value.raw(), 10000, precision);
    return finish_bound(out, value);
}

namespace {

// The special-function values of Zimmert 1981, Satz 3 (p. 374) that depend
// on gamma alone: log Gamma(1+g), log Gamma(3/2+g), psi((1+g)/2) and
// psi(1+g/2), at g = gamma_numerator / gamma_denominator.  They cost nearly
// all of the time of one Satz 3 term, and the gamma set and precisions of
// regulator_lower_bound_from_signature are fixed, so the same values are
// asked for on every call.
struct ZimmertSatz3GammaTerms {
    flint::Arb lgamma_one_plus_g;
    flint::Arb lgamma_three_halves_plus_g;
    flint::Arb digamma_half_one_plus_g;
    flint::Arb digamma_one_plus_half_g;
};

// g and one_plus_g are the enclosures of g and 1 + g that
// regulator_lower_bound_zimmert_satz3 computes from gamma_numerator,
// gamma_denominator and precision; the arguments are built from them with
// the same operations that function used inline, so the balls are the ones
// it used to compute.
void zimmert_satz3_gamma_terms(ZimmertSatz3GammaTerms& out,
                               const flint::Arb& g,
                               const flint::Arb& one_plus_g,
                               slong precision) noexcept {
    flint::Arb x;
    arb_lgamma(out.lgamma_one_plus_g.raw(), one_plus_g.raw(), precision);

    arb_set_ui(x.raw(), 3);
    arb_mul_2exp_si(x.raw(), x.raw(), -1);
    arb_add(x.raw(), x.raw(), g.raw(), precision);
    arb_lgamma(out.lgamma_three_halves_plus_g.raw(), x.raw(), precision);

    arb_mul_2exp_si(x.raw(), one_plus_g.raw(), -1);
    arb_digamma(out.digamma_half_one_plus_g.raw(), x.raw(), precision);

    arb_mul_2exp_si(x.raw(), g.raw(), -1);
    arb_add_ui(x.raw(), x.raw(), 1, precision);
    arb_digamma(out.digamma_one_plus_half_g.raw(), x.raw(), precision);
}

// Memo of zimmert_satz3_gamma_terms.  regulator_lower_bound_from_signature
// evaluates Satz 3 at the 15 gammas of kZimmertSatz3Gammas, at the coarse
// precision and then at the working precision for the terms it keeps, each
// time it is called; a repeated class-group computation calls it again with
// the same gammas and precisions.
//
// Exactness: an entry is keyed by the numerator, denominator and precision.
// They determine g and one_plus_g, hence the argument balls (midpoint and
// radius) of the four evaluations, and Arb is deterministic, so a hit gives
// bit for bit the balls that recomputation would give.  The key is the
// fraction as given, not reduced.
//
// Lifetime and thread safety: as for the Satz 2 memo of
// factor_base/factor_base.cpp and the Hensel data memos of
// element/hensel.cpp, the memo is thread_local, so a thread only sees
// entries it computed itself, no locking is needed, and entries are
// released when the thread exits.  It holds kZimmertSatz3CacheCapacity
// entries, enough for the 15 gammas at two precisions, replaced round-robin
// once full.  The pointer a lookup returns is read only by
// regulator_lower_bound_zimmert_satz3, which makes FLINT calls only and does
// not reach the memo again before it is done with the pointer.
struct ZimmertSatz3CacheEntry {
    slong gamma_numerator = 0;
    slong gamma_denominator = 0;
    slong precision = 0;
    ZimmertSatz3GammaTerms terms;
};

constexpr std::size_t kZimmertSatz3CacheCapacity = 32;

struct ZimmertSatz3Cache {
    std::array<ZimmertSatz3CacheEntry, kZimmertSatz3CacheCapacity> entries;
    std::size_t size = 0;
    std::size_t next_replacement = 0;
};

const ZimmertSatz3GammaTerms& cached_zimmert_satz3_gamma_terms(
        slong gamma_numerator,
        slong gamma_denominator,
        slong precision,
        const flint::Arb& g,
        const flint::Arb& one_plus_g) noexcept {
    thread_local ZimmertSatz3Cache cache;
    for (std::size_t i = 0; i < cache.size; ++i) {
        const ZimmertSatz3CacheEntry& entry = cache.entries[i];
        if (entry.gamma_numerator == gamma_numerator &&
            entry.gamma_denominator == gamma_denominator &&
            entry.precision == precision) {
            return entry.terms;
        }
    }
    ZimmertSatz3GammaTerms terms;
    zimmert_satz3_gamma_terms(terms, g, one_plus_g, precision);
    std::size_t slot = cache.size;
    if (cache.size < kZimmertSatz3CacheCapacity) {
        ++cache.size;
    } else {
        slot = cache.next_replacement;
        cache.next_replacement =
                (cache.next_replacement + 1) % kZimmertSatz3CacheCapacity;
    }
    ZimmertSatz3CacheEntry& entry = cache.entries[slot];
    entry.gamma_numerator = gamma_numerator;
    entry.gamma_denominator = gamma_denominator;
    entry.precision = precision;
    entry.terms = std::move(terms);
    return entry.terms;
}

}  // namespace

bool regulator_lower_bound_zimmert_satz3(flint::ArbRef out,
                                         slong r1,
                                         slong r2,
                                         flint::FmpzConstRef w,
                                         slong gamma_numerator,
                                         slong gamma_denominator,
                                         slong precision) noexcept {
    if (!valid_signature_bound_input(r1, r2, w, precision) ||
        gamma_numerator <= 0 || gamma_denominator <= 0) {
        return false;
    }

    // R/w >= (1+g)(1+2g)/2 * Gamma(1+g)^(r1+r2) * Gamma(3/2+g)^r2
    //        * 2^(-r1-r2) * pi^(-r2/2)
    //        * exp{(-1-g)[(r1+r2) psi((1+g)/2) + r2 psi(1+g/2)
    //                     + 2/g + 1/(1+g)]},
    // evaluated as the exponential of its logarithm.
    flint::Arb g;
    flint::Arb one_plus_g;
    flint::Arb a;
    flint::Arb b;
    flint::Arb x;
    flint::Arb log_bound;
    flint::Arb bracket;

    arb_set_si(g.raw(), gamma_numerator);
    arb_div_si(g.raw(), g.raw(), gamma_denominator, precision);
    arb_add_ui(one_plus_g.raw(), g.raw(), 1, precision);
    arb_set_si(a.raw(), r1 + r2);
    arb_set_si(b.raw(), r2);

    // log((1+g)(1+2g)/2)
    arb_mul_2exp_si(x.raw(), g.raw(), 1);
    arb_add_ui(x.raw(), x.raw(), 1, precision);
    arb_mul(x.raw(), x.raw(), one_plus_g.raw(), precision);
    arb_mul_2exp_si(x.raw(), x.raw(), -1);
    arb_log(log_bound.raw(), x.raw(), precision);

    // The log Gamma and digamma values, from the per-thread memo.
    const ZimmertSatz3GammaTerms& terms = cached_zimmert_satz3_gamma_terms(
            gamma_numerator, gamma_denominator, precision, g, one_plus_g);

    // (r1+r2) log Gamma(1+g)
    arb_addmul(log_bound.raw(), a.raw(), terms.lgamma_one_plus_g.raw(),
               precision);

    // r2 log Gamma(3/2+g)
    arb_addmul(log_bound.raw(), b.raw(),
               terms.lgamma_three_halves_plus_g.raw(), precision);

    // -(r1+r2) log 2
    arb_const_log2(x.raw(), precision);
    arb_submul(log_bound.raw(), a.raw(), x.raw(), precision);

    // -(r2/2) log pi
    arb_const_pi(x.raw(), precision);
    arb_log(x.raw(), x.raw(), precision);
    arb_mul_2exp_si(x.raw(), x.raw(), -1);
    arb_submul(log_bound.raw(), b.raw(), x.raw(), precision);

    // (r1+r2) psi((1+g)/2)
    arb_mul(bracket.raw(), a.raw(), terms.digamma_half_one_plus_g.raw(),
            precision);

    // + r2 psi(1+g/2)
    arb_addmul(bracket.raw(), b.raw(), terms.digamma_one_plus_half_g.raw(),
               precision);

    // + 2/g + 1/(1+g)
    arb_set_ui(x.raw(), 2);
    arb_div(x.raw(), x.raw(), g.raw(), precision);
    arb_add(bracket.raw(), bracket.raw(), x.raw(), precision);
    arb_inv(x.raw(), one_plus_g.raw(), precision);
    arb_add(bracket.raw(), bracket.raw(), x.raw(), precision);

    // -(1+g) [ ... ]
    arb_submul(log_bound.raw(), one_plus_g.raw(), bracket.raw(), precision);

    flint::Arb value;
    arb_exp(value.raw(), log_bound.raw(), precision);
    arb_mul_fmpz(value.raw(), value.raw(), w.raw(), precision);
    return finish_bound(out, value);
}

bool regulator_lower_bound_friedman_table6(flint::ArbRef out,
                                           slong r1,
                                           slong r2,
                                           slong precision) noexcept {
    if (precision <= 0) {
        return false;
    }
    for (const SignatureRegulatorBound& entry : kFriedmanTable6) {
        if (entry.r1 == r1 && entry.r2 == r2) {
            flint::Arb value;
            arb_set_ui(value.raw(), entry.ten_thousandths);
            arb_div_ui(value.raw(), value.raw(), 10000, precision);
            return finish_bound(out, value);
        }
    }
    return false;
}

bool regulator_lower_bound_from_signature(flint::ArbRef out,
                                          slong r1,
                                          slong r2,
                                          flint::FmpzConstRef w,
                                          slong precision) noexcept {
    if (!valid_signature_bound_input(r1, r2, w, precision)) {
        return false;
    }
    const slong prec = precision < kRegulatorBoundPrecision
                               ? precision
                               : kRegulatorBoundPrecision;

    flint::Arf best;
    bool have_best = false;
    flint::Arb term;

    if (regulator_lower_bound_friedman_minimum(flint::ArbRef(term), prec)) {
        raise_lower_bound(best, have_best, term, prec);
    }
    if (regulator_lower_bound_zimmert_corollary(flint::ArbRef(term), r1, r2,
                                                w, prec)) {
        raise_lower_bound(best, have_best, term, prec);
    }
    if (regulator_lower_bound_friedman_corollary(flint::ArbRef(term), r1, r2,
                                                 w, prec)) {
        raise_lower_bound(best, have_best, term, prec);
    }
    // Table 6 covers only fields of positive unit rank.  It is taken before
    // Satz 3 so that it can prune Satz 3 terms below; the maximum does not
    // depend on the order.
    if (r1 + r2 >= 2 &&
        regulator_lower_bound_friedman_table6(flint::ArbRef(term), r1, r2,
                                              prec)) {
        raise_lower_bound(best, have_best, term, prec);
    }

    // Zimmert Satz 3 at each gamma of the fixed set, pruned so that the
    // result is exactly that of evaluating every term at `prec`.
    //
    // Soundness of skipping term j.  Arb's contract is that a ball computed
    // at any working precision contains the exact value of the expression,
    // and the Satz 3 term is the same exact real number v_j at every
    // precision.  So a coarse evaluation gives an upper endpoint
    // ub_j >= v_j, and an evaluation at `prec` would give a lower endpoint
    // lb_j <= v_j.  raise_lower_bound replaces `best` only by a strictly
    // larger finite positive lower endpoint, so if ub_j <= best then
    // lb_j <= v_j <= ub_j <= best and evaluating j at `prec` would leave
    // `best` unchanged.  `best` only grows, so the same holds for its final
    // value.
    //
    // The coarse pass only orders the work: the first fine pass evaluates
    // the terms whose coarse upper endpoint reaches the best coarse lower
    // endpoint (one of them attains the maximum in the usual case), and the
    // second fine pass evaluates every remaining term whose coarse upper
    // endpoint exceeds `best`.  A term whose coarse evaluation fails, or
    // whose upper endpoint is not finite, is always evaluated at `prec`.
    constexpr slong kCoarsePrecision = 16;
    constexpr std::size_t kGammaCount =
            sizeof(kZimmertSatz3Gammas) / sizeof(kZimmertSatz3Gammas[0]);
    const auto evaluate_satz3 = [&](std::size_t i, slong working) noexcept {
        return regulator_lower_bound_zimmert_satz3(
                flint::ArbRef(term), r1, r2, w,
                kZimmertSatz3Gammas[i].numerator,
                kZimmertSatz3Gammas[i].denominator, working);
    };
    if (prec <= kCoarsePrecision) {
        for (std::size_t i = 0; i < kGammaCount; ++i) {
            if (evaluate_satz3(i, prec)) {
                raise_lower_bound(best, have_best, term, prec);
            }
        }
    } else {
        flint::Arf upper[kGammaCount];
        bool bounded[kGammaCount] = {};
        bool evaluated[kGammaCount] = {};
        flint::Arf coarse_best;
        bool have_coarse = have_best;
        if (have_best) {
            arf_set(coarse_best.raw(), best.raw());
        }
        // A failed or non-finite coarse evaluation leaves bounded[i] false, so
        // that term is always evaluated below.  This is defensive: the fixed
        // gamma set is not expected to trigger it.
        for (std::size_t i = 0; i < kGammaCount; ++i) {
            if (evaluate_satz3(i, kCoarsePrecision)) {
                arb_get_ubound_arf(upper[i].raw(), term.raw(),
                                   kCoarsePrecision);
                bounded[i] = arf_is_finite(upper[i].raw()) != 0;
                raise_lower_bound(coarse_best, have_coarse, term,
                                  kCoarsePrecision);
            }
        }
        for (std::size_t i = 0; i < kGammaCount; ++i) {
            if (bounded[i] && have_coarse &&
                arf_cmp(upper[i].raw(), coarse_best.raw()) < 0) {
                continue;
            }
            evaluated[i] = true;
            if (evaluate_satz3(i, prec)) {
                raise_lower_bound(best, have_best, term, prec);
            }
        }
        for (std::size_t i = 0; i < kGammaCount; ++i) {
            if (evaluated[i] ||
                (have_best && arf_cmp(upper[i].raw(), best.raw()) <= 0)) {
                continue;
            }
            if (evaluate_satz3(i, prec)) {
                raise_lower_bound(best, have_best, term, prec);
            }
        }
    }

    if (!have_best) {
        return false;
    }
    arb_set_arf(out.raw(), best.raw());
    return true;
}

bool regulator_lower_bound_remak_pohst(flint::ArbRef out,
                                       slong r1,
                                       slong r2,
                                       flint::FmpzConstRef field_discriminant,
                                       slong precision) noexcept {
    if (r1 < 0 || r2 < 0 || precision <= 0) {
        return false;
    }
    const slong n = r1 + 2 * r2;
    const slong r = r1 + r2 - 1;
    // Prime degree certifies that Q is the only proper subfield, the
    // primitivity hypothesis of (6.22).  Rank zero has no regulator bound
    // to give.
    if (n < 2 || r < 1 || n_is_prime(static_cast<ulong>(n)) == 0) {
        return false;
    }

    // c = 4^floor(n/2) for totally real fields of degree at most 11 (the
    // remark after (6.22)), else n^n; the bound needs |d_K| > c.
    flint::Fmpz c;
    if (r2 == 0 && n <= 11) {
        fmpz_one(c.raw());
        fmpz_mul_2exp(c.raw(), c.raw(), static_cast<ulong>(2 * (n / 2)));
    } else {
        fmpz_ui_pow_ui(c.raw(), static_cast<ulong>(n), static_cast<ulong>(n));
    }
    if (fmpz_cmpabs(field_discriminant.raw(), c.raw()) <= 0) {
        return false;
    }

    // (n-1) n (n+1) - 6 r2, positive for every n >= 2 since r2 <= n/2.
    flint::Fmpz denominator;
    fmpz_set_si(denominator.raw(), n - 1);
    fmpz_mul_si(denominator.raw(), denominator.raw(), n);
    fmpz_mul_si(denominator.raw(), denominator.raw(), n + 1);
    fmpz_sub_si(denominator.raw(), denominator.raw(), 6 * r2);
    if (fmpz_sgn(denominator.raw()) <= 0) {
        return false;
    }

    // 3 log^2(|d_K| / c) / ((n-1) n (n+1) - 6 r2)
    flint::Arb value;
    flint::Arb term;
    arb_set_fmpz(value.raw(), field_discriminant.raw());
    arb_abs(value.raw(), value.raw());
    arb_div_fmpz(value.raw(), value.raw(), c.raw(), precision);
    arb_log(value.raw(), value.raw(), precision);
    arb_sqr(value.raw(), value.raw(), precision);
    arb_mul_ui(value.raw(), value.raw(), 3, precision);
    arb_div_fmpz(value.raw(), value.raw(), denominator.raw(), precision);

    // ( ... )^r 2^r2 / n
    arb_pow_ui(value.raw(), value.raw(), static_cast<ulong>(r), precision);
    arb_mul_2exp_si(value.raw(), value.raw(), r2);
    arb_div_si(value.raw(), value.raw(), n, precision);

    // gamma_r^r: Pohst-Zassenhaus (3.35a) for r <= 8; Blichfeldt's upper
    // bound (3.35b) beyond, which only lowers the bound.
    constexpr ulong kHermiteNumerator[] = {1, 4, 2, 4, 8, 64, 64, 256};
    constexpr ulong kHermiteDenominator[] = {1, 3, 1, 1, 1, 3, 1, 1};
    if (r <= 8) {
        arb_set_ui(term.raw(), kHermiteNumerator[r - 1]);
        arb_div_ui(term.raw(), term.raw(), kHermiteDenominator[r - 1],
                   precision);
    } else {
        flint::Arb factor;
        arb_set_si(term.raw(), r + 4);
        arb_mul_2exp_si(term.raw(), term.raw(), -1);
        arb_gamma(term.raw(), term.raw(), precision);
        arb_sqr(term.raw(), term.raw(), precision);
        arb_const_pi(factor.raw(), precision);
        arb_ui_div(factor.raw(), 2, factor.raw(), precision);
        arb_pow_ui(factor.raw(), factor.raw(), static_cast<ulong>(r),
                   precision);
        arb_mul(term.raw(), term.raw(), factor.raw(), precision);
    }
    arb_div(value.raw(), value.raw(), term.raw(), precision);
    arb_sqrt(value.raw(), value.raw(), precision);
    return finish_bound(out, value);
}

namespace {

// Bisection steps of t2_minimum_relaxation_lower_bound past the bracketing
// power of two.  Any number of steps keeps lo <= root <= hi; 48 steps put
// the root's relative width near 2^-48, far below what the bound needs.
constexpr slong kT2MinimumBisectionSteps = 48;
// Largest k tried for the bracket hi = 2^k.  Every root here is below
// K + 1 (R_p(K + 1) > 0 and Q(K) > 0 for K > n), so k = 64 suffices for
// any K below 2^63.
constexpr slong kT2MinimumBracketExponent = 64;

// Isolates the unique root zeta > 1 of `poly`, which the callers know is
// negative on (1, zeta) and positive on (zeta, oo), by exact bisection on
// rationals (REG-t2min-relaxation, Evaluation procedure, "Root isolation by
// exact bisection"): lo = 1, hi = 2^k with poly(hi) > 0, then the exact sign
// of poly at the midpoint.  On success lo <= zeta <= hi.
bool t2_minimum_isolate_root(fmpq_t lo,
                             fmpq_t hi,
                             const fmpq_poly_t poly) noexcept {
    fmpq_t value;
    fmpq_t mid;
    fmpq_init(value);
    fmpq_init(mid);
    bool ok = false;
    fmpq_one(lo);
    fmpq_set_si(hi, 2, 1);
    for (slong k = 1; k <= kT2MinimumBracketExponent; ++k) {
        fmpq_poly_evaluate_fmpq(value, poly, hi);
        const int sign = fmpq_sgn(value);
        if (sign > 0) {
            ok = true;
            break;
        }
        // poly(hi) <= 0 puts hi in (1, zeta], so lo may move to hi.
        fmpq_set(lo, hi);
        if (sign == 0) {
            ok = true;
            break;
        }
        fmpq_mul_2exp(hi, hi, 1);
    }
    for (slong step = 0; ok && fmpq_equal(lo, hi) == 0 &&
                         step < kT2MinimumBisectionSteps;
         ++step) {
        fmpq_add(mid, lo, hi);
        fmpq_div_2exp(mid, mid, 1);
        fmpq_poly_evaluate_fmpq(value, poly, mid);
        const int sign = fmpq_sgn(value);
        if (sign == 0) {
            fmpq_set(lo, mid);
            fmpq_set(hi, mid);
        } else if (sign < 0) {
            fmpq_set(lo, mid);
        } else {
            fmpq_set(hi, mid);
        }
    }
    fmpq_clear(mid);
    fmpq_clear(value);
    return ok;
}

// The lower endpoint of log(x) for an exact rational x >= 1, clamped to
// max(L, 0).
void t2_minimum_log_lower(arf_t out, const fmpq_t x, slong prec) noexcept {
    arb_t ball;
    arb_init(ball);
    arb_set_fmpq(ball, x, prec);
    arb_log(ball, ball, prec);
    arb_get_lbound_arf(out, ball, prec);
    if (arf_sgn(out) < 0 || arf_is_nan(out)) {
        arf_zero(out);
    }
    arb_clear(ball);
}

// out = lower endpoint of (1/2) arcosh^2(u) for an exact dyadic u >= 1.
void t2_minimum_half_arcosh_sq_lower(arf_t out,
                                     const arf_t u,
                                     slong prec) noexcept {
    arb_t ball;
    arb_init(ball);
    arb_set_arf(ball, u);
    arb_acosh(ball, ball, prec);
    arb_sqr(ball, ball, prec);
    arb_mul_2exp_si(ball, ball, -1);
    arb_get_lbound_arf(out, ball, prec);
    arb_clear(ball);
}

// Lowers `best` to `value`.  A candidate value that is not finite cannot be
// dropped from the minimum, so it fails the evaluation.
bool t2_minimum_take_min(arf_t best,
                         bool& have_best,
                         const arf_t value) noexcept {
    if (arf_is_finite(value) == 0) {
        return false;
    }
    if (!have_best || arf_cmp(value, best) < 0) {
        arf_set(best, value);
        have_best = true;
    }
    return true;
}

// out = max(1, lower endpoint of the ball x).
void t2_minimum_clamped_lower(arf_t out, const arb_t x, slong prec) noexcept {
    arb_get_lbound_arf(out, x, prec);
    if (arf_is_nan(out) || arf_cmp_si(out, 1) < 0) {
        arf_one(out);
    }
}

// gamma_r^r <= out, exact: Pohst-Zassenhaus (3.35a) for r <= 8, and for
// r > 8 the upper endpoint of a ball for Blichfeldt's (2/pi)^r
// Gamma(2 + r/2)^2, (3.35b) (REG-t2min-regulator-bound, Evaluation
// procedure, step 4).
bool t2_minimum_hermite_upper(fmpq_t out, slong r, slong prec) noexcept {
    constexpr ulong kNumerator[] = {1, 4, 2, 4, 8, 64, 64, 256};
    constexpr ulong kDenominator[] = {1, 3, 1, 1, 1, 3, 1, 1};
    if (r < 1) {
        return false;
    }
    if (r <= 8) {
        fmpq_set_ui(out, kNumerator[r - 1], kDenominator[r - 1]);
        return true;
    }
    arb_t value;
    arb_t factor;
    arf_t upper;
    arb_init(value);
    arb_init(factor);
    arf_init(upper);
    arb_set_si(value, r + 4);
    arb_mul_2exp_si(value, value, -1);
    arb_gamma(value, value, prec);
    arb_sqr(value, value, prec);
    arb_const_pi(factor, prec);
    arb_ui_div(factor, 2, factor, prec);
    arb_pow_ui(factor, factor, static_cast<ulong>(r), prec);
    arb_mul(value, value, factor, prec);
    arb_get_ubound_arf(upper, value, prec);
    const bool ok = arf_is_finite(upper) != 0 && arf_sgn(upper) > 0;
    if (ok) {
        arf_get_fmpq(out, upper);
    }
    arf_clear(upper);
    arb_clear(factor);
    arb_clear(value);
    return ok;
}

}  // namespace

bool t2_minimum_relaxation_lower_bound(flint::ArbRef out,
                                       slong n,
                                       flint::FmpqConstRef bound,
                                       slong precision) noexcept {
    if (n < 2 || precision <= 0) {
        return false;
    }
    const fmpq* K = bound.raw();
    fmpq_t threshold;
    fmpq_init(threshold);
    fmpq_set_si(threshold, n, 1);
    const bool above_degree = fmpq_cmp(K, threshold) > 0;
    fmpq_clear(threshold);
    if (!above_degree) {
        return false;
    }
    const slong prec = precision < kRegulatorBoundPrecision
                               ? precision
                               : kRegulatorBoundPrecision;

    bool ok = true;
    arf_t best;
    arf_t term;
    arf_t log_lower;
    arb_t ball;
    fmpq_t lo_p;
    fmpq_t hi_p;
    fmpq_t lo_q;
    fmpq_t hi_q;
    fmpq_t scratch;
    fmpq_poly_t poly;
    arf_init(best);
    arf_init(term);
    arf_init(log_lower);
    arb_init(ball);
    fmpq_init(lo_p);
    fmpq_init(hi_p);
    fmpq_init(lo_q);
    fmpq_init(hi_q);
    fmpq_init(scratch);
    fmpq_poly_init(poly);
    bool have_best = false;

    // R_p(z) = p z^n - K z^p + (n - p).
    const auto set_r_poly = [&](slong p) noexcept {
        fmpq_poly_zero(poly);
        fmpq_poly_set_coeff_si(poly, n, p);
        fmpq_neg(scratch, K);
        fmpq_poly_set_coeff_fmpq(poly, p, scratch);
        fmpq_poly_set_coeff_si(poly, 0, n - p);
    };

    // Step P1: a_p = (p q n / 4) L^2 rounded down, L the lower endpoint of
    // log(max(lo_p, lo_q)) clamped at 0.
    for (slong p = 1; ok && p <= n / 2; ++p) {
        const slong q = n - p;
        set_r_poly(p);
        ok = t2_minimum_isolate_root(lo_p, hi_p, poly);
        if (ok && q != p) {
            set_r_poly(q);
            ok = t2_minimum_isolate_root(lo_q, hi_q, poly);
        } else if (ok) {
            fmpq_set(lo_q, lo_p);
        }
        if (!ok) {
            break;
        }
        t2_minimum_log_lower(log_lower,
                             fmpq_cmp(lo_p, lo_q) >= 0 ? lo_p : lo_q, prec);
        arb_set_arf(ball, log_lower);
        arb_sqr(ball, ball, prec);
        arb_mul_si(ball, ball, p * q * n, prec);
        arb_mul_2exp_si(ball, ball, -2);
        arb_get_lbound_arf(term, ball, prec);
        ok = t2_minimum_take_min(best, have_best, term);
    }

    if (ok && n >= 3) {
        // Step P2: b_1 = lower endpoint of (1/2) arcosh^2((K - n + 2) / 2).
        // The argument is an exact rational > 1; it enters as the lower
        // endpoint of its ball clamped at 1, which only lowers b_1.
        fmpq_sub_si(scratch, K, n - 2);
        fmpq_div_2exp(scratch, scratch, 1);
        arb_set_fmpq(ball, scratch, prec);
        t2_minimum_clamped_lower(term, ball, prec);
        t2_minimum_half_arcosh_sq_lower(term, term, prec);
        ok = t2_minimum_take_min(best, have_best, term);

        // Step P3: y_0 is the root > 1 of
        // Q(y) = (n-2)(1 + y + ... + y^(n-1)) - K (y + ... + y^(n-2)).
        fmpq_poly_zero(poly);
        fmpq_set_si(scratch, n - 2, 1);
        fmpq_sub(scratch, scratch, K);
        for (slong i = 1; i <= n - 2; ++i) {
            fmpq_poly_set_coeff_fmpq(poly, i, scratch);
        }
        fmpq_poly_set_coeff_si(poly, 0, n - 2);
        fmpq_poly_set_coeff_si(poly, n - 1, n - 2);
        ok = ok && t2_minimum_isolate_root(lo_p, hi_p, poly);
        if (ok) {
            // U(y) = K - (n-2) y, V(y) = K - (n-2)/y,
            // UV(y) = K^2 + (n-2)^2 - K (n-2) (y + 1/y).
            fmpq_t u_lo;
            fmpq_t v_hi;
            fmpq_t uv_lo;
            fmpq_t uv_hi;
            fmpq_init(u_lo);
            fmpq_init(v_hi);
            fmpq_init(uv_lo);
            fmpq_init(uv_hi);
            fmpq_mul_si(u_lo, lo_p, n - 2);
            fmpq_sub(u_lo, K, u_lo);
            fmpq_inv(v_hi, hi_p);
            fmpq_mul_si(v_hi, v_hi, n - 2);
            fmpq_sub(v_hi, K, v_hi);
            const auto set_uv = [&](fmpq_t result, const fmpq_t y) noexcept {
                fmpq_inv(scratch, y);
                fmpq_add(scratch, scratch, y);
                fmpq_mul(scratch, scratch, K);
                fmpq_mul_si(scratch, scratch, n - 2);
                fmpq_mul(result, K, K);
                fmpq_add_si(result, result, (n - 2) * (n - 2));
                fmpq_sub(result, result, scratch);
            };
            set_uv(uv_lo, lo_p);
            set_uv(uv_hi, hi_p);
            fmpq_set_si(scratch, 4, 1);
            const bool skip = fmpq_sgn(u_lo) <= 0 || fmpq_sgn(v_hi) <= 0 ||
                              fmpq_cmp(uv_lo, scratch) < 0;
            if (!skip) {
                // b_0 = lower endpoint of (n(n-2)/8) max(0, log lo)^2
                //       + (1/2) arcosh^2(max(1, sqrt(max(0, UV(hi))) / 2)).
                arb_t sum;
                arb_init(sum);
                t2_minimum_log_lower(log_lower, lo_p, prec);
                arb_set_arf(sum, log_lower);
                arb_sqr(sum, sum, prec);
                arb_mul_si(sum, sum, n * (n - 2), prec);
                arb_mul_2exp_si(sum, sum, -3);
                arf_one(term);
                if (fmpq_sgn(uv_hi) > 0) {
                    arb_set_fmpq(ball, uv_hi, prec);
                    arb_sqrt(ball, ball, prec);
                    arb_mul_2exp_si(ball, ball, -1);
                    t2_minimum_clamped_lower(term, ball, prec);
                }
                t2_minimum_half_arcosh_sq_lower(term, term, prec);
                arb_add_arf(sum, sum, term, prec);
                arb_get_lbound_arf(term, sum, prec);
                ok = t2_minimum_take_min(best, have_best, term);
                arb_clear(sum);
            }
            fmpq_clear(uv_hi);
            fmpq_clear(uv_lo);
            fmpq_clear(v_hi);
            fmpq_clear(u_lo);
        }
    }

    // A NaN or infinite endpoint from a failed ball evaluation fails closed.
    ok = ok && have_best && arf_is_finite(best) != 0;
    if (ok) {
        arb_set_arf(out.raw(), best);
    }

    fmpq_poly_clear(poly);
    fmpq_clear(scratch);
    fmpq_clear(hi_q);
    fmpq_clear(lo_q);
    fmpq_clear(hi_p);
    fmpq_clear(lo_p);
    arb_clear(ball);
    arf_clear(log_lower);
    arf_clear(term);
    arf_clear(best);
    return ok;
}

bool regulator_lower_bound_t2_minimum(flint::ArbRef out,
                                      slong r1,
                                      slong r2,
                                      flint::FmpqConstRef bound,
                                      slong precision) noexcept {
    if (r1 < 0 || r2 < 0 || precision <= 0) {
        return false;
    }
    const slong n = r1 + 2 * r2;
    const slong r = r1 + r2 - 1;
    // Step 1: unit rank zero has no regulator bound.
    if (r < 1 || n < 2) {
        return false;
    }
    const slong prec = precision < kRegulatorBoundPrecision
                               ? precision
                               : kRegulatorBoundPrecision;

    // Step 3: lambda = l(n, B), checked exactly to be positive.  B > n is
    // checked there.
    flint::Arb lambda;
    if (!t2_minimum_relaxation_lower_bound(flint::ArbRef(lambda), n, bound,
                                           prec) ||
        arf_sgn(arb_midref(lambda.raw())) <= 0) {
        return false;
    }

    // Step 4: an exact G_r >= gamma_r^r.
    flint::Fmpq hermite;
    if (!t2_minimum_hermite_upper(hermite.raw(), r, prec)) {
        return false;
    }

    // Step 5: the ball for (lambda^r 2^t / (n G_r))^(1/2), t = r2, from the
    // exact lambda, 2^t, n and G_r; its lower endpoint is the bound.
    flint::Arb value;
    arb_pow_ui(value.raw(), lambda.raw(), static_cast<ulong>(r), prec);
    arb_mul_2exp_si(value.raw(), value.raw(), r2);
    arb_div_si(value.raw(), value.raw(), n, prec);
    arb_mul_fmpz(value.raw(), value.raw(), fmpq_denref(hermite.raw()), prec);
    arb_div_fmpz(value.raw(), value.raw(), fmpq_numref(hermite.raw()), prec);
    if (arb_is_positive(value.raw()) == 0) {
        return false;
    }
    arb_sqrt(value.raw(), value.raw(), prec);
    flint::Arf lower;
    arb_get_lbound_arf(lower.raw(), value.raw(), prec);
    if (arf_is_finite(lower.raw()) == 0 || arf_sgn(lower.raw()) <= 0) {
        return false;
    }
    arb_set_arf(out.raw(), lower.raw());
    return true;
}

bool field_lower_regulator_bound(flint::ArbRef out,
                                 const NumberField& field,
                                 const flint::Fmpz* field_discriminant,
                                 slong precision) noexcept {
    if (!field.is_defined() || precision <= 0) {
        return false;
    }

    Signature sig;
    if (!sig.compute(field)) {
        return false;
    }

    // Every bound used here is non-decreasing in w, so it is valid for any
    // w <= w_K.  For an order O in K, O^x is a finite-index subgroup of
    // O_K^x, so Reg(O) >= R_K and a lower bound for R_K bounds Reg(O); w is
    // therefore the root-of-unity count of the field, not of the order.  If
    // it cannot be computed, w = 2 (every number field contains -1) keeps
    // the bound valid.
    flint::Fmpz roots_order;
    if (!root_of_unity_order(flint::FmpzRef(roots_order), field)) {
        fmpz_set_ui(roots_order.raw(), 2);
    }

    flint::Arb bound;
    if (!regulator_lower_bound_from_signature(
                flint::ArbRef(bound), sig.r1(), sig.r2(),
                flint::FmpzConstRef(roots_order.raw()), precision)) {
        return false;
    }

    // Pohst-Zassenhaus (6.22) needs d_K; it never lowers the bound, and it
    // is skipped (the signature bound kept) whenever it does not apply.
    if (field_discriminant != nullptr) {
        const slong prec = precision < kRegulatorBoundPrecision
                                   ? precision
                                   : kRegulatorBoundPrecision;
        flint::Arf best;
        arf_set(best.raw(), arb_midref(bound.raw()));
        bool have_best = true;
        flint::Arb term;
        if (regulator_lower_bound_remak_pohst(
                    flint::ArbRef(term), sig.r1(), sig.r2(),
                    flint::FmpzConstRef(field_discriminant->raw()), prec)) {
            raise_lower_bound(best, have_best, term, prec);
        }
        arb_set_arf(bound.raw(), best.raw());
    }
    arb_set(out.raw(), bound.raw());
    return true;
}

}  // namespace detail

}  // namespace silex
