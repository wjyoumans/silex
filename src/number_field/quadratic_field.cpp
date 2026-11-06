#include <silex/quadratic_field.hpp>

#include <flint/fmpq_poly.h>
#include <flint/fmpz_factor.h>

#include <silex/flint/fmpq_poly.hpp>
#include <silex/flint/fmpz_factor.hpp>

#include "number_field_internal.hpp"

namespace silex {

namespace {

bool is_squarefree(const fmpz_t value) noexcept {
    flint::FmpzFactor factorization;
    fmpz_factor(factorization.raw(), value);
    for (slong i = 0; i < factorization.raw()->num; ++i) {
        if (factorization.raw()->exp[i] > 1) {
            return false;
        }
    }
    return true;
}

// D is a fundamental discriminant other than 1: D = 1 mod 4 squarefree, or
// D = 4m with m = 2, 3 mod 4 squarefree (Cohen, GTM 138, Section 5.1).  On
// success sets `radicand` to the squarefree d with Q(sqrt(d)) of
// discriminant D: d = D in the first case, d = m in the second (Cohen,
// GTM 138, Prop. 5.1.1).
bool fundamental_discriminant_radicand(flint::FmpzRef radicand,
                                       flint::FmpzConstRef D) noexcept {
    if (fmpz_is_zero(D.raw()) != 0 || fmpz_is_one(D.raw()) != 0) {
        return false;
    }
    const ulong residue = fmpz_fdiv_ui(D.raw(), 4);
    if (residue == 1) {
        fmpz_set(radicand.raw(), D.raw());
        return is_squarefree(D.raw());
    }
    if (residue != 0) {
        return false;
    }
    fmpz_fdiv_q_2exp(radicand.raw(), D.raw(), 2);
    const ulong m_residue = fmpz_fdiv_ui(radicand.raw(), 4);
    return (m_residue == 2 || m_residue == 3) && is_squarefree(radicand.raw());
}

const detail::NumberFieldData* quadratic_data(
        const NumberField& field) noexcept {
    const detail::NumberFieldData* data =
            detail::NumberFieldAccess::data(field);
    if (data == nullptr || !data->has_quadratic_metadata) {
        return nullptr;
    }
    return data;
}

}  // namespace

QuadraticField QuadraticField::by_radicand(flint::FmpzConstRef d) noexcept {
    return from_field(NumberField::quadratic(d));
}

QuadraticField QuadraticField::by_discriminant(
        flint::FmpzConstRef D) noexcept {
    flint::Fmpz radicand;
    if (!fundamental_discriminant_radicand(flint::FmpzRef(radicand), D)) {
        return {};
    }

    // GP quadpoly(D): x^2 - x + (1 - D)/4 when D = 1 mod 4, else x^2 - D/4.
    flint::Fmpz constant;
    flint::FmpqPoly polynomial;
    fmpq_poly_set_coeff_si(polynomial.raw(), 2, 1);
    if (fmpz_fdiv_ui(D.raw(), 4) == 1) {
        fmpz_sub_ui(constant.raw(), D.raw(), 1);
        fmpz_neg(constant.raw(), constant.raw());
        fmpz_divexact_ui(constant.raw(), constant.raw(), 4);
        fmpq_poly_set_coeff_si(polynomial.raw(), 1, -1);
    } else {
        fmpz_divexact_ui(constant.raw(), D.raw(), 4);
        fmpz_neg(constant.raw(), constant.raw());
    }
    fmpq_poly_set_coeff_fmpz(polynomial.raw(), 0, constant.raw());
    // The discriminant of quadpoly(D) is D, whose squarefree part is d:
    // reuse it instead of factoring D again.
    NumberField field;
    if (!detail::NumberFieldAccess::define_quadratic_with_radicand(
                field, flint::FmpqPolyConstRef(polynomial),
                flint::FmpzConstRef(radicand))) {
        return {};
    }
    return from_field(field);
}

QuadraticField QuadraticField::from_field(const NumberField& field) noexcept {
    QuadraticField out;
    if (field.family() != NumberFieldFamily::quadratic ||
        quadratic_data(field) == nullptr) {
        return out;
    }
    out.field_ = field;
    return out;
}

bool QuadraticField::is_defined() const noexcept {
    return quadratic_data(field_) != nullptr;
}

const NumberField& QuadraticField::field() const noexcept {
    return field_;
}

void QuadraticField::radicand(flint::FmpzRef out) const noexcept {
    const detail::NumberFieldData* data = quadratic_data(field_);
    if (data == nullptr) {
        fmpz_zero(out.raw());
        return;
    }
    fmpz_set(out.raw(), data->family_radicand.raw());
}

void QuadraticField::discriminant(flint::FmpzRef out) const noexcept {
    const detail::NumberFieldData* data = quadratic_data(field_);
    if (data == nullptr) {
        fmpz_zero(out.raw());
        return;
    }
    fmpz_set(out.raw(), data->family_discriminant.raw());
}

bool QuadraticField::is_imaginary() const noexcept {
    const detail::NumberFieldData* data = quadratic_data(field_);
    return data != nullptr && fmpz_sgn(data->family_discriminant.raw()) < 0;
}

void QuadraticField::generator_in_radicand(flint::FmpzRef u,
                                           flint::FmpzRef v,
                                           flint::FmpzRef w) const noexcept {
    const detail::NumberFieldData* data = quadratic_data(field_);
    if (data == nullptr) {
        fmpz_zero(u.raw());
        fmpz_zero(v.raw());
        fmpz_zero(w.raw());
        return;
    }
    fmpz_set(u.raw(), data->generator_u.raw());
    fmpz_set(v.raw(), data->generator_v.raw());
    fmpz_set(w.raw(), data->generator_w.raw());
}

}  // namespace silex
