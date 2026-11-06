#include <silex/number_field.hpp>

#include <flint/fmpz_factor.h>
#include <flint/fmpz_poly_factor.h>

#include <silex/flint/fmpz_factor.hpp>
#include <silex/flint/fmpz_poly.hpp>
#include <silex/flint/fmpz_poly_factor.hpp>

#include "number_field_internal.hpp"

#include <utility>

namespace silex {

namespace {

bool degree_is_positive(flint::FmpqPolyConstRef polynomial) noexcept {
    return fmpq_poly_degree(polynomial.raw()) >= 1;
}

// Irreducibility over Q of a polynomial of positive degree.  By Gauss's
// lemma this is irreducibility over Z of its primitive part.  Per the FLINT
// 3.6 src/fmpz_poly_factor/factor.c contract, fmpz_poly_factor returns the
// content (with sign) separately and the remaining factors as primitive
// irreducible polynomials of positive degree with multiplicities, so the
// input is irreducible exactly when that list is a single factor of
// multiplicity one.  Degree-one polynomials are
// irreducible and need no factorization.
bool is_irreducible_over_q(flint::FmpqPolyConstRef polynomial) noexcept {
    if (fmpq_poly_degree(polynomial.raw()) == 1) {
        return true;
    }

    flint::FmpzPoly numerator;
    fmpq_poly_get_numerator(numerator.raw(), polynomial.raw());

    flint::FmpzPolyFactor factorization;
    fmpz_poly_factor(factorization.raw(), numerator.raw());
    return factorization.raw()->num == 1 && factorization.raw()->exp[0] == 1;
}

bool is_squarefree_nonzero(flint::FmpzConstRef value) noexcept {
    if (fmpz_is_zero(value.raw()) != 0) {
        return false;
    }

    flint::FmpzFactor factorization;
    fmpz_factor(factorization.raw(), value.raw());
    for (slong i = 0; i < factorization.raw()->num; ++i) {
        if (factorization.raw()->exp[i] > 1) {
            return false;
        }
    }
    return true;
}

bool is_valid_quadratic_radicand(flint::FmpzConstRef radicand) noexcept {
    return fmpz_is_square(radicand.raw()) == 0 &&
           is_squarefree_nonzero(radicand);
}

// The shape x^2 - r with r an integer: sets out = r.  Any r is accepted.
bool quadratic_radicand_shape(
        flint::FmpzRef out, flint::FmpqPolyConstRef polynomial) noexcept {
    if (flint::fmpq_poly_degree(polynomial) != 2) {
        return false;
    }

    flint::Fmpq coefficient;
    flint::fmpq_poly_get_coeff_fmpq(flint::FmpqRef(coefficient), polynomial, 2);
    if (!flint::fmpq_equal_si(coefficient, 1)) {
        return false;
    }

    flint::fmpq_poly_get_coeff_fmpq(flint::FmpqRef(coefficient), polynomial, 1);
    if (!flint::fmpq_equal_si(coefficient, 0)) {
        return false;
    }

    flint::fmpq_poly_get_coeff_fmpq(flint::FmpqRef(coefficient), polynomial, 0);
    if (!flint::fmpz_is_one(flint::fmpq_den_ref(coefficient))) {
        return false;
    }

    flint::fmpz_neg(out, flint::fmpq_num_ref(coefficient));
    return true;
}

bool canonical_quadratic_radicand(
        flint::FmpzRef out, flint::FmpqPolyConstRef polynomial) noexcept {
    return quadratic_radicand_shape(out, polynomial) &&
           is_valid_quadratic_radicand(flint::FmpzConstRef(out.raw()));
}

std::shared_ptr<detail::NumberFieldData> make_field_data(
        flint::FmpqPolyConstRef polynomial) noexcept {
    auto next = std::make_shared<detail::NumberFieldData>();
    if (!next->field.define(polynomial.raw())) {
        return {};
    }
    return next;
}

// Empty FLINT field context viewed by flint_field_ref() on an undefined
// NumberField, so the returned reference's raw() is nullptr, matching
// raw_flint_field().  It is never defined or mutated.
flint::Nf& undefined_flint_field() noexcept {
    static flint::Nf empty;
    return empty;
}

void set_quadratic_backend(
        detail::NumberFieldData& data, flint::FmpzConstRef radicand) noexcept {
    data.backend_kind = NumberFieldBackendKind::quadratic;
    data.has_quadratic_radicand = true;
    flint::fmpz_set(flint::FmpzRef(data.quadratic_radicand), radicand);
}

// Quadratic family metadata of the monic integral quadratic
// x^2 + b x + c = `polynomial`, which the caller has checked is irreducible,
// so its discriminant b^2 - 4c is a nonsquare.  With b^2 - 4c = f^2 d, d
// squarefree and f > 0, the root theta = (-b + sqrt(b^2 - 4c)) / 2 is
// (-b + f sqrt(d)) / 2, stored in lowest terms, and the field is Q(sqrt(d))
// with fundamental discriminant D = d when d = 1 mod 4 and D = 4d otherwise
// (Cohen, GTM 138, Prop. 5.1.1).  This extends canonical_quadratic_radicand
// above, which reads d only from the shape x^2 - d.
//
// When the caller already knows d (`known_radicand` non-null: the
// squarefree part of b^2 - 4c, which it has validated), f is the exact
// square root of (b^2 - 4c) / d and nothing is factored again; the result
// is the one the factorization below gives.
void record_quadratic_metadata(detail::NumberFieldData& data,
                               const fmpz_poly_struct* polynomial,
                               const fmpz* known_radicand) noexcept {
    const fmpz* c = polynomial->coeffs;
    const fmpz* b = polynomial->coeffs + 1;

    flint::Fmpz delta;
    fmpz_mul(delta.raw(), b, b);
    fmpz_submul_ui(delta.raw(), c, 4);

    flint::Fmpz radicand;
    flint::Fmpz square_root;
    if (known_radicand != nullptr) {
        fmpz_set(radicand.raw(), known_radicand);
        fmpz_divexact(square_root.raw(), delta.raw(), known_radicand);
        fmpz_sqrt(square_root.raw(), square_root.raw());
    } else {
        flint::FmpzFactor factorization;
        fmpz_factor(factorization.raw(), delta.raw());

        flint::Fmpz power;
        fmpz_set_si(radicand.raw(), factorization.raw()->sign);
        fmpz_one(square_root.raw());
        for (slong i = 0; i < factorization.raw()->num; ++i) {
            const fmpz* prime = factorization.raw()->p + i;
            const ulong exponent = factorization.raw()->exp[i];
            if (exponent % 2 == 1) {
                fmpz_mul(radicand.raw(), radicand.raw(), prime);
            }
            fmpz_pow_ui(power.raw(), prime, exponent / 2);
            fmpz_mul(square_root.raw(), square_root.raw(), power.raw());
        }
    }

    fmpz_set(data.family_radicand.raw(), radicand.raw());
    if (fmpz_fdiv_ui(radicand.raw(), 4) == 1) {
        fmpz_set(data.family_discriminant.raw(), radicand.raw());
    } else {
        fmpz_mul_ui(data.family_discriminant.raw(), radicand.raw(), 4);
    }

    flint::Fmpz divisor;
    fmpz_neg(data.generator_u.raw(), b);
    fmpz_set(data.generator_v.raw(), square_root.raw());
    fmpz_set_ui(data.generator_w.raw(), 2);
    fmpz_gcd3(divisor.raw(), data.generator_u.raw(), data.generator_v.raw(),
              data.generator_w.raw());
    fmpz_divexact(data.generator_u.raw(), data.generator_u.raw(),
                  divisor.raw());
    fmpz_divexact(data.generator_v.raw(), data.generator_v.raw(),
                  divisor.raw());
    fmpz_divexact(data.generator_w.raw(), data.generator_w.raw(),
                  divisor.raw());
    data.has_quadratic_metadata = true;
}

// Records the family metadata of a field whose irreducible defining
// polynomial is `polynomial`, by exact inspection and with no isomorphism
// test.  Only a monic integral polynomial can be recognized: Phi_n by FLINT
// fmpz_poly_is_cyclotomic, which returns n exactly when the polynomial
// equals Phi_n coefficient for coefficient (as
// src/unit/roots_of_unity.cpp uses it), and any quadratic by
// record_quadratic_metadata, which reuses `known_radicand` when non-null.
void record_family_metadata(detail::NumberFieldData& data,
                            flint::FmpqPolyConstRef polynomial,
                            const fmpz* known_radicand) noexcept {
    const fmpq_poly_struct* raw = polynomial.raw();
    const slong degree = fmpq_poly_degree(raw);
    if (degree < 1 || fmpz_is_one(fmpq_poly_denref(raw)) == 0 ||
        fmpz_is_one(fmpq_poly_numref(raw) + degree) == 0) {
        return;
    }

    flint::FmpzPoly numerator;
    fmpq_poly_get_numerator(numerator.raw(), raw);
    data.cyclotomic_index = fmpz_poly_is_cyclotomic(numerator.raw());
    if (degree == 2) {
        record_quadratic_metadata(data, numerator.raw(), known_radicand);
        data.family = NumberFieldFamily::quadratic;
    } else if (data.cyclotomic_index != 0 && degree > 2) {
        data.family = NumberFieldFamily::cyclotomic;
    }
}

// Backend and family metadata of a field defined by `polynomial`, the same
// for every construction route that reaches that polynomial.  A non-null
// `known_radicand` is the squarefree part d of the discriminant of the
// monic integral quadratic `polynomial`, already validated by the caller;
// then x^2 - r has the quadratic backend exactly when r = d (the squarefree
// part of 4r is r exactly when r is squarefree), and d is not factored again.
void record_field_metadata(detail::NumberFieldData& data,
                           flint::FmpqPolyConstRef polynomial,
                           const fmpz* known_radicand = nullptr) noexcept {
    flint::Fmpz radicand;
    if (known_radicand != nullptr) {
        if (quadratic_radicand_shape(flint::FmpzRef(radicand), polynomial) &&
            fmpz_equal(radicand.raw(), known_radicand) != 0) {
            set_quadratic_backend(data, flint::FmpzConstRef(radicand));
        }
    } else if (canonical_quadratic_radicand(flint::FmpzRef(radicand),
                                            polynomial)) {
        set_quadratic_backend(data, flint::FmpzConstRef(radicand));
        // x^2 - d with d squarefree: d is the squarefree part of 4d.
        known_radicand = radicand.raw();
    }
    record_family_metadata(data, polynomial, known_radicand);
}

}  // namespace

NumberField::~NumberField() noexcept = default;

NumberField::NumberField(const NumberField& other) noexcept = default;

NumberField& NumberField::operator=(const NumberField& other) noexcept = default;

NumberField::NumberField(NumberField&& other) noexcept {
    swap(other);
}

NumberField& NumberField::operator=(NumberField&& other) noexcept {
    if (this != &other) {
        clear();
        swap(other);
    }
    return *this;
}

void NumberField::swap(NumberField& other) noexcept {
    data_.swap(other.data_);
}

void NumberField::clear() noexcept {
    data_.reset();
}

bool NumberField::set(const NumberField& other) noexcept {
    data_ = other.data_;
    return true;
}

NumberField NumberField::by_polynomial(
        flint::FmpqPolyConstRef polynomial) noexcept {
    NumberField field;
    if (!field.define_by_polynomial(polynomial)) {
        return {};
    }
    return field;
}

NumberField NumberField::by_polynomial(
        flint::FmpzPolyConstRef polynomial) noexcept {
    NumberField field;
    if (!field.define_by_polynomial(polynomial)) {
        return {};
    }
    return field;
}

NumberField NumberField::quadratic(flint::FmpzConstRef radicand) noexcept {
    NumberField field;
    if (!field.define_quadratic(radicand)) {
        return {};
    }
    return field;
}

bool NumberField::define_by_polynomial(flint::FmpqPolyConstRef polynomial) noexcept {
    if (!degree_is_positive(polynomial) || !is_irreducible_over_q(polynomial)) {
        return false;
    }

    auto next = make_field_data(polynomial);
    if (next == nullptr) {
        return false;
    }
    record_field_metadata(*next, polynomial);

    data_ = std::move(next);
    return true;
}

bool NumberField::define_by_polynomial(flint::FmpzPolyConstRef polynomial) noexcept {
    flint::FmpqPoly rational_polynomial;
    fmpq_poly_set_fmpz_poly(rational_polynomial.raw(), polynomial.raw());
    return define_by_polynomial(flint::FmpqPolyConstRef(rational_polynomial));
}

bool NumberField::define_quadratic(flint::FmpzConstRef radicand) noexcept {
    if (!is_valid_quadratic_radicand(radicand)) {
        return false;
    }

    flint::FmpqPoly polynomial;
    fmpq_poly_set_coeff_si(polynomial.raw(), 2, 1);
    fmpq_poly_set_coeff_fmpz(polynomial.raw(), 0, radicand.raw());
    fmpq_poly_neg(polynomial.raw(), polynomial.raw());
    fmpq_poly_set_coeff_si(polynomial.raw(), 2, 1);

    auto next = make_field_data(flint::FmpqPolyConstRef(polynomial));
    if (next == nullptr) {
        return false;
    }
    set_quadratic_backend(*next, radicand);
    // d squarefree, so d is the squarefree part of 4d.
    record_family_metadata(*next, flint::FmpqPolyConstRef(polynomial),
                           radicand.raw());

    data_ = std::move(next);
    return true;
}

bool NumberField::is_defined() const noexcept {
    return data_ != nullptr && data_->field.is_defined();
}

bool NumberField::has_same_data(const NumberField& other) const noexcept {
    return is_defined() && other.is_defined() && data_ == other.data_;
}

slong NumberField::degree() const noexcept {
    if (!is_defined()) {
        return 0;
    }
    return fmpq_poly_degree(data_->field.raw()->pol);
}

NumberFieldBackendKind NumberField::backend_kind() const noexcept {
    if (!is_defined()) {
        return NumberFieldBackendKind::generic;
    }
    return data_->backend_kind;
}

NumberFieldFamily NumberField::family() const noexcept {
    if (!is_defined()) {
        return NumberFieldFamily::generic;
    }
    return data_->family;
}

bool NumberField::quadratic_radicand(flint::FmpzRef out) const noexcept {
    if (!is_defined() || !data_->has_quadratic_radicand) {
        return false;
    }
    fmpz_set(out.raw(), data_->quadratic_radicand.raw());
    return true;
}

flint::NfRef NumberField::flint_field_ref() noexcept {
    return flint::NfRef(is_defined() ? data_->field : undefined_flint_field());
}

flint::NfConstRef NumberField::flint_field_ref() const noexcept {
    return flint::NfConstRef(is_defined() ? data_->field
                                          : undefined_flint_field());
}

nf_struct* NumberField::raw_flint_field() noexcept {
    return is_defined() ? data_->field.raw() : nullptr;
}

const nf_struct* NumberField::raw_flint_field() const noexcept {
    return is_defined() ? data_->field.raw() : nullptr;
}

namespace detail {

const NumberFieldData* NumberFieldAccess::data(
        const NumberField& field) noexcept {
    return field.is_defined() ? field.data_.get() : nullptr;
}

ulong NumberFieldAccess::cyclotomic_index(const NumberField& field) noexcept {
    return field.is_defined() ? field.data_->cyclotomic_index : 0;
}

bool NumberFieldAccess::define_cyclotomic(NumberField& out, ulong n) noexcept {
    if (n == 0) {
        return false;
    }

    flint::FmpzPoly cyclotomic;
    fmpz_poly_cyclotomic(cyclotomic.raw(), n);
    flint::FmpqPoly polynomial;
    fmpq_poly_set_fmpz_poly(polynomial.raw(), cyclotomic.raw());

    auto next = make_field_data(flint::FmpqPolyConstRef(polynomial));
    if (next == nullptr) {
        return false;
    }
    record_field_metadata(*next, flint::FmpqPolyConstRef(polynomial));

    out.data_ = std::move(next);
    return true;
}

bool NumberFieldAccess::define_quadratic_with_radicand(
        NumberField& out, flint::FmpqPolyConstRef polynomial,
        flint::FmpzConstRef radicand) noexcept {
    if (!degree_is_positive(polynomial) || !is_irreducible_over_q(polynomial)) {
        return false;
    }

    auto next = make_field_data(polynomial);
    if (next == nullptr) {
        return false;
    }
    record_field_metadata(*next, polynomial, radicand.raw());

    out.data_ = std::move(next);
    return true;
}

}  // namespace detail

}  // namespace silex
