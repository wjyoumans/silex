#include <silex/cyclotomic_field.hpp>

#include <flint/fmpq_poly.h>
#include <flint/ulong_extras.h>

#include <silex/flint/fmpq.hpp>
#include <silex/flint/fmpq_poly.hpp>

#include "number_field_internal.hpp"

namespace silex {

CyclotomicField CyclotomicField::by_order(ulong n) noexcept {
    NumberField field;
    if (!detail::NumberFieldAccess::define_cyclotomic(field, n)) {
        return {};
    }
    return from_field(field);
}

CyclotomicField CyclotomicField::from_field(const NumberField& field) noexcept {
    CyclotomicField out;
    if (detail::NumberFieldAccess::cyclotomic_index(field) == 0) {
        return out;
    }
    out.field_ = field;
    return out;
}

bool CyclotomicField::is_defined() const noexcept {
    return detail::NumberFieldAccess::cyclotomic_index(field_) != 0;
}

const NumberField& CyclotomicField::field() const noexcept {
    return field_;
}

ulong CyclotomicField::order() const noexcept {
    return detail::NumberFieldAccess::cyclotomic_index(field_);
}

ulong CyclotomicField::conductor() const noexcept {
    const ulong n = order();
    return n % 4 == 2 ? n / 2 : n;
}

slong CyclotomicField::degree() const noexcept {
    return is_defined() ? field_.degree() : 0;
}

ulong CyclotomicField::torsion_order() const noexcept {
    const ulong n = order();
    return n % 2 == 0 ? n : 2 * n;
}

// sigma_k(x) for x = sum a_i zeta^i: since Phi_n divides x^n - 1,
// zeta^(i k) = zeta^(i k mod n), so the image is sum a_i zeta^(i k mod n)
// reduced modulo Phi_n.  This is the substitution x -> x^k modulo Phi_n
// that src/class_group/cyclotomic_galois_images.cpp applies to the
// generator, extended linearly.
bool CyclotomicField::apply_automorphism(Element& out, const Element& x,
                                         ulong k) const noexcept {
    const ulong n = order();
    if (n == 0 || n_gcd(k, n) != 1 || !x.has_parent(field_) ||
        !out.has_parent(field_)) {
        return false;
    }

    flint::FmpqPoly input;
    if (!x.get_fmpq_poly(flint::FmpqPolyRef(input))) {
        return false;
    }

    // exponent runs through i k mod n for i = 0, 1, ...; both summands are
    // below n, so the update never wraps.
    const ulong step = k % n;
    ulong exponent = 0;
    flint::FmpqPoly image;
    flint::Fmpq coefficient;
    flint::Fmpq sum;
    for (slong i = 0; i < fmpq_poly_length(input.raw());
         ++i, exponent = exponent >= n - step ? exponent - (n - step)
                                              : exponent + step) {
        fmpq_poly_get_coeff_fmpq(coefficient.raw(), input.raw(), i);
        if (fmpq_is_zero(coefficient.raw()) != 0) {
            continue;
        }
        fmpq_poly_get_coeff_fmpq(sum.raw(), image.raw(),
                                 static_cast<slong>(exponent));
        fmpq_add(sum.raw(), sum.raw(), coefficient.raw());
        fmpq_poly_set_coeff_fmpq(image.raw(), static_cast<slong>(exponent),
                                 sum.raw());
    }
    return out.set_fmpq_poly(flint::FmpqPolyConstRef(image));
}

}  // namespace silex
