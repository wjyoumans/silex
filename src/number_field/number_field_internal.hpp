#pragma once

#include <flint/flint.h>

#include <silex/flint/fmpq_poly.hpp>
#include <silex/flint/fmpz.hpp>
#include <silex/flint/nf.hpp>
#include <silex/number_field.hpp>

namespace silex::detail {

// Shared data of a NumberField.  The family fields are set once at
// construction by exact inspection of the defining polynomial (no
// isomorphism test) and never change afterwards.  They are independent of
// the backend fields: backend_kind and quadratic_radicand keep their meaning
// (quadratic only for the generator shape x^2 - d with d squarefree).
struct NumberFieldData {
    flint::Nf field;
    NumberFieldBackendKind backend_kind = NumberFieldBackendKind::generic;
    flint::Fmpz quadratic_radicand;
    bool has_quadratic_radicand = false;

    NumberFieldFamily family = NumberFieldFamily::generic;

    // Quadratic metadata, set exactly when the defining polynomial is a
    // monic integral quadratic x^2 + b x + c (its discriminant is then a
    // nonsquare, the polynomial being irreducible): the squarefree part d of
    // b^2 - 4c, the fundamental discriminant D of Q(sqrt(d)) (Cohen, GTM 138,
    // Prop. 5.1.1), and the root theta of the polynomial as
    // theta = (u + v sqrt(d)) / w with gcd(u, v, w) = 1, v > 0 and w > 0.
    bool has_quadratic_metadata = false;
    flint::Fmpz family_radicand;
    flint::Fmpz family_discriminant;
    flint::Fmpz generator_u;
    flint::Fmpz generator_v;
    flint::Fmpz generator_w;

    // n when the defining polynomial is exactly Phi_n (coefficient for
    // coefficient, as FLINT fmpz_poly_is_cyclotomic reports it), else 0.
    // Recorded whatever `family` reports: n = 1, 2 are degree one (family
    // generic) and n = 3, 4, 6 are degree two (family quadratic).
    ulong cyclotomic_index = 0;
};

// Noninstalled access to NumberField internals.
class NumberFieldAccess {
public:
    // The field's shared data, or null when `field` is undefined.  The data
    // never changes after construction.
    static const NumberFieldData* data(const NumberField& field) noexcept;

    // n when the defining polynomial of `field` is exactly Phi_n, else 0
    // (also 0 for an undefined field).
    static ulong cyclotomic_index(const NumberField& field) noexcept;

    // Defines `out` as Q(zeta_n) with defining polynomial Phi_n and records
    // the same metadata NumberField::by_polynomial records for Phi_n.  Phi_n
    // is irreducible over Q (Washington, GTM 83, Ch. 2), so the
    // factorization check of by_polynomial is not repeated.  Returns false,
    // leaving `out` unchanged, when n == 0.
    static bool define_cyclotomic(NumberField& out, ulong n) noexcept;

    // Defines `out` by the monic integral quadratic `polynomial`, as
    // NumberField::by_polynomial does, when the caller has already computed
    // and validated `radicand`, the squarefree part d of the polynomial's
    // discriminant: the recorded metadata is the same, but d is not
    // factored again.  Returns false, leaving `out` unchanged, when
    // `polynomial` is reducible.
    static bool define_quadratic_with_radicand(
            NumberField& out, flint::FmpqPolyConstRef polynomial,
            flint::FmpzConstRef radicand) noexcept;
};

}  // namespace silex::detail
