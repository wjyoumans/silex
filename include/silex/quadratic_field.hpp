#pragma once

#include <silex/flint/fmpz.hpp>
#include <silex/number_field.hpp>

namespace silex {

// A typed handle on a quadratic number field: it holds a NumberField, which
// is the parent of everything built from it, and adds the quadratic family
// metadata recorded at the field's construction.  Copying a handle shares
// the field data, as copying a NumberField does; two factory calls with the
// same input give two parents.
class QuadraticField {
public:
    QuadraticField() noexcept = default;  // undefined

    // d squarefree, d != 0, 1.  Defining polynomial x^2 - d, generator
    // sqrt(d): the same field data NumberField::quadratic(d) builds.
    static QuadraticField by_radicand(flint::FmpzConstRef d) noexcept;
    // D a fundamental discriminant other than 1.  Defining polynomial
    // the GP quadpoly(D): x^2 - x + (1 - D)/4 when D = 1 mod 4, else
    // x^2 - D/4, so the equation order is the maximal order.  The same field
    // data NumberField::by_polynomial builds for that polynomial.
    static QuadraticField by_discriminant(flint::FmpzConstRef D) noexcept;
    // A handle on `field` when field.family() is quadratic, else undefined.
    // The handle shares `field`'s data (same parent).
    static QuadraticField from_field(const NumberField& field) noexcept;

    bool is_defined() const noexcept;
    // The handle's field; an undefined NumberField for an undefined handle.
    const NumberField& field() const noexcept;
    // The squarefree d with field() = Q(sqrt(d)); 0 for an undefined handle.
    void radicand(flint::FmpzRef out) const noexcept;
    // The fundamental discriminant D of field(); 0 for an undefined handle.
    void discriminant(flint::FmpzRef out) const noexcept;
    // D < 0; false for an undefined handle.
    bool is_imaginary() const noexcept;
    // The defining polynomial's root in terms of sqrt(d):
    // generator = (u + v sqrt(d)) / w, with u, v, w integers, w > 0, v > 0
    // and gcd(u, v, w) = 1, where sqrt(d) denotes the element
    // (w * generator - u) / v of field().  All three are 0 for an undefined
    // handle.
    void generator_in_radicand(flint::FmpzRef u, flint::FmpzRef v,
                               flint::FmpzRef w) const noexcept;

private:
    NumberField field_;
};

}  // namespace silex
