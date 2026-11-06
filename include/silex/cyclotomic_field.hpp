#pragma once

#include <flint/flint.h>

#include <silex/element.hpp>
#include <silex/number_field.hpp>

namespace silex {

// A typed handle on the cyclotomic field Q(zeta_n) defined by exactly the
// cyclotomic polynomial Phi_n: it holds a NumberField, which is the parent of
// everything built from it, and adds the cyclotomic metadata recorded at the
// field's construction.  Copying a handle shares the field data, as copying a
// NumberField does; two factory calls with the same n give two parents.
class CyclotomicField {
public:
    CyclotomicField() noexcept = default;  // undefined

    // n >= 1, kept as given.  Defining polynomial Phi_n, generator zeta_n:
    // the same field data NumberField::by_polynomial builds for Phi_n.
    // n = 1, 2 give handles on Q (Phi_1 = x - 1, Phi_2 = x + 1) with
    // family() generic; n = 3, 4, 6 give degree two with family() quadratic.
    // n = 0 returns an undefined handle.
    static CyclotomicField by_order(ulong n) noexcept;
    // A handle on `field` when its defining polynomial is exactly Phi_n (the
    // field data records n, whatever family() reports), else undefined.  The
    // handle shares `field`'s data (same parent); order() is the recorded n.
    static CyclotomicField from_field(const NumberField& field) noexcept;

    bool is_defined() const noexcept;
    // The handle's field; an undefined NumberField for an undefined handle.
    const NumberField& field() const noexcept;
    // Each accessor below returns 0 for an undefined handle.
    ulong order() const noexcept;          // n, the order of the generator
    ulong conductor() const noexcept;      // n/2 if n = 2 mod 4, else n
    slong degree() const noexcept;         // phi(n)
    ulong torsion_order() const noexcept;  // w = lcm(2, n)
    // sigma_k: zeta_n -> zeta_n^k for gcd(k, n) = 1.  `x` and `out` must
    // both be elements of field(); out may alias x.  Returns false, leaving
    // `out` unchanged, when gcd(k, n) != 1, the handle is undefined, or an
    // element has another parent.
    bool apply_automorphism(Element& out, const Element& x,
                            ulong k) const noexcept;

private:
    NumberField field_;
};

}  // namespace silex
