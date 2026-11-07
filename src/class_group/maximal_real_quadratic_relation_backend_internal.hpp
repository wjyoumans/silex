#pragma once

// Indefinite binary quadratic forms with exact multipliers and certified
// distances, for maximal orders of real quadratic fields.  This is the form
// layer of the real quadratic relation backend: exact reduction, the
// reduction operator rho with its multiplier and distance, and composition
// with distance.  Nothing in the class/unit routes calls it yet.
//
// Sources: H. Cohen, A Course in Computational Algebraic Number Theory,
// GTM 138 ([C]): Theorem 5.2.9 (form-ideal correspondence for D > 0),
// Lemma 5.4.5 (composition of ideals, the content d), Section 5.6.1
// (Definition 5.6.2 and Proposition 5.6.3 (3): reduced indefinite forms;
// the operator rho), Proposition 5.8.3 (the rho multiplier), Algorithm
// 5.9.1 (composition with distance; distance only).  M. J. Jacobson Jr. and
// H. C. Williams, Solving the Pell Equation, 2009 ([JW]): Proposition 13.13
// (the distance coordinate log|gamma| of the extended relation lattice).

#include <silex/element.hpp>
#include <silex/factored_element.hpp>
#include <silex/flint/arb.hpp>
#include <silex/flint/fmpz.hpp>
#include <silex/number_field.hpp>
#include <silex/order.hpp>

namespace silex::detail {

// A binary quadratic form a x^2 + b x y + c y^2.
struct IndefiniteQuadraticForm {
    flint::Fmpz a;
    flint::Fmpz b;
    flint::Fmpz c;
};

// The data of a maximal real quadratic order O_K of discriminant D > 0 that
// the form layer needs, built from the order's discriminant and the field's
// defining polynomial, never from the field's radicand, so that it is
// defined for every quadratic defining polynomial.
//
// - sqrt_discriminant is the exact element sqrt D = +-(2 theta + b0) / s of
//   K, where x^2 + b0 x + c0 is the monic defining polynomial with root
//   theta and s > 0 is the rational square root of (b0^2 - 4 c0) / D; its
//   sign makes sigma_1(sqrt D) > 0, with sigma_1 the real embedding at index
//   0 of the field's EmbeddingContext.  This is the convention of [C]
//   Proposition 5.8.3, where sqrt D is the positive real root.
// - omega = (t + sqrt D) / 2 with t = D mod 2 is the integral generator of
//   O_K = Z + omega Z, with trace t and norm (t - D) / 4.
// - The form (a, b, c) of discriminant D corresponds to the O_K-ideal
//   a Z + ((-b + sqrt D) / 2) Z = |a| Z + (omega - (b + t) / 2) Z
//   ([C] Theorem 5.2.9; as a lattice it does not depend on the sign of a,
//   which records only the narrow orientation).
// - precision is the Arb precision of every distance.
struct RealQuadraticFormContext {
    NumberField field;
    flint::Fmpz discriminant;
    // floor(sqrt D); D is not a square.
    flint::Fmpz sqrt_floor;
    Element sqrt_discriminant;
    Element omega;
    flint::Fmpz omega_trace;
    flint::Fmpz omega_norm;
    // sqrt D as a real ball at `precision`.
    flint::Arb sqrt_discriminant_ball;
    slong precision = 0;
};

// Sets `out` for `order`.  Returns false, leaving `out` unusable, unless the
// order is defined, of degree two, known to be maximal, of positive
// nonsquare discriminant, precision is positive, and the sign of
// sigma_1(sqrt D) is decided.
bool real_quadratic_form_context_define(RealQuadraticFormContext& out,
                                        const Order& order,
                                        slong precision) noexcept;

// True when b^2 - 4 a c = D.
bool indefinite_form_has_discriminant(const RealQuadraticFormContext& context,
                                      const IndefiniteQuadraticForm& form)
        noexcept;

// The reduction criterion |sqrt D - 2|a|| < b < sqrt D ([C] Definition 5.6.2
// and Proposition 5.6.3 (3)), decided exactly with s = floor(sqrt D):
// 0 < b <= s, 2|a| - b <= s and 2|a| + b > s.  False for a form of another
// discriminant.
bool indefinite_form_is_reduced(const RealQuadraticFormContext& context,
                                const IndefiniteQuadraticForm& form) noexcept;

// The reduction operator of [C] Section 5.6.1:
// rho(a, b, c) = (c, r, (r^2 - D) / (4c)) with r = r(-b, c) the integer
// r = -b mod 2c with -|c| < r <= |c| when |c| > sqrt D, and
// sqrt D - 2|c| < r < sqrt D when |c| < sqrt D.  Returns false, leaving
// `out` unchanged, for a form of another discriminant.  `out` may alias
// `form`.
bool indefinite_form_rho(IndefiniteQuadraticForm& out,
                         const RealQuadraticFormContext& context,
                         const IndefiniteQuadraticForm& form) noexcept;

// The multiplier psi = (b + sqrt D) / (2a) of the rho step at `form`
// ([C] Proposition 5.8.3): psi (a Z + ((-b + sqrt D) / 2) Z) is the lattice
// of rho(form).  Returns false for a form of another discriminant.
bool indefinite_form_rho_multiplier(Element& out,
                                    const RealQuadraticFormContext& context,
                                    const IndefiniteQuadraticForm& form)
        noexcept;

// The distance log|sigma_1(psi)| of the rho step at `form` as an Arb ball
// at the context precision.  It is evaluated without cancellation:
// log(sqrt D + b) - log(2|a|) for b >= 0, and log(2|c|) - log(sqrt D - b)
// for b < 0, since |b + sqrt D| = 4|a c| / (sqrt D - b) there.  Returns
// false for a form of another discriminant.
bool indefinite_form_rho_distance(flint::Arb& out,
                                  const RealQuadraticFormContext& context,
                                  const IndefiniteQuadraticForm& form)
        noexcept;

// The composite of the ideals of two forms of discriminant D ([C] Lemma
// 5.4.5): with a1 = |first.a|, a2 = |second.a|, s = (b1 + b2) / 2 and
// d = gcd(a1, a2, s) = u a1 + v a2 + w s,
// I(first) I(second) = d I(out), out = (a1 a2 / d^2, b3, c3),
// b3 = (u a1 b2 + v a2 b1 + w (b1 b2 + D) / 2) / d taken modulo 2 a3 in
// (-a3, a3].  This b3 is not the formula the lemma states,
// B = b2 + (2 a2 / d)(v (s - b2) - w c2).  It is derived from the
// generators of the product in the lemma's proof: with
// beta_i = (-b_i + sqrt D) / 2,
// u a1 beta2 + v a2 beta1 - w beta1 beta2 = d (-b3 + sqrt D) / 2,
// so b3 is congruent to the lemma's B modulo 2 a3.  Sets `content` to d.  The output is checked before it is
// set: b3 = b1 mod 2 a1 / d, b3 = b2 mod 2 a2 / d and 4 a3 divides
// b3^2 - D.  Returns false, leaving the outputs unchanged, for a form of
// another discriminant or when a check fails.  `out` may alias an input.
bool indefinite_form_compose(IndefiniteQuadraticForm& out,
                             flint::Fmpz& content,
                             const RealQuadraticFormContext& context,
                             const IndefiniteQuadraticForm& first,
                             const IndefiniteQuadraticForm& second) noexcept;

// A form f with an exact multiplier mu and its distance: by construction
// I(f) = mu J for the ideal J the computation started from (a form's own
// ideal, or a product of such ideals), and distance is a ball containing
// log|sigma_1(mu)|.  mu keeps every factor exactly: one rho multiplier psi
// per step and one rational factor d per composition, with exponent -1
// (the content of [C] Lemma 5.4.5; [C] p. 282: "we must subtract ln(d)").
// This is the distance of [JW] Proposition 13.13, log|gamma|, not the
// distance (1/2) log|psi / psi'| of [C] Definition 5.8.1.
struct DistancedIndefiniteForm {
    IndefiniteQuadraticForm form;
    FactoredElement multiplier;
    flint::Arb distance;
};

// Sets `out` to `form` with multiplier 1 and distance 0.  Returns false for
// a form of another discriminant.
bool distanced_form_set(DistancedIndefiniteForm& out,
                        const RealQuadraticFormContext& context,
                        const IndefiniteQuadraticForm& form) noexcept;

// One rho step: form <- rho(form), multiplier <- multiplier psi,
// distance <- distance + log|sigma_1(psi)|.  Returns false, leaving `value`
// unchanged, on failure.
bool distanced_form_rho(DistancedIndefiniteForm& value,
                        const RealQuadraticFormContext& context) noexcept;

// Applies rho until the form is reduced ([C] Section 5.6.1: iterating rho
// reduces every form); a reduced form is left unchanged.  Returns false,
// leaving `value` unchanged, on failure.
bool distanced_form_reduce(DistancedIndefiniteForm& value,
                           const RealQuadraticFormContext& context) noexcept;

// Composition with distance (the distance part of [C] Algorithm 5.9.1, with
// the exact multiplier carried as well): out.form is the reduction of the
// composite of first.form and second.form, out.multiplier is
// first.multiplier second.multiplier d^(-1) psi_1 ... psi_k and
// out.distance is first.distance + second.distance - log d + the rho
// distances, so I(out.form) = out.multiplier J1 J2 when
// I(first.form) = first.multiplier J1 and I(second.form) =
// second.multiplier J2.  Returns false, leaving `out` unchanged, on
// failure.  `out` may alias an input.
bool distanced_form_compose(DistancedIndefiniteForm& out,
                            const RealQuadraticFormContext& context,
                            const DistancedIndefiniteForm& first,
                            const DistancedIndefiniteForm& second) noexcept;

}  // namespace silex::detail
