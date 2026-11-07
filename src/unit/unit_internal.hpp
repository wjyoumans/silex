#pragma once

#include <silex/flint/arb.hpp>
#include <silex/flint/fmpq.hpp>
#include <silex/flint/fmpz.hpp>

#include <flint/fmpz_poly.h>

#include <vector>

namespace silex {
class Element;
class EmbeddingContext;
class NumberField;
}  // namespace silex

namespace silex::detail {

// Search step of roots_of_unity (see src/unit/roots_of_unity.cpp), exposed
// for tests.  `bound` must be a multiple of the number w of roots of unity in
// `field`; the function enforces this by failing unless `bound` is a multiple
// of the reduced good-prime bound, itself a proven multiple of w.  Succeeds
// only when it finds a root of unity of exact order `bound`, which then
// proves w = bound; writes order = bound and that generator.  Fails closed,
// leaving the outputs unchanged, when it cannot attain the bound, including
// when the bound is a strict multiple of w, and when the precondition fails.
bool roots_of_unity_for_bound(flint::FmpzRef order,
                              Element& generator,
                              const NumberField& field,
                              ulong bound) noexcept;

// The gcd of the degrees of the irreducible factors of `polynomial` modulo
// the prime `p`, read from FLINT's distinct-degree factorization as in the
// good-prime step of roots_of_unity; 0 when the reduction is constant or not
// squarefree, when `polynomial` is null, or when p < 2.  Callers pass a monic
// integral model; for a non-monic polynomial with p dividing the leading
// coefficient, the result is that of the degree-dropped reduction.  Exposed
// for tests.
ulong residue_degree_gcd(const fmpz_poly_struct* polynomial,
                         ulong p) noexcept;

// The index n when the defining polynomial of `field` is exactly the
// cyclotomic polynomial Phi_n (integral, with Phi_n's coefficients), and 0
// otherwise, including for translates Phi_n(+-x + c) that are not themselves a
// cyclotomic polynomial, scalar multiples and undefined fields.  It reads the
// raw defining polynomial, not the monic integral model that the root bound
// uses, so it returns 0 for 3*Phi_7 where the root bound still gets 14.  Candidates are the n with phi(n) equal to
// the degree, compared with FLINT's fmpz_poly_cyclotomic.
ulong cyclotomic_defining_polynomial_index(const NumberField& field) noexcept;

// The index n >= 3 when `polynomial` is exactly psi_n, the minimal
// polynomial of 2 cos(2 pi / n) over Q (FLINT fmpz_poly_cos_minpoly), which
// defines the maximal real subfield Q(zeta_n + zeta_n^-1) of Q(zeta_n) and
// has degree phi(n) / 2; 0 otherwise, including for translates, scalar
// multiples and null or constant input.  The candidate n is read from
// x^d psi(x + 1/x), d = deg(psi), which is Phi_n exactly when psi = psi_n
// (its roots are then the zeta^(+-k), k coprime to n), and confirmed by an
// exact comparison with fmpz_poly_cos_minpoly(n).  Degree one is never
// matched (psi_3 = x + 1 and psi_6 = x - 1 are also Phi_2 and Phi_1).
ulong real_cyclotomic_polynomial_index(
        const fmpz_poly_struct* polynomial) noexcept;

// real_cyclotomic_polynomial_index of the raw defining polynomial of
// `field` when it is integral, and 0 otherwise, read like
// cyclotomic_defining_polynomial_index (no monic integral model is taken).
ulong real_cyclotomic_defining_polynomial_index(
        const NumberField& field) noexcept;

// The defining polynomial f of a field when it is recognized exactly as Phi_n
// (cyclotomic_index = n, from cyclotomic_defining_polynomial_index) or else
// as psi_n (real_cyclotomic_index = n, from
// real_cyclotomic_defining_polynomial_index); both are 0 otherwise.
struct CyclotomicDefiningPolynomial {
    ulong cyclotomic_index = 0;
    ulong real_cyclotomic_index = 0;
};

CyclotomicDefiningPolynomial cyclotomic_defining_polynomial(
        const NumberField& field) noexcept;

// Closed form of the test "f modulo the prime p is a product of distinct
// linear factors" for a recognized f = Phi_n or psi_n and p not dividing n:
// writes the answer to `splits` and returns true.  Returns false, leaving
// `splits` unchanged, when f is not recognized or p divides n; the caller
// then tests the reduction of f itself.  `prime` must be prime.  For p not
// dividing n, Phi_n splits so exactly when p = 1 mod n and psi_n exactly
// when p = +-1 mod n (see roots_of_unity.cpp for the sources).
bool cyclotomic_defining_polynomial_splits(
        bool& splits,
        const CyclotomicDefiningPolynomial& polynomial,
        ulong prime) noexcept;

// The cyclotomic units of source nfcyclotomicunits (buch2.c) when the
// defining polynomial of `field` is exactly Phi_m
// (cyclotomic_defining_polynomial_index), and none otherwise, including
// for fields that merely contain a root of unity.  With w = lcm(2, m) and
// z a primitive n-th root of unity, n = w or w / 2 so that n != 2 (mod 4)
// (z = x, or z = -x when m = 2 (mod 4)): nothing when w <= 6; otherwise
// (Z^a - 1) / (Z - 1) for each p^k || n, Z = z^(n / p^k),
// 1 < a <= (p^k - 1) / 2, p not dividing a; and, when n is not a prime
// power, z^a - 1 for 1 <= a < n / 2 with a = 1 or a not dividing n and
// n / gcd(a, n) not a prime power.  When n is a prime power the source
// states the list is independent, and it has phi(n) / 2 - 1 elements, the
// unit rank; otherwise it may be dependent or longer than the unit rank.  Every element is
// checked exactly to be integral (integer coordinates in the power basis)
// with norm +-1.  Returns false, with `out` empty, when an operation or one
// of these checks fails.
bool cyclotomic_field_units(std::vector<Element>& out,
                            const NumberField& field) noexcept;

// Cyclotomic units of the maximal real cyclotomic subfield
// Q(zeta_n)^+ when the defining polynomial of `field` is exactly psi_n
// (real_cyclotomic_defining_polynomial_index), and none otherwise.  With
// y = x, or y = -x and n replaced by n / 2 when n = 2 (mod 4): for n
// prime, the reference's prime-conductor routine (eta = S_(g-1)(y), g a
// primitive root, and its images sigma_a(eta), 2 <= a < n / 2 - 1); for n a
// prime power, the reference's prime-power routine after Washington,
// Lemma 8.1 (xi_a for 1 < a < n / 2 prime to n); for other n, the integer kernel, LLL-reduced, of the norm
// exponents at the primes dividing n of real elements of the group generated
// by +-zeta_n and the 1 - zeta_n^a (see cyclotomic_units.cpp).  Every
// candidate is checked exactly to be integral with norm +-1, and the list
// keeps, in order, the candidates proved independent of the earlier kept
// ones by the test of units_independent (positive Gram determinant of the
// logarithmic embeddings, at 128 bits, then 512) until it has the unit rank
// deg - 1.  On success `out` holds exactly deg - 1 independent units.
// Returns false, with `out` empty, when an operation or an exact check
// fails or fewer than deg - 1 independent units are proved.
// `embeddings` must be a context for `field`.
bool real_cyclotomic_field_units(std::vector<Element>& out,
                                 const NumberField& field,
                                 EmbeddingContext& embeddings) noexcept;

// The proven multiple of w that roots_of_unity searches against, for the
// monic integral model of the defining polynomial of `field`, exposed for
// tests.  With use_cyclotomic_shortcut, a cyclotomic model polynomial Phi_n
// gives w = lcm(2, n) directly; without it the reduced good-prime bound is
// always computed.  False when the bound is not computed.
bool proven_root_of_unity_bound(ulong& bound,
                                const NumberField& field,
                                bool use_cyclotomic_shortcut) noexcept;

// Per-thread counts of the roots-of-unity memo in
// src/unit/roots_of_unity.cpp, which stores w and a generator per defining
// polynomial and backend.  Diagnostic only: the memo never changes a
// computed value.
struct RootsOfUnityCacheCounters {
    slong hits = 0;
    slong misses = 0;
};
RootsOfUnityCacheCounters roots_of_unity_cache_counters() noexcept;

// Empties the roots-of-unity memo on the calling thread, so a test can
// compare a cold computation with a memoized one.  Diagnostic only.
void clear_roots_of_unity_cache() noexcept;

// Rigorous lower bounds for the regulator R of a number field with r1 real
// and r2 complex places and w roots of unity.  Each function writes an Arb
// enclosure of its bound, or returns false when the bound does not apply or
// its evaluation is not finite.  unit_lower_regulator_bound takes the maximum
// of the lower endpoints; see docs/reference/algorithms_and_sources.rst.

// Friedman 1989, Theorem B (p. 599): R >= 0.2052 for every number field.
bool regulator_lower_bound_friedman_minimum(flint::ArbRef out,
                                            slong precision) noexcept;

// Zimmert 1981, Korollar (i) (p. 375): 2R/w >= 0.04 exp(0.46 r1 + 0.1 r2),
// that is R >= 0.02 w exp(0.46 r1 + 0.1 r2).
bool regulator_lower_bound_zimmert_corollary(flint::ArbRef out,
                                             slong r1,
                                             slong r2,
                                             flint::FmpzConstRef w,
                                             slong precision) noexcept;

// Friedman 1989, Corollary on p. 620: R/w > 0.0031 exp(0.241 n + 0.497 r1)
// with n = r1 + 2 r2.
bool regulator_lower_bound_friedman_corollary(flint::ArbRef out,
                                              slong r1,
                                              slong r2,
                                              flint::FmpzConstRef w,
                                              slong precision) noexcept;

// Zimmert 1981, Satz 3 (p. 374), at the exact rational
// gamma = gamma_numerator / gamma_denominator > 0; the result bounds R, that
// is w times the Satz 3 bound for R/w.
bool regulator_lower_bound_zimmert_satz3(flint::ArbRef out,
                                         slong r1,
                                         slong r2,
                                         flint::FmpzConstRef w,
                                         slong gamma_numerator,
                                         slong gamma_denominator,
                                         slong precision) noexcept;

// Friedman 1989, Table 6 (p. 621), for the signatures of positive unit rank
// that the table lists; false for any other signature.
bool regulator_lower_bound_friedman_table6(flint::ArbRef out,
                                           slong r1,
                                           slong r2,
                                           slong precision) noexcept;

// The maximum of the lower endpoints of all the bounds above, with Satz 3
// evaluated at a fixed set of rational gamma values; an exact positive
// point.
bool regulator_lower_bound_from_signature(flint::ArbRef out,
                                          slong r1,
                                          slong r2,
                                          flint::FmpzConstRef w,
                                          slong precision) noexcept;

// Pohst-Zassenhaus 1989, (6.22) (p. 366), which excerpts it from Pohst 1977
// and 1978 (Remak's method, Remak 1932): for a field K of degree n = r1 + 2 r2 with no proper subfield other than Q,
// unit rank r = r1 + r2 - 1 and |d_K| > c,
//   R >= ((3 log^2(|d_K| / c) / ((n-1) n (n+1) - 6 r2))^r
//         * 2^r2 / (n gamma_r^r))^(1/2),
// with c = 4^floor(n/2) when r2 = 0 and n <= 11 and c = n^n otherwise, and
// gamma_r^r Hermite's constant to the power r: the exact values of
// Pohst-Zassenhaus (3.35a) (p. 198) for r <= 8, else Blichfeldt's upper
// bound (2/pi)^r Gamma(2 + r/2)^2, (3.35b) (p. 199).  Silex certifies that
// K has no proper subfield other than Q only by n being prime, so the
// function returns false unless n is prime, r >= 1 and |d_K| > c.
// `field_discriminant` must be the discriminant of K (of its maximal order).
bool regulator_lower_bound_remak_pohst(flint::ArbRef out,
                                       slong r1,
                                       slong r2,
                                       flint::FmpzConstRef field_discriminant,
                                       slong precision) noexcept;

// REG-t2min-relaxation (silex-research, research/proofs/regulator), its
// Evaluation procedure: for n >= 2 and a rational K > n (checked exactly),
// a dyadic l(n, K) <= m(n, K), where
//   m(n, K) = inf { |y|^2 : sum y_j = 0, sum e^(2 y_j) >= K,
//                   sum e^(-2 y_j) >= K },
// as the minimum over the finite candidate set of its Theorem: the
// two-value candidates a_p (Step P1), the symmetric three-value candidate
// b_1 (Step P2, n >= 3) and the asymmetric one b_0 (Step P3, n >= 3; kept
// whenever exact arithmetic does not exclude it).  Roots are isolated by
// exact bisection on rationals; log and arcosh enter as lower endpoints of
// Arb balls at min(precision, 64) bits.  `out` is set to the exact point
// l(n, K), which may be zero or negative; false on invalid input or when a
// candidate cannot be evaluated.
bool t2_minimum_relaxation_lower_bound(flint::ArbRef out,
                                       slong n,
                                       flint::FmpqConstRef bound,
                                       slong precision) noexcept;

// REG-t2min-regulator-bound (silex-research, research/proofs/regulator),
// its Evaluation procedure, steps 1 and 3 to 5: for an order O of signature
// (r1, r2), n = r1 + 2 r2, unit rank r = r1 + r2 - 1 >= 1 and a rational
// B > n such that T2(e) >= B for every non-torsion unit e of O (hypothesis
// 2; the caller certifies it), Reg(O) >= (l^r 2^r2 / (n G_r))^(1/2) with
// l = t2_minimum_relaxation_lower_bound(n, B), checked exactly to be
// positive, and G_r >= gamma_r^r exact: Pohst-Zassenhaus (3.35a) for r <= 8,
// the upper endpoint of Blichfeldt's bound (3.35b) beyond.  `out` is set to
// the lower endpoint of the ball for that value, an exact positive point.
// False, leaving `out` unchanged, when r < 1, B <= n, l <= 0, or a ball
// evaluation fails.
bool regulator_lower_bound_t2_minimum(flint::ArbRef out,
                                      slong r1,
                                      slong r2,
                                      flint::FmpqConstRef bound,
                                      slong precision) noexcept;

// unit_lower_regulator_bound, raised to the lower endpoint of
// regulator_lower_bound_remak_pohst when `field_discriminant` is non-null
// (it must then be the discriminant of `field`) and that bound applies.
// With a null discriminant this is exactly unit_lower_regulator_bound.
bool field_lower_regulator_bound(flint::ArbRef out,
                                 const NumberField& field,
                                 const flint::Fmpz* field_discriminant,
                                 slong precision) noexcept;

}  // namespace silex::detail
