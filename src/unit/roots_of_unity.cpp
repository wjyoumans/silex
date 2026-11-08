#include <silex/unit.hpp>

#include "../element/element_internal.hpp"

#include <flint/fmpq_poly.h>
#include <flint/fmpz_poly.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_factor.h>
#include <flint/ulong_extras.h>

#include <silex/flint/fmpq.hpp>
#include <silex/flint/fmpq_poly.hpp>
#include <silex/flint/fmpz_factor.hpp>
#include <silex/flint/fmpz_poly.hpp>
#include <silex/flint/nmod_poly.hpp>
#include <silex/flint/nmod_poly_factor.hpp>
#include <silex/signature.hpp>

#include "unit_internal.hpp"

#include <cstddef>
#include <utility>
#include <vector>

namespace silex {
namespace {

bool set_rational_half(Element& out, slong constant, slong linear) noexcept {
    flint::FmpqPoly polynomial;
    flint::Fmpq coeff;

    fmpq_set_si(coeff.raw(), constant, 2);
    fmpq_poly_set_coeff_fmpq(polynomial.raw(), 0, coeff.raw());
    fmpq_set_si(coeff.raw(), linear, 2);
    fmpq_poly_set_coeff_fmpq(polynomial.raw(), 1, coeff.raw());
    return out.set_fmpq_poly(flint::FmpqPolyConstRef(polynomial));
}

bool c_parity_defining_polynomial_is_x4_plus_one(
        const NumberField& field) noexcept {
    const nf_struct* raw = field.raw_flint_field();
    if (raw == nullptr || fmpq_poly_degree(raw->pol) != 4) {
        return false;
    }

    flint::Fmpq coeff;
    fmpq_poly_get_coeff_fmpq(coeff.raw(), raw->pol, 0);
    bool ok = flint::fmpq_equal_si(coeff, 1);
    fmpq_poly_get_coeff_fmpq(coeff.raw(), raw->pol, 1);
    ok = ok && fmpq_is_zero(coeff.raw()) != 0;
    fmpq_poly_get_coeff_fmpq(coeff.raw(), raw->pol, 2);
    ok = ok && fmpq_is_zero(coeff.raw()) != 0;
    fmpq_poly_get_coeff_fmpq(coeff.raw(), raw->pol, 3);
    ok = ok && fmpq_is_zero(coeff.raw()) != 0;
    fmpq_poly_get_coeff_fmpq(coeff.raw(), raw->pol, 4);
    return ok && flint::fmpq_equal_si(coeff, 1);
}

bool c_parity_roots_x4_plus_one(Element& generator,
                                const NumberField& field) noexcept {
    if (!c_parity_defining_polynomial_is_x4_plus_one(field)) {
        return false;
    }

    Element theta(field);
    Element theta2(field);
    Element theta4(field);
    Element theta8(field);
    if (!theta.is_defined() || !theta2.is_defined() ||
        !theta4.is_defined() || !theta8.is_defined() ||
        !theta.gen() ||
        !theta2.multiply(theta, theta) ||
        !theta4.multiply(theta2, theta2) ||
        !theta8.multiply(theta4, theta4) ||
        !theta4.equal_si(-1) || !theta8.equal_si(1)) {
        return false;
    }

    return generator.set(theta);
}

// Element::is_square(is_square, root) for the rational constant `value`
// (-1 or -3, never a rational square), answer and root unchanged, with less
// work when `value` is a square.  In degree at least 3 Element::is_square
// reaches pure_power_hensel_root for such a constant (its rational-constant
// and quadratic-family routes do not decide it), and that runs the Silex
// pre-lift residue disproof (src/element/hensel.cpp,
// pure_power_pre_lift_disproves) before lifting.  That disproof never fires
// on a square, and the lift after it is the same, so for a square the
// lift-only call (PreLiftResidueDisproof::disabled) publishes the same
// exactly verified root without building the residue fields of the further
// primes.  A definite "not a square" from the lift-only call is an exact
// residue disproof at the prime search, where the default call stops too.
// When the lift-only call does not decide (in particular when `value` is
// not a square and no residue at the chosen prime disproves it), the full
// Element::is_square answers, as before.  So a field without the root pays
// for one failed lift more.
bool rational_constant_is_square(bool& is_square,
                                 Element& root,
                                 const Element& value,
                                 const NumberField& field) noexcept {
    if (field.degree() >= 3 &&
        detail::pure_power_hensel_root(
                is_square, root, value, 2, nullptr,
                detail::PreLiftResidueDisproof::disabled)) {
        return true;
    }
    return value.is_square(is_square, root);
}

bool primitive_fourth_root(Element& generator,
                           const NumberField& field) noexcept {
    Element minus_one(field);
    Element root(field);
    bool is_square = false;
    if (!minus_one.is_defined() || !root.is_defined() ||
        !minus_one.set_si(-1) ||
        !rational_constant_is_square(is_square, root, minus_one, field) ||
        !is_square) {
        return false;
    }
    return generator.set(root);
}

bool primitive_sixth_root(Element& generator,
                          const NumberField& field) noexcept {
    Element minus_three(field);
    Element root(field);
    Element numerator(field);
    bool is_square = false;
    if (!minus_three.is_defined() || !root.is_defined() ||
        !numerator.is_defined() ||
        !minus_three.set_si(-3) ||
        !rational_constant_is_square(is_square, root, minus_three, field) ||
        !is_square ||
        !numerator.add_si(root, 1)) {
        return false;
    }
    return generator.scalar_div_si(numerator, 2);
}

// The index n when `polynomial` equals the cyclotomic polynomial Phi_n
// coefficient for coefficient, and 0 otherwise.  FLINT's
// fmpz_poly_is_cyclotomic screens degree, constant term and palindromy, then
// compares the polynomial with fmpz_poly_cyclotomic(n) for each n with
// phi(n) equal to the degree.
ulong cyclotomic_polynomial_index(const flint::FmpzPoly& polynomial) noexcept {
    return fmpz_poly_is_cyclotomic(polynomial.raw());
}

// The gcd of the degrees of the irreducible factors of `polynomial` modulo
// the prime p, or 0 when that reduction is constant or not squarefree.
// Callers pass the monic integral model of the defining polynomial, so the
// reduction keeps its degree.  For a non-monic polynomial with p dividing the
// leading coefficient, the result is that of the degree-dropped reduction.
//
// Source trace: reference 2.17.3 src/basemath/nffactor.c `guess_roots`
// (lines 1999-2039) reduces T to a word-size Flx and reads the gcd from the
// distinct-degree counts of `Flx_nbfact_by_degree` (FpX_factor.c, lines
// 2329-2347), without splitting equal-degree factors.  Silex does the same
// with FLINT's nmod_poly_factor_distinct_deg, whose d-th factor is the
// product of the monic irreducible factors of degree d, so the degrees it
// reports are exactly the distinct irreducible-factor degrees.  p is a word,
// so no multiprecision modulus is needed.
ulong factor_residue_degree_gcd(const fmpz_poly_struct* polynomial,
                                ulong p) noexcept {
    flint::NmodPoly reduced(p);
    fmpz_poly_get_nmod_poly(reduced.raw(), polynomial);
    const slong degree = nmod_poly_degree(reduced.raw());
    if (degree <= 0 || nmod_poly_is_squarefree(reduced.raw()) == 0) {
        return 0;
    }

    // nmod_poly_factor_distinct_deg documents a monic input; scaling by the
    // inverse leading coefficient keeps the factor degrees and is a no-op for
    // the monic production inputs.  It writes one degree per nonconstant
    // factor, at most `degree` of them.
    nmod_poly_make_monic(reduced.raw(), reduced.raw());
    flint::NmodPolyFactor factorization;
    std::vector<slong> degrees(static_cast<std::size_t>(degree));
    slong* degree_data = degrees.data();
    nmod_poly_factor_distinct_deg(factorization.raw(), reduced.raw(),
                                  &degree_data);

    ulong degree_gcd = 0;
    for (slong i = 0; i < factorization.raw()->num; ++i) {
        const slong d = degrees[static_cast<std::size_t>(i)];
        if (d <= 0) {
            return 0;
        }
        degree_gcd = degree_gcd == 0
                ? static_cast<ulong>(d)
                : n_gcd(degree_gcd, static_cast<ulong>(d));
    }
    return degree_gcd;
}

// Monic integral defining polynomial of theta' = scale * theta, where theta
// is the field generator and scale is a positive integer.
//
// Source trace: reference 2.17.3 src/basemath/base1.c `ZX_primitive_to_monic`
// (lines 390-446), which `nfmaxord` applies (through `ZX_Q_normalize`) to a
// non-monic defining polynomial.  Let a_0 + ... + a_n x^n be the primitive
// integral numerator of the defining polynomial, with a_n > 0.  For each
// prime power p^e || a_n, take the least k with k n >= e and
// v_p(a_j) + (k n - e) >= k j for every j < n with a_j != 0.  Then
// p^(k n - e) a(x / p^k) has integral coefficients and p-free leading
// coefficient.  Over all p this gives a monic integral polynomial whose root
// is scale * theta with scale = prod p^k.  scale = 1 when the numerator is
// already monic.
bool monic_integral_defining_poly(flint::FmpzPoly& out,
                                  flint::Fmpz& scale,
                                  const NumberField& field) noexcept {
    const nf_struct* raw = field.raw_flint_field();
    if (raw == nullptr || fmpq_poly_degree(raw->pol) < 1) {
        return false;
    }

    fmpq_poly_get_numerator(out.raw(), raw->pol);
    fmpz_poly_primitive_part(out.raw(), out.raw());
    const slong n = fmpz_poly_degree(out.raw());
    fmpz_one(scale.raw());
    fmpz* a = out.raw()->coeffs;
    if (fmpz_is_one(a + n) != 0) {
        return true;
    }

    flint::FmpzFactor factorization;
    fmpz_factor(factorization.raw(), a + n);
    flint::Fmpz p;
    flint::Fmpz pk;
    flint::Fmpz power;
    flint::Fmpz cofactor;
    for (slong i = 0; i < factorization.raw()->num; ++i) {
        fmpz_set(p.raw(), factorization.raw()->p + i);
        const slong e = static_cast<slong>(factorization.raw()->exp[i]);
        slong k = (e + n - 1) / n;
        slong d = k * n - e;
        for (slong j = n - 1; j > 0; --j) {
            if (fmpz_is_zero(a + j) != 0) {
                continue;
            }
            const slong v = static_cast<slong>(
                    fmpz_remove(cofactor.raw(), a + j, p.raw()));
            while (v + d < k * j) {
                ++k;
                d += n;
            }
        }
        fmpz_pow_ui(pk.raw(), p.raw(), static_cast<ulong>(k));
        fmpz_mul(scale.raw(), scale.raw(), pk.raw());
        // a_j *= p^(d - k j) for k j <= d, and a_j /= p^(k j - d) otherwise.
        for (slong j = 0; j <= n; ++j) {
            const slong shift = d - k * j;
            if (shift >= 0) {
                fmpz_pow_ui(power.raw(), p.raw(), static_cast<ulong>(shift));
                fmpz_mul(a + j, a + j, power.raw());
            } else {
                fmpz_pow_ui(power.raw(), p.raw(), static_cast<ulong>(-shift));
                fmpz_divexact(a + j, a + j, power.raw());
            }
        }
    }
    _fmpz_poly_normalise(out.raw());
    return fmpz_poly_degree(out.raw()) == n && fmpz_is_one(a + n) != 0;
}

// Resource bound only: the search below stops by the stationarity rule long
// before this in practice.  Reaching it leaves the caller without a bound,
// which fails closed.
constexpr slong kGoodPrimeSearchLimit = slong{1} << 16;

// Proven multiple of the number w of roots of unity, from good primes.
//
// Source trace: reference 2.17.3 src/basemath/nffactor.c `guess_roots`.  For a
// prime p not dividing disc(T), every prime P | p has N(P) = p^f(P) and
// mu(K) injects into (O_K/P)^*, so w | p^f(P) - 1 for every P | p, hence
// w | gcd_P (p^f(P) - 1) = p^(gcd f(P)) - 1.  The gcd over primes p >= 3 is a
// proven multiple of w, whatever the stopping rule.  As in the reference, the
// loop stops once the gcd fits in a word and has been unchanged for more than
// B = n + 20 consecutive good primes.  Following reference v0.38.6
// `TorsionUnits.jl:_torsion_group_order_divisor` (lines 274-345), it also
// stops as soon as the gcd is 2, which is exact since w is even and every odd
// p^f - 1 is even, and it resets the stability count while phi(gcd) does not
// divide n: Q(zeta_w) is a subfield of K, so phi(w) | n, and such a gcd is a
// strict multiple of w.  The reset only delays the stop, so the final gcd
// still divides the one the reference rule would return.
//
// Why the gcd over all good primes equals w (Chebotarev density theorem):
// let l^a = l^(v_l(w) + 1), so zeta_(l^a) is not in K, and let M be the Galois
// closure of K(zeta_(l^a)) over Q.  The subgroup of Gal(M/Q) fixing K does not
// fix zeta_(l^a), so it contains some sigma that moves it.  The good primes
// whose Frobenius is conjugate to sigma have positive density; each has a
// residue-degree-one prime in K, so gcd f = 1, and satisfies p != 1
// (mod l^a), so l^a does not divide p^(gcd f) - 1 = p - 1.  Only finitely
// many l divide the first term, so the gcd over all good primes is w.  The
// stopping rule is therefore a heuristic for when to stop, never for what w
// is: w is published only after a root of exact order equal to the reduced
// bound is certified, and otherwise the computation fails closed.
bool good_prime_root_bound(ulong& bound,
                           const flint::FmpzPoly& polynomial,
                           const flint::Fmpz& discriminant) noexcept {
    const slong degree = fmpz_poly_degree(polynomial.raw());
    const slong stable_limit = degree + 20;

    flint::Fmpz gcd;
    flint::Fmpz local;
    flint::Fmpz previous;
    bool have = false;
    slong stable = 0;
    bool phi_divides_degree = false;
    ulong p = 3;
    for (slong attempt = 0; attempt < kGoodPrimeSearchLimit;
         ++attempt, p = n_nextprime(p, 1)) {
        if (fmpz_fdiv_ui(discriminant.raw(), p) == 0) {
            continue;
        }
        const ulong degree_gcd = factor_residue_degree_gcd(polynomial.raw(), p);
        if (degree_gcd == 0) {
            continue;
        }

        fmpz_ui_pow_ui(local.raw(), p, degree_gcd);
        fmpz_sub_ui(local.raw(), local.raw(), 1);
        fmpz_set(previous.raw(), gcd.raw());
        if (have) {
            fmpz_gcd(gcd.raw(), gcd.raw(), local.raw());
        } else {
            fmpz_set(gcd.raw(), local.raw());
        }

        if (flint::fmpz_equal_si(gcd, 2)) {
            bound = 2;
            return true;
        }

        if (have && fmpz_equal(previous.raw(), gcd.raw()) != 0) {
            if (phi_divides_degree && ++stable > stable_limit) {
                bound = fmpz_get_ui(gcd.raw());
                return true;
            }
        } else {
            stable = 0;
            // phi(gcd) is recomputed only when the gcd changes.  A gcd that
            // does not fit in a word never counts as stable, as in
            // reference 2.17.3 `guess_roots`.
            phi_divides_degree =
                    fmpz_abs_fits_ui(gcd.raw()) != 0 &&
                    static_cast<ulong>(degree) %
                                    n_euler_phi(fmpz_get_ui(gcd.raw())) ==
                            0;
        }
        have = true;
    }
    return false;
}

// Degree and ramification reduction of the good-prime bound.
//
// Source trace: reference 2.17.3 src/basemath/nffactor.c `nfrootsof1`, step 1
// after `guess_roots`.  Q(zeta_(p^k)) has degree (p-1) p^(k-1) and
// v_p(disc) = ((p-1)k - 1) p^(k-1), so Q(zeta_(p^k)) subset K needs
// (p-1) | n and v_p(disc_K) >= kn - n/(p-1) (for p = 2: v_2 >= n(k-1)), and
// p^(k-1) | n/(p-1).  The reference polynomial branch uses disc(T) for disc_K;
// v_p(disc(T)) >= v_p(disc_K), so the test is weaker but the reduced bound is
// still a proven multiple of w.
ulong reduce_root_bound(ulong bound,
                        slong degree,
                        const flint::Fmpz& discriminant) noexcept {
    n_factor_t factors;
    n_factor_init(&factors);
    n_factor(&factors, bound, 1);

    flint::Fmpz prime;
    flint::Fmpz cofactor;
    for (int i = 0; i < factors.num; ++i) {
        const ulong p = factors.p[i];
        const slong e = static_cast<slong>(factors.exp[i]);
        fmpz_set_ui(prime.raw(), p);
        const slong v = static_cast<slong>(
                fmpz_remove(cofactor.raw(), discriminant.raw(), prime.raw()));
        if (p == 2) {
            if (e == 1) {
                continue;
            }
            const slong vnf = static_cast<slong>(
                    flint_ctz(static_cast<ulong>(degree)));
            for (slong k = e < vnf + 1 ? e : vnf + 1; k >= 1; --k) {
                if (v >= degree * (k - 1)) {
                    bound >>= e - k;
                    break;
                }
            }
            continue;
        }

        if (static_cast<ulong>(degree) % (p - 1) != 0) {
            bound /= n_pow(p, static_cast<ulong>(e));
            continue;
        }
        const slong q = degree / static_cast<slong>(p - 1);
        ulong q_rest = static_cast<ulong>(q);
        const slong vnf = static_cast<slong>(n_remove(&q_rest, p));
        for (slong k = e < vnf + 1 ? e : vnf + 1; k >= 0; --k) {
            if (v >= degree * k - q) {
                bound /= n_pow(p, static_cast<ulong>(e - k));
                break;
            }
        }
    }
    return bound;
}

// Candidate root of unity when T(y) = Phi_N(+-y + c) for the scaled
// generator y = theta'.
//
// Source trace: reference 2.17.3 src/basemath/nffactor.c
// `ZXirred_is_cyclo_translate` (step 1.5 of `nfrootsof1`, used when
// phi(bound) = n).  The coefficient of y^(n-1) in Phi_N(+-y + c) is
// +-(n c - mu(N)), so c is the quotient of that coefficient by n, with
// remainder +-1 when N is squarefree and 0 otherwise.  The reference then confirms the
// translate with a Graeffe comparison and returns +-(theta' + c).  Here the
// two candidates +-(theta' + c) are instead confirmed by has_exact_order, an
// exact certificate that does not depend on the guess.
bool cyclotomic_translate_root(Element& generator,
                               const NumberField& field,
                               const flint::FmpzPoly& polynomial,
                               const flint::Fmpz& scale,
                               ulong bound) noexcept {
    const slong degree = fmpz_poly_degree(polynomial.raw());
    flint::Fmpz c;
    flint::Fmpz r;
    flint::Fmpz trace_coeff;
    flint::Fmpz degree_fmpz;
    fmpz_poly_get_coeff_fmpz(trace_coeff.raw(), polynomial.raw(), degree - 1);
    fmpz_set_si(degree_fmpz.raw(), degree);
    fmpz_tdiv_qr(c.raw(), r.raw(), trace_coeff.raw(), degree_fmpz.raw());

    if (n_is_squarefree(bound) == 0) {
        if (fmpz_is_zero(r.raw()) == 0) {
            return false;
        }
    } else {
        if (fmpz_cmp_si(r.raw(), -1) < 0) {
            fmpz_add_si(r.raw(), r.raw(), degree);
            fmpz_sub_ui(c.raw(), c.raw(), 1);
        } else if (fmpz_equal_si(r.raw(), degree - 1) != 0) {
            fmpz_set_si(r.raw(), -1);
            fmpz_add_ui(c.raw(), c.raw(), 1);
        }
        if (!fmpz_is_pm1(r.raw())) {
            return false;
        }
    }

    Element candidate(field);
    Element term(field);
    if (!candidate.is_defined() || !term.is_defined() ||
        !candidate.gen() ||
        !term.set_fmpz(flint::FmpzConstRef(scale)) ||
        !candidate.multiply(candidate, term) ||
        !term.set_fmpz(flint::FmpzConstRef(c)) ||
        !candidate.add(candidate, term)) {
        return false;
    }
    if (detail::has_exact_order(candidate, bound)) {
        return generator.set(candidate);
    }
    if (candidate.negate(candidate) &&
        detail::has_exact_order(candidate, bound)) {
        return generator.set(candidate);
    }
    return false;
}

// A primitive p^k-th root of unity for p = 2 (k >= 2) or p = 3 (k >= 1),
// built with the exact square- and power-root primitives: zeta_4 = sqrt(-1)
// and zeta_(2^(j+1)) = sqrt(zeta_(2^j)); zeta_3 = (-1 + sqrt(-3)) / 2 and
// zeta_(3^(j+1)) = zeta_(3^j)^(1/3).  Any p-th root of a primitive
// p^j-th root of unity (j >= 1) is a primitive p^(j+1)-th root, and if
// zeta_(p^(j+1)) is in K then every p^j-th root of unity is a p-th power in K,
// so the choice of root at each step does not matter.  It is tried before
// the Hensel search of prime_power_component and needs a monic integral
// field of degree less than 10 (the contract of is_square and is_power);
// false when a root is not found or not decided.
bool prime_power_root_of_unity(Element& out,
                               const NumberField& field,
                               ulong p,
                               slong k) noexcept {
    Element z(field);
    Element next(field);
    if (!z.is_defined() || !next.is_defined()) {
        return false;
    }
    flint::Fmpz exponent;
    fmpz_set_ui(exponent.raw(), p);
    slong have = 0;
    if (p == 2 && k >= 2) {
        if (!primitive_fourth_root(z, field)) {
            return false;
        }
        have = 2;
    } else if (p == 3 && k >= 1) {
        if (!primitive_sixth_root(z, field) || !z.multiply(z, z)) {
            return false;
        }
        have = 1;
    } else {
        return false;
    }

    for (; have < k; ++have) {
        bool found = false;
        if (!z.is_power(found, next, flint::FmpzConstRef(exponent)) ||
            !found) {
            return false;
        }
        z.swap(next);
    }
    return out.set(z);
}

// The good-prime bound of `guess_roots` reduced by degree and ramification:
// a proven multiple of w for the field defined by the monic integral
// `polynomial`.  False when the discriminant vanishes or the good-prime
// search reaches its resource limit.
bool good_prime_reduced_root_bound(ulong& bound,
                                   const flint::FmpzPoly& polynomial) noexcept {
    flint::Fmpz discriminant;
    fmpz_poly_discriminant(discriminant.raw(), polynomial.raw());
    if (fmpz_is_zero(discriminant.raw()) != 0) {
        return false;
    }
    ulong good_prime_bound = 0;
    if (!good_prime_root_bound(good_prime_bound, polynomial, discriminant)) {
        return false;
    }
    if (good_prime_bound != 2) {
        good_prime_bound = reduce_root_bound(
                good_prime_bound, fmpz_poly_degree(polynomial.raw()),
                discriminant);
    }
    bound = good_prime_bound;
    return true;
}

// w of Q(zeta_n) when the monic integral `polynomial` is exactly Phi_n:
// n for even n and 2n for odd n.
//
// Source trace: reference v0.38.6
// `TorsionUnits.jl:_torsion_units_gen` (lines 416-423), which returns f for
// even f and 2f for odd f when K is the cyclotomic field Q(zeta_f).  Silex
// recognizes Phi_n by exact equality (`cyclotomic_polynomial_index`) instead
// of a field attribute.  Proof that w = m := lcm(2, n): K contains
// +-zeta_n, so m | w, and Q(zeta_w) is a subfield of K, so
// phi(w) <= [K : Q] = phi(n) = phi(m).  With w = m t,
// phi(w) >= phi(m) phi(t), and phi(t) = 1 only for t = 1, 2; t = 2 with m even
// gives phi(w) = 2 phi(m).  So t = 1.  The bound is therefore w itself, a
// proven multiple of w as the callers require, and the published w is still
// certified by exact order in search_roots_for_bound.
bool cyclotomic_root_bound(ulong& bound,
                           const flint::FmpzPoly& polynomial) noexcept {
    const ulong n = cyclotomic_polynomial_index(polynomial);
    if (n == 0) {
        return false;
    }
    bound = n % 2 == 0 ? n : 2 * n;
    return true;
}

// A proven multiple of w for the field defined by the monic integral
// `polynomial`: w itself when `polynomial` is a cyclotomic polynomial, and
// otherwise the reduced good-prime bound.  Translates Phi_n(+-y + c) that are
// not themselves a cyclotomic polynomial (Phi_6(y+1) = Phi_3 is) and every
// other presentation take the good-prime loop.
bool proven_root_bound(ulong& bound,
                       const flint::FmpzPoly& polynomial) noexcept {
    return cyclotomic_root_bound(bound, polynomial) ||
           good_prime_reduced_root_bound(bound, polynomial);
}

// True when the field's defining polynomial is monic with integer
// coefficients, so that it equals the polynomial T' of theta' = theta.
bool defining_polynomial_is_monic_integral(const NumberField& field) noexcept {
    const nf_struct* raw = field.raw_flint_field();
    if (raw == nullptr) {
        return false;
    }
    const slong length = fmpq_poly_length(raw->pol);
    return length >= 2 && fmpz_is_one(fmpq_poly_denref(raw->pol)) != 0 &&
           fmpz_is_one(fmpq_poly_numref(raw->pol) + length - 1) != 0;
}

// A primitive p^e-th root of unity in the monic integral field `field`
// (p^e >= 3).  The exact square- and power-root chain is tried first; when it
// fails or is unsupported (p >= 5), the Hensel root
// search for Phi_(p^e) of reference `_torsion_units_gen` decides.  Both
// results are certified by exact order in the caller.
bool prime_power_component(Element& out,
                           const NumberField& field,
                           ulong p,
                           slong e) noexcept {
    if (prime_power_root_of_unity(out, field, p, e)) {
        return true;
    }
    return detail::cyclotomic_root_hensel(
            out, field, n_pow(p, static_cast<ulong>(e)));
}

// Step 2 of reference `nfrootsof1` against a proven multiple `bound` of w,
// with a fail-closed rule: the search succeeds only when it certifies a root
// of unity of exact order `bound`, which with the upper bound proves
// w = bound.  The reference instead accepts a smaller p-power after a "wrong
// guess" warning; Silex fails, because w is then not certified by the bound.
//
// The prime-power roots are searched in a monic integral model of the field:
// the field itself when its defining polynomial is monic and integral, and
// otherwise Q(theta') with theta' = scale * theta defined by `polynomial`.  A
// root g(theta') found there is the element g(scale * theta) of the field.
bool search_roots_for_bound(flint::FmpzRef order,
                            Element& generator,
                            const NumberField& field,
                            const flint::FmpzPoly& polynomial,
                            const flint::Fmpz& scale,
                            ulong bound) noexcept {
    if (bound < 2 || bound % 2 != 0) {
        return false;
    }
    Element result(field);
    if (!result.is_defined()) {
        return false;
    }
    if (bound == 2) {
        fmpz_set_ui(order.raw(), 2);
        return result.set_si(-1) && generator.set(result);
    }

    const slong degree = fmpz_poly_degree(polynomial.raw());
    if (degree >= 1 &&
        n_euler_phi(bound) == static_cast<ulong>(degree) &&
        cyclotomic_translate_root(result, field, polynomial, scale, bound)) {
        fmpz_set_ui(order.raw(), bound);
        return generator.set(result);
    }

    const bool use_model = !defining_polynomial_is_monic_integral(field);
    NumberField model;
    if (use_model &&
        !model.define_by_polynomial(flint::FmpzPolyConstRef(polynomial))) {
        return false;
    }
    const NumberField& search_field = use_model ? model : field;

    n_factor_t factors;
    n_factor_init(&factors);
    n_factor(&factors, bound, 1);
    Element product(search_field);
    Element component(search_field);
    if (!product.is_defined() || !component.is_defined() ||
        !product.set_si(1)) {
        return false;
    }
    for (int i = 0; i < factors.num; ++i) {
        const ulong p = factors.p[i];
        const slong e = static_cast<slong>(factors.exp[i]);
        if (p == 2 && e == 1) {
            if (!component.set_si(-1)) {
                return false;
            }
        } else if (!prime_power_component(component, search_field, p, e)) {
            return false;
        }
        if (!product.multiply(product, component)) {
            return false;
        }
    }

    if (use_model) {
        flint::FmpqPoly coordinates;
        flint::Fmpq scale_q;
        fmpz_set(fmpq_numref(scale_q.raw()), scale.raw());
        fmpz_one(fmpq_denref(scale_q.raw()));
        if (!product.get_fmpq_poly(flint::FmpqPolyRef(coordinates))) {
            return false;
        }
        fmpq_poly_rescale(coordinates.raw(), coordinates.raw(),
                          scale_q.raw());
        if (!result.set_fmpq_poly(flint::FmpqPolyConstRef(coordinates))) {
            return false;
        }
    } else if (!result.set(product)) {
        return false;
    }
    if (!detail::has_exact_order(result, bound)) {
        return false;
    }
    fmpz_set_ui(order.raw(), bound);
    return generator.set(result);
}

bool compute_roots_of_unity_uncached(flint::FmpzRef order,
                                     Element& generator,
                                     const NumberField& field) noexcept {
    Signature sig;
    if (!sig.compute(field)) {
        return false;
    }

    if (sig.r1() > 0) {
        fmpz_set_ui(order.raw(), 2);
        return generator.set_si(-1);
    }

    flint::Fmpz radicand;
    if (field.quadratic_radicand(flint::FmpzRef(radicand))) {
        if (flint::fmpz_equal_si(radicand, -1)) {
            fmpz_set_ui(order.raw(), 4);
            return generator.gen();
        }
        if (flint::fmpz_equal_si(radicand, -3)) {
            fmpz_set_ui(order.raw(), 6);
            return set_rational_half(generator, 1, 1);
        }
        fmpz_set_ui(order.raw(), 2);
        return generator.set_si(-1);
    }

    if (c_parity_roots_x4_plus_one(generator, field)) {
        fmpz_set_ui(order.raw(), 8);
        return true;
    }

    // Source trace: reference 2.17.3 src/basemath/nffactor.c `nfrootsof1`
    // (polynomial branch) and reference `_torsion_units_gen`: a proven multiple of
    // w (w itself when the model is a cyclotomic polynomial, otherwise a
    // good-prime multiple reduced by degree and ramification), then a search
    // for a root of unity of that order.
    flint::FmpzPoly polynomial;
    flint::Fmpz scale;
    if (!monic_integral_defining_poly(polynomial, scale, field)) {
        return false;
    }
    ulong bound = 0;
    if (!proven_root_bound(bound, polynomial)) {
        return false;
    }
    return search_roots_for_bound(order, generator, field, polynomial, scale,
                                  bound);
}

// Memo of compute_roots_of_unity.  The class-group and unit stages ask for w
// several times per field (the torsion order of the class/regulator product,
// the regulator lower bound, the rank-zero torsion check), and each call
// otherwise repeats the good-prime search, whose Cantor-Zassenhaus
// factorizations dominate on cyclotomic fields.
//
// Exactness: an entry is keyed by the defining polynomial and the backend,
// compared for exact equality.  compute_roots_of_unity_uncached reads nothing
// else (the quadratic radicand is a function of the polynomial), and it is
// deterministic, so a hit returns the order and the generator that
// recomputation would return.  The generator is stored by its coordinates
// in the power basis, so a field object other than the one that filled the
// entry receives an element of its own parent.  Only successes are stored; a
// failure is recomputed each time, so failure behavior is unchanged.
//
// Lifetime and thread safety: as for the Hensel data memo in
// src/element/hensel.cpp, the cache is thread_local (no locking; a thread
// only sees entries it computed), holds a bounded number of entries with
// round-robin replacement, and is read by copying an entry out.
struct RootsOfUnityEntry {
    flint::FmpqPoly polynomial;
    NumberFieldBackendKind backend = NumberFieldBackendKind::generic;
    flint::Fmpz order;
    flint::FmpqPoly generator;
};

// A thread rarely works in more than a few fields at once.
constexpr std::size_t kRootsOfUnityCacheCapacity = 8;

struct RootsOfUnityCache {
    std::vector<RootsOfUnityEntry> entries;
    std::size_t next_replacement = 0;
};

thread_local RootsOfUnityCache roots_of_unity_cache_tls;
thread_local detail::RootsOfUnityCacheCounters roots_of_unity_counters_tls;

void insert_roots_of_unity_entry(RootsOfUnityEntry entry) noexcept {
    RootsOfUnityCache& cache = roots_of_unity_cache_tls;
    if (cache.entries.size() < kRootsOfUnityCacheCapacity) {
        cache.entries.push_back(std::move(entry));
        return;
    }
    cache.entries[cache.next_replacement] = std::move(entry);
    cache.next_replacement =
            (cache.next_replacement + 1) % kRootsOfUnityCacheCapacity;
}

// Writes w and a generator of the roots of unity of `field` (its parent).
// On failure the outputs may be partially written; the public entry points
// below compute into temporaries.
bool compute_roots_of_unity(flint::FmpzRef order,
                            Element& generator,
                            const NumberField& field) noexcept {
    const nf_struct* raw = field.raw_flint_field();
    if (raw == nullptr) {
        return false;
    }
    const NumberFieldBackendKind backend = field.backend_kind();
    for (const RootsOfUnityEntry& entry : roots_of_unity_cache_tls.entries) {
        if (entry.backend == backend &&
            fmpq_poly_equal(entry.polynomial.raw(), raw->pol) != 0) {
            if (!generator.set_fmpq_poly(
                        flint::FmpqPolyConstRef(entry.generator))) {
                return false;
            }
            fmpz_set(order.raw(), entry.order.raw());
            ++roots_of_unity_counters_tls.hits;
            return true;
        }
    }

    ++roots_of_unity_counters_tls.misses;
    if (!compute_roots_of_unity_uncached(order, generator, field)) {
        return false;
    }
    RootsOfUnityEntry entry;
    if (!generator.get_fmpq_poly(flint::FmpqPolyRef(entry.generator))) {
        // Not memoized; the computed outputs are still valid.
        return true;
    }
    fmpq_poly_set(entry.polynomial.raw(), raw->pol);
    entry.backend = backend;
    fmpz_set(entry.order.raw(), order.raw());
    insert_roots_of_unity_entry(std::move(entry));
    return true;
}

}  // namespace

bool roots_of_unity(flint::FmpzRef order,
                    Element& generator,
                    const NumberField& field) noexcept {
    if (!field.is_defined() || !detail::ensure_parent(generator, field)) {
        return false;
    }

    flint::Fmpz tmp_order;
    Element tmp_generator(field);
    if (!tmp_generator.is_defined() ||
        !compute_roots_of_unity(flint::FmpzRef(tmp_order), tmp_generator,
                                field)) {
        return false;
    }

    // Publish the generator first: it is the only write that can fail, so a
    // failure leaves both outputs unchanged.
    if (!generator.set(tmp_generator)) {
        return false;
    }
    fmpz_set(order.raw(), tmp_order.raw());
    return true;
}

bool root_of_unity_order(flint::FmpzRef order,
                         const NumberField& field) noexcept {
    Element generator(field);
    if (!field.is_defined() || !generator.is_defined()) {
        return false;
    }

    flint::Fmpz tmp_order;
    if (!compute_roots_of_unity(flint::FmpzRef(tmp_order), generator,
                                field)) {
        return false;
    }
    fmpz_set(order.raw(), tmp_order.raw());
    return true;
}

bool root_of_unity_generator(Element& generator,
                             const NumberField& field) noexcept {
    if (!field.is_defined() || !detail::ensure_parent(generator, field)) {
        return false;
    }

    flint::Fmpz tmp_order;
    Element tmp_generator(field);
    if (!tmp_generator.is_defined() ||
        !compute_roots_of_unity(flint::FmpzRef(tmp_order), tmp_generator,
                                field)) {
        return false;
    }
    return generator.set(tmp_generator);
}


namespace detail {

ulong residue_degree_gcd(const fmpz_poly_struct* polynomial,
                         ulong p) noexcept {
    if (polynomial == nullptr || p < 2) {
        return 0;
    }
    return factor_residue_degree_gcd(polynomial, p);
}

ulong cyclotomic_defining_polynomial_index(const NumberField& field) noexcept {
    const nf_struct* raw = field.is_defined() ? field.raw_flint_field()
                                              : nullptr;
    if (raw == nullptr || fmpz_is_one(fmpq_poly_denref(raw->pol)) == 0) {
        return 0;
    }
    return _fmpz_poly_is_cyclotomic(fmpq_poly_numref(raw->pol),
                                    fmpq_poly_length(raw->pol));
}

ulong real_cyclotomic_polynomial_index(
        const fmpz_poly_struct* polynomial) noexcept {
    if (polynomial == nullptr || fmpz_poly_degree(polynomial) < 2 ||
        fmpz_is_one(fmpz_poly_lead(polynomial)) == 0) {
        return 0;
    }
    // Horner in y = x + 1/x: h_d = c_d and h_i = h_(i+1) (x^2 + 1) +
    // c_i x^(d - i), so h_0 = sum_i c_i (x^2 + 1)^i x^(d - i), which is
    // x^d psi(x + 1/x).
    const slong degree = fmpz_poly_degree(polynomial);
    flint::FmpzPoly substituted;
    flint::FmpzPoly shifted;
    fmpz_poly_set_fmpz(substituted.raw(), fmpz_poly_lead(polynomial));
    for (slong i = degree - 1; i >= 0; --i) {
        fmpz_poly_shift_left(shifted.raw(), substituted.raw(), 2);
        fmpz_poly_add(substituted.raw(), substituted.raw(), shifted.raw());
        flint::Fmpz coefficient;
        fmpz_poly_get_coeff_fmpz(coefficient.raw(), polynomial, i);
        if (fmpz_is_zero(coefficient.raw()) == 0) {
            flint::Fmpz sum;
            fmpz_poly_get_coeff_fmpz(sum.raw(), substituted.raw(),
                                     degree - i);
            fmpz_add(sum.raw(), sum.raw(), coefficient.raw());
            fmpz_poly_set_coeff_fmpz(substituted.raw(), degree - i,
                                     sum.raw());
        }
    }
    const ulong n = fmpz_poly_is_cyclotomic(substituted.raw());
    if (n < 3) {
        return 0;
    }
    flint::FmpzPoly real_cyclotomic;
    fmpz_poly_cos_minpoly(real_cyclotomic.raw(), n);
    return fmpz_poly_equal(real_cyclotomic.raw(), polynomial) != 0 ? n : 0;
}

ulong real_cyclotomic_defining_polynomial_index(
        const NumberField& field) noexcept {
    const nf_struct* raw = field.is_defined() ? field.raw_flint_field()
                                              : nullptr;
    if (raw == nullptr || fmpz_is_one(fmpq_poly_denref(raw->pol)) == 0) {
        return 0;
    }
    flint::FmpzPoly numerator;
    fmpq_poly_get_numerator(numerator.raw(), raw->pol);
    return real_cyclotomic_polynomial_index(numerator.raw());
}

CyclotomicDefiningPolynomial cyclotomic_defining_polynomial(
        const NumberField& field) noexcept {
    CyclotomicDefiningPolynomial out;
    out.cyclotomic_index = cyclotomic_defining_polynomial_index(field);
    if (out.cyclotomic_index == 0) {
        out.real_cyclotomic_index =
                real_cyclotomic_defining_polynomial_index(field);
    }
    return out;
}

// For a prime p not dividing n, x^n - 1 is squarefree modulo p, so its
// factor Phi_n is too, and Phi_n modulo p is a product of phi(n) / k
// distinct monic irreducible factors of degree k, the order of p modulo n
// (Lidl and Niederreiter, Finite Fields, 2nd ed., 1997, Theorem 2.47(ii); in
// field terms, p splits in Q(zeta_n) into phi(n) / k primes of residue
// degree k, Washington, Introduction to Cyclotomic Fields, 2nd ed., 1997,
// Theorem 2.13).  The factors are linear exactly when k = 1, that is
// p = 1 mod n.
//
// For psi_n, n >= 3, of degree d = phi(n) / 2: x^d psi_n(x + 1/x) = Phi_n(x),
// so for p not dividing n the phi(n) roots of Phi_n modulo p, the elements
// zeta of exact order n in an algebraic closure of F_p (the cyclotomic
// polynomial Q_n over F_p and its reduction Phi_n = Q_n, Lidl and Niederreiter,
// Section 2.4; its factorization is Theorem 2.47(ii)), give roots zeta + zeta^-1 of psi_n.  These are d
// distinct values, because zeta^a + zeta^-a = zeta^b + zeta^-b means
// (zeta^a - zeta^b)(1 - zeta^-(a + b)) = 0, that is zeta^b = zeta^(+-a), and
// zeta != zeta^-1 for n >= 3; so psi_n modulo p is their product and is
// squarefree.  Frobenius sends zeta + zeta^-1 to zeta^p + zeta^-p, which
// equals it exactly when p = +-1 mod n, for every zeta at once.  So psi_n
// modulo p splits into distinct linear factors exactly when p = +-1 mod n;
// in field terms, p splits completely in the maximal real subfield of
// Q(zeta_n), the fixed field of complex conjugation (-1 mod n), exactly
// when its Frobenius p mod n lies in {+-1} (Washington, Theorem 2.13, with
// the Galois correspondence).  The same derivation gives the
// closed forms in zeta.cpp (bf_linear_residue_degree_count_from_defining_
// polynomial_ui) and relation_candidate.cpp (add_next_split_prime).
bool cyclotomic_defining_polynomial_splits(
        bool& splits,
        const CyclotomicDefiningPolynomial& polynomial,
        ulong prime) noexcept {
    const bool real = polynomial.cyclotomic_index == 0;
    const ulong n = real ? polynomial.real_cyclotomic_index
                         : polynomial.cyclotomic_index;
    if (n == 0 || prime < 2 || n % prime == 0) {
        return false;
    }
    const ulong residue = prime % n;
    splits = real ? residue == 1 || residue == n - 1 : residue == 1 % n;
    return true;
}

bool proven_root_of_unity_bound(ulong& bound,
                                const NumberField& field,
                                bool use_cyclotomic_shortcut) noexcept {
    flint::FmpzPoly polynomial;
    flint::Fmpz scale;
    if (!field.is_defined() ||
        !monic_integral_defining_poly(polynomial, scale, field)) {
        return false;
    }
    return use_cyclotomic_shortcut
            ? proven_root_bound(bound, polynomial)
            : good_prime_reduced_root_bound(bound, polynomial);
}

RootsOfUnityCacheCounters roots_of_unity_cache_counters() noexcept {
    return roots_of_unity_counters_tls;
}

void clear_roots_of_unity_cache() noexcept {
    roots_of_unity_cache_tls.entries.clear();
    roots_of_unity_cache_tls.next_replacement = 0;
}

bool roots_of_unity_for_bound(flint::FmpzRef order,
                              Element& generator,
                              const NumberField& field,
                              ulong bound) noexcept {
    if (!field.is_defined() || !detail::ensure_parent(generator, field)) {
        return false;
    }
    flint::FmpzPoly polynomial;
    flint::Fmpz scale;
    if (!monic_integral_defining_poly(polynomial, scale, field)) {
        return false;
    }

    // Guard the precondition: `bound` must be a multiple of the proven
    // root bound (w itself on a cyclotomic model, else the reduced good-prime
    // bound), hence of w.  Without it a proper divisor of w
    // (bound 6 for Q(zeta_9)) would pass the exact-order check and be
    // published as w.
    ulong proven = 0;
    if (bound == 0 || !proven_root_bound(proven, polynomial) ||
        bound % proven != 0) {
        return false;
    }

    flint::Fmpz tmp_order;
    Element tmp_generator(field);
    if (!tmp_generator.is_defined() ||
        !search_roots_for_bound(flint::FmpzRef(tmp_order), tmp_generator,
                                field, polynomial, scale, bound)) {
        return false;
    }
    if (!generator.set(tmp_generator)) {
        return false;
    }
    fmpz_set(order.raw(), tmp_order.raw());
    return true;
}

}  // namespace detail

}  // namespace silex
