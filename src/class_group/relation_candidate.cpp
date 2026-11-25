#include <silex/class_group.hpp>

#include <silex/embedding.hpp>
#include <silex/order_element.hpp>
#include <silex/relation.hpp>

#include "class_group_certification_internal.hpp"
#include "relation_admission_cache_internal.hpp"
#include "relation_candidate_internal.hpp"
#include "relation_search_internal.hpp"
#include "../order/order_internal.hpp"
#include "../order_unit/class_unit_transaction_internal.hpp"
#include "../relation/relation_internal.hpp"
#include "../unit/unit_internal.hpp"

#include <silex/flint/acb_vec.hpp>
#include <silex/flint/arb.hpp>
#include <silex/flint/arb_mat.hpp>
#include <silex/flint/nmod_poly_factor.hpp>

#include <flint/acb.h>
#include <flint/arb_fmpz_poly.h>
#include <flint/arb_mat.h>
#include <flint/fmpz_mat.h>
#include <flint/fmpz_vec.h>
#include <flint/mag.h>
#include <flint/ulong_extras.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

namespace silex {
namespace detail::relation_search {

namespace {

// Measured speed threshold, not from a source, and revisable: below this
// degree the per-row cost of the exact prefilter resultants is a few
// milliseconds on the grh corpus, so the split-prime search does not pay
// for itself; those fields keep fmpz_poly_resultant only.  Either path
// gives the same exact resultant, so the value never depends on it.
constexpr slong kSplitPrimeResultantMinDegree = 16;

// Split primes are taken from [2^27, 2^28).  For p < 2^28,
// 255 * (p - 1)^2 < 2^64, so up to 255 products of reduced residues
// accumulate in one word before a reduction.
constexpr ulong kSplitPrimeSearchStart = UWORD(1) << 27;
constexpr ulong kSplitPrimeSearchEnd = UWORD(1) << 28;
constexpr slong kSplitPrimeDotChunk = 255;

// By Chebotarev, primes splitting completely in f have density
// 1/|Gal(f)| <= 1/deg(f).  The search stops once
// kSplitPrimeSearchFactor * deg(f) primes per split prime found (plus one)
// have been tested, which bounds the work spent on fields where such
// primes are rare.  Stopping only routes candidates to the exact
// fmpz_poly_resultant.
constexpr slong kSplitPrimeSearchFactor = 4;
// Measured speed threshold, not from a source, and revisable: at most this
// many split primes are kept; candidates whose bound needs more fall back
// to the exact fmpz_poly_resultant.
constexpr std::size_t kMaxSplitPrimes = 64;

// Precisions of the root enclosures and of the Gram matrix and Cholesky
// checks behind the T2 bound.  Numerical choices, not from a source: when
// they are too low for a field, the Cholesky checks fail and the bound
// stays at trace(G), which is still certified.
constexpr slong kT2BoundRootPrecision = 32;
constexpr slong kT2BoundPrecision = 64;
// Power-iteration steps for the estimate of lambda_max(G) and the relative
// margin 2^-7 added to it before the Cholesky check; the search stops once
// the certified upper end is within a factor 1 + 2^-6 of the lower end, or
// after kT2BoundBisectionSteps checks.  A factor 1 + 2^-6 in lambda costs at
// most n / 2 * log2(1 + 2^-6) < n / 87 bits of the resultant bound.
constexpr int kT2BoundPowerSteps = 32;
constexpr slong kT2BoundMarginExponent = -7;
constexpr slong kT2BoundStopExponent = -6;
constexpr int kT2BoundBisectionSteps = 12;

// Approximates lambda_max(G) 2^-scale_exponent by power iteration in double
// precision on the midpoints of G 2^-scale_exponent (Golub and Van Loan,
// Matrix Computations, Section 8.2.1: the Rayleigh quotient of the iterate
// converges to the largest eigenvalue of a symmetric positive semidefinite
// matrix).  Only an estimate: it picks the first lambda to certify.
double t2_gram_power_estimate(const arb_mat_t gram,
                              slong degree,
                              slong scale_exponent) noexcept {
    const auto n = static_cast<std::size_t>(degree);
    std::vector<double> matrix(n * n);
    flint::Arf scaled;
    for (slong j = 0; j < degree; ++j) {
        for (slong k = 0; k < degree; ++k) {
            arf_mul_2exp_si(scaled.raw(),
                            arb_midref(arb_mat_entry(gram, j, k)),
                            -scale_exponent);
            matrix[static_cast<std::size_t>(j) * n +
                   static_cast<std::size_t>(k)] =
                    arf_get_d(scaled.raw(), ARF_RND_NEAR);
        }
    }
    // A fixed pseudo-random start, so the estimate is deterministic and the
    // start is not orthogonal to the top eigenspace in structured cases
    // (the all-ones vector is an eigenvector of Phi_p's G for eigenvalue 1).
    std::vector<double> vector(n);
    std::vector<double> image(n);
    ulong state = 1;
    for (std::size_t j = 0; j < n; ++j) {
        state = state * UWORD(6364136223846793005) +
                UWORD(1442695040888963407);
        vector[j] = 0.5 + static_cast<double>(state >> 11) * 0x1p-53;
    }
    double estimate = 0.0;
    for (int step = 0; step < kT2BoundPowerSteps; ++step) {
        double vector_norm = 0.0;
        double rayleigh = 0.0;
        double image_norm = 0.0;
        for (std::size_t j = 0; j < n; ++j) {
            double sum = 0.0;
            for (std::size_t k = 0; k < n; ++k) {
                sum += matrix[j * n + k] * vector[k];
            }
            image[j] = sum;
            vector_norm += vector[j] * vector[j];
            rayleigh += vector[j] * sum;
            image_norm += sum * sum;
        }
        if (!(vector_norm > 0.0) || !(image_norm > 0.0)) {
            return 0.0;
        }
        estimate = rayleigh / vector_norm;
        const double inverse = 1.0 / std::sqrt(image_norm);
        for (std::size_t j = 0; j < n; ++j) {
            vector[j] = image[j] * inverse;
        }
    }
    return estimate;
}

// Returns whether lambda I - G is certainly positive definite, which gives
// lambda_max(G) < lambda for the symmetric matrix G inside the balls.
bool t2_gram_bound_certified(flint::ArbMat& shifted,
                             flint::ArbMat& cholesky,
                             const arb_mat_t gram,
                             const arf_t lambda,
                             slong degree) noexcept {
    arb_mat_neg(shifted.raw(), gram);
    for (slong j = 0; j < degree; ++j) {
        arb_add_arf(arb_mat_entry(shifted.raw(), j, j),
                    arb_mat_entry(shifted.raw(), j, j), lambda,
                    kT2BoundPrecision);
    }
    return arb_mat_cho(cholesky.raw(), shifted.raw(), kT2BoundPrecision) != 0;
}

// Sets out to a certified upper bound for lambda_max(G) / n, where
// G[j][k] = Re sum_i r_i^j conj(r_i)^k over the n complex roots r_i of the
// squarefree f, so that T2(a) = a^T G a for the coefficient vector of a.
// G = A^T A + B^T B with A = Re(r_i^j) and B = Im(r_i^j) is positive
// semidefinite, so lambda_max(G) <= trace(G); each smaller lambda for which
// FLINT arb_mat_cho certifies lambda I - G positive definite gives
// lambda_max(G) < lambda.  The first lambda tried is the power-iteration
// estimate plus a margin; a geometric bisection between the lower end (the
// largest diagonal entry or the estimate) and the certified upper end
// follows only while they are far apart.  Returns false when no finite
// bound is found.
bool certified_t2_ratio_bound(flint::Arf& out,
                              const fmpz_poly_struct* field_polynomial,
                              slong degree) noexcept {
    const slong prec = kT2BoundPrecision;
    if (degree <= 0 || fmpz_poly_is_squarefree(field_polynomial) == 0) {
        return false;
    }
    // lambda_max(G) >= G[j][j] = sum_i |r_i|^(2j) >= |p_(2j)|, the exact
    // power sums of the monic f.  When some |p_(2j)| >= n ||f||_2^2, then
    // lambda / n >= ||f||_2^2 and the real-valued T2 bound is never below
    // the real-valued Hadamard bound, so the roots are not computed.  (The
    // rounded bit counts can still differ by a few bits; that costs speed
    // only.)
    {
        flint::FmpzPoly power_sums;
        flint::Fmpz field_norm_squared;
        flint::Fmpz threshold;
        fmpz_poly_power_sums(power_sums.raw(), field_polynomial,
                             2 * degree - 1);
        _fmpz_vec_dot(field_norm_squared.raw(), field_polynomial->coeffs,
                      field_polynomial->coeffs, field_polynomial->length);
        fmpz_mul_si(threshold.raw(), field_norm_squared.raw(), degree);
        for (slong j = 0; 2 * j < power_sums.raw()->length; ++j) {
            if (fmpz_cmpabs(power_sums.raw()->coeffs + 2 * j,
                            threshold.raw()) >= 0) {
                return false;
            }
        }
    }
    flint::AcbVec roots(degree);
    arb_fmpz_poly_complex_roots(roots.data(), field_polynomial, 0,
                                kT2BoundRootPrecision);

    flint::ArbMat real_powers(degree, degree);
    flint::ArbMat imag_powers(degree, degree);
    {
        acb_t power;
        acb_init(power);
        for (slong i = 0; i < degree; ++i) {
            acb_one(power);
            for (slong j = 0; j < degree; ++j) {
                arb_set(arb_mat_entry(real_powers.raw(), i, j),
                        acb_realref(power));
                arb_set(arb_mat_entry(imag_powers.raw(), i, j),
                        acb_imagref(power));
                acb_mul(power, power, roots.data() + i, prec);
            }
        }
        acb_clear(power);
    }
    flint::ArbMat transpose(degree, degree);
    flint::ArbMat gram(degree, degree);
    flint::ArbMat term(degree, degree);
    arb_mat_transpose(transpose.raw(), real_powers.raw());
    arb_mat_mul(gram.raw(), transpose.raw(), real_powers.raw(), prec);
    arb_mat_transpose(transpose.raw(), imag_powers.raw());
    arb_mat_mul(term.raw(), transpose.raw(), imag_powers.raw(), prec);
    arb_mat_add(gram.raw(), gram.raw(), term.raw(), prec);

    flint::Arb trace;
    flint::Arf high;
    flint::Arf low;
    flint::Arf scratch;
    arb_mat_trace(trace.raw(), gram.raw(), prec);
    arb_get_ubound_arf(high.raw(), trace.raw(), prec);
    if (arf_is_finite(high.raw()) == 0 || arf_sgn(high.raw()) <= 0) {
        return false;
    }
    arf_zero(low.raw());
    for (slong j = 0; j < degree; ++j) {
        arb_get_lbound_arf(scratch.raw(), arb_mat_entry(gram.raw(), j, j),
                           prec);
        if (arf_cmp(scratch.raw(), low.raw()) > 0) {
            arf_set(low.raw(), scratch.raw());
        }
    }

    flint::ArbMat shifted(degree, degree);
    flint::ArbMat cholesky(degree, degree);
    if (fmpz_fits_si(ARF_EXPREF(high.raw())) != 0) {
        const slong scale_exponent = fmpz_get_si(ARF_EXPREF(high.raw()));
        const double estimate =
                t2_gram_power_estimate(gram.raw(), degree, scale_exponent);
        if (estimate > 0.0 && estimate <= 1.0) {
            flint::Arf candidate;
            arf_set_d(scratch.raw(), estimate);
            arf_mul_2exp_si(scratch.raw(), scratch.raw(), scale_exponent);
            arf_mul_2exp_si(candidate.raw(), scratch.raw(),
                            kT2BoundMarginExponent);
            arf_add(candidate.raw(), candidate.raw(), scratch.raw(), prec,
                    ARF_RND_UP);
            if (arf_cmp(candidate.raw(), high.raw()) < 0) {
                if (t2_gram_bound_certified(shifted, cholesky, gram.raw(),
                                            candidate.raw(), degree)) {
                    arf_set(high.raw(), candidate.raw());
                    // The estimate only steers the search below.
                    if (arf_cmp(scratch.raw(), low.raw()) > 0) {
                        arf_set(low.raw(), scratch.raw());
                    }
                } else if (arf_cmp(candidate.raw(), low.raw()) > 0) {
                    arf_set(low.raw(), candidate.raw());
                }
            }
        }
    }

    if (arf_sgn(low.raw()) > 0 && arf_is_finite(low.raw()) != 0) {
        flint::Arf middle;
        for (int step = 0; step < kT2BoundBisectionSteps; ++step) {
            arf_mul_2exp_si(scratch.raw(), low.raw(), kT2BoundStopExponent);
            arf_add(scratch.raw(), scratch.raw(), low.raw(), prec,
                    ARF_RND_UP);
            if (arf_cmp(high.raw(), scratch.raw()) <= 0) {
                break;
            }
            arf_mul(middle.raw(), low.raw(), high.raw(), prec, ARF_RND_NEAR);
            arf_sqrt(middle.raw(), middle.raw(), prec, ARF_RND_NEAR);
            if (t2_gram_bound_certified(shifted, cholesky, gram.raw(),
                                        middle.raw(), degree)) {
                arf_set(high.raw(), middle.raw());
            } else {
                arf_set(low.raw(), middle.raw());
            }
        }
    }

    arf_div_ui(out.raw(), high.raw(), static_cast<ulong>(degree), prec,
               ARF_RND_UP);
    return true;
}

// Sets out so that |Res(f, a)| < 2^out, from
// |Res(f, a)|^2 <= (ratio ||a||_2^2)^n with ratio >= lambda_max(G) / n.
// mag_t arithmetic rounds every step upward.  Returns false when the bound
// does not fit a word.
bool t2_resultant_half_bits(flint_bitcnt_t& out,
                            const fmpz_t norm_squared,
                            const arf_t ratio,
                            slong degree) noexcept {
    mag_t bound;
    mag_t factor;
    mag_init(bound);
    mag_init(factor);
    mag_set_fmpz(bound, norm_squared);
    arf_get_mag(factor, ratio);
    mag_mul(bound, bound, factor);
    mag_pow_ui(bound, bound, static_cast<ulong>(degree));
    bool ok = true;
    if (mag_is_zero(bound) != 0) {
        out = 0;
    } else if (mag_is_finite(bound) == 0 ||
               fmpz_fits_si(MAG_EXPREF(bound)) == 0) {
        ok = false;
    } else {
        // bound < 2^exponent: a mag_t is m 2^(e - MAG_BITS) with
        // m < 2^MAG_BITS; the loop only guards that representation.
        slong exponent = fmpz_get_si(MAG_EXPREF(bound));
        while (mag_cmp_2exp_si(bound, exponent) >= 0) {
            ++exponent;
        }
        // |Res|^2 < 2^exponent, so |Res| < 2^ceil(exponent / 2).
        out = exponent <= 0 ? 0
                            : static_cast<flint_bitcnt_t>((exponent + 1) / 2);
    }
    mag_clear(bound);
    mag_clear(factor);
    return ok;
}

// Not from a source, and revisable: the bases a tried for a primitive n-th
// root before a closed-form split prime falls back to the generic test.
// Each try succeeds with probability about phi(n) / (2n) or more, and a
// fallback finds the same split prime, so the cap affects speed only.
constexpr ulong kClosedFormRootAttempts = 64;

// f(x) mod p by Horner's rule on the reduced coefficients c_0, ..., c_n.
ulong evaluate_reduced(const std::vector<ulong>& coefficients,
                       ulong x,
                       nmod_t mod) noexcept {
    ulong value = 0;
    for (std::size_t i = coefficients.size(); i > 0; --i) {
        value = nmod_add(nmod_mul(value, x, mod), coefficients[i - 1], mod);
    }
    return value;
}

// V_e(a) mod p for the Lucas sequence V_0 = 2, V_1 = a,
// V_(k+1) = a V_k - V_(k-1) (P = a, Q = 1), so V_k = alpha^k + alpha^-k
// for a root alpha of x^2 - a x + 1, by the binary ladder on
// (V_k, V_(k+1)) with V_2k = V_k^2 - 2 and V_(2k+1) = V_k V_(k+1) - a
// (Crandall and Pomerance, Prime Numbers: A Computational Perspective,
// 2nd ed., 2005, Section 3.6.1).  e >= 1 and p odd.
ulong lucas_v(ulong a, ulong e, nmod_t mod) noexcept {
    const ulong two = nmod_set_ui(2, mod);
    ulong low = two;
    ulong high = a;
    for (slong bit = static_cast<slong>(FLINT_BIT_COUNT(e)) - 1; bit >= 0;
         --bit) {
        const ulong cross = nmod_sub(nmod_mul(low, high, mod), a, mod);
        if (((e >> bit) & 1) != 0) {
            low = cross;
            high = nmod_sub(nmod_mul(high, high, mod), two, mod);
        } else {
            high = cross;
            low = nmod_sub(nmod_mul(low, low, mod), two, mod);
        }
    }
    return low;
}

}  // namespace

void SplitPrimeResultant::reset(
        const fmpz_poly_struct* monic_field_polynomial) noexcept {
    // Rebuilding the prefilter for the same f keeps the split primes
    // already found and the search state, so the search is not repeated.
    if (enabled && monic_field_polynomial != nullptr &&
        fmpz_poly_equal(field_polynomial.raw(), monic_field_polynomial) !=
                0) {
        return;
    }
    enabled = false;
    search_exhausted = false;
    degree = 0;
    field_norm_squared_bits = 0;
    last_tested_prime = kSplitPrimeSearchStart;
    tested_primes = 0;
    last_prime_count = 0;
    t2_bound_state = T2BoundState::not_computed;
    discriminant_computed = false;
    split_closed_form = SplitClosedForm::not_checked;
    split_closed_form_index = 0;
    closed_form_split_primes = 0;
    moduli.clear();
    crt_prefix_moduli.clear();
    crt_weights.clear();
    crt_inverses.clear();
    root_powers.clear();
    residues.clear();
    // The row values belong to the split primes just dropped.
    for (std::vector<ulong>& values : row_values) {
        values.clear();
    }
    if (monic_field_polynomial == nullptr) {
        return;
    }

    const slong field_degree = fmpz_poly_degree(monic_field_polynomial);
    if (field_degree < kSplitPrimeResultantMinDegree ||
        fmpz_is_one(fmpz_poly_lead(monic_field_polynomial)) == 0) {
        return;
    }

    fmpz_poly_set(field_polynomial.raw(), monic_field_polynomial);
    _fmpz_vec_dot(coordinate_norm_squared.raw(),
                  monic_field_polynomial->coeffs,
                  monic_field_polynomial->coeffs,
                  monic_field_polynomial->length);
    field_norm_squared_bits = fmpz_bits(coordinate_norm_squared.raw());
    degree = field_degree;
    residues.assign(static_cast<std::size_t>(field_degree), 0);
    enabled = true;
}

bool SplitPrimeResultant::add_next_split_prime() noexcept {
    const auto n = static_cast<std::size_t>(degree);
    // The search is deterministic in f.  After a reset with a new f it
    // starts from last_tested_prime = kSplitPrimeSearchStart with no prime
    // tested or found; each step takes the next prime p with n_nextprime,
    // and whether p is kept as a split prime is decided exactly from f and
    // p alone (the closed form and the discriminant screen below skip only
    // primes the generic test rejects, so they change neither the primes
    // kept nor tested_primes); the budget depends only on deg f and the
    // number found.  So every search on an equal f tests the same primes
    // and keeps the same ones, and a search that once ended at its budget
    // with none found ends there again on every later NormPrefilter of the
    // same f.  The memo records that outcome and lets a later evaluator set
    // search_exhausted without testing the primes: it then returns false
    // here and on every later call, as the repeated search would, so the
    // callers fall back to fmpz_poly_resultant for exactly the candidates
    // they would have anyway.  The fields the skipped search would have
    // set (tested_primes, last_tested_prime, the discriminant and the
    // closed form) are read only inside this loop, which no longer runs
    // once search_exhausted is set.
    if (!search_exhausted && moduli.empty() && tested_primes == 0 &&
        search_memo != nullptr &&
        search_memo->contains(field_polynomial.raw())) {
        search_exhausted = true;
        return false;
    }
    while (!search_exhausted) {
        const auto found = static_cast<slong>(moduli.size());
        if (moduli.size() >= kMaxSplitPrimes ||
            tested_primes >=
                    kSplitPrimeSearchFactor * degree * (found + 1)) {
            search_exhausted = true;
            if (found == 0 && search_memo != nullptr) {
                search_memo->record(field_polynomial.raw());
            }
            break;
        }
        const ulong p = n_nextprime(last_tested_prime, 1);
        if (p >= kSplitPrimeSearchEnd) {
            search_exhausted = true;
            break;
        }
        last_tested_prime = p;
        ++tested_primes;

        // Closed form for f = Phi_n or f = psi_n, n < 2^27 <= p, so p does
        // not divide n.  Modulo such p, the roots of Phi_n are the elements
        // of exact order n (the definition of the cyclotomic polynomial
        // Q_n), which all lie in F_p exactly when n | p - 1, so f splits
        // into distinct linear factors exactly when p = 1 mod n (Lidl and Niederreiter, Finite Fields, 2nd ed.,
        // 1997, Theorem 2.47(ii); Washington, Introduction to Cyclotomic
        // Fields, 2nd ed., 1997, Theorem 2.13).  Since
        // x^d psi_n(x + 1/x) = Phi_n(x), d = phi(n) / 2, the roots of psi_n are zeta^k + zeta^-k for zeta
        // of exact order n and k coprime to n, 0 < k < n / 2, distinct for
        // n >= 3.  zeta + zeta^-1 lies in F_p exactly when zeta^p is zeta
        // or zeta^-1, that is when n | p - 1 or n | p + 1, so psi_n splits
        // exactly when p = +-1 mod n.  Other primes fail the generic test
        // below, so skipping them leaves the split primes found, their
        // order and tested_primes unchanged.  The roots are built from a
        // primitive root of unity and checked exactly; if that fails, the
        // generic test decides the prime.
        if (split_closed_form == SplitClosedForm::not_checked) {
            split_closed_form = SplitClosedForm::none;
            const ulong cyclotomic =
                    fmpz_poly_is_cyclotomic(field_polynomial.raw());
            const ulong real_cyclotomic =
                    cyclotomic != 0
                            ? 0
                            : detail::real_cyclotomic_polynomial_index(
                                      field_polynomial.raw());
            if (cyclotomic != 0 && cyclotomic < kSplitPrimeSearchStart) {
                split_closed_form = SplitClosedForm::cyclotomic;
                split_closed_form_index = cyclotomic;
            } else if (real_cyclotomic != 0 &&
                       real_cyclotomic < kSplitPrimeSearchStart) {
                split_closed_form = SplitClosedForm::real_cyclotomic;
                split_closed_form_index = real_cyclotomic;
            }
        }
        if (split_closed_form == SplitClosedForm::cyclotomic ||
            split_closed_form == SplitClosedForm::real_cyclotomic) {
            const ulong residue = p % split_closed_form_index;
            if (residue != 1 &&
                (split_closed_form != SplitClosedForm::real_cyclotomic ||
                 residue != split_closed_form_index - 1)) {
                continue;
            }
            nmod_t mod;
            nmod_init(&mod, p);
            if (add_closed_form_roots(mod)) {
                moduli.push_back(mod);
                ++closed_form_split_primes;
                return true;
            }
        }

        // f splits into distinct linear factors modulo p exactly when
        // f divides x^p - x = prod_{a in F_p} (x - a) in F_p[x] (Fermat).  The
        // roots a_1, ..., a_n of f mod p are then distinct elements of F_p and
        // disc(f) mod p = prod_{i<j} (a_i - a_j)^2 is a nonzero square, so
        // the Jacobi symbol (disc(f) / p) is +1.  Here disc(f) is the
        // discriminant of the monic integer polynomial f itself (FLINT's
        // fmpz_poly_discriminant: (-1)^(n(n-1)/2) Res(f, f') / lc(f) =
        // lc(f)^(2n-2) prod_{i<j} (alpha_i - alpha_j)^2 over the roots
        // alpha_i of f), not the field discriminant; it is a polynomial in
        // the coefficients, so for monic f its reduction mod p is the
        // discriminant of f mod p.  Every odd prime p with
        // (disc(f) / p) = -1, or with p | disc(f) (symbol 0: f mod p has a
        // repeated root, whatever the reason, ramification or an index
        // divisor), therefore fails the test below, and skipping it leaves
        // the split primes found and their order unchanged.  The prime
        // still counts in tested_primes, so the search stops where it did
        // without the screen.  The screen only saves work when disc(f) is
        // not a square: then about half of the tested primes have symbol
        // -1.  The tested primes are odd, as the Jacobi symbol requires.
        if (!discriminant_computed) {
            fmpz_poly_discriminant(discriminant.raw(),
                                   field_polynomial.raw());
            discriminant_computed = true;
        }
        if (n_jacobi_unsigned(fmpz_fdiv_ui(discriminant.raw(), p), p) != 1) {
            continue;
        }

        // deg(f) >= 2 here, so x mod f = x.
        flint::NmodPoly reduced(p);
        flint::NmodPoly reversed_inverse(p);
        flint::NmodPoly frobenius(p);
        fmpz_poly_get_nmod_poly(reduced.raw(), field_polynomial.raw());
        nmod_poly_reverse(reversed_inverse.raw(), reduced.raw(), degree + 1);
        nmod_poly_inv_series(reversed_inverse.raw(), reversed_inverse.raw(),
                             degree + 1);
        nmod_poly_powmod_x_ui_preinv(frobenius.raw(), p, reduced.raw(),
                                     reversed_inverse.raw());
        if (nmod_poly_length(frobenius.raw()) != 2 ||
            nmod_poly_get_coeff_ui(frobenius.raw(), 0) != 0 ||
            nmod_poly_get_coeff_ui(frobenius.raw(), 1) != 1) {
            continue;
        }

        flint::NmodPolyFactor roots;
        nmod_poly_roots(roots.raw(), reduced.raw(), 0);
        if (roots.raw()->num != degree) {
            continue;
        }

        nmod_t mod;
        nmod_init(&mod, p);
        const std::size_t base = root_powers.size();
        root_powers.resize(base + n * n);
        bool linear = true;
        for (std::size_t i = 0; i < n && linear; ++i) {
            const nmod_poly_struct* factor =
                    roots.raw()->p + static_cast<slong>(i);
            if (nmod_poly_length(factor) != 2 ||
                nmod_poly_get_coeff_ui(factor, 1) != 1) {
                linear = false;
                break;
            }
            const ulong root =
                    nmod_neg(nmod_poly_get_coeff_ui(factor, 0), mod);
            ulong power = 1;
            for (std::size_t j = 0; j < n; ++j) {
                root_powers[base + i * n + j] = power;
                power = nmod_mul(power, root, mod);
            }
        }
        if (!linear) {
            root_powers.resize(base);
            continue;
        }
        moduli.push_back(mod);
        return true;
    }
    return false;
}

bool SplitPrimeResultant::add_closed_form_roots(nmod_t mod) noexcept {
    const ulong p = mod.n;
    const ulong index = split_closed_form_index;
    const bool real = split_closed_form == SplitClosedForm::real_cyclotomic;
    const auto n = static_cast<std::size_t>(degree);
    reduced_coefficients.resize(n + 1);
    for (std::size_t i = 0; i <= n; ++i) {
        reduced_coefficients[i] = fmpz_fdiv_ui(
                field_polynomial.raw()->coeffs + static_cast<slong>(i), p);
    }

    // A first root.  When n | p - 1, zeta = a^((p - 1) / n) has exact order
    // n exactly when Phi_n(zeta) = 0, or, for psi_n, when
    // psi_n(zeta + zeta^-1) = 0 (the roots zeta^k + zeta^-k determine
    // zeta^(+-k)).  When n | p + 1 (psi_n only), alpha = (a + sqrt(a^2 - 4)) / 2
    // lies in F_(p^2) with alpha^(p+1) = 1 when a^2 - 4 is not a square, and
    // y = V_e(a) = beta + beta^-1 with beta = alpha^e, e = (p + 1) / n, is a
    // root of psi_n when beta has exact order n.  Every candidate is
    // checked exactly against f, which also rejects the bases a where
    // these conditions fail.
    const bool minus_one = (p - 1) % index != 0;
    const ulong exponent = minus_one ? (p + 1) / index : (p - 1) / index;
    ulong first = 0;
    bool found = false;
    // a = 2 gives alpha = 1, so the n | p + 1 search starts at a = 3.
    const ulong first_base = minus_one ? 3 : 2;
    for (ulong a = first_base; a < first_base + kClosedFormRootAttempts &&
                               !found;
         ++a) {
        ulong candidate = 0;
        if (minus_one) {
            candidate = lucas_v(a, exponent, mod);
        } else {
            candidate = nmod_pow_ui(a, exponent, mod);
            if (real) {
                candidate = nmod_add(candidate, nmod_inv(candidate, mod),
                                     mod);
            }
        }
        if (evaluate_reduced(reduced_coefficients, candidate, mod) == 0) {
            first = candidate;
            found = true;
        }
    }
    if (!found) {
        return false;
    }

    // The roots in increasing k coprime to n: zeta^k, 0 < k < n, for
    // Phi_n, and V_k(y) = beta^k + beta^-k, 0 < k < n / 2, for psi_n
    // (V_0 = 2, V_1 = y, V_(k+1) = y V_k - V_(k-1)).  Each is checked to be
    // a root of f, and the n roots to be distinct, so f = prod (x - r_i)
    // modulo p.
    const std::size_t base = root_powers.size();
    root_powers.resize(base + n * n);
    std::size_t count = 0;
    bool ok = true;
    ulong previous = nmod_set_ui(2, mod);
    ulong current = real ? first : 1;
    const ulong limit = real ? (index + 1) / 2 : index;
    for (ulong k = 1; k < limit && ok; ++k) {
        if (real) {
            if (k > 1) {
                const ulong next = nmod_sub(nmod_mul(first, current, mod),
                                            previous, mod);
                previous = current;
                current = next;
            }
        } else {
            current = nmod_mul(current, first, mod);
        }
        if (n_gcd(k, index) != 1) {
            continue;
        }
        if (count >= n ||
            evaluate_reduced(reduced_coefficients, current, mod) != 0) {
            ok = false;
            break;
        }
        ulong power = 1;
        for (std::size_t j = 0; j < n; ++j) {
            root_powers[base + count * n + j] = power;
            power = nmod_mul(power, current, mod);
        }
        ++count;
    }
    if (ok && count == n) {
        // root_powers[base + i n + 1] is r_i (n >= 2).
        std::vector<ulong> roots(n);
        for (std::size_t i = 0; i < n; ++i) {
            roots[i] = root_powers[base + i * n + 1];
        }
        std::sort(roots.begin(), roots.end());
        ok = std::adjacent_find(roots.begin(), roots.end()) == roots.end();
    }
    if (!ok || count != n) {
        root_powers.resize(base);
        return false;
    }
    return true;
}

ulong split_prime_crt_row(ulong* weights,
                          const nmod_t* moduli,
                          std::size_t index) noexcept {
    const nmod_t mod = moduli[index];
    ulong product = 1;
    for (std::size_t j = 0; j < index; ++j) {
        weights[j] = product;
        ulong reduced = 0;
        NMOD_RED(reduced, moduli[j].n, mod);
        product = nmod_mul(product, reduced, mod);
    }
    // The moduli are distinct primes, so the product is invertible.
    return n_invmod(product, mod.n);
}

// split_prime_crt keeps its digit sums and two-digit products in one word:
// every modulus is below kSplitPrimeSearchEnd <= 2^28 and there are at
// most kMaxSplitPrimes <= 64 of them, so each term is below 2^56 and each
// sum of at most 63 terms is below 2^62.
static_assert(kSplitPrimeSearchEnd <= (UWORD(1) << 28),
              "split_prime_crt word-size bounds need split primes < 2^28");
static_assert(kMaxSplitPrimes <= 64,
              "split_prime_crt word-size bounds need at most 64 split primes");

void split_prime_crt(fmpz_t out,
                     fmpz_t scratch,
                     ulong* digits,
                     const ulong* residues,
                     const nmod_t* moduli,
                     const ulong* weights,
                     const ulong* inverses,
                     std::size_t count,
                     const fmpz_t modulus) noexcept {
    for (std::size_t k = 0; k < count; ++k) {
        const nmod_t mod = moduli[k];
        // d_0 + d_1 m_0 + ... + d_(k - 1) m_0 ... m_(k - 2) mod m_k as a
        // dot product with the weights.  Each term is below 2^56 and
        // k < 64, so the sum is below 2^62 and one reduction suffices.
        const ulong* row = weights + k * (k - 1) / 2;
        ulong sum = 0;
        for (std::size_t j = 0; j < k; ++j) {
            sum += digits[j] * row[j];
        }
        ulong prefix = 0;
        NMOD_RED(prefix, sum, mod);
        digits[k] = nmod_mul(nmod_sub(residues[k], prefix, mod),
                             inverses[k], mod);
    }
    // x = d_0 + m_0 (d_1 + m_1 (d_2 + ...)), so 0 <= x < M, taken two
    // digits per step: d_j + m_j d_(j + 1) and m_j m_(j + 1) are below
    // 2^56.
    std::size_t top = count - 1;
    fmpz_set_ui(out, digits[top]);
    while (top >= 2) {
        const ulong low = moduli[top - 2].n;
        fmpz_mul_ui(out, out, low * moduli[top - 1].n);
        fmpz_add_ui(out, out, digits[top - 2] + low * digits[top - 1]);
        top -= 2;
    }
    if (top == 1) {
        fmpz_mul_ui(out, out, moduli[0].n);
        fmpz_add_ui(out, out, digits[0]);
    }
    // M is odd, so x > M/2 exactly when |x - M| < x.
    fmpz_sub(scratch, out, modulus);
    if (fmpz_cmpabs(scratch, out) < 0) {
        fmpz_swap(out, scratch);
    }
}

void degree_two_resultant(bool& handled,
                          fmpz_t out,
                          const fmpz_poly_struct* f,
                          const fmpz_poly_struct* g) noexcept {
    handled = false;
    if (f == nullptr || g == nullptr || f->length != 3 || g->length > 2) {
        return;
    }
    handled = true;
    if (g->length == 0) {
        fmpz_zero(out);
        return;
    }
    const fmpz* g0 = g->coeffs;
    if (g->length == 1) {
        fmpz_mul(out, g0, g0);
        return;
    }
    const fmpz* g1 = g->coeffs + 1;
    const fmpz* f0 = f->coeffs;
    const fmpz* f1 = f->coeffs + 1;
    const fmpz* f2 = f->coeffs + 2;
    // g0 (f2 g0 - f1 g1) + (f0 g1) g1.
    flint::Fmpz t;
    fmpz_mul(t.raw(), f2, g0);
    fmpz_submul(t.raw(), f1, g1);
    fmpz_mul(out, t.raw(), g0);
    fmpz_mul(t.raw(), f0, g1);
    fmpz_addmul(out, t.raw(), g1);
}

void degree_three_resultant(bool& handled,
                            fmpz_t out,
                            const fmpz_poly_struct* f,
                            const fmpz_poly_struct* g) noexcept {
    handled = false;
    if (f == nullptr || g == nullptr || f->length != 4 ||
        fmpz_is_one(f->coeffs + 3) == 0 || g->length > 3) {
        return;
    }
    handled = true;
    if (g->length == 0) {
        fmpz_zero(out);
        return;
    }
    // Missing coefficients of g are 0; a zero fmpz is the word 0.
    const fmpz zero = 0;
    const fmpz* g0 = g->coeffs;
    const fmpz* g1 = g->length > 1 ? g->coeffs + 1 : &zero;
    const fmpz* g2 = g->length > 2 ? g->coeffs + 2 : &zero;
    const fmpz* f0 = f->coeffs;
    const fmpz* f1 = f->coeffs + 1;
    const fmpz* f2 = f->coeffs + 2;
    // Columns of the multiplication matrix of g(theta) in the basis
    // 1, theta, theta^2, with theta^3 = -f0 - f1 theta - f2 theta^2:
    //   v0 = g = (g0, g1, g2),
    //   v1 = theta v0 = (-f0 g2, g0 - f1 g2, g1 - f2 g2),
    //   v2 = theta v1 = (-f0 v1_2, v1_0 - f1 v1_2, v1_1 - f2 v1_2).
    // The determinant is v0 . (v1 x v2).
    flint::Fmpz v10;
    flint::Fmpz v11;
    flint::Fmpz v12;
    flint::Fmpz v20;
    flint::Fmpz v21;
    flint::Fmpz v22;
    flint::Fmpz t;
    fmpz_mul(v10.raw(), f0, g2);
    fmpz_neg(v10.raw(), v10.raw());
    fmpz_set(v11.raw(), g0);
    fmpz_submul(v11.raw(), f1, g2);
    fmpz_set(v12.raw(), g1);
    fmpz_submul(v12.raw(), f2, g2);
    fmpz_mul(v20.raw(), f0, v12.raw());
    fmpz_neg(v20.raw(), v20.raw());
    fmpz_set(v21.raw(), v10.raw());
    fmpz_submul(v21.raw(), f1, v12.raw());
    fmpz_set(v22.raw(), v11.raw());
    fmpz_submul(v22.raw(), f2, v12.raw());
    // g0 (v11 v22 - v12 v21)
    fmpz_mul(t.raw(), v11.raw(), v22.raw());
    fmpz_submul(t.raw(), v12.raw(), v21.raw());
    fmpz_mul(out, g0, t.raw());
    // + g1 (v12 v20 - v10 v22)
    fmpz_mul(t.raw(), v12.raw(), v20.raw());
    fmpz_submul(t.raw(), v10.raw(), v22.raw());
    fmpz_addmul(out, g1, t.raw());
    // + g2 (v10 v21 - v11 v20)
    fmpz_mul(t.raw(), v10.raw(), v21.raw());
    fmpz_submul(t.raw(), v11.raw(), v20.raw());
    fmpz_addmul(out, g2, t.raw());
}

namespace {

// a(r) mod p = sum_j r^j a_j for the powers r^j of one root and the
// residues a_j mod p, j < length.  Each product is below 2^56 (p < 2^28),
// so a chunk of kSplitPrimeDotChunk of them fits in one word.
ulong split_prime_root_evaluation(const ulong* powers,
                                  const ulong* residues,
                                  std::size_t length,
                                  nmod_t mod) noexcept {
    ulong evaluation = 0;
    for (std::size_t start = 0; start < length;
         start += static_cast<std::size_t>(kSplitPrimeDotChunk)) {
        std::size_t end =
                start + static_cast<std::size_t>(kSplitPrimeDotChunk);
        if (end > length) {
            end = length;
        }
        ulong accumulator = 0;
        for (std::size_t j = start; j < end; ++j) {
            accumulator += powers[j] * residues[j];
        }
        evaluation = nmod_add(evaluation,
                              n_mod2_preinv(accumulator, mod.n, mod.ninv),
                              mod);
    }
    return evaluation;
}

}  // namespace

void SplitPrimeResultant::bind_row_basis(
        const fmpz_mat_struct* basis) noexcept {
    row_basis = basis;
    const std::size_t rows =
            basis == nullptr ? 0
                             : static_cast<std::size_t>(fmpz_mat_nrows(basis));
    if (row_values.size() < rows) {
        row_values.resize(rows);
    }
    for (std::vector<ulong>& values : row_values) {
        values.clear();
    }
    row_value_fills = 0;
    clear_row_combination();
}

void SplitPrimeResultant::set_row_combination(slong left,
                                              slong right,
                                              slong sign) noexcept {
    row_candidate_set = true;
    row_candidate_left = left;
    row_candidate_right = right;
    row_candidate_sign = sign;
}

void SplitPrimeResultant::clear_row_combination() noexcept {
    row_candidate_set = false;
    row_candidate_left = -1;
    row_candidate_right = -1;
    row_candidate_sign = 0;
}

bool SplitPrimeResultant::row_combination_matches(
        const fmpz_poly_struct* coordinate_polynomial) noexcept {
    if (!row_candidate_set || row_basis == nullptr ||
        fmpz_mat_ncols(row_basis) != degree) {
        return false;
    }
    const slong rows = fmpz_mat_nrows(row_basis);
    const slong left = row_candidate_left;
    const slong right = row_candidate_right;
    if (left < 0 || left >= rows ||
        static_cast<std::size_t>(rows) > row_values.size() ||
        (right >= 0 && (right >= rows || (row_candidate_sign != 1 &&
                                          row_candidate_sign != -1)))) {
        return false;
    }
    // The polynomial is the described combination, coefficient by
    // coefficient, so the row values evaluate exactly this polynomial.
    for (slong j = 0; j < degree; ++j) {
        const fmpz* expected = fmpz_mat_entry(row_basis, left, j);
        if (right >= 0) {
            if (row_candidate_sign > 0) {
                fmpz_add(row_scratch.raw(), expected,
                         fmpz_mat_entry(row_basis, right, j));
            } else {
                fmpz_sub(row_scratch.raw(), expected,
                         fmpz_mat_entry(row_basis, right, j));
            }
            expected = row_scratch.raw();
        }
        if (j < coordinate_polynomial->length) {
            if (fmpz_equal(expected, coordinate_polynomial->coeffs + j) ==
                0) {
                return false;
            }
        } else if (fmpz_is_zero(expected) == 0) {
            return false;
        }
    }
    return true;
}

const ulong* SplitPrimeResultant::row_values_at(
        slong row,
        std::size_t prime_index) noexcept {
    const auto n = static_cast<std::size_t>(degree);
    std::vector<ulong>& values = row_values[static_cast<std::size_t>(row)];
    // Primes are filled in order; a call reaches prime k only after it
    // has used primes 0, ..., k - 1.
    while (values.size() < (prime_index + 1) * n) {
        const std::size_t prime = values.size() / n;
        const nmod_t mod = moduli[prime];
        for (std::size_t j = 0; j < n; ++j) {
            residues[j] = fmpz_fdiv_ui(
                    fmpz_mat_entry(row_basis, row, static_cast<slong>(j)),
                    mod.n);
        }
        const ulong* powers = root_powers.data() + prime * n * n;
        const std::size_t base = values.size();
        values.resize(base + n);
        for (std::size_t i = 0; i < n; ++i) {
            values[base + i] = split_prime_root_evaluation(
                    powers + i * n, residues.data(), n, mod);
        }
        ++row_value_fills;
    }
    return values.data() + prime_index * n;
}

void SplitPrimeResultant::resultant(
        bool& handled,
        fmpz_t out,
        const fmpz_poly_struct* coordinate_polynomial) noexcept {
    handled = false;
    last_used_row_values = false;
    // The row description applies to this call only.
    const bool row_described = row_candidate_set;
    const slong row_left = row_candidate_left;
    const slong row_right = row_candidate_right;
    const slong row_sign = row_candidate_sign;
    if (!enabled || coordinate_polynomial == nullptr) {
        clear_row_combination();
        return;
    }
    const bool use_rows =
            row_described && row_combination_matches(coordinate_polynomial);
    clear_row_combination();
    const slong length = coordinate_polynomial->length;
    if (length <= 0 || length > degree) {
        return;
    }

    // Hadamard bound on the Sylvester matrix:
    // |Res(f, a)| <= ||f||_2^(len(a) - 1) ||a||_2^deg(f) < 2^half_bits.
    _fmpz_vec_dot(coordinate_norm_squared.raw(),
                  coordinate_polynomial->coeffs,
                  coordinate_polynomial->coeffs, length);
    const flint_bitcnt_t doubled_bits =
            static_cast<flint_bitcnt_t>(length - 1) *
                    field_norm_squared_bits +
            static_cast<flint_bitcnt_t>(degree) *
                    fmpz_bits(coordinate_norm_squared.raw());
    flint_bitcnt_t half_bits = (doubled_bits + 1) / 2;
    // The T2 bound, when smaller (see SplitPrimeResultant).  It is set up
    // only once a split prime exists, so fields without one never pay
    // for it; the loop below needs that first prime anyway.
    if (moduli.empty() && !add_next_split_prime()) {
        return;
    }
    if (t2_bound_state == T2BoundState::not_computed) {
        t2_bound_state = certified_t2_ratio_bound(t2_ratio_bound,
                                                  field_polynomial.raw(),
                                                  degree)
                                 ? T2BoundState::available
                                 : T2BoundState::unavailable;
    }
    flint_bitcnt_t t2_half_bits = 0;
    if (t2_bound_state == T2BoundState::available &&
        t2_resultant_half_bits(t2_half_bits, coordinate_norm_squared.raw(),
                               t2_ratio_bound.raw(), degree) &&
        t2_half_bits < half_bits) {
        half_bits = t2_half_bits;
    }
    // The symmetric residue is the integer once the modulus exceeds twice
    // the bound: fmpz_bits(modulus) >= half_bits + 2 gives
    // modulus >= 2^(half_bits + 1).
    const flint_bitcnt_t modulus_bits = half_bits + 2;

    const auto n = static_cast<std::size_t>(degree);
    const auto used_length = static_cast<std::size_t>(length);
    if (crt_prefix_moduli.empty()) {
        crt_prefix_moduli.reserve(kMaxSplitPrimes + 1);
        crt_prefix_moduli.emplace_back();
        fmpz_one(crt_prefix_moduli.back().raw());
    }
    fmpz_zero(out);
    std::size_t used = 0;
    while (fmpz_bits(crt_prefix_moduli[used].raw()) < modulus_bits) {
        if (used == moduli.size() && !add_next_split_prime()) {
            return;
        }
        const nmod_t mod = moduli[used];

        // Res(f, a) = prod_i a(r_i) mod p for monic f = prod_i (x - r_i).
        ulong value = 1;
        if (use_rows) {
            row_values_at(row_left, used);
            if (row_right >= 0) {
                row_values_at(row_right, used);
            }
            const ulong* left_values =
                    row_values[static_cast<std::size_t>(row_left)].data() +
                    used * n;
            const ulong* right_values =
                    row_right < 0
                            ? nullptr
                            : row_values[static_cast<std::size_t>(row_right)]
                                              .data() +
                                      used * n;
            for (std::size_t i = 0; i < n && value != 0; ++i) {
                ulong evaluation = left_values[i];
                if (right_values != nullptr) {
                    evaluation = row_sign > 0
                                         ? nmod_add(evaluation,
                                                    right_values[i], mod)
                                         : nmod_sub(evaluation,
                                                    right_values[i], mod);
                }
                value = nmod_mul(value, evaluation, mod);
            }
        } else {
            const ulong* powers = root_powers.data() + used * n * n;
            for (std::size_t j = 0; j < used_length; ++j) {
                residues[j] = fmpz_fdiv_ui(
                        coordinate_polynomial->coeffs + static_cast<slong>(j),
                        mod.n);
            }
            for (std::size_t i = 0; i < n && value != 0; ++i) {
                value = nmod_mul(value,
                                 split_prime_root_evaluation(
                                         powers + i * n, residues.data(),
                                         used_length, mod),
                                 mod);
            }
        }

        if (crt_residues.size() == used) {
            crt_residues.push_back(0);
            crt_digits.push_back(0);
        }
        crt_residues[used] = value;
        if (crt_inverses.size() == used) {
            crt_weights.resize(used * (used + 1) / 2);
            crt_inverses.push_back(split_prime_crt_row(
                    crt_weights.data() + used * (used - 1) / 2,
                    moduli.data(), used));
            crt_prefix_moduli.emplace_back();
            fmpz_mul_ui(crt_prefix_moduli.back().raw(),
                        crt_prefix_moduli[used].raw(), mod.n);
        }
        ++used;
    }
    split_prime_crt(out, crt_scratch.raw(), crt_digits.data(),
                    crt_residues.data(), moduli.data(), crt_weights.data(),
                    crt_inverses.data(), used,
                    crt_prefix_moduli[used].raw());
    last_prime_count = static_cast<slong>(used);
    last_used_row_values = use_rows;
    handled = true;
}

bool OrderCoordinateElementConversion::reset(
        const Order& next_order) noexcept {
    if (next_order.parent() == nullptr || next_order.degree() <= 0) {
        return false;
    }

    const slong degree = next_order.degree();
    flint::FmpqMat next_basis(degree, degree);
    flint::FmpqMat next_power_row(1, degree);
    if (!next_order.get_basis(flint::FmpqMatRef(next_basis))) {
        return false;
    }

    // The coordinates of 1 let coordinates_are_scalar decide the scalar
    // check of try_coordinate_candidate_den without building the element.
    // They are left unset (0 x 0) on the equation order, whose scalar check
    // reads the coordinates directly, and when they cannot be computed; the
    // candidate then builds the element for the check as before.
    flint::FmpzMat next_one_coordinates(0, 0);
    if (!next_order.is_equation_order()) {
        // The order basis is a Q-basis of the field, so the coordinates of
        // 1 are unique: e_0 when the first basis element is 1, and
        // otherwise those OrderElement computes.
        bool first_is_one =
                fmpq_is_one(fmpq_mat_entry(next_basis.raw(), 0, 0)) != 0;
        for (slong col = 1; first_is_one && col < degree; ++col) {
            first_is_one =
                    fmpq_is_zero(fmpq_mat_entry(next_basis.raw(), 0, col)) !=
                    0;
        }
        flint::FmpzMat coordinates(1, degree);
        if (first_is_one) {
            fmpz_one(fmpz_mat_entry(coordinates.raw(), 0, 0));
            next_one_coordinates = std::move(coordinates);
        } else {
            OrderElement one(next_order);
            if (one.is_defined() && one.one() &&
                one.get_coordinates(flint::FmpzMatRef(coordinates))) {
                next_one_coordinates = std::move(coordinates);
            }
        }
    }

    order = &next_order;
    basis = std::move(next_basis);
    power_row = std::move(next_power_row);
    one_coordinates = std::move(next_one_coordinates);
    return true;
}

bool OrderCoordinateElementConversion::coordinates_are_scalar(
        bool& scalar,
        flint::FmpzMatConstRef coordinates) noexcept {
    scalar = false;
    const fmpz_mat_struct* a = coordinates.raw();
    const fmpz_mat_struct* c = one_coordinates.raw();
    if (order == nullptr || fmpz_mat_nrows(c) != 1 ||
        fmpz_mat_ncols(c) != order->degree() || fmpz_mat_nrows(a) != 1 ||
        fmpz_mat_ncols(a) != order->degree()) {
        return false;
    }
    const slong n = order->degree();
    // The rule of required_prime_witness_prefilter_is_scalar
    // (factor_base_honesty.cpp).  The order basis is a Q-basis of the field
    // and c, the coordinates of 1, is nonzero, so x = (sum a_i w_i) / den
    // lies in Q = Q * 1 exactly when a is a rational multiple of c:
    // a_i c_k = a_k c_i for every i, at one k with c_k != 0.  The zero row
    // counts as scalar, as element_is_scalar_rational counts the zero
    // element.
    slong k = 0;
    while (k < n && fmpz_is_zero(fmpz_mat_entry(c, 0, k)) != 0) {
        ++k;
    }
    if (k == n) {
        return false;
    }
    const fmpz* a_k = fmpz_mat_entry(a, 0, k);
    const fmpz* c_k = fmpz_mat_entry(c, 0, k);
    fmpz* minor = scalar_scratch.raw();
    for (slong i = 0; i < n; ++i) {
        if (i == k) {
            continue;
        }
        fmpz_mul(minor, fmpz_mat_entry(a, 0, i), c_k);
        fmpz_submul(minor, a_k, fmpz_mat_entry(c, 0, i));
        if (fmpz_is_zero(minor) == 0) {
            return true;
        }
    }
    scalar = true;
    return true;
}

bool OrderCoordinateElementConversion::set(
        Element& out,
        flint::FmpzMatConstRef coordinates,
        flint::FmpzConstRef den) noexcept {
    if (order == nullptr || order->parent() == nullptr ||
        out.parent() == nullptr ||
        !out.parent()->has_same_data(*order->parent()) ||
        fmpz_sgn(den.raw()) <= 0 ||
        flint::fmpz_mat_nrows(coordinates) != 1 ||
        flint::fmpz_mat_ncols(coordinates) != order->degree()) {
        return false;
    }

    ::fmpq_mat_mul_r_fmpz_mat(power_row.raw(), coordinates.raw(),
                              basis.raw());
    flint::fmpq_poly_zero(flint::FmpqPolyRef(polynomial));
    for (slong col = 0; col < order->degree(); ++col) {
        flint::fmpq_poly_set_coeff_fmpq(
                flint::FmpqPolyRef(polynomial), col,
                flint::fmpq_mat_entry(
                        flint::FmpqMatConstRef(power_row), 0, col));
    }
    if (fmpz_is_one(den.raw()) == 0) {
        flint::fmpq_poly_scalar_div_fmpz(
                flint::FmpqPolyRef(polynomial),
                flint::FmpqPolyConstRef(polynomial), den);
    }
    return out.set_fmpq_poly(flint::FmpqPolyConstRef(polynomial));
}

void coordinates_from_lattice_combination(
        flint::FmpzMat& out,
        flint::FmpzMatConstRef coefficients,
        flint::FmpzMatConstRef basis) noexcept {
    flint::fmpz_mat_zero(flint::FmpzMatRef(out));

    for (slong i = 0; i < flint::fmpz_mat_nrows(basis); ++i) {
        for (slong j = 0; j < flint::fmpz_mat_ncols(basis); ++j) {
            flint::fmpz_addmul(flint::fmpz_mat_entry(out, 0, j),
                               flint::fmpz_mat_entry(coefficients, 0, i),
                               flint::fmpz_mat_entry(basis, i, j));
        }
    }
}

bool fmpq_poly_to_monic_integral_fmpz_poly(
        flint::FmpzPoly& out,
        const fmpq_poly_t polynomial) noexcept {
    const slong degree = fmpq_poly_degree(polynomial);
    if (degree <= 0) {
        return false;
    }

    flint::Fmpq coefficient;
    fmpq_poly_get_coeff_fmpq(coefficient.raw(), polynomial, degree);
    if (fmpq_is_one(coefficient.raw()) == 0) {
        return false;
    }

    fmpz_poly_zero(out.raw());
    flint::Fmpz integer_coefficient;
    for (slong i = 0; i <= degree; ++i) {
        fmpq_poly_get_coeff_fmpq(coefficient.raw(), polynomial, i);
        if (fmpz_is_one(fmpq_denref(coefficient.raw())) == 0) {
            fmpz_poly_zero(out.raw());
            return false;
        }
        fmpz_set(integer_coefficient.raw(), fmpq_numref(coefficient.raw()));
        fmpz_poly_set_coeff_fmpz(out.raw(), i, integer_coefficient.raw());
    }
    return true;
}

void integral_coordinates_to_polynomial(
        flint::FmpzPoly& out,
        flint::FmpzMatConstRef coordinates) noexcept {
    fmpz_poly_zero(out.raw());
    const slong cols = flint::fmpz_mat_ncols(coordinates);
    for (slong j = 0; j < cols; ++j) {
        fmpz_poly_set_coeff_fmpz(
                out.raw(), j,
                flint::fmpz_mat_entry(coordinates, 0, j).raw());
    }
}

bool build_norm_prefilter(NormPrefilter& out,
                          const FactorBase& base,
                          flint::FmpzConstRef factor_base_bound,
                          bool allow_large_prime,
                          SplitPrimeSearchMemo* split_prime_search_memo)
        noexcept {
    out.valid = false;
    out.split_prime_resultant.search_memo = split_prime_search_memo;
    out.allow_large_prime = allow_large_prime;
    out.rejected_count = 0;
    out.has_equation_order_norm_polynomial = false;
    out.has_order_basis_norm_polynomial = false;
    out.use_arb_coordinate_norm = false;
    out.arb_norm.source = nullptr;
    out.arb_norm.source_precision = 0;
    if (!base.is_defined() || base.length() <= 0) {
        return true;
    }

    const Order* order = base.parent();
    if (order == nullptr) {
        return false;
    }

    flint::fmpz_one(flint::FmpzRef(out.rational_prime_product));
    flint::fmpz_mul(flint::FmpzRef(out.large_prime_norm_bound),
                    factor_base_bound, factor_base_bound);

    flint::Fmpz rational_prime;
    for (slong block = 0; block < base.rational_prime_block_count();
         ++block) {
        slong block_length = 0;
        if (!base.rational_prime_block_data(
                    flint::FmpzRef(rational_prime), block_length, block)) {
            return false;
        }
        if (block_length <= 0) {
            continue;
        }
        flint::fmpz_mul(flint::FmpzRef(out.rational_prime_product),
                        flint::FmpzConstRef(out.rational_prime_product),
                        flint::FmpzConstRef(rational_prime));
    }

    const NumberField* field = order->parent();
    const nf_struct* raw_field = field == nullptr
                                         ? nullptr
                                         : field->raw_flint_field();
    out.has_equation_order_norm_polynomial =
            order->is_equation_order() && raw_field != nullptr &&
            fmpq_poly_to_monic_integral_fmpz_poly(out.field_polynomial,
                                                  raw_field->pol);
    out.split_prime_resultant.reset(
            out.has_equation_order_norm_polynomial
                    ? out.field_polynomial.raw()
                    : nullptr);
    out.use_arb_coordinate_norm = norm_prefilter_prefers_arb_norm(*order);
    out.has_order_basis_norm_polynomial = false;
    if (!order->is_equation_order() && !out.use_arb_coordinate_norm) {
        static_cast<void>(norm_prefilter_enable_order_basis_norm(out, *order));
    }

    out.valid = true;
    return true;
}

namespace {

// The strip loop on words, for gcd > 0 dividing remainder > 0: divide out
// every prime of gcd and return what is left.  Each round divides by gcd,
// gcd^2, gcd^4, ... while they divide, then by the same powers in
// descending order while they divide, so a prime of gcd with exponent e
// goes in about log2(e) divisions instead of e.  Every division is exact
// and by a power of gcd, and gcd = gcd(gcd, remainder) keeps every prime
// of gcd that still divides remainder, so the result is the one the
// divide-by-gcd loop gives: remainder with the primes of gcd removed.
ulong strip_factor_base_gcd_word(ulong remainder, ulong gcd) noexcept {
    constexpr ulong half_word = UWORD(1) << (FLINT_BITS / 2);
    while (gcd != 1) {
        // powers[j] = gcd^(2^j); powers[0..count) were divided out.
        ulong powers[FLINT_BITS / 2];
        int count = 0;
        ulong power = gcd;
        while (remainder % power == 0) {
            remainder /= power;
            powers[count++] = power;
            // power^2 > remainder when power >= 2^(FLINT_BITS / 2), and
            // power >= 2 squares at most FLINT_BITS / 2 times below 2^64.
            if (power >= half_word || power * power > remainder) {
                break;
            }
            power *= power;
        }
        for (int j = count - 1; j >= 0; --j) {
            if (remainder % powers[j] == 0) {
                remainder /= powers[j];
            }
        }
        if (remainder == 1) {
            return 1;
        }
        gcd = n_gcd(gcd, remainder);
    }
    return remainder;
}

}  // namespace

void strip_factor_base_primes(flint::FmpzRef remainder,
                              flint::FmpzRef gcd,
                              flint::FmpzConstRef product) noexcept {
    fmpz_gcd(gcd.raw(), product.raw(), remainder.raw());
    while (!fmpz_is_one(gcd.raw())) {
        fmpz_divexact(remainder.raw(), remainder.raw(), gcd.raw());
        fmpz_gcd(gcd.raw(), gcd.raw(), remainder.raw());
        // Once the remainder is a small fmpz (below 2^(FLINT_BITS - 2)),
        // so is gcd, which divides it: finish the strip on words.
        if (!COEFF_IS_MPZ(*remainder.raw())) {
            fmpz_set_ui(remainder.raw(),
                        strip_factor_base_gcd_word(
                                fmpz_get_ui(remainder.raw()),
                                fmpz_get_ui(gcd.raw())));
            return;
        }
    }
}

ulong strip_factor_base_primes_word(ulong remainder,
                                    flint::FmpzConstRef product) noexcept {
    // gcd(product, n) = gcd(product mod n, n), and n_gcd(0, n) = n.  The
    // loop then runs on the same integers as the fmpz form.
    return strip_factor_base_gcd_word(
            remainder,
            n_gcd(fmpz_fdiv_ui(product.raw(), remainder), remainder));
}

bool norm_prefilter_accepts_current_norm(
        bool& accepts,
        NormPrefilter& prefilter,
        const DiagnosticsContext* diagnostics) noexcept {
    accepts = true;
    if (!flint::fmpz_is_one(flint::fmpq_den_ref(
                flint::FmpqConstRef(prefilter.norm_scratch)))) {
        return true;
    }

    flint::fmpz_abs(flint::FmpzRef(prefilter.norm_remainder),
                    flint::fmpq_num_ref(
                            flint::FmpqConstRef(prefilter.norm_scratch)));
    if (flint::fmpz_cmp_ui(
                flint::FmpzConstRef(prefilter.norm_remainder), 1) <= 0) {
        return true;
    }

    {
        SILEX_PROFILE_SCOPE(
                diagnostics, DiagnosticsModule::class_group,
                "class_group.coordinate_candidate_prefilter.factor_base_gcd");
        // Norms below 2^(FLINT_BITS - 1) take the word form; larger ones
        // keep the fmpz form.  Both leave the same remainder.
        if (fmpz_bits(prefilter.norm_remainder.raw()) < FLINT_BITS) {
            const ulong remainder = strip_factor_base_primes_word(
                    fmpz_get_ui(prefilter.norm_remainder.raw()),
                    flint::FmpzConstRef(prefilter.rational_prime_product));
            if (remainder == 1) {
                return true;
            }
            fmpz_set_ui(prefilter.norm_remainder.raw(), remainder);
        } else {
            strip_factor_base_primes(
                    flint::FmpzRef(prefilter.norm_remainder),
                    flint::FmpzRef(prefilter.norm_gcd),
                    flint::FmpzConstRef(prefilter.rational_prime_product));
        }
    }

    if (flint::fmpz_is_one(flint::FmpzConstRef(prefilter.norm_remainder))) {
        return true;
    }
    if (prefilter.allow_large_prime) {
        SILEX_PROFILE_SCOPE(
                diagnostics, DiagnosticsModule::class_group,
                "class_group.coordinate_candidate_prefilter.large_prime_screen");
        if (flint::fmpz_cmp(flint::FmpzConstRef(prefilter.norm_remainder),
                            flint::FmpzConstRef(
                                    prefilter.large_prime_norm_bound)) <= 0 &&
            flint::fmpz_is_prime(
                    flint::FmpzConstRef(prefilter.norm_remainder))) {
            return true;
        }
    }

    accepts = false;
    ++prefilter.rejected_count;
    return true;
}

bool norm_prefilter_accepts(bool& accepts,
                            NormPrefilter* prefilter,
                            const Element& alpha,
                            const DiagnosticsContext* diagnostics) noexcept {
    accepts = true;
    if (prefilter == nullptr || !prefilter->valid) {
        return true;
    }

    {
        SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                            "class_group.coordinate_candidate_prefilter.norm");
        if (!alpha.norm(flint::FmpqRef(prefilter->norm_scratch))) {
            return false;
        }
    }
    return norm_prefilter_accepts_current_norm(accepts, *prefilter,
                                               diagnostics);
}

bool norm_prefilter_prefers_arb_norm(const Order& order) noexcept {
    constexpr slong kMinDegree = 8;
    constexpr slong kMinCoefficientBits = 8;
    if (!order.is_defined() || order.degree() < kMinDegree) {
        return false;
    }
    const NumberField* field = order.parent();
    const nf_struct* raw_field =
            field == nullptr ? nullptr : field->raw_flint_field();
    if (raw_field == nullptr) {
        return false;
    }
    const fmpq_poly_struct* polynomial = raw_field->pol;
    const slong bits = _fmpz_vec_max_bits(polynomial->coeffs,
                                          polynomial->length);
    return FLINT_ABS(bits) >= kMinCoefficientBits;
}

void weighted_rows_unique_integral_norm(
        bool& unique,
        flint::FmpzRef out,
        ArbCoordinateNorm& scratch,
        flint::ArbMatConstRef rows,
        slong r1,
        slong r2,
        flint::FmpzMatConstRef coordinates,
        slong precision) noexcept {
    unique = false;
    const slong n = r1 + 2 * r2;
    const arb_mat_struct* matrix = rows.raw();
    if (r1 < 0 || r2 < 0 || n <= 0 || arb_mat_nrows(matrix) != n ||
        arb_mat_ncols(matrix) != n ||
        flint::fmpz_mat_nrows(coordinates) != 1 ||
        flint::fmpz_mat_ncols(coordinates) != n) {
        return;
    }
    if (arb_mat_nrows(scratch.coordinates.raw()) != 1 ||
        arb_mat_ncols(scratch.coordinates.raw()) != n) {
        scratch.coordinates = flint::ArbMat(1, n);
    }
    arb_ptr values = arb_mat_entry(scratch.coordinates.raw(), 0, 0);
    for (slong i = 0; i < n; ++i) {
        arb_set_fmpz(values + i,
                     flint::fmpz_mat_entry(coordinates, 0, i).raw());
    }
    // Column j of coordinates * rows is the weighted embedding j of alpha.
    arb_struct* re = scratch.real_part.raw();
    arb_struct* im = scratch.imaginary_part.raw();
    arb_struct* product = scratch.product.raw();
    const slong stride = matrix->stride;
    arb_one(product);
    for (slong j = 0; j < r1; ++j) {
        arb_dot(re, nullptr, 0, values, 1, arb_mat_entry(matrix, 0, j),
                stride, n, precision);
        arb_mul(product, product, re, precision);
    }
    for (slong k = 0; k < r2; ++k) {
        const slong column = r1 + 2 * k;
        arb_dot(re, nullptr, 0, values, 1, arb_mat_entry(matrix, 0, column),
                stride, n, precision);
        arb_dot(im, nullptr, 0, values, 1,
                arb_mat_entry(matrix, 0, column + 1), stride, n, precision);
        arb_sqr(re, re, precision);
        arb_sqr(im, im, precision);
        arb_add(re, re, im, precision);
        arb_mul(product, product, re, precision);
    }
    // Each weighted pair gave 2 |sigma(alpha)|^2; the scaling is exact.
    arb_mul_2exp_si(product, product, -r2);
    unique = arb_get_unique_fmpz(out.raw(), product) != 0;
}

void norm_prefilter_arb_coordinate_norm(
        bool& handled,
        NormPrefilter& prefilter,
        const Order& order,
        flint::FmpzMatConstRef coordinates,
        flint::FmpzConstRef den,
        const DiagnosticsContext* diagnostics) noexcept {
    handled = false;
    if (!prefilter.valid || !prefilter.use_arb_coordinate_norm ||
        !flint::fmpz_is_one(den)) {
        return;
    }
    SILEX_PROFILE_SCOPE(
            diagnostics, DiagnosticsModule::class_group,
            "class_group.coordinate_candidate_prefilter.arb_norm");
    slong source_precision = 0;
    const flint::ArbMat* source =
            OrderAccess::cached_minkowski_embedding_rows(source_precision,
                                                         order);
    const EmbeddingContext* embeddings =
            OrderAccess::minkowski_embedding_context(order);
    const slong n = order.degree();
    if (source == nullptr || embeddings == nullptr ||
        !embeddings->is_defined() || embeddings->degree() != n) {
        SILEX_PROFILE_EVENT(
                diagnostics, DiagnosticsModule::class_group,
                "class_group.coordinate_candidate_prefilter.arb_norm.no_rows");
        return;
    }
    ArbCoordinateNorm& arb_norm = prefilter.arb_norm;
    if (arb_norm.source != source ||
        arb_norm.source_precision != source_precision ||
        arb_mat_nrows(arb_norm.rows.raw()) != n) {
        // Rounding keeps a certified enclosure of every entry.
        arb_norm.rows = flint::ArbMat(n, n);
        for (slong i = 0; i < n; ++i) {
            for (slong j = 0; j < n; ++j) {
                arb_set_round(arb_mat_entry(arb_norm.rows.raw(), i, j),
                              arb_mat_entry(source->raw(), i, j),
                              kArbCoordinateNormRowPrecision);
            }
        }
        arb_norm.source = source;
        arb_norm.source_precision = source_precision;
    }
    const Signature signature = embeddings->signature();
    bool unique = false;
    weighted_rows_unique_integral_norm(
            unique, flint::FmpzRef(prefilter.norm_resultant_scratch),
            arb_norm, flint::ArbMatConstRef(arb_norm.rows), signature.r1(),
            signature.r2(), coordinates, kArbCoordinateNormPrecision);
    if (!unique) {
        SILEX_PROFILE_EVENT(
                diagnostics, DiagnosticsModule::class_group,
                "class_group.coordinate_candidate_prefilter.arb_norm.ambiguous");
        return;
    }
    flint::fmpq_set_fmpz(flint::FmpqRef(prefilter.norm_scratch),
                         flint::FmpzConstRef(prefilter.norm_resultant_scratch));
    handled = true;
}

bool norm_prefilter_accepts_integral_equation_coordinates(
        bool& handled,
        bool& accepts,
        NormPrefilter* prefilter,
        flint::FmpzMatConstRef coordinates,
        flint::FmpzConstRef den,
        const DiagnosticsContext* diagnostics) noexcept {
    handled = false;
    accepts = true;
    if (prefilter == nullptr || !prefilter->valid ||
        !prefilter->has_equation_order_norm_polynomial ||
        fmpz_is_one(den.raw()) == 0 ||
        flint::fmpz_mat_nrows(coordinates) != 1) {
        return true;
    }
    if (flint::fmpz_mat_ncols(coordinates) !=
        fmpz_poly_degree(prefilter->field_polynomial.raw())) {
        return true;
    }

    {
        SILEX_PROFILE_SCOPE(
                diagnostics, DiagnosticsModule::class_group,
                "class_group.coordinate_candidate_prefilter.coordinate_norm");
        integral_coordinates_to_polynomial(prefilter->coordinate_polynomial,
                                           coordinates);
        // Quadratic fields: the closed-form Sylvester determinant.
        bool resultant_handled = false;
        degree_two_resultant(resultant_handled,
                             prefilter->norm_resultant_scratch.raw(),
                             prefilter->field_polynomial.raw(),
                             prefilter->coordinate_polynomial.raw());
        // Cubic fields: the closed-form multiplication-matrix determinant.
        if (!resultant_handled) {
            degree_three_resultant(resultant_handled,
                                   prefilter->norm_resultant_scratch.raw(),
                                   prefilter->field_polynomial.raw(),
                                   prefilter->coordinate_polynomial.raw());
        }
        if (!resultant_handled) {
            prefilter->split_prime_resultant.resultant(
                    resultant_handled,
                    prefilter->norm_resultant_scratch.raw(),
                    prefilter->coordinate_polynomial.raw());
        }
        if (!resultant_handled) {
            fmpz_poly_resultant(prefilter->norm_resultant_scratch.raw(),
                                prefilter->field_polynomial.raw(),
                                prefilter->coordinate_polynomial.raw());
        }
        flint::fmpq_set_fmpz(
                flint::FmpqRef(prefilter->norm_scratch),
                flint::FmpzConstRef(prefilter->norm_resultant_scratch));
    }
    handled = true;
    return norm_prefilter_accepts_current_norm(accepts, *prefilter,
                                               diagnostics);
}

bool norm_prefilter_enable_order_basis_norm(NormPrefilter& prefilter,
                                            const Order& order) noexcept {
    prefilter.has_order_basis_norm_polynomial = false;
    const slong n = order.degree();
    const NumberField* field = order.parent();
    const nf_struct* raw_field =
            field == nullptr ? nullptr : field->raw_flint_field();
    const flint::FmpqMat* basis = OrderAccess::basis(order);
    if (n <= 0 || raw_field == nullptr || basis == nullptr ||
        fmpq_mat_nrows(basis->raw()) != n ||
        fmpq_mat_ncols(basis->raw()) != n ||
        !fmpq_poly_to_monic_integral_fmpz_poly(prefilter.field_polynomial,
                                               raw_field->pol) ||
        fmpz_poly_degree(prefilter.field_polynomial.raw()) != n) {
        return false;
    }
    // D = the least common denominator of the basis entries, and
    // numerators = D * basis exactly.
    prefilter.order_basis_numerators = flint::FmpzMat(n, n);
    fmpq_mat_get_fmpz_mat_matwise(prefilter.order_basis_numerators.raw(),
                                  prefilter.order_basis_denominator.raw(),
                                  basis->raw());
    fmpz_pow_ui(prefilter.order_basis_norm_denominator.raw(),
                prefilter.order_basis_denominator.raw(),
                static_cast<ulong>(n));
    prefilter.has_order_basis_norm_polynomial = true;
    return true;
}

void norm_prefilter_order_basis_norm(
        bool& handled,
        NormPrefilter& prefilter,
        flint::FmpzMatConstRef coordinates,
        flint::FmpzConstRef den,
        const DiagnosticsContext* diagnostics) noexcept {
    handled = false;
    const fmpz_mat_struct* numerators =
            prefilter.order_basis_numerators.raw();
    const slong n = fmpz_mat_nrows(numerators);
    if (!prefilter.valid || !prefilter.has_order_basis_norm_polynomial ||
        fmpz_is_one(den.raw()) == 0 ||
        flint::fmpz_mat_nrows(coordinates) != 1 ||
        flint::fmpz_mat_ncols(coordinates) != n) {
        return;
    }
    SILEX_PROFILE_SCOPE(
            diagnostics, DiagnosticsModule::class_group,
            "class_group.coordinate_candidate_prefilter.order_basis_norm");
    // Why this is the norm Element::norm gives.  The order's basis element
    // w_i is row i of the basis matrix in the power basis 1, theta, ...,
    // theta^(n-1) (the multiply OrderElement::set_coordinates does), and
    // that matrix is numerators / D.  So the candidate alpha = sum_i c_i w_i
    // is a(theta) / D with a = sum_j (sum_i c_i numerators[i][j]) x^j, an
    // integral polynomial of degree < n.  For the monic defining
    // polynomial f, N(a(theta)) = prod_k a(theta_k) = Res(f, a) over the
    // roots theta_k of f (Cohen, GTM 138, Proposition 4.3.4), and the norm
    // is multiplicative with N(D) = D^n, so N(alpha) = Res(f, a) / D^n,
    // the same rational number nf_elem_norm returns for alpha.  The
    // smoothness screen then sees the same norm and accepts or rejects
    // exactly as it does after Element::norm.
    fmpz_poly_struct* a = prefilter.coordinate_polynomial.raw();
    fmpz_poly_fit_length(a, n);
    for (slong j = 0; j < n; ++j) {
        fmpz_zero(a->coeffs + j);
        for (slong i = 0; i < n; ++i) {
            fmpz_addmul(a->coeffs + j,
                        flint::fmpz_mat_entry(coordinates, 0, i).raw(),
                        fmpz_mat_entry(numerators, i, j));
        }
    }
    _fmpz_poly_set_length(a, n);
    _fmpz_poly_normalise(a);
    // Quadratic fields: the closed-form Sylvester determinant.
    bool resultant_handled = false;
    degree_two_resultant(resultant_handled,
                         prefilter.norm_resultant_scratch.raw(),
                         prefilter.field_polynomial.raw(), a);
    // Cubic fields: the closed-form multiplication-matrix determinant.
    if (!resultant_handled) {
        degree_three_resultant(resultant_handled,
                               prefilter.norm_resultant_scratch.raw(),
                               prefilter.field_polynomial.raw(), a);
    }
    if (!resultant_handled) {
        fmpz_poly_resultant(prefilter.norm_resultant_scratch.raw(),
                            prefilter.field_polynomial.raw(), a);
    }
    fmpq_set_fmpz_frac(prefilter.norm_scratch.raw(),
                       prefilter.norm_resultant_scratch.raw(),
                       prefilter.order_basis_norm_denominator.raw());
    handled = true;
}

bool element_from_order_basis_polynomial(Element& out,
                                         NormPrefilter& prefilter) noexcept {
    if (!out.is_defined() || !prefilter.has_order_basis_norm_polynomial) {
        return false;
    }
    // a(theta) / D with the a and D of norm_prefilter_order_basis_norm:
    // the rational coefficients coordinates * basis that
    // element_from_order_coordinates_den sets, in canonical form.
    fmpq_poly_struct* polynomial =
            prefilter.order_basis_element_polynomial.raw();
    fmpq_poly_set_fmpz_poly(polynomial,
                            prefilter.coordinate_polynomial.raw());
    fmpq_poly_scalar_div_fmpz(polynomial, polynomial,
                              prefilter.order_basis_denominator.raw());
    return out.set_fmpq_poly(flint::FmpqPolyConstRef(
            prefilter.order_basis_element_polynomial));
}

namespace {

// True when the relation just stored in `context` is left out of the
// relation cap max_relations (ClassGroupRelationSearchAccess::
// capped_relation_count), and then counted there: a relation stored while
// the relation rank, `rank_before` before it, was below the generator count
// and that did not raise the rank, while the context's limit allows
// (ClassGroupContextStorage::rank_neutral_relation_limit; nonzero only on
// the grh small-field attempt).  The reference applies its relation count
// 2 KC + 2 RU + RELSUP (buch2.c 2.17.3, Buchall_param, line 3905) to the
// small-norm search only, and counts every stored relation there
// (cache.last - cache.base), including the rank-neutral ones add_rel_i
// keeps through relsup or as random relations (lines 2349-2356).  It then
// keeps asking for relations until `need` is 0: full relation rank
// (line 4047), full unit rank (RU-1-zc, line 4061), and the compute_R
// check (`need` is set back to 1 when a pass adds no relation, line 4112,
// or compute_R returns fupb_RELAT, line 4125).  Silex keeps the count as
// the attempt's relation budget (grh_small_field_relation_budget) but, as
// its own choice, spends it only on relations that raise the rank or come
// at full rank.  The limit keeps the number of stored relations of the
// attempt bounded.
bool relation_left_out_of_cap(ClassGroupContext& context,
                              slong rank_before) noexcept {
    if (rank_before >= context.generator_count() ||
        context.relation_rank() != rank_before) {
        return false;
    }
    return detail::ClassGroupRelationSearchAccess::
            note_uncapped_rank_neutral_relation(context);
}

}  // namespace

bool try_generator_relation(ClassGroupContext& context,
                            const Element& alpha,
                            const fmpq* known_norm,
                            const fmpz_mat_struct* known_integral_coordinates,
                            const flint::FmpzPoly*
                                    known_integral_coordinate_polynomial,
                            ClassGroupRelationSource source,
                            slong& accepted_relations,
                            bool& partial_throttle_exit,
                            bool& relation_appended,
                            bool galois_image) noexcept {
    const slong relation_count_before = context.relation_count();
    const slong rank_before = context.relation_rank();
    bool candidate_partial_throttle = false;
    relation_appended = false;
    bool ok = false;
    if (known_norm != nullptr && known_integral_coordinates != nullptr) {
        // reference Rel_add.jl and reference factorgen keep the exact norm/factor data
        // produced during admission.  Keep this prefilter data on the same
        // private path instead of reconstructing it for relation materialization.
        ok = detail::ClassGroupRelationSearchAccess::
                try_append_integral_generator_relation(
                        context, candidate_partial_throttle, alpha,
                        flint::FmpzMatConstRef(known_integral_coordinates),
                        flint::FmpqConstRef(known_norm),
                        known_integral_coordinate_polynomial, source);
    } else if (known_norm != nullptr) {
        ok = detail::ClassGroupRelationSearchAccess::
                try_append_generator_relation_with_norm(
                        context, candidate_partial_throttle, alpha,
                        flint::FmpqConstRef(known_norm), source);
    } else {
        ok = context.try_append_generator_relation(
                candidate_partial_throttle, alpha, source);
    }
    if (!ok) {
        return false;
    }
    if (context.relation_count() > relation_count_before) {
        // A Galois image is already left out of the cap as an image
        // (galois_image_relations), so it is never also counted here.
        if (galois_image ||
            !relation_left_out_of_cap(context, rank_before)) {
            ++accepted_relations;
        }
        relation_appended = true;
    }
    if (candidate_partial_throttle &&
        source == ClassGroupRelationSource::Search) {
        partial_throttle_exit = true;
    }
    return true;
}

bool element_from_order_coordinates_den(
        Element& out,
        const Order& order,
        flint::FmpzMatConstRef coordinates,
        flint::FmpzConstRef den) noexcept {
    if (out.parent() == nullptr || order.parent() == nullptr ||
        !out.parent()->has_same_data(*order.parent()) ||
        fmpz_sgn(den.raw()) <= 0) {
        return false;
    }

    OrderElement order_element(order);
    Element candidate(*order.parent());
    if (!order_element.is_defined() || !candidate.is_defined() ||
        !order_element.set_coordinates(coordinates) ||
        !order_element.get_element(candidate)) {
        return false;
    }

    if (fmpz_is_one(den.raw()) == 0) {
        flint::FmpqPoly polynomial;
        if (!candidate.get_fmpq_poly(flint::FmpqPolyRef(polynomial))) {
            return false;
        }
        flint::fmpq_poly_scalar_div_fmpz(
                polynomial, polynomial, den);
        if (!candidate.set_fmpq_poly(flint::FmpqPolyConstRef(polynomial))) {
            return false;
        }
    }

    out.swap(candidate);
    return true;
}

bool element_is_scalar_rational(bool& scalar, const Element& element) noexcept {
    scalar = false;
    flint::FmpqPoly polynomial;
    if (!element.get_fmpq_poly(flint::FmpqPolyRef(polynomial))) {
        return false;
    }

    scalar = flint::fmpq_poly_degree(
                     flint::FmpqPolyConstRef(polynomial)) <= 0;
    return true;
}

bool reduced_basis_first_row_is_scalar_rational(
        bool& scalar,
        const Order& order,
        flint::FmpzMatConstRef basis) noexcept {
    scalar = false;
    const NumberField* field = order.parent();
    const slong degree = order.degree();
    if (field == nullptr || degree <= 0 ||
        flint::fmpz_mat_nrows(basis) != degree ||
        flint::fmpz_mat_ncols(basis) != degree) {
        return false;
    }

    flint::FmpzMat row(1, degree);
    for (slong j = 0; j < degree; ++j) {
        flint::fmpz_set(flint::fmpz_mat_entry(row, 0, j),
                        flint::fmpz_mat_entry(basis, 0, j));
    }

    flint::Fmpz denominator;
    flint::fmpz_one(flint::FmpzRef(denominator));
    Element element(*field);
    return element.is_defined() &&
           element_from_order_coordinates_den(
                   element, order, flint::FmpzMatConstRef(row),
                   flint::FmpzConstRef(denominator)) &&
           element_is_scalar_rational(scalar, element);
}

namespace {

// Modular rank state of the relation module for the Galois-image step.
// With an admission cache (the port of the reference relation cache) it is
// the cache's own `missing` and `relation_surplus` (the reference
// cache->missing and cache->relsup, buch2.c add_rel_i, lines 2284-2376);
// otherwise it is the rank of the generator relation module (reference
// ModuleCtx Mp) against the factor-base length.
struct ModularRankState {
    slong rank = 0;
    slong missing = 0;
    slong relation_surplus = 0;
};

ModularRankState modular_rank_state(
        const ClassGroupContext& context,
        const detail::RelationAdmissionCache* admission_cache) noexcept {
    ModularRankState state;
    if (admission_cache != nullptr) {
        state.missing = admission_cache->missing;
        state.relation_surplus = admission_cache->relation_surplus;
        return state;
    }
    state.rank =
            detail::ClassGroupRelationSearchAccess::relation_module_rank(
                    context);
    const slong generators = context.generator_count();
    state.missing = state.rank < generators ? generators - state.rank : 0;
    return state;
}

// True when a stored relation raised the modular rank between `before` and
// `after`.
bool modular_rank_raised(const ModularRankState& before,
                         const ModularRankState& after) noexcept {
    return after.missing < before.missing || after.rank > before.rank;
}

// Reference add_rel_i returns k > 0 for a stored relation that raised the
// modular rank, for every stored relation once the rank is full
// (cache->missing == 0, buch2.c:2350), and for a dependent relation stored
// under the surplus allowance (cache->relsup > 0, lines 2357-2361); a
// dependent relation stored only because it came from rnd_rel returns 0.
// Reference add_rel (lines 2380-2410) tries the images of exactly those
// relations.
bool relation_gets_galois_images(const ModularRankState& before,
                                 const ModularRankState& after) noexcept {
    return before.missing == 0 || modular_rank_raised(before, after) ||
           after.relation_surplus < before.relation_surplus;
}

// The cyclotomic automorphism data of `context` for `order`, built on first
// use (prepare_cyclotomic_galois_images) and kept until the order changes.
// When an exact construction step fails the data is left unavailable, so
// the search adds no images and keeps its ordinary path.  Returns nullptr
// only when the context storage is unavailable.
detail::CyclotomicGaloisImages* prepared_cyclotomic_galois_images(
        ClassGroupContext& context,
        const Order& order) noexcept {
    detail::CyclotomicGaloisImages* images =
            detail::ClassGroupRelationSearchAccess::cyclotomic_galois_images(
                    context);
    if (images == nullptr) {
        return nullptr;
    }
    if (!images->initialized ||
        !same_order_parent(&images->order, &order)) {
        if (!detail::prepare_cyclotomic_galois_images(*images, order)) {
            SILEX_LOG(context.diagnostics(), DiagnosticsModule::class_group,
                      LogLevel::detail,
                      "cyclotomic Galois image setup failed");
            images->clear();
            images->order = order;
            images->initialized = true;
        }
    }
    return images;
}

// True when `order` is a field defined by exactly Phi_n or psi_n with its
// automorphism data available, and the field degree and factor-base bound
// pass detail::capped_galois_images_selected for that field, or a field of
// degree at least detail::kCappedFieldAutomorphismImageMinDegree defined
// by neither on which the automorphism finder
// (detail::prepare_field_automorphism_images) finds an automorphism, with
// the field degree and factor-base bound passing the Phi_n limits of
// detail::capped_galois_images_selected and every rational-prime block of
// the factor base complete: the fields that get the capped image rule
// below galois_image_min_degree.  The gate is tested first, so a field it
// excludes builds no automorphism data.  On a field the finder
// handles, its order bound (the reference's _order_bound) stops at the
// first prime that brings it to 1, so a field without automorphisms
// usually pays for a discriminant and a few root counts modulo p, once per
// factor base, and the finder's lifting runs only on a field whose bound
// exceeds 1.
bool capped_cyclotomic_image_field(ClassGroupContext& context,
                                   const Order& order) noexcept {
    const flint::FmpzConstRef bound =
            detail::ClassGroupRelationSearchAccess::factor_base_build_bound(
                    context);
    // The psi_n degree limit is the smaller one, so a field this excludes
    // is excluded as Phi_n and as psi_n.
    if (!detail::capped_galois_images_selected(order.degree(), bound)) {
        return false;
    }
    const bool real_subfield_selected =
            detail::capped_galois_images_selected(order.degree(), bound,
                                                  true);
    detail::CyclotomicGaloisImages* images =
            detail::ClassGroupRelationSearchAccess::cyclotomic_galois_images(
                    context);
    if (images == nullptr) {
        return false;
    }
    if (!images->initialized ||
        !same_order_parent(&images->order, &order)) {
        // Below the crossover a field not defined by exactly Phi_n or psi_n
        // of degree below kCappedFieldAutomorphismImageMinDegree, and a
        // psi_n field the gate excludes, is recorded as having no images,
        // without building its automorphism data.  A field of at least
        // that degree defined by neither gets the automorphism finder's
        // data instead, recorded the same way when it finds none.  The
        // record lasts as long as the factor base: build_factor_base
        // starts a new context storage.
        ulong n = 0;
        const NumberField* field = order.parent();
        bool admitted = false;
        bool finder_field = false;
        if (field != nullptr && detail::cyclotomic_field_index(n, *field)) {
            if (n != 0) {
                admitted = true;
            } else if (detail::real_cyclotomic_defining_polynomial_index(
                               *field) != 0) {
                admitted = real_subfield_selected;
            } else {
                finder_field = order.degree() >=
                        detail::kCappedFieldAutomorphismImageMinDegree;
            }
        }
        if (finder_field) {
            // The image step adds no image on a base that is not complete
            // (add_cyclotomic_galois_image_relations), so on such a base
            // the field is recorded as having none without running the
            // finder, as the small-field retry does not run there either.
            const FactorBase* base = context.factor_base();
            bool stable = false;
            if (base == nullptr ||
                !detail::factor_base_rational_prime_blocks_complete(stable,
                                                                    *base) ||
                !stable) {
                images->clear();
                images->order = order;
                images->initialized = true;
                return false;
            }
            if (!detail::prepare_field_automorphism_images(*images, order)) {
                SILEX_LOG(context.diagnostics(),
                          DiagnosticsModule::class_group, LogLevel::detail,
                          "field automorphism image setup failed");
                images->clear();
                images->order = order;
                images->initialized = true;
            }
            return images->available;
        }
        if (!admitted) {
            images->clear();
            images->order = order;
            images->initialized = true;
            return false;
        }
    }
    images = prepared_cyclotomic_galois_images(context, order);
    return images != nullptr && images->available &&
           (!images->real_subfield || real_subfield_selected);
}

// Tries sigma_k(alpha) for every automorphism sigma_k of a field defined by
// exactly Phi_n or psi_n, where alpha (order coordinates `coordinates` /
// den) has just given a relation for which reference add_rel_i returned
// k > 0 (see relation_gets_galois_images).  Each image goes through
// try_coordinate_candidate_den, so it is factored and admitted exactly like
// a searched candidate; it uses its own candidate counter and no
// factor-attempt budget, so images do not consume the search budget.  Each
// image is kept as reference add_rel_i keeps a relation with m = NULL
// (buch2.c:2350-2351): before full modular rank only when it raises the
// rank (the admission cache also applies its surplus allowance; the
// generator path has none and skips dependent rows), and at full rank
// whenever it is not already known (already_known, line 2294).
//
// On the generator path the images form one batch: an image runs no
// presentation publication or row-module checkpoint of its own (the caller
// publishes once after the batch), and images are left out of the relation
// cap max_relations.  Every stored image is counted in
// ClassGroupContextStorage::galois_image_relations.  From
// galois_image_min_degree on, an image stored without raising the rank is
// also counted in galois_image_kernel_relations, which the relation-search
// goals leave out of the kernel-unit target (only on the routes that read
// these counters; other readers of the plain counts include images).
//
// Below galois_image_min_degree the step runs only when `capped` is set: a
// field defined by exactly Phi_n or psi_n, or one of degree at least
// detail::kCappedFieldAutomorphismImageMinDegree with automorphisms found
// by the finder (or, with small_field_images, a field with automorphisms on
// the grh small-field retry), that passes
// detail::capped_galois_images_selected.  There a kernel image does count
// toward the kernel-unit target (it is counted in
// galois_image_capped_kernel_relations instead), and within one relation
// round kernel images stop once the round's relation target plus |G| - 1
// of them are stored (the cap of galois_image_round_kernel_limit).  The
// cap and the gate are Silex's own rules, set by measurement, not taken
// from the references.
//
// The admission cache path (the port of the reference relation cache)
// keeps the reference behaviour: each image counts toward the cache's
// relation target and the loop stops when that target is met.  Its images
// are counted in the same counters (under the capped rule, kernel images in
// galois_image_capped_kernel_relations, and the round cap applies), so the
// later cap and kernel-unit target treat them as on the generator path.
//
// Does nothing unless the field is exactly Phi_n or psi_n (degree at least
// 4), or has automorphisms found by the internal finder (the
// capped_cyclotomic_image_field data at degree at least
// detail::kCappedFieldAutomorphismImageMinDegree, or small_field_images on
// the grh small-field retry), and every rational-prime block of the factor
// base is complete, which makes the base Galois-stable.
bool add_cyclotomic_galois_image_relations(
        ClassGroupContext& context,
        const Order& order,
        flint::FmpzMatConstRef coordinates,
        flint::FmpzConstRef den,
        NormPrefilter* norm_prefilter,
        ClassGroupRelationSource source,
        slong target_relation_kernel_units,
        slong max_candidates,
        slong max_relations,
        slong& accepted_relations,
        CertificationMode requested_certification,
        bool& goal_reached,
        detail::RelationAdmissionCache* admission_cache,
        Relation* admission_scratch,
        OrderCoordinateElementConversion* coordinate_conversion,
        bool admission_scratch_base_verified,
        bool capped,
        detail::CyclotomicGaloisImages* small_field_images) noexcept {
    const DiagnosticsContext* diagnostics = context.diagnostics();
    detail::CyclotomicGaloisImages* images =
            small_field_images != nullptr
                    ? small_field_images
                    : prepared_cyclotomic_galois_images(context, order);
    if (images == nullptr) {
        return false;
    }
    if (!images->available) {
        return true;
    }

    const FactorBase* base = context.factor_base();
    bool stable = false;
    if (base == nullptr ||
        !detail::factor_base_rational_prime_blocks_complete(stable,
                                                            *base)) {
        return false;
    }
    if (!stable) {
        return true;
    }

    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                        "class_group.galois_image_relations");
    using Access = detail::ClassGroupRelationSearchAccess;
    const bool batch = admission_cache == nullptr;
    // On the generator path images are left out of the relation cap: they
    // run against a local count with no cap, and set no goal.
    slong image_accepted_relations = 0;
    bool image_goal_reached = false;
    const slong image_count =
            static_cast<slong>(images->image_matrices.size());
    // Capped rule: within one relation round, kernel images stop once
    // need + |G| - 1 of them are stored, need being the round's relation
    // target (ClassGroupContextStorage::galois_image_round_kernel_limit).
    // This cap is Silex's own rule, set by measurement; the reference
    // relation cache is never this tight.
    const slong round_limit =
            Access::galois_image_round_kernel_limit(context);
    const slong kernel_image_cap =
            round_limit < 0 || round_limit > WORD_MAX - image_count
                    ? WORD_MAX
                    : round_limit + image_count;
    flint::FmpzMat image(0, 0);
    for (slong i = 0; i < image_count; ++i) {
        if (!batch &&
            (goal_reached || accepted_relations >= max_relations)) {
            break;
        }
        if (!detail::cyclotomic_galois_image_coordinates(
                    image, *images, i, coordinates)) {
            return false;
        }
        const slong relations_before = context.relation_count();
        const ModularRankState rank_before =
                modular_rank_state(context, admission_cache);
        // At full rank every remaining image would be a kernel image.
        if (capped && rank_before.missing == 0 &&
            Access::galois_image_capped_kernel_relations(context) >=
                    kernel_image_cap) {
            break;
        }
        slong image_candidates = 0;
        bool image_partial_throttle = false;
        ++images->image_candidates;
        SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::class_group,
                            "class_group.galois_image_candidate");
        // The admission cache admits the image as a non-random relation,
        // which is reference add_rel_i with m = NULL.  The generator path
        // skips dependent rows before full rank and keeps every new row at
        // full rank.
        const Access::GeneratorRelationPolicyScope image_policy(
                context,
                rank_before.missing > 0
                        ? Access::DependentRelationPolicy::skip
                        : Access::DependentRelationPolicy::keep_nonduplicate);
        if (!try_coordinate_candidate_den(
                    context, order, image, den, norm_prefilter, source,
                    target_relation_kernel_units, max_candidates,
                    batch ? WORD_MAX : max_relations, image_candidates,
                    batch ? image_accepted_relations : accepted_relations,
                    requested_certification,
                    batch ? image_goal_reached : goal_reached,
                    image_partial_throttle, admission_cache,
                    false, nullptr, 0, nullptr,
                    admission_scratch, coordinate_conversion,
                    admission_scratch_base_verified, true)) {
            return false;
        }
        if (context.relation_count() > relations_before) {
            ++images->image_relations;
            SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::class_group,
                                "class_group.galois_image_relation");
            const bool kernel = !modular_rank_raised(
                    rank_before,
                    modular_rank_state(context, admission_cache));
            if (kernel) {
                SILEX_PROFILE_EVENT(
                        diagnostics, DiagnosticsModule::class_group,
                        "class_group.galois_image_kernel_relation");
            }
            Access::note_galois_image_relation(context, kernel, capped);
        }
    }
    return true;
}

}  // namespace

bool try_coordinate_candidate_den(ClassGroupContext& context,
                                  const Order& order,
                                  flint::FmpzMat& coordinates,
                                  flint::FmpzConstRef den,
                                  NormPrefilter* norm_prefilter,
                                  ClassGroupRelationSource source,
                                  slong target_relation_kernel_units,
                                  slong max_candidates,
                                  slong max_relations,
                                  slong& candidates_tried,
                                  slong& accepted_relations,
                                  CertificationMode requested_certification,
                                  bool& goal_reached,
                                  bool& partial_throttle_exit,
                                  detail::RelationAdmissionCache* admission_cache,
                                  bool random_relation,
                                  slong* factor_attempts,
                                  slong max_factor_attempts,
                                  bool* factor_attempt_limit_reached,
                                  Relation* admission_scratch,
                                  OrderCoordinateElementConversion*
                                          coordinate_conversion,
                                  bool admission_scratch_base_verified,
                                  bool galois_image)
        noexcept {
    const DiagnosticsContext* diagnostics = context.diagnostics();
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                        "class_group.coordinate_candidate");
    if (candidates_tried >= max_candidates ||
        accepted_relations >= max_relations) {
        return true;
    }

    bool scalar_check_done = false;
    if (admission_cache != nullptr && order.is_equation_order() &&
        flint::fmpz_mat_nrows(flint::FmpzMatConstRef(coordinates)) == 1 &&
        flint::fmpz_mat_ncols(flint::FmpzMatConstRef(coordinates)) ==
                order.degree()) {
        bool scalar = true;
        for (slong col = 1; col < order.degree(); ++col) {
            if (!flint::fmpz_is_zero(
                        flint::fmpz_mat_entry(coordinates, 0, col))) {
                scalar = false;
                break;
            }
        }
        scalar_check_done = true;
        if (scalar) {
            return true;
        }
    }

    Element alpha(*order.parent());
    bool alpha_ready = false;
    // Set once the order-basis coordinate norm has left this candidate's
    // a(theta) / D in the prefilter (norm_prefilter_order_basis_norm); the
    // element is then read from it instead of converting the coordinates.
    bool order_basis_polynomial_ready = false;
    auto ensure_alpha = [&]() noexcept -> bool {
        if (alpha_ready) {
            return true;
        }
        SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                            "class_group.coordinate_candidate_element");
        const bool converted =
                alpha.is_defined() &&
                (order_basis_polynomial_ready
                         ? element_from_order_basis_polynomial(
                                   alpha, *norm_prefilter)
                         : coordinate_conversion == nullptr
                         ? element_from_order_coordinates_den(
                                   alpha, order,
                                   flint::FmpzMatConstRef(coordinates), den)
                         : coordinate_conversion->set(
                                   alpha,
                                   flint::FmpzMatConstRef(coordinates), den));
        if (!converted) {
            SILEX_LOG(diagnostics, DiagnosticsModule::class_group,
                      LogLevel::detail,
                      "coordinate candidate conversion failed");
            return false;
        }
        alpha_ready = true;
        return true;
    };

    // On other orders the coordinates of 1 decide the same scalar check
    // without the element (coordinates_are_scalar), so a candidate the norm
    // prefilter rejects is never converted.  It is used only where set
    // succeeds on the candidate (alpha is defined, the conversion is for
    // this order, the denominator is positive, and coordinates_are_scalar
    // checks the shape), so skipping the conversion here skips no failure.
    if (admission_cache != nullptr && !scalar_check_done &&
        alpha.is_defined() && coordinate_conversion != nullptr &&
        coordinate_conversion->order == &order && fmpz_sgn(den.raw()) > 0) {
        bool scalar = false;
        if (coordinate_conversion->coordinates_are_scalar(
                    scalar, flint::FmpzMatConstRef(coordinates))) {
            scalar_check_done = true;
            if (scalar) {
                return true;
            }
        }
    }

    if (admission_cache != nullptr && !scalar_check_done) {
        bool scalar = false;
        if (!ensure_alpha() || !element_is_scalar_rational(scalar, alpha)) {
            SILEX_LOG(diagnostics, DiagnosticsModule::class_group,
                      LogLevel::detail,
                      "coordinate candidate scalar check failed");
            return false;
        }
        if (scalar) {
            return true;
        }
    }

    if (admission_cache != nullptr && factor_attempts != nullptr &&
        max_factor_attempts > 0) {
        // The source finite quadratic-form ideal search increments try_factor before
        // factorgen, so candidates rejected by the norm/factorability gate
        // still consume the per-ideal factor-attempt budget.
        if (*factor_attempts >= max_factor_attempts) {
            if (factor_attempt_limit_reached != nullptr) {
                *factor_attempt_limit_reached = true;
            }
            return true;
        }
        ++*factor_attempts;
    }

    bool prefilter_accepts = true;
    const fmpq* known_norm = nullptr;
    const fmpz_mat_struct* known_integral_coordinates = nullptr;
    const flint::FmpzPoly* known_integral_coordinate_polynomial = nullptr;
    {
        SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                            "class_group.coordinate_candidate_prefilter");
        bool norm_prefilter_handled = false;
        if (!norm_prefilter_accepts_integral_equation_coordinates(
                    norm_prefilter_handled, prefilter_accepts,
                    norm_prefilter,
                    flint::FmpzMatConstRef(coordinates), den,
                    diagnostics)) {
            SILEX_LOG(diagnostics, DiagnosticsModule::class_group,
                      LogLevel::detail,
                      "coordinate candidate coordinate norm prefilter failed");
            return false;
        }
        bool order_basis_norm_handled = false;
        if (!norm_prefilter_handled && norm_prefilter != nullptr) {
            norm_prefilter_order_basis_norm(
                    order_basis_norm_handled, *norm_prefilter,
                    flint::FmpzMatConstRef(coordinates), den, diagnostics);
            if (order_basis_norm_handled) {
                order_basis_polynomial_ready = true;
                if (!norm_prefilter_accepts_current_norm(
                            prefilter_accepts, *norm_prefilter,
                            diagnostics)) {
                    SILEX_LOG(diagnostics, DiagnosticsModule::class_group,
                              LogLevel::detail,
                              "coordinate candidate norm prefilter failed");
                    return false;
                }
            }
        }
        bool arb_norm_handled = false;
        if (!norm_prefilter_handled && !order_basis_norm_handled &&
            norm_prefilter != nullptr) {
            norm_prefilter_arb_coordinate_norm(
                    arb_norm_handled, *norm_prefilter, order,
                    flint::FmpzMatConstRef(coordinates), den, diagnostics);
            if (arb_norm_handled &&
                !norm_prefilter_accepts_current_norm(
                        prefilter_accepts, *norm_prefilter, diagnostics)) {
                SILEX_LOG(diagnostics, DiagnosticsModule::class_group,
                          LogLevel::detail,
                          "coordinate candidate norm prefilter failed");
                return false;
            }
        }
        if (!norm_prefilter_handled && !order_basis_norm_handled &&
            !arb_norm_handled &&
            (!ensure_alpha() ||
             !norm_prefilter_accepts(prefilter_accepts, norm_prefilter,
                                     alpha, diagnostics))) {
            SILEX_LOG(diagnostics, DiagnosticsModule::class_group,
                      LogLevel::detail,
                      "coordinate candidate norm prefilter failed");
            return false;
        }
        if (norm_prefilter != nullptr && norm_prefilter->valid) {
            known_norm = norm_prefilter->norm_scratch.raw();
            if (flint::fmpz_is_one(den)) {
                known_integral_coordinates =
                        flint::FmpzMatConstRef(coordinates).raw();
            }
            if (norm_prefilter_handled) {
                known_integral_coordinate_polynomial =
                        &norm_prefilter->coordinate_polynomial;
            }
        }
    }
    if (!prefilter_accepts) {
        SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::class_group,
                            "class_group.candidate_prefilter_reject");
        return true;
    }
    const bool can_defer_integral_alpha =
            admission_cache != nullptr && known_norm != nullptr &&
            flint::fmpz_is_one(den) && order.is_equation_order() &&
            flint::fmpz_mat_nrows(flint::FmpzMatConstRef(coordinates)) == 1 &&
            flint::fmpz_mat_ncols(flint::FmpzMatConstRef(coordinates)) ==
                    order.degree();
    if (!can_defer_integral_alpha && !ensure_alpha()) {
        return false;
    }

    ++candidates_tried;
    SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::class_group,
                        "class_group.candidate_relation");
    bool candidate_partial_throttle = false;
    bool relation_appended = false;
    // Galois images (the step below) run only on grh requests: from the
    // large-field crossover on, and below it only under the capped rule on
    // a field defined by exactly Phi_n or psi_n, or of degree at least
    // detail::kCappedFieldAutomorphismImageMinDegree with automorphisms
    // found by the finder, that passes
    // detail::capped_galois_images_selected.  Elsewhere a grh candidate
    // costs a degree test, the gate test and, on fields the gate admits, a
    // lookup of the cached automorphism data more than without the step.
    // The modular rank state before this candidate is needed only when the
    // step runs.
    const bool grh_image_request = !galois_image &&
            (requested_certification == CertificationMode::grh ||
             (requested_certification == CertificationMode::unknown &&
              detail::ClassGroupCertificationAccess::
                      grh_factor_base_generation_covered(context)));
    const bool large_image_field = order.degree() >=
            detail::ClassGroupRelationSearchAccess::galois_image_min_degree(
                    context);
    const bool capped_images = grh_image_request && !large_image_field &&
            capped_cyclotomic_image_field(context, order);
    // On the grh small-field Galois-image retry, a field with automorphisms
    // that is not under the Phi_n / psi_n rules above gets its images under
    // the capped rule too (ClassGroupRelationSearchAccess::
    // small_field_galois_images; set by the LLL route only there).  A
    // proven degree-4 Galois order gets them in the relation-completion
    // prepass once its finish checks stall, which alone sets that data on a
    // proven run (ClassUnitTransactionContext::proven_prepass_galois_images).
    detail::CyclotomicGaloisImages* const small_field_images =
            !galois_image && !large_image_field && !capped_images &&
                    (grh_image_request ||
                     detail::ClassUnitTransactionAccess::proven_run(context))
                    ? detail::ClassGroupRelationSearchAccess::
                              small_field_galois_images(context, order)
                    : nullptr;
    const bool galois_image_route =
            (grh_image_request && (large_image_field || capped_images)) ||
            small_field_images != nullptr;
    ModularRankState rank_before;
    if (galois_image_route) {
        rank_before = modular_rank_state(context, admission_cache);
    }
    {
        SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                            "class_group.coordinate_candidate_try_relation");
        if (admission_cache != nullptr) {
            const FactorBase* base = context.factor_base();
            if (base == nullptr) {
                SILEX_LOG(diagnostics, DiagnosticsModule::class_group,
                          LogLevel::detail,
                          "relation admission missing factor base");
                return false;
            }
            Relation local_relation;
            Relation* relation = admission_scratch;
            if (relation == nullptr) {
                SILEX_PROFILE_SCOPE(
                        diagnostics, DiagnosticsModule::class_group,
                        "class_group.admission_scratch_define");
                if (!local_relation.define(*base)) {
                    SILEX_LOG(
                            diagnostics, DiagnosticsModule::class_group,
                            LogLevel::detail,
                            "relation admission scratch allocation failed");
                    return false;
                }
                relation = &local_relation;
            } else if (!relation->is_defined() ||
                       relation->factor_base() == nullptr ||
                       (admission_scratch_base_verified
                                ? relation->length() != base->length()
                                : !relation->factor_base()->equal(*base))) {
                SILEX_LOG(diagnostics, DiagnosticsModule::class_group,
                          LogLevel::detail,
                          "relation admission scratch mismatch");
                return false;
            }
            bool relation_set = false;
            bool deferred_integral_relation_row = false;
            // alpha / deferred_generator_divisor is the deferred relation's
            // generator (one unless the screen divided out an omitted split
            // conjugate; see relation_internal.hpp).
            flint::Fmpz deferred_generator_divisor;
            {
                SILEX_PROFILE_SCOPE(
                        diagnostics, DiagnosticsModule::class_group,
                        "class_group.coordinate_candidate_set_relation");
                if (can_defer_integral_alpha) {
                    bool handled = false;
                    bool smooth = false;
                    if (!detail::RelationAccess::
                                factor_relation_row_from_integral_coordinates_and_norm(
                                        *relation, handled, smooth,
                                        flint::FmpzMatConstRef(coordinates),
                                        flint::FmpqConstRef(known_norm),
                                        known_integral_coordinate_polynomial,
                                        diagnostics,
                                        &deferred_generator_divisor)) {
                        return false;
                    }
                    if (handled) {
                        relation_set = smooth;
                        deferred_integral_relation_row = smooth;
                    } else {
                        if (!ensure_alpha()) {
                            return false;
                        }
                        relation_set =
                                detail::RelationAccess::
                                        set_relation_from_integral_coordinates_and_norm(
                                        *relation, alpha,
                                        flint::FmpzMatConstRef(coordinates),
                                        flint::FmpqConstRef(known_norm),
                                        diagnostics);
                    }
                } else if (known_norm != nullptr &&
                           flint::fmpz_is_one(den)) {
                    relation_set =
                            detail::RelationAccess::
                                    set_relation_from_integral_coordinates_and_norm(
                                    *relation, alpha,
                                    flint::FmpzMatConstRef(coordinates),
                                    flint::FmpqConstRef(known_norm),
                                    diagnostics);
                } else {
                    relation_set = known_norm == nullptr
                            ? relation->set_generator(alpha, diagnostics)
                            : detail::RelationAccess::set_generator_with_norm(
                                      *relation, alpha,
                                      flint::FmpqConstRef(known_norm),
                                      diagnostics);
                }
            }
            if (!relation_set) {
                return true;
            }
            const slong relation_rank_before = context.relation_rank();
            {
                SILEX_PROFILE_SCOPE(
                        diagnostics, DiagnosticsModule::class_group,
                        "class_group.coordinate_candidate_admit_relation");
                bool admitted = false;
                if (deferred_integral_relation_row) {
                    admitted = detail::try_admit_deferred_integral_relation(
                            context, relation_appended, *admission_cache,
                            *relation,
                            flint::FmpzMatConstRef(coordinates),
                            random_relation,
                            admission_scratch_base_verified,
                            &deferred_generator_divisor);
                } else {
                    admitted = detail::try_admit_relation(
                            context, relation_appended, *admission_cache,
                            *relation, random_relation,
                            admission_scratch_base_verified);
                }
                if (!admitted) {
                    SILEX_LOG(diagnostics, DiagnosticsModule::class_group,
                              LogLevel::detail,
                              "relation admission failed");
                    return false;
                }
            }
            // A Galois image is already left out of the cap as an image
            // (galois_image_relations), so it is never also counted here.
            if (relation_appended &&
                (galois_image ||
                 !relation_left_out_of_cap(context, relation_rank_before))) {
                ++accepted_relations;
            }
        } else {
            if (!try_generator_relation(
                        context, alpha, known_norm,
                        known_integral_coordinates,
                        known_integral_coordinate_polynomial, source,
                        accepted_relations, candidate_partial_throttle,
                        relation_appended, galois_image)) {
                return false;
            }
        }
    }

    // The admission-cache goal is the cache's relation target, which every
    // stored relation, image or not, counts toward (reference cache->last).
    if (relation_appended && admission_cache != nullptr) {
        SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                            "class_group.coordinate_candidate_publish");
        goal_reached = context.relation_count() >= max_relations;
    }
    // Galois images of a new relation, following reference buch2.c:add_rel
    // (2.17.3, lines 2380-2410): every stored relation for which add_rel_i
    // returns k > 0 gets the images under all non-trivial automorphisms,
    // and each image is kept by the rule of add_rel_i with m = NULL; see
    // relation_gets_galois_images and add_cyclotomic_galois_image_relations.
    // A relation whose generator is a rational integer gets none (the
    // reference tests typ(m) != t_INT; scalar candidates never reach here).
    // Reference Rel_add.jl:97-131 (v0.38.6) adds images only before full
    // rank; the reference relation cache is followed here instead.  Images
    // are added only for fields defined by exactly Phi_n or psi_n, or on the
    // grh small-field Galois-image retry (compute_class_unit_transaction)
    // for a field of degree 4 to kGrhSmallFieldMaxDegree with automorphisms,
    // with a factor base stable under Gal(K/Q), and only for grh requests: a
    // grh relation request, or the relation search of a grh class/unit
    // transaction.
    // That search runs with an unknown requested certification on a base
    // that carries the GRH generation record, which only a grh class/unit
    // request writes (record_grh_factor_base_generation).  Proven requests
    // add images only in the relation-completion prepass of a degree-4
    // Galois order once its finish checks stall (small_field_images above).
    // Otherwise images are added only on fields of degree at least
    // kLargeFieldRelationSearchMinDegree (galois_image_route above): below
    // it they cost more relation work than they save.  See
    // cyclotomic_galois_images_internal.hpp for the sources and the
    // stability condition.
    if (relation_appended && galois_image_route && !goal_reached &&
        relation_gets_galois_images(
                rank_before, modular_rank_state(context, admission_cache)) &&
        !add_cyclotomic_galois_image_relations(
                context, order, flint::FmpzMatConstRef(coordinates), den,
                norm_prefilter, source, target_relation_kernel_units,
                max_candidates, max_relations, accepted_relations,
                requested_certification, goal_reached, admission_cache,
                admission_scratch, coordinate_conversion,
                admission_scratch_base_verified,
                capped_images || small_field_images != nullptr,
                small_field_images)) {
        return false;
    }
    // The generator-path goal is checked once per searched relation, after
    // its Galois images (if any) are stored, so an image batch costs one
    // presentation publication or row-module checkpoint, not one per
    // image.  An image itself publishes nothing.
    if (relation_appended && admission_cache == nullptr && !galois_image) {
        SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                            "class_group.coordinate_candidate_publish");
        goal_reached = publish_and_check_compute_goal(
                context, target_relation_kernel_units,
                requested_certification);
    }
    if (admission_cache == nullptr && candidate_partial_throttle &&
        !goal_reached) {
        partial_throttle_exit = true;
    }
    return true;
}

bool try_coordinate_candidate(ClassGroupContext& context,
                              const Order& order,
                              flint::FmpzMat& coordinates,
                              NormPrefilter* norm_prefilter,
                              ClassGroupRelationSource source,
                              slong target_relation_kernel_units,
                              slong max_candidates,
                              slong max_relations,
                              slong& candidates_tried,
                              slong& accepted_relations,
                              CertificationMode requested_certification,
                              bool& goal_reached,
                              bool& partial_throttle_exit,
                              OrderCoordinateElementConversion*
                                      coordinate_conversion) noexcept {
    flint::Fmpz den;
    fmpz_one(den.raw());
    return try_coordinate_candidate_den(
            context, order, coordinates, flint::FmpzConstRef(den),
            norm_prefilter, source, target_relation_kernel_units,
            max_candidates, max_relations, candidates_tried,
            accepted_relations, requested_certification, goal_reached,
            partial_throttle_exit, nullptr, false, nullptr, 0, nullptr,
            nullptr, coordinate_conversion);
}

}  // namespace detail::relation_search
}  // namespace silex
