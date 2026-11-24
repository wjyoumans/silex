#include <silex/zeta.hpp>

#include "zeta_internal.hpp"
#include "../order/order_internal.hpp"
#include "../prime_ideal/prime_ideal_internal.hpp"
#include "../unit/unit_internal.hpp"
#include "../residue_field/word_frobenius_internal.hpp"

#include <flint/flint.h>

#include <silex/diagnostics.hpp>
#include <silex/factor_base.hpp>
#include <silex/flint/arb.hpp>
#include <silex/flint/arb_vec.hpp>
#include <silex/flint/fmpq.hpp>
#include <silex/flint/nmod_poly.hpp>
#include <silex/flint/nmod_poly_factor.hpp>
#include <silex/prime_ideal.hpp>
#include <silex/signature.hpp>
#include <silex/unit.hpp>

#include <flint/arb.h>
#include <flint/arb_hypgeom.h>
#include <flint/fmpq.h>
#include <flint/fmpq_poly.h>
#include <flint/longlong.h>
#include <flint/mag.h>
#include <flint/nmod_poly_factor.h>
#include <flint/ulong_extras.h>

#include <algorithm>
#include <array>
#include <climits>
#include <cstddef>
#include <cmath>
#include <utility>
#include <vector>

namespace silex {
namespace {

constexpr ulong kBfMinCutoff = UWORD(70);
constexpr ulong kBfDefaultMaxCutoff = UWORD(20000);
constexpr slong kBfMaxTargetBits = WORD(20);
constexpr slong kBfMaxWorkPrecision = WORD(2048);
constexpr slong kBfArrayLinearFactorMaxDegree = WORD(6);
constexpr slong kValidationInitialWorkPrecision = WORD(64);
constexpr slong kValidationReserveBits = WORD(20);
static_assert(detail::kZetaBfIndexOneLogRadiusDenominatorLimit ==
              UWORD(1) << kValidationReserveBits);

using detail::BfResidueDegreeContext;

struct BfSummandScratch {
    flint::Arb log_norm;
    flint::Arb sqrt_norm_power;
    flint::Arb term1;
    flint::Arb term2;
};

struct BfPrimeTermScratch {
    flint::Arb term;
    flint::Arb weighted_term;
    BfSummandScratch summand;
};

bool bf_residue_degree_cache_lookup(
        std::vector<slong>& out,
        detail::ZetaBfResidueDegreeCache* cache,
        ulong p,
        const DiagnosticsContext* diagnostics) noexcept {
    if (cache == nullptr || cache->entries.empty()) {
        return false;
    }

    std::size_t& hint = cache->lookup_hint;
    if (hint < cache->entries.size() && cache->entries[hint].p == p) {
        SILEX_PROFILE_EVENT(
                diagnostics, DiagnosticsModule::unit_group,
                "unit_group.zeta_bf.term.prime_decomposition_type.cache_hit");
        const detail::ZetaBfResidueDegreeCacheEntry& entry =
                cache->entries[hint];
        out.assign(cache->residue_degrees.begin() +
                           static_cast<std::ptrdiff_t>(entry.offset),
                   cache->residue_degrees.begin() +
                           static_cast<std::ptrdiff_t>(
                                   entry.offset + entry.length));
        ++hint;
        return true;
    }
    if (p > cache->entries.back().p) {
        return false;
    }

    auto it = std::lower_bound(
            cache->entries.begin(), cache->entries.end(), p,
            [](const detail::ZetaBfResidueDegreeCacheEntry& entry,
               ulong prime) {
                return entry.p < prime;
            });
    if (it == cache->entries.end() || it->p != p) {
        return false;
    }

    SILEX_PROFILE_EVENT(
            diagnostics, DiagnosticsModule::unit_group,
            "unit_group.zeta_bf.term.prime_decomposition_type.cache_hit");
    out.assign(cache->residue_degrees.begin() +
                       static_cast<std::ptrdiff_t>(it->offset),
               cache->residue_degrees.begin() +
                       static_cast<std::ptrdiff_t>(it->offset + it->length));
    hint = static_cast<std::size_t>(it - cache->entries.begin()) + 1;
    return true;
}

detail::ZetaBfResidueDegreeCacheEntry
bf_residue_degree_cache_entry(detail::ZetaBfResidueDegreeCache* cache,
                              ulong p,
                              const std::vector<slong>& residue_degrees)
        noexcept {
    const std::size_t offset = cache->residue_degrees.size();
    cache->residue_degrees.insert(cache->residue_degrees.end(),
                                  residue_degrees.begin(),
                                  residue_degrees.end());
    return detail::ZetaBfResidueDegreeCacheEntry{
            p, offset, residue_degrees.size()};
}

void bf_residue_degree_cache_store(
        detail::ZetaBfResidueDegreeCache* cache,
        ulong p,
        const std::vector<slong>& residue_degrees,
        const DiagnosticsContext* diagnostics) noexcept {
    if (cache == nullptr || residue_degrees.empty()) {
        return;
    }
    SILEX_PROFILE_EVENT(
            diagnostics, DiagnosticsModule::unit_group,
            "unit_group.zeta_bf.term.prime_decomposition_type.cache_store");
    if (cache->entries.empty() || cache->entries.back().p < p) {
        cache->entries.push_back(
                bf_residue_degree_cache_entry(cache, p, residue_degrees));
        return;
    }

    auto it = std::lower_bound(
            cache->entries.begin(), cache->entries.end(), p,
            [](const detail::ZetaBfResidueDegreeCacheEntry& entry,
               ulong prime) {
                return entry.p < prime;
            });
    if (it != cache->entries.end() && it->p == p) {
        *it = bf_residue_degree_cache_entry(cache, p, residue_degrees);
        return;
    }
    cache->entries.insert(
            it, bf_residue_degree_cache_entry(cache, p, residue_degrees));
}

bool bf_linear_factor_count_cache_lookup(
        slong& out,
        detail::ZetaBfResidueDegreeCache* cache,
        ulong p,
        const DiagnosticsContext* diagnostics) noexcept {
    if (cache == nullptr || cache->linear_factor_counts.empty()) {
        return false;
    }

    const std::vector<detail::ZetaBfLinearFactorCountEntry>& counts =
            cache->linear_factor_counts;
    std::size_t& hint = cache->linear_factor_count_hint;
    std::size_t index = hint;
    if (index >= counts.size() || counts[index].p != p) {
        if (p > counts.back().p) {
            return false;
        }
        auto it = std::lower_bound(
                counts.begin(), counts.end(), p,
                [](const detail::ZetaBfLinearFactorCountEntry& entry,
                   ulong prime) {
                    return entry.p < prime;
                });
        if (it == counts.end() || it->p != p) {
            return false;
        }
        index = static_cast<std::size_t>(it - counts.begin());
    }

    SILEX_PROFILE_EVENT(
            diagnostics, DiagnosticsModule::unit_group,
            "unit_group.zeta_bf.term.prime_decomposition_type."
            "linear_count_cache_hit");
    out = counts[index].count;
    hint = index + 1;
    return true;
}

void bf_linear_factor_count_cache_store(
        detail::ZetaBfResidueDegreeCache* cache,
        ulong p,
        slong count) noexcept {
    if (cache == nullptr) {
        return;
    }
    std::vector<detail::ZetaBfLinearFactorCountEntry>& counts =
            cache->linear_factor_counts;
    const detail::ZetaBfLinearFactorCountEntry entry{p, count};
    if (counts.empty() || counts.back().p < p) {
        counts.push_back(entry);
        return;
    }

    auto it = std::lower_bound(
            counts.begin(), counts.end(), p,
            [](const detail::ZetaBfLinearFactorCountEntry& existing,
               ulong prime) {
                return existing.p < prime;
            });
    if (it != counts.end() && it->p == p) {
        *it = entry;
        return;
    }
    counts.insert(it, entry);
}

bool supported_order(const Order& order, slong precision) noexcept {
    return precision > 0 && order.has_basis() && order.is_maximal();
}

bool fmpq_poly_is_monic_integral(const fmpq_poly_t polynomial) noexcept {
    const slong degree = fmpq_poly_degree(polynomial);
    if (degree < 1) {
        return false;
    }

    flint::Fmpq coeff;
    for (slong i = 0; i <= degree; ++i) {
        fmpq_poly_get_coeff_fmpq(coeff.raw(), polynomial, i);
        if (fmpz_is_one(fmpq_denref(coeff.raw())) == 0) {
            return false;
        }
    }

    fmpq_poly_get_coeff_fmpq(coeff.raw(), polynomial, degree);
    return fmpz_is_one(fmpq_numref(coeff.raw())) != 0;
}

// L(1, chi_D) for the real primitive character chi_D(n) = (D/n) (Kronecker
// symbol) of a fundamental discriminant D, modulo q = |D| (Davenport,
// "Multiplicative Number Theory", 3rd ed., Chapter 5).  The evaluation is the
// approximate functional equation of FLINT 3.6.0
// `acb_dirichlet_l_fmpq_afe` (src/acb_dirichlet/l_fmpq_afe.c) at s = 1: the
// same two sums, the same truncation rule and tail bound
// (`acb_dirichlet_afe_tail_bound`), the same tolerances and working
// precisions.  The code below from here through
// `quadratic_l1_afe_with_tolerance` is derived from that file:
//
//   Copyright (C) 2021 Fredrik Johansson
//   This file is part of FLINT, licensed under the GNU Lesser General Public
//   License, version 3 or (at your option) any later version
//   (LGPL-3.0-or-later); see <https://www.gnu.org/licenses/>.
//
// The adaptation is distributed with Silex under GPL-3.0-or-later.
// Intentional deviations from FLINT:
// - chi(n) is the Kronecker symbol `fmpz_kronecker(D, n)` instead of a
//   discrete logarithm in the Dirichlet group (`acb_dirichlet_chi`), so the
//   cost is O(sqrt(q prec)) special-function evaluations and no Dirichlet
//   group is built; the symbol is evaluated at n = 1 and the primes only, and
//   the other values come from its complete multiplicativity
//   (`detail::QuadraticCharacterTable`, one table for both sums);
// - W(chi) = 1 is used directly (see below) instead of the root number
//   computed from the character;
// - the incomplete gamma values use the closed forms below, evaluated with
//   arb ball functions, instead of FLINT's incremental series for
//   Gamma((s + parity) / 2, z) along the sum;
// - `quadratic_l1_afe_with_tolerance` takes the first sum's tolerance
//   directly instead of FLINT's mapping from a target precision, for the
//   analytic class number (src/class_group/class_group.cpp).
//
// With parity a (a = 0 for D > 0, a = 1 for D < 0) and z_n = pi n^2 / q,
//   L(1, chi) Gamma((1 + a) / 2)
//     = sum chi(n) Gamma((1 + a) / 2, z_n) / n
//       + W(chi) (pi / q)^(1/2) sum chi(n) Gamma(a / 2, z_n),
// where W(chi) = tau(chi) / (i^a sqrt(q)) = 1 because the Gauss sum of a real
// primitive character is sqrt(D) for D > 0 and i sqrt(|D|) for D < 0
// (Davenport, Chapters 2 and 9).  The incomplete gamma values used are
// Gamma(1, z) = exp(-z), Gamma(1/2, z) = sqrt(pi) erfc(sqrt(z)), and
// Gamma(0, z) = E_1(z) (DLMF 8.4).
//
// Caller contract: D must be fundamental; it is not checked here.  For a
// non-fundamental D the Kronecker symbol (D / n) is an imprimitive
// character modulo |D|, so neither the functional equation above (conductor
// |D|) nor W(chi) = 1 applies and the ball returned is not a certified
// enclosure of L(1, chi_D).  There are two callers, each gated to fundamental
// D: the analytic class number (imaginary_quadratic_class_number_analytic in
// src/class_group/class_group.cpp), reached from
// imaginary_quadratic_class_number for fundamental D only, and
// quadratic_residue, gated by quadratic_residue_modulus, which requires the
// quadratic backend and conductor 1, so D is a field discriminant.

class MagValue {
public:
    MagValue() noexcept {
        mag_init(value_);
    }

    ~MagValue() noexcept {
        mag_clear(value_);
    }

    MagValue(const MagValue&) = delete;
    MagValue& operator=(const MagValue&) = delete;

    mag_struct* raw() noexcept {
        return value_;
    }

    const mag_struct* raw() const noexcept {
        return value_;
    }

private:
    mag_t value_;
};

double quadratic_afe_log_gamma_upper_approx(double a, double z) noexcept {
    if (a < z) {
        return (a - 1) * std::log(z) - z;
    }
    return a * (std::log(a) - 1);
}

// FLINT `acb_dirichlet_afe_tail_bound` for the half-integer
// sd2 = (s + parity) / 2 with s in {0, 1}; `sprime` is ceil(sd2) in {0, 1}.
void quadratic_afe_tail_bound(mag_struct* res,
                              slong sprime,
                              ulong n,
                              ulong q,
                              int parity) noexcept {
    MagValue pi_n2_q;
    MagValue t;
    MagValue u;

    mag_const_pi_lower(pi_n2_q.raw());
    mag_mul_ui_lower(pi_n2_q.raw(), pi_n2_q.raw(), n);
    mag_mul_ui_lower(pi_n2_q.raw(), pi_n2_q.raw(), n);
    mag_set_ui(t.raw(), q);
    mag_div_lower(pi_n2_q.raw(), pi_n2_q.raw(), t.raw());

    mag_set_ui(t.raw(), static_cast<ulong>(sprime));
    if (sprime > 0 && mag_cmp(pi_n2_q.raw(), t.raw()) <= 0) {
        mag_inf(res);
        return;
    }

    mag_expinv(res, pi_n2_q.raw());
    mag_div_ui(res, res, n);
    if (parity == 0) {
        mag_div_ui(res, res, n);
    }

    mag_set_ui(t.raw(), q);
    mag_const_pi_lower(u.raw());
    mag_div(t.raw(), t.raw(), u.raw());
    mag_add_ui(t.raw(), t.raw(), 1);
    mag_mul(res, res, t.raw());

    if (sprime > 0) {
        mag_mul_2exp_si(res, res, sprime);
    }

    // (pi / q)^(sprime - 1): one for sprime = 1, an upper bound for q / pi
    // for sprime = 0.
    if (sprime == 0) {
        mag_const_pi_lower(t.raw());
        mag_set_ui(u.raw(), q);
        mag_div_lower(t.raw(), t.raw(), u.raw());
        mag_inv(t.raw(), t.raw());
        mag_mul(res, res, t.raw());
    }
}

// A lower bound for the quantity that `quadratic_afe_tail_bound` bounds from
// above when it is finite: for n >= 1,
//   F(n) = e^{-pi n^2 / q} n^{parity - 2} (1 + q / pi) 2^sprime
//          (q / pi)^{1 - sprime},
// with every step rounded the other way (pi and q rounded up or down so that
// each factor is a lower bound).
void quadratic_afe_tail_bound_lower(mag_struct* res,
                                    slong sprime,
                                    ulong n,
                                    ulong q,
                                    int parity) noexcept {
    MagValue z;
    MagValue t;
    MagValue u;

    // z >= pi n^2 / q, so e^{-z} <= e^{-pi n^2 / q}.
    mag_const_pi(z.raw());
    mag_mul_ui(z.raw(), z.raw(), n);
    mag_mul_ui(z.raw(), z.raw(), n);
    mag_set_ui_lower(t.raw(), q);
    mag_div(z.raw(), z.raw(), t.raw());
    mag_expinv_lower(res, z.raw());

    mag_set_ui(t.raw(), n);
    mag_div_lower(res, res, t.raw());
    if (parity == 0) {
        mag_div_lower(res, res, t.raw());
    }

    // u <= q / pi.
    mag_set_ui_lower(u.raw(), q);
    mag_const_pi(t.raw());
    mag_div_lower(u.raw(), u.raw(), t.raw());
    mag_add_ui_lower(t.raw(), u.raw(), 1);
    mag_mul_lower(res, res, t.raw());

    if (sprime > 0) {
        mag_mul_2exp_si(res, res, sprime);
    } else {
        mag_mul_lower(res, res, u.raw());
    }
}

// The largest index m found with F(m) >= abs_tol certified by
// `quadratic_afe_tail_bound_lower` (0 when none is found), searched from
// the estimate `n_end` of the stop index.  `evaluations`, when given, counts
// the lower-bound evaluations of the search (audit only).  F is decreasing in n, so
// F(n) >= abs_tol for every n <= m.  Only the certificate at the returned
// index matters, not the search, which needs no monotonicity of the rounded
// bounds.
ulong quadratic_afe_tail_skip(slong sprime,
                              ulong q,
                              int parity,
                              const mag_struct* abs_tol,
                              double n_end,
                              ulong* evaluations) noexcept {
    MagValue f;
    const auto certified = [&](ulong m) noexcept {
        if (evaluations != nullptr) {
            ++*evaluations;
        }
        quadratic_afe_tail_bound_lower(f.raw(), sprime, m, q, parity);
        return mag_cmp(f.raw(), abs_tol) >= 0;
    };
    ulong lo = 0;
    ulong hi = n_end >= 1.0 && n_end < 9.0e15 ? static_cast<ulong>(n_end)
                                               : UWORD(1);
    while (certified(hi)) {
        lo = hi;
        if (hi > UWORD_MAX / 4) {
            return lo;
        }
        hi *= 2;
    }
    while (hi - lo > 1) {
        const ulong mid = lo + (hi - lo) / 2;
        if (certified(mid)) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return lo;
}

// Upper incomplete gamma Gamma(shift / 2, z) for shift in {0, 1, 2}.
void quadratic_afe_gamma_upper(flint::Arb& out,
                               ulong shift,
                               const flint::Arb& z,
                               slong prec) noexcept {
    flint::Arb t;
    if (shift == 2) {
        ::arb_neg(t.raw(), z.raw());
        ::arb_exp(out.raw(), t.raw(), prec);
    } else if (shift == 1) {
        ::arb_sqrt(t.raw(), z.raw(), prec);
        ::arb_hypgeom_erfc(out.raw(), t.raw(), prec);
        ::arb_const_sqrt_pi(t.raw(), prec);
        ::arb_mul(out.raw(), out.raw(), t.raw(), prec);
    } else {
        // E_1(z) = -Ei(-z) for z > 0 (DLMF 6.2); FLINT's `arb_hypgeom_ei`
        // keeps the requested precision where `arb_hypgeom_expint` with
        // s = 1 can return a much wider ball.
        ::arb_neg(t.raw(), z.raw());
        ::arb_hypgeom_ei(out.raw(), t.raw(), prec);
        ::arb_neg(out.raw(), out.raw());
    }
}

// Gamma(shift / 2, z_n) for z_n = pi n^2 / q directly from the closed forms
// above: z_n at precision `zprec` (FLINT's wp2), the value at `prec`.  `z`
// is scratch storage, reused across terms.
void quadratic_afe_gamma_direct(flint::Arb& out,
                                flint::Arb& z,
                                ulong shift,
                                ulong n,
                                ulong q,
                                slong prec,
                                slong zprec) noexcept {
    ::arb_const_pi(z.raw(), zprec);
    ::arb_mul_ui(z.raw(), z.raw(), n, zprec);
    ::arb_mul_ui(z.raw(), z.raw(), n, zprec);
    ::arb_div_ui(z.raw(), z.raw(), q, zprec);
    quadratic_afe_gamma_upper(out, shift, z, prec);
}

// Taylor stepping for the incomplete gamma values of the sums below.  The
// block scheme is Silex's own; its truncation bound and radius choice follow
// FLINT, as described below.  The closest
// upstream analogue is in FLINT `acb_dirichlet/l_fmpq_afe.c`: its term loop
// has a disabled branch that would continue Gamma(a, z_n) from the previous
// term with `_arb_gamma_upper_fmpq_step_bsplit` (the enabled branch evaluates
// each term from scratch, which a comment there says "seems to be faster"),
// and it uses that routine for the bit-burst refinement within each term.
// `_arb_gamma_upper_fmpq_step_bsplit` takes one step between two points,
// choosing its own number of terms and summing the Taylor series by binary
// splitting.  Silex instead fixes one polynomial per block of consecutive
// indices: its coefficients are computed once at the block anchor, each
// value in the block is a Horner evaluation, and one truncation bound at the
// largest step covers the whole block.
//
// Identity.  Let a = shift / 2 in {0, 1/2, 1}, z > 0 and K = e^{-z} z^{a-1}.
// Substituting u = z + w gives u^{a-1} e^{-u} = K e^{-w} (1 + w / z)^{a-1},
// and for 0 <= w < z (any w >= 0 when a = 1)
//   e^{-w} (1 + w / z)^{a-1} = sum_{m >= 0} (-1)^m p_m w^m,
//   p_m = sum_{j=0}^{m} |binom(a - 1, j)| z^{-j} / (m - j)!,
// because binom(a - 1, j) has sign (-1)^j for a in {0, 1/2} (it is (-1)^j
// for a = 0 and (-1)^j binom(2j, j) / 4^j for a = 1/2) and vanishes for
// j >= 1 when a = 1 (DLMF 4.6.7 for the binomial series, absolutely
// convergent for w < z).  Integrating termwise over [0, v] for 0 <= v < z,
//   Gamma(a, z + v) = Gamma(a, z) - int_z^{z+v} u^{a-1} e^{-u} du
//                   = Gamma(a, z) + K sum_{m >= 0} p_m (-v)^{m+1} / (m + 1).
//
// Coefficients by recurrence.  `start` computes p_0, ..., p_{M-1} in O(M)
// ball operations from recurrences in which every operand is positive, so
// they involve no cancellation.  The p_m are the coefficients of
// f(w) = e^w (1 - w / z)^{a-1} = sum_{m >= 0} p_m w^m (the identity above
// with w replaced by -w).  For a = 1, p_m = 1 / m!.  For a = 0, splitting
// off j = 0 in the sum defining p_m gives
//   p_0 = 1,  p_m = 1 / m! + p_{m-1} / z.
// For a = 1/2, f'(w) = f(w) (1 + (1 - a) / (z - w)), and comparing the
// coefficients of w^m on both sides gives
//   (m + 1) p_{m+1} = p_m + (1 - a) S_m / z,
//   S_m = sum_{k=0}^{m} p_k z^{k-m} = p_m + S_{m-1} / z,  S_{-1} = 0,
// where S_m is the coefficient of w^m in f(w) / (1 - w / z).  Eliminating
// S_m gives z (m + 1) p_{m+1} = (z + m + 1 - a) p_m - p_{m-1}, which is
// Johansson 2021 (cited below), section 3.2.2, eq. (22),
//   u (n + 1) (n + 2) c_{n+2} + (n + 1) (n + 1 + u - a) c_{n+1} + n c_n = 0,
// for the Taylor coefficients c_{m+1} = (-1)^{m+1} K p_m / (m + 1) of
// Gamma(a, u + v) at u = z, from the differential equation
// u y'' + (u + 1 - a) y' = 0 of y = Gamma(a, u) (the paper prints y
// for y' in this equation; only the corrected form yields eq. (22)); FLINT uses the same
// recurrence in matrix form in `gamma_upper_taylor_bsplit`
// (`arb_hypgeom/gamma_upper_fmpq_step_bsplit.c`).  The form above is that
// recurrence split into two sums of positive terms, which avoids the
// cancellation of its subtraction in ball arithmetic.
//
// Truncation bound (Johansson 2021, Lemma 5).  The series above is the
// Taylor series sum_{k >= 0} c_k(z) v^k of Gamma(a, z + v) at z, with
// c_0(z) = Gamma(a, z) and c_{m+1}(z) = (-1)^{m+1} K p_m / (m + 1): both are
// power series in v converging to Gamma(a, z + v) for 0 <= v < z, so their
// coefficients agree.  F. Johansson, "Rapid computation of special values of
// Dirichlet L-functions", arXiv:2110.10583v1 (2021), section 3.2.2, Lemma 5
// with j = 0 states: for a in C, u > 0, n >= 1 and 0 < R < u,
//   |c_n(u)| <= M_R(u) / (n R^(n-1)),
//   M_R(u) = max over |t - u| = R of |t^(a-1) e^(-t)|          (eq. 26),
// and consequently, for N >= 1 and |x| < R, with C = |x| / R,
//   |sum_{n >= N} c_n(u) x^n| <= R M_R(u) C^N / (N (1 - C))    (eq. 27).
// M_R is bounded as in FLINT `arb_hypgeom/gamma_upper_fmpq_step_bsplit.c`
// (`taylor_M`; the paper asks only for "naive upper bounds"): on
// |t - u| = R < u, Re t >= u - R > 0 gives |e^(-t)| <= e^(R-u), and
// |t| >= u - R with a - 1 <= 0 real gives |t^(a-1)| = |t|^(a-1) <=
// (u - R)^(a-1) (which is 1 for a = 1), so
//   M_R(u) <= (u - R)^(a-1) e^(R-u).
// A block keeps the terms m < M, that is n = m + 1 <= M, so its truncation
// error is the tail from N = M + 1, evaluated as FLINT `taylor_bound` does,
// with R = 2^r an exact power of two.
//
// Hypotheses of the lemma for every block used.  The expansion point is
// u = z_{n0} = pi n0^2 / q > 0 (n0 >= 1); a is in {0, 1/2, 1}, so it is
// complex and a - 1 <= 0 is real; j = 0; N = M + 1 >= 2.  `start` uses a
// block only after checking R < z_{n0} against a lower bound of z_{n0}
// (and R = 2^r > 0), and v_max < R against an upper bound of v_max.  Every
// value of the block has 0 < x = v <= v_max < R, and the right side of
// eq. (27) increases with |x|, so the bound at v_max covers the block.  The
// stepper never uses an R >= z_{n0}, also for a = 1, where Gamma(1, .) is
// entire.
//
// Scheme.  The indices n are split into consecutive blocks.  A block
// anchored at n0 with z = z_{n0} covers n0 <= n <= n0 + B, so every
// v = z_n - z = (pi / q) (n - n0) (n + n0) satisfies v <= v_max with
// v_max = (pi / q) B (2 n0 + B).  `plan` chooses R, B and M in floating
// point.  R is a power of two below z, as in FLINT
// `arb_hypgeom_gamma_upper_taylor_choose` (the paper allows any R that makes
// the bound small).  For each number of terms M up to a cap, the longest B
// for which some such R meets the anchor tolerance with C <= 1/2 gives an
// estimated cost per value (see Cost below); the M with the least cost is
// kept, and for its B, R is the power of two that needs the fewest terms,
// with M chosen as in FLINT `mag_geom_choose_N` (eq. 27 without the factor
// 1 / N).  None of these choices affects rigor, only width and cost.  The
// anchor value Gamma(a, z_{n0}) is either computed directly (closed forms,
// arb special functions) or, chaining blocks, is the value at the last index
// n0 + B of the previous block.  Within a block, Gamma(a, z_n) is the anchor
// value plus the degree-M polynomial in -v (Horner's rule) plus the
// truncation bound as radius.
//
// Error analysis.  Every quantity is an arb ball: z_{n0} and v from
// pi / q and exact integers, K from `arb_exp`, `arb_rsqrt` and `arb_inv`,
// p_m from the exact rational constants 1 / i! and the ball 1 / z (from
// `arb_inv`) by the recurrences above, the coefficients K p_m / (m + 1), and the Horner
// evaluation.
// Each ball contains the exact value of the quantity it stands for, at any
// precision, by the inclusion property of ball arithmetic.  The truncation
// bound is computed in upward-rounded `mag` arithmetic from an upper bound
// of v_max, the exact R, and an upper bound of (z_{n0} - R)^(a-1)
// e^(R - z_{n0}) evaluated in ball arithmetic from the ball of z_{n0}; the
// hypotheses above are checked on these bounds, so they hold for the exact
// z_{n0}.  Adding the bound to the radius therefore gives a ball containing
// Gamma(a, z_n) whenever the anchor ball contains Gamma(a, z_{n0}); by
// induction over the chained anchors, which start from a direct evaluation,
// every value is a valid enclosure.  The precisions only control the width:
// the anchors carry `guard` extra bits, an estimate of the binary length of
// the number of chained anchors, so that the radii they pass on to the later
// terms stay within the per-term tolerance of the direct evaluation; the
// coefficients carry extra bits for the cancellation in the Horner sum,
// whose terms add up to at most K v e^v (1 - v / z)^(a-1) in absolute value
// (the integral of the absolutely summed series) while the anchor value is
// about K z / (z + 1 - a); and each Horner step works at the precision that
// its partial sum, estimated from the coefficient magnitudes, needs.
//
// Cost.  The constants below are measured tuning values, not proof
// parameters; they decide only where blocks are used.  Costs are in units
// of one Horner step (an `arb_mul` and an `arb_add`, about 35-70 ns from 64
// to 512 bits).  A block costs `quadratic_afe_step_setup_cost` plus
// M (M + 1) / 2 for its coefficients, and each of its values M plus
// `quadratic_afe_step_value_cost`.  (The M (M + 1) / 2 is the cost of the
// dot-product coefficient setup that the plan was tuned with; the
// recurrences above take about 2 M steps, and the plan has not been retuned
// for them, so it overestimates the setup cost.)  `plan` uses a block only when that cost
// per value is below the estimated cost of a direct evaluation, a lower
// envelope of FLINT timings at 64 to 512 bits: about 8 for e^-z (a = 1),
// 50 + 4 z for sqrt(pi) erfc(sqrt z) (a = 1/2) and 100 + 30 z for E_1(z)
// (a = 0), dropping to the constant once FLINT can use the asymptotic
// expansion, which happens when z exceeds about the working precision times
// log 2, here estimated as 2 z >= (a - 1) log z - target log 2.  Without
// this test, cheap direct evaluations (e^-z, and erfc at small |D|) were
// measured to get slower with stepping.  The cap of 48 terms keeps the
// coefficient cost bounded (caps from 32 to 96 were timed on D = 31333 at
// the precision of its proven class-unit computation, with the earlier plan
// that used the longest block at the cap and no cost test; 48 was the
// fastest there, and the sweep was not repeated with the cost-based plan); an index where even the shortest block would need more is
// evaluated directly.
constexpr slong quadratic_afe_step_max_terms = 48;
constexpr ulong quadratic_afe_step_min_block = 4;
constexpr ulong quadratic_afe_step_max_block = UWORD(1) << 20;
constexpr double quadratic_afe_step_setup_cost = 64.0;
constexpr double quadratic_afe_step_value_cost = 4.0;
constexpr std::array<double, 3> quadratic_afe_step_direct_cost = {100.0, 50.0,
                                                                  8.0};
constexpr std::array<double, 3> quadratic_afe_step_direct_slope = {30.0, 4.0,
                                                                   0.0};
constexpr int quadratic_afe_step_radii = 64;
constexpr ulong quadratic_afe_step_retry_divisor = 16;

class QuadraticAfeGammaStepper {
public:
    QuadraticAfeGammaStepper(ulong shift, ulong q) noexcept
        : shift_(shift),
          q_(q),
          inverse_factorial_(quadratic_afe_step_max_terms),
          coefficient_(quadratic_afe_step_max_terms) {
        for (std::size_t k = 1; k <= log2_count_.size(); ++k) {
            log2_count_[k - 1] = std::log2(static_cast<double>(k));
        }
    }

    bool active() const noexcept {
        return active_;
    }

    ulong next_anchor() const noexcept {
        return next_anchor_;
    }

    // True once stepping is turned off for the rest of the sum (`disable`),
    // so that no further block can start.
    bool exhausted() const noexcept {
        return exhausted_;
    }

    // False when the stepper does nothing at index n: n is not the next
    // anchor of the active block, or no block is active and `plan` would
    // refuse n before planning (stepping is off, or n is before the retry
    // index).  A term with chi(n) = 0 is then skipped before any setup.
    bool visits(ulong n) const noexcept {
        if (active_) {
            return n == next_anchor_;
        }
        return !exhausted_ && n >= retry_;
    }

    void stop() noexcept {
        active_ = false;
    }

    // Turns stepping off for the rest of the sum, which then evaluates
    // every value directly (for tests).
    void disable() noexcept {
        active_ = false;
        exhausted_ = true;
    }

    // Caps the block length at `block`, at least the minimum block length
    // (for tests).  A shorter block only changes cost and width.
    void set_max_block(ulong block) noexcept {
        max_block_ = FLINT_MAX(block, quadratic_afe_step_min_block);
    }

    // Plans blocks whatever their estimated cost against direct evaluation
    // (for tests).  This only changes cost.
    void always_step() noexcept {
        always_step_ = true;
    }

    // The block length B, the number of terms M, the exponent r of R = 2^r
    // and the truncation bound of the last block started (for tests).
    ulong block() const noexcept {
        return block_;
    }

    slong terms() const noexcept {
        return terms_;
    }

    slong radius_exponent() const noexcept {
        return radius_exponent_;
    }

    const mag_struct* truncation() const noexcept {
        return truncation_.raw();
    }

    // The coefficients K p_m / (m + 1), m < M, of the last block started
    // (for tests).
    arb_srcptr coefficients() const noexcept {
        return coefficient_.data();
    }

    // The check that rejected the last block `start` refused (for tests).
    enum class Rejection : unsigned char { radius, step, truncation };

    Rejection rejection() const noexcept {
        return rejection_;
    }

    // Forces `fault` on the block planned at n, before `start` (for tests of
    // the fail-closed paths of `start`): R = 2^r with r = ceil(log2 z_n) + 1,
    // or r = floor(log2 v_max) - 1, both with a factor-two margin over the
    // double estimates of z_n and v_max; or a truncation bound that `start`
    // replaces by infinity.  Each skips the planned invariant v_max < R < z_n
    // or the finite bound, so `start` must reject the block.
    void force_fault(detail::QuadraticAfeStepFault fault, ulong n) noexcept {
        const double nd = static_cast<double>(n);
        const double bd = static_cast<double>(block_);
        const double pi_q = 3.1415926535897932385 / static_cast<double>(q_);
        infinite_truncation_ =
                fault == detail::QuadraticAfeStepFault::infinite_truncation;
        if (fault == detail::QuadraticAfeStepFault::radius_above_z) {
            radius_exponent_ =
                    static_cast<slong>(std::ceil(std::log2(pi_q * nd * nd))) +
                    1;
        } else if (fault == detail::QuadraticAfeStepFault::radius_below_step) {
            radius_exponent_ =
                    static_cast<slong>(std::floor(
                            std::log2(pi_q * bd * (2.0 * nd + bd)))) -
                    1;
        }
    }

    // Floating-point choice of R = 2^r, the block length B and the number
    // of terms M for a block anchored at n, with anchor tolerance 2^target
    // (see Scheme above).  Returns false when the block would be shorter
    // than the minimum, need more than the maximum number of terms, or not
    // be estimated cheaper than evaluating its values directly.
    //
    // After a plan fails at n, the next attempt is at n + 1 + n / 16 at the
    // earliest, and `plan` returns false for the indices before it: z_n
    // grows by about an eighth over that gap, so planning at every index
    // would mostly repeat the failure, at a cost comparable to a direct
    // evaluation.  This only changes where blocks start.
    bool plan(ulong n, double target) noexcept {
        if (n < retry_) {
            return false;
        }
        if (plan_block(n, target)) {
            return true;
        }
        const ulong gap = 1 + n / quadratic_afe_step_retry_divisor;
        retry_ = n <= UWORD_MAX - gap ? n + gap : UWORD_MAX;
        return false;
    }

private:
    bool plan_block(ulong n, double target) noexcept {
        const double pi = 3.1415926535897932385;
        const double inv_log2 = 1.4426950408889634074;
        const double qd = static_cast<double>(q_);
        const double nd = static_cast<double>(n);
        const double z = pi * nd * nd / qd;
        const double a = 0.5 * static_cast<double>(shift_);
        if (!(z > 0.0) || !std::isfinite(z)) {
            return false;
        }
        // The largest power of two below z.
        int top = static_cast<int>(std::ceil(std::log2(z))) - 1;
        if (!(std::ldexp(1.0, top) < z)) {
            --top;
        }
        // log2 of the bound (z - R)^(a-1) e^(R-z) on M_R for R = 2^(top-k),
        // computed when first needed.
        std::array<double, quadratic_afe_step_radii> log2_m{};
        int known = 0;
        const auto log2_m_at = [&](int k) noexcept {
            while (known <= k) {
                const double radius = std::ldexp(1.0, top - known);
                log2_m[static_cast<std::size_t>(known)] =
                        (a - 1.0) * std::log2(z - radius) +
                        (radius - z) * inv_log2;
                ++known;
            }
            return log2_m[static_cast<std::size_t>(k)];
        };

        // log2 of the longest step v for M terms: the longest v for which
        // some R = 2^r meets the tolerance with M terms and C <= 1/2, where
        // eq. (27) with N = M + 1 is at most 2 M_R v^(M+1) / R^M, so that
        // log2 v = min(r - 1, (target - 1 - log2 M_R + M r) / (M + 1)).
        // Both are concave in r (-log2 M_R is (1 - a) log2(z - 2^r) plus
        // (z - 2^r) / log 2), hence so is their minimum, and the search
        // down from the largest r stops at its first decrease.
        const auto longest_step = [&](double terms) noexcept {
            double best = -HUGE_VAL;
            for (int k = 0; k < quadratic_afe_step_radii; ++k) {
                const double r = static_cast<double>(top - k);
                const double log2_v = FLINT_MIN(
                        r - 1.0, (target - 1.0 - log2_m_at(k) + terms * r) /
                                         (terms + 1.0));
                if (!(log2_v >= best)) {
                    break;
                }
                best = log2_v;
            }
            return best;
        };

        // The number of terms with the least estimated cost per value, in
        // Horner steps: a block costs `quadratic_afe_step_setup_cost` plus
        // M (M + 1) / 2 multiply-adds for its coefficients, and each value
        // M Horner steps plus `quadratic_afe_step_value_cost`.  The cost per
        // value is more than M, so the search stops once M reaches the best
        // cost or the cost of a direct evaluation; a block is planned only
        // when it is estimated to be cheaper than evaluating directly.
        const auto index = static_cast<std::size_t>(shift_);
        double direct_cost = quadratic_afe_step_direct_cost[index];
        if (2.0 * z < (a - 1.0) * std::log(z) - target / inv_log2) {
            direct_cost += quadratic_afe_step_direct_slope[index] * z;
        }
        double b = 0.0;
        double best_cost = always_step_ ? HUGE_VAL : direct_cost;
        for (slong terms = 1; terms <= quadratic_afe_step_max_terms;
             ++terms) {
            const double m = static_cast<double>(terms);
            if (!(m < best_cost)) {
                break;
            }
            // B (2 n + B) <= v q / pi, solved without cancellation.
            const double y = std::exp2(longest_step(m)) * qd / pi;
            const double length = FLINT_MIN(
                    std::floor(y / (std::sqrt(nd * nd + y) + nd)),
                    static_cast<double>(max_block_));
            if (!(length >= static_cast<double>(quadratic_afe_step_min_block))) {
                continue;
            }
            const double cost =
                    (quadratic_afe_step_setup_cost + 0.5 * m * (m + 1.0)) /
                            length +
                    m + quadratic_afe_step_value_cost;
            if (cost < best_cost) {
                best_cost = cost;
                b = length;
            }
        }
        if (!(b >= static_cast<double>(quadratic_afe_step_min_block))) {
            return false;
        }
        const double v = pi / qd * b * (2.0 * nd + b);
        const double log2_v = std::log2(v);

        // The R below z that needs the fewest terms for this v: the
        // smallest M with M_R v C^M / (1 - C) <= 2^target.
        const double max_terms =
                static_cast<double>(quadratic_afe_step_max_terms);
        double terms = max_terms + 1.0;
        int radius_exponent = 0;
        for (int k = 0; k < quadratic_afe_step_radii; ++k) {
            const int r = top - k;
            const double radius = std::ldexp(1.0, r);
            if (!(radius > v)) {
                break;
            }
            const double c = v / radius;
            const double need =
                    log2_m_at(k) + log2_v - std::log2(1.0 - c) - target;
            const double m =
                    need <= 0.0 ? 1.0
                                : FLINT_MAX(1.0, std::ceil(need / -std::log2(c)));
            if (m < terms) {
                terms = m;
                radius_exponent = r;
            }
        }
        if (!(terms <= max_terms)) {
            return false;
        }

        // Extra coefficient bits for the cancellation estimate of the error
        // analysis; v < R < z.
        const double cancellation =
                log2_v + v * inv_log2 - (1.0 - a) * std::log2(1.0 - v / z) +
                std::log2((z + 1.0 - a) / z);
        block_ = static_cast<ulong>(b);
        terms_ = static_cast<slong>(terms);
        radius_exponent_ = radius_exponent;
        extra_bits_ = cancellation > 0.0
                              ? static_cast<slong>(std::ceil(cancellation))
                              : 0;
        return true;
    }

public:
    // Starts the block planned by `plan(n, ...)`, anchored at n with
    // anchor_value containing Gamma(a, z_n); coefficients at `prec` plus the
    // planned extra bits.  Returns false, leaving the stepper inactive, when
    // the rigorous bounds do not give R < z_n and v_max < R, or the
    // truncation bound is not finite; `rejection` then names the check.
    bool start(ulong n, const flint::Arb& anchor_value, slong prec) noexcept {
        active_ = false;
        const slong cprec = prec + extra_bits_;
        ensure_tables(cprec + 32);

        flint::Arb z;
        flint::Arb t;
        flint::Arb inv_z;
        flint::Arb power;
        const slong zprec = cprec + 24;
        ::arb_const_pi(z.raw(), zprec);
        ::arb_mul_ui(z.raw(), z.raw(), n, zprec);
        ::arb_mul_ui(z.raw(), z.raw(), n, zprec);
        ::arb_div_ui(z.raw(), z.raw(), q_, zprec);

        // Hypotheses of Lemma 5: 0 < R = 2^r < z_n and v_max < R.
        const slong r = radius_exponent_;
        MagValue v_max;
        MagValue u;
        ::arb_mul_ui(t.raw(), c2_.raw(), block_, cprec);
        ::arb_mul_ui(t.raw(), t.raw(), 2 * n + block_, cprec);
        ::arb_get_mag(v_max.raw(), t.raw());
        ::arb_get_mag_lower(u.raw(), z.raw());
        if (mag_cmp_2exp_si(u.raw(), r) <= 0) {
            rejection_ = Rejection::radius;
            return false;
        }
        if (mag_cmp_2exp_si(v_max.raw(), r) >= 0) {
            rejection_ = Rejection::step;
            return false;
        }

        // Eq. (27) with N = M + 1: R M_R C^N / (N (1 - C)), C = v_max / R,
        // and M_R <= (z - R)^(a-1) e^(R-z) in ball arithmetic as FLINT
        // `taylor_M` (53 bits).
        MagValue c;
        mag_mul_2exp_si(c.raw(), v_max.raw(), -r);
        mag_geom_series(truncation_.raw(), c.raw(),
                        static_cast<ulong>(terms_ + 1));
        ::arb_one(t.raw());
        ::arb_mul_2exp_si(t.raw(), t.raw(), r);
        ::arb_sub(t.raw(), z.raw(), t.raw(), 53);
        ::arb_neg(power.raw(), t.raw());
        ::arb_exp(power.raw(), power.raw(), 53);
        if (shift_ == 1) {
            ::arb_rsqrt(t.raw(), t.raw(), 53);
            ::arb_mul(power.raw(), power.raw(), t.raw(), 53);
        } else if (shift_ == 0) {
            ::arb_inv(t.raw(), t.raw(), 53);
            ::arb_mul(power.raw(), power.raw(), t.raw(), 53);
        }
        ::arb_get_mag(u.raw(), power.raw());
        mag_mul(truncation_.raw(), truncation_.raw(), u.raw());
        mag_mul_2exp_si(truncation_.raw(), truncation_.raw(), r);
        mag_div_ui(truncation_.raw(), truncation_.raw(),
                   static_cast<ulong>(terms_ + 1));
        if (infinite_truncation_) {
            mag_inf(truncation_.raw());
        }
        if (!mag_is_finite(truncation_.raw())) {
            rejection_ = Rejection::truncation;
            return false;
        }

        // K = e^{-z} z^{a-1}.
        ::arb_neg(t.raw(), z.raw());
        ::arb_exp(k_.raw(), t.raw(), cprec);
        if (shift_ != 2) {
            ::arb_inv(inv_z.raw(), z.raw(), cprec);
        }
        if (shift_ == 1) {
            ::arb_rsqrt(t.raw(), z.raw(), cprec);
            ::arb_mul(k_.raw(), k_.raw(), t.raw(), cprec);
        } else if (shift_ == 0) {
            ::arb_mul(k_.raw(), k_.raw(), inv_z.raw(), cprec);
        }

        // Coefficients K p_m / (m + 1), and their magnitudes for `evaluate`,
        // with p_m from the recurrences of "Coefficients by recurrence"
        // above: `t` holds p_m and, for a = 1/2, `sum` holds S_m.
        arb_srcptr inverse_factorial = inverse_factorial_.data();
        arb_ptr coefficient = coefficient_.data();
        flint::Arb sum;
        if (shift_ == 1) {
            // (1 - a) / z = 1 / (2 z), exact from 1 / z.
            ::arb_mul_2exp_si(inv_z.raw(), inv_z.raw(), -1);
        }
        for (slong m = 0; m < terms_; ++m) {
            if (shift_ == 2 || m == 0) {
                // p_m = 1 / m! for a = 1, and p_0 = 1.
                ::arb_set(t.raw(), inverse_factorial + m);
            } else if (shift_ == 0) {
                // p_m = 1 / m! + p_{m-1} / z.
                ::arb_mul(t.raw(), t.raw(), inv_z.raw(), cprec);
                ::arb_add(t.raw(), t.raw(), inverse_factorial + m, cprec);
            } else {
                // p_m = (p_{m-1} + S_{m-1} / (2 z)) / m, and
                // S_m = p_m + S_{m-1} / z below.
                ::arb_mul(sum.raw(), sum.raw(), inv_z.raw(), cprec);
                ::arb_add(t.raw(), t.raw(), sum.raw(), cprec);
                ::arb_div_ui(t.raw(), t.raw(), static_cast<ulong>(m), cprec);
                ::arb_mul_2exp_si(sum.raw(), sum.raw(), 1);
            }
            if (shift_ == 1) {
                ::arb_add(sum.raw(), sum.raw(), t.raw(), cprec);
            }
            ::arb_mul(coefficient + m, t.raw(), k_.raw(), cprec);
            ::arb_div_ui(coefficient + m, coefficient + m,
                         static_cast<ulong>(m + 1), cprec);
            ::arb_get_mag(u.raw(), coefficient + m);
            log2_coefficient_[static_cast<std::size_t>(m)] =
                    mag_get_d_log2_approx(u.raw());
        }

        ::arb_set(anchor_value_.raw(), anchor_value.raw());
        coefficient_prec_ = cprec;
        anchor_ = n;
        next_anchor_ = n + block_;
        active_ = true;
        return true;
    }

    // Gamma(a, z_n) for anchor < n <= next_anchor, to absolute tolerance
    // about 2^target, rounded to `prec`.
    void evaluate(flint::Arb& out, ulong n, double target,
                  slong prec) noexcept {
        const ulong d1 = n - anchor_;
        const ulong d2 = n + anchor_;
        const double v = 3.1415926535897932385 / static_cast<double>(q_) *
                         static_cast<double>(d1) * static_cast<double>(d2);
        const double log2_v = std::log2(v);
        // Bits of Horner step m: the partial sum at step m carries the terms
        // c_k v^(k+1) with k >= m, at most M - m times the largest of them,
        // against 2^target, with a few bits for the M roundings.
        const double slack =
                log2_count_[static_cast<std::size_t>(terms_ - 1)] + 4.0 -
                target;
        std::array<slong, quadratic_afe_step_max_terms> step_prec{};
        double largest = -HUGE_VAL;
        for (slong m = terms_ - 1; m >= 0; --m) {
            largest = FLINT_MAX(
                    largest,
                    log2_coefficient_[static_cast<std::size_t>(m)] +
                            static_cast<double>(m + 1) * log2_v);
            const double bits = std::ceil(
                    largest +
                    log2_count_[static_cast<std::size_t>(terms_ - m - 1)] +
                    slack);
            slong p = WORD(30);
            if (bits >= static_cast<double>(coefficient_prec_)) {
                p = coefficient_prec_;
            } else if (bits > 30.0) {
                p = static_cast<slong>(bits);
            }
            step_prec[static_cast<std::size_t>(m)] = p;
        }

        arb_srcptr coefficient = coefficient_.data();
        const slong prec0 = step_prec[0];
        ::arb_mul_ui(t_.raw(), c2_.raw(), d1, prec0 + 8);
        ::arb_mul_ui(t_.raw(), t_.raw(), d2, prec0 + 8);
        ::arb_neg(t_.raw(), t_.raw());

        ::arb_set_round(acc_.raw(), coefficient + terms_ - 1,
                        step_prec[static_cast<std::size_t>(terms_ - 1)]);
        for (slong m = terms_ - 2; m >= 0; --m) {
            const slong p = step_prec[static_cast<std::size_t>(m)];
            ::arb_mul(acc_.raw(), acc_.raw(), t_.raw(), p);
            ::arb_add(acc_.raw(), acc_.raw(), coefficient + m, p);
        }
        ::arb_mul(acc_.raw(), acc_.raw(), t_.raw(), prec0);
        ::arb_add(out.raw(), anchor_value_.raw(), acc_.raw(), prec);
        ::arb_add_error_mag(out.raw(), truncation_.raw());
    }

private:
    // pi / q and 1 / i! at precision at least `prec`.
    void ensure_tables(slong prec) noexcept {
        if (prec <= table_prec_) {
            return;
        }
        table_prec_ = prec + 64;
        ::arb_const_pi(c2_.raw(), table_prec_);
        ::arb_div_ui(c2_.raw(), c2_.raw(), q_, table_prec_);
        arb_ptr inverse_factorial = inverse_factorial_.data();
        ::arb_one(inverse_factorial);
        for (slong j = 1; j < quadratic_afe_step_max_terms; ++j) {
            const ulong uj = static_cast<ulong>(j);
            ::arb_div_ui(inverse_factorial + j, inverse_factorial + j - 1, uj,
                         table_prec_);
        }
    }

    ulong shift_;
    ulong q_;
    flint::ArbVec inverse_factorial_;
    flint::ArbVec coefficient_;
    flint::Arb c2_;
    flint::Arb k_;
    flint::Arb anchor_value_;
    flint::Arb t_;
    flint::Arb acc_;
    MagValue truncation_;
    std::array<double, quadratic_afe_step_max_terms> log2_coefficient_{};
    // log2(k) for k = 1, ..., the maximum number of terms.
    std::array<double, quadratic_afe_step_max_terms> log2_count_{};
    slong table_prec_ = 0;
    slong coefficient_prec_ = 0;
    slong extra_bits_ = 0;
    slong terms_ = 1;
    slong radius_exponent_ = 0;
    ulong block_ = 0;
    ulong max_block_ = quadratic_afe_step_max_block;
    ulong anchor_ = 0;
    ulong next_anchor_ = 0;
    ulong retry_ = 0;
    bool always_step_ = false;
    bool active_ = false;
    bool exhausted_ = false;
    bool infinite_truncation_ = false;
    Rejection rejection_ = Rejection::radius;
};

// Starts the block that `stepper` planned at n, anchored at `anchor_value`
// containing Gamma(shift / 2, z_n), with coefficients at `prec`.  With
// `audit`, the fault it names is forced on the block once `fault_after`
// blocks of this shift have started, and the started block, or the check
// that rejected the start, is counted.  A rejected start leaves the stepper
// inactive, so the caller evaluates the values directly until a later block
// starts.  Shared by `quadratic_afe_sum` and its test entry.
bool quadratic_afe_start_block(QuadraticAfeGammaStepper& stepper,
                               ulong n,
                               const flint::Arb& anchor_value,
                               slong prec,
                               ulong shift,
                               detail::QuadraticAfeStepAudit* audit) noexcept {
    if (audit != nullptr &&
        audit->fault != detail::QuadraticAfeStepFault::none &&
        audit->blocks[shift] >= audit->fault_after) {
        stepper.force_fault(audit->fault, n);
    }
    if (stepper.start(n, anchor_value, prec)) {
        if (audit != nullptr) {
            ++audit->blocks[shift];
        }
        return true;
    }
    stepper.stop();
    if (audit != nullptr) {
        switch (stepper.rejection()) {
        case QuadraticAfeGammaStepper::Rejection::radius:
            ++audit->rejected_radius[shift];
            break;
        case QuadraticAfeGammaStepper::Rejection::step:
            ++audit->rejected_step[shift];
            break;
        case QuadraticAfeGammaStepper::Rejection::truncation:
            ++audit->rejected_truncation[shift];
            break;
        }
    }
    return false;
}

// FLINT `acb_dirichlet_fmpq_sum_afe` at s in {0, 1} for a real character:
//   sum_{n >= 1} chi(n) Gamma((s + parity) / 2, pi n^2 / q) / n^s,
// truncated at the first n whose tail bound is below `abs_tol`, which is then
// added to the radius, with chi(n) read from `characters` (the sieved values
// of `quadratic_character`, shared by the two sums).  FLINT evaluates the tail bound at every n; here the
// indices n <= m of `quadratic_afe_tail_skip` are not checked.  The stop is
// the same: the rounded bound of `quadratic_afe_tail_bound` is infinite or at
// least the exact F(n) of `quadratic_afe_tail_bound_lower` (each step rounds
// up), F is a product of e^{-pi n^2 / q}, n^{parity - 2} and positive
// constants, so it decreases in n, and so for n <= m the rounded bound is at
// least F(n) >= F(m) >= abs_tol: those n are not below the tolerance.  The gamma values come from the Taylor stepping above
// where it applies, and directly from the closed forms otherwise; once no
// block can start any more, the loop is FLINT's term loop again.  `audit`,
// when given, can turn stepping off and counts the blocks and stepped values.
void quadratic_afe_sum(flint::Arb& res,
                       detail::QuadraticCharacterTable& characters,
                       ulong q,
                       int parity,
                       ulong s,
                       const mag_struct* abs_tol,
                       slong prec,
                       detail::QuadraticAfeStepAudit* audit) noexcept {
    const ulong shift = s + static_cast<ulong>(parity);
    const slong sprime = static_cast<slong>((shift + 1) / 2);
    const double aa = 0.5 * static_cast<double>(shift);
    const double abs_tol_mag = mag_get_d_log2_approx(abs_tol);

    // Extra bits for the chained anchors: the binary length of an estimate
    // of the truncation index, which bounds the number of anchors.  The tail
    // bound is about e^{-pi n^2 / q} (1 + q / pi) 2, so the loop stops near
    // pi n^2 / q = -abs_tol_mag log(2) + log(1 + q / pi) + log(2).
    const double qd = static_cast<double>(q);
    const double z_end = FLINT_MAX(
            1.0, (1.0 - abs_tol_mag) * 0.69314718055994530942 +
                         std::log1p(qd / 3.1415926535897932385));
    const double n_end = std::sqrt(qd * z_end / 3.1415926535897932385) + 2.0;
    const slong guard =
            n_end < 9.0e15 ? static_cast<slong>(FLINT_BIT_COUNT(
                                     static_cast<ulong>(n_end))) + 2
                           : 64;

    MagValue err;
    flint::Arb z;
    flint::Arb term;
    QuadraticAfeGammaStepper stepper(shift, q);
    if (audit != nullptr && !audit->stepping) {
        stepper.disable();
    }

    const ulong skip_through =
            audit != nullptr && !audit->tail_skip
                    ? 0
                    : quadratic_afe_tail_skip(
                              sprime, q, parity, abs_tol, n_end,
                              audit != nullptr ? &audit->skip_evals[shift]
                                               : nullptr);
    if (audit != nullptr) {
        audit->skip_index[shift] = skip_through;
    }

    ::arb_zero(res.raw());

    for (ulong n = 1;; ++n) {
        if (n > skip_through) {
            quadratic_afe_tail_bound(err.raw(), sprime, n, q, parity);
            if (audit != nullptr) {
                ++audit->tail_bounds[shift];
            }
            if (mag_cmp(err.raw(), abs_tol) < 0) {
                ::arb_add_error_mag(res.raw(), err.raw());
                if (audit != nullptr) {
                    audit->stop_index[shift] = n;
                }
                return;
            }
        }

        const int chi = characters.value(n);
        // A term with chi(n) = 0 adds nothing; it is still visited where a
        // block may start at it or carries its anchor to it, and skipped
        // before any setup everywhere else.
        if (chi == 0 && !stepper.visits(n)) {
            continue;
        }
        const bool stepping = !stepper.exhausted();

        // Working precision of FLINT's term: Gamma(a, z) n^-s to `abs_tol`.
        const double nd = static_cast<double>(n);
        const double zz = 3.1415926535897932385 * nd * nd /
                          static_cast<double>(q);
        const double gammainc_mag =
                quadratic_afe_log_gamma_upper_approx(aa, zz) / std::log(2.0);
        const double ns_mag = -static_cast<double>(s) * std::log(nd) /
                              std::log(2.0);
        slong wp = static_cast<slong>(gammainc_mag + ns_mag - abs_tol_mag + 5);
        wp = FLINT_MAX(wp, 30);

        // FLINT's wp2, the precision allowing for cancellation, at which it
        // computes z.  Gamma(a, z) is singular only for a = 0 (shift 0);
        // otherwise Gamma(a) is Gamma(1/2) = sqrt(pi) or Gamma(1) = 1, whose
        // binary exponent (`ARF_EXP` of the midpoint) is 1 in both cases.
        slong wp2;
        if (shift == 0) {
            wp2 = static_cast<slong>(-abs_tol_mag + ns_mag + aa * std::log(zz) +
                                     zz / std::log(2.0) + 5);
        } else {
            wp2 = static_cast<slong>(FLINT_MAX(1.0, gammainc_mag) + ns_mag -
                                     abs_tol_mag + 5);
        }
        wp2 = FLINT_MAX(wp2, 30);

        // Absolute tolerance of Gamma(a, z_n) matching `wp`, and the tighter
        // one of the anchors.
        const double target = abs_tol_mag - 5.0 - ns_mag;
        const double anchor_target = target - static_cast<double>(guard);
        const slong anchor_wp = wp + guard;

        bool have_term = false;
        if (!stepping) {
            // No block can start; evaluate directly below.
        } else if (stepper.active() && n == stepper.next_anchor()) {
            stepper.evaluate(term, n, anchor_target, anchor_wp);
            have_term = true;
            if (audit != nullptr) {
                ++audit->stepped_values[shift];
            }
            if (!stepper.plan(n, anchor_target)) {
                stepper.stop();
            } else {
                quadratic_afe_start_block(stepper, n, term, anchor_wp, shift,
                                          audit);
            }
        } else if (stepper.active()) {
            if (chi != 0) {
                stepper.evaluate(term, n, target, wp);
                have_term = true;
                if (audit != nullptr) {
                    ++audit->stepped_values[shift];
                }
            }
        } else if (stepper.plan(n, anchor_target)) {
            quadratic_afe_gamma_direct(term, z, shift, n, q, anchor_wp,
                                       wp2 + guard);
            have_term = true;
            quadratic_afe_start_block(stepper, n, term, anchor_wp, shift,
                                      audit);
        }

        if (chi == 0) {
            continue;
        }
        if (!have_term) {
            quadratic_afe_gamma_direct(term, z, shift, n, q, wp, wp2);
        }
        if (s == 1) {
            ::arb_div_ui(term.raw(), term.raw(), n, wp);
        }
        if (chi > 0) {
            ::arb_add(res.raw(), res.raw(), term.raw(), prec);
        } else {
            ::arb_sub(res.raw(), res.raw(), term.raw(), prec);
        }
    }
}

// Magnitudes (log2) of FLINT's two AFE sums at s = 1, as in
// `acb_dirichlet_l_fmpq_afe`: m1 and m2 + m2pre estimate the first and the
// scaled second sum, mmax is the larger of the two.
struct QuadraticAfeMagnitudes {
    double m1 = 0.0;
    double m2 = 0.0;
    double m2pre = 0.0;
    double mmax = 0.0;
};

QuadraticAfeMagnitudes quadratic_afe_magnitudes(ulong q, int parity) noexcept {
    const double pi_q = 3.1415926535897932385 / static_cast<double>(q);
    const double inv_log2 = 1.4426950408889634074;
    QuadraticAfeMagnitudes m;
    m.m1 = quadratic_afe_log_gamma_upper_approx(0.5 * (1.0 + parity), pi_q) *
           inv_log2;
    m.m2 = quadratic_afe_log_gamma_upper_approx(0.5 * parity, pi_q) *
           inv_log2;
    m.m2pre = 0.5 * std::log(pi_q) * inv_log2;
    m.mmax = FLINT_MAX(m.m1, m.m2 + m.m2pre);
    return m;
}

// The two sums of FLINT `acb_dirichlet_l_fmpq_afe` at s = 1 with W(chi_D) = 1,
// and their combination: the first sum to the absolute tolerance
// tol1 = 2^log2_tol1 accumulated at prec1, the second to FLINT's
// tol2 = tol1 2^(-m2pre) (about tol1 sqrt(q / pi)) accumulated at prec2,
// combined at `prec`.  Not rounded.
void quadratic_l1_afe_sums(flint::Arb& out,
                           flint::FmpzConstRef discriminant,
                           ulong q,
                           int parity,
                           const QuadraticAfeMagnitudes& m,
                           slong log2_tol1,
                           slong prec1,
                           slong prec2,
                           slong prec,
                           detail::QuadraticAfeStepAudit* audit) noexcept {
    MagValue tol1;
    MagValue tol2;
    mag_one(tol1.raw());
    mag_mul_2exp_si(tol1.raw(), tol1.raw(), log2_tol1);
    mag_mul_2exp_si(tol2.raw(), tol1.raw(), static_cast<slong>(-m.m2pre));

    flint::Arb s1;
    flint::Arb s2;
    flint::Arb t;
    // One table of chi(n) serves both sums.
    detail::QuadraticCharacterTable characters(discriminant);
    quadratic_afe_sum(s1, characters, q, parity, 1, tol1.raw(), prec1,
                      audit);
    quadratic_afe_sum(s2, characters, q, parity, 0, tol2.raw(), prec2,
                      audit);

    // S1 + (pi / q)^(1/2) S2, divided by Gamma((1 + parity) / 2).
    ::arb_const_pi(t.raw(), prec);
    ::arb_div_ui(t.raw(), t.raw(), q, prec);
    ::arb_sqrt(t.raw(), t.raw(), prec);
    ::arb_mul(s2.raw(), s2.raw(), t.raw(), prec);
    ::arb_add(out.raw(), s1.raw(), s2.raw(), prec);
    if (parity == 0) {
        ::arb_const_sqrt_pi(t.raw(), prec);
        ::arb_div(out.raw(), out.raw(), t.raw(), prec);
    }
}

// FLINT `acb_dirichlet_l_fmpq_afe` at s = 1 for chi_D, with W(chi_D) = 1.
bool quadratic_l1_afe(flint::Arb& out,
                      flint::FmpzConstRef discriminant,
                      ulong q,
                      slong precision,
                      detail::QuadraticAfeStepAudit* audit = nullptr)
        noexcept {
    if (q < 3 || precision <= 0) {
        return false;
    }
    const int parity = flint::fmpz_sgn(discriminant) < 0 ? 1 : 0;
    const slong origprec = precision;
    const slong prec = static_cast<slong>(
            static_cast<double>(precision) * 1.001 +
            2 * static_cast<double>(FLINT_BIT_COUNT(q)));

    const QuadraticAfeMagnitudes m = quadratic_afe_magnitudes(q, parity);
    const slong log2_tol1 =
            static_cast<slong>(m.mmax - static_cast<double>(prec));

    slong prec1 =
            static_cast<slong>(static_cast<double>(prec) - (m.mmax - m.m1));
    prec1 = FLINT_MAX(prec1, 32);
    slong prec2 = static_cast<slong>(static_cast<double>(prec) -
                                     (m.mmax - (m.m2 + m.m2pre)));
    prec2 = FLINT_MAX(prec2, 32);

    quadratic_l1_afe_sums(out, discriminant, q, parity, m, log2_tol1, prec1,
                          prec2, prec, audit);
    ::arb_set_round(out.raw(), out.raw(), origprec);
    return ::arb_is_finite(out.raw()) != 0;
}

// Silex deviation from FLINT's precision mapping (see
// `quadratic_dirichlet_l1_with_tolerance`): the same two sums, tail bound and
// per-term working precisions, but the first sum's tolerance 2^log2_tol1 is
// given directly, and both sums and their combination are accumulated at
// `precision`.
bool quadratic_l1_afe_with_tolerance(flint::Arb& out,
                                     flint::FmpzConstRef discriminant,
                                     ulong q,
                                     slong log2_tol1,
                                     slong precision,
                                     detail::QuadraticAfeStepAudit* audit)
        noexcept {
    if (q < 3 || precision <= 0 || log2_tol1 > 0) {
        return false;
    }
    const int parity = flint::fmpz_sgn(discriminant) < 0 ? 1 : 0;
    const QuadraticAfeMagnitudes m = quadratic_afe_magnitudes(q, parity);
    quadratic_l1_afe_sums(out, discriminant, q, parity, m, log2_tol1,
                          precision, precision, precision, audit);
    return ::arb_is_finite(out.raw()) != 0;
}

// Size cap of the quadratic L(1, chi) route: it takes only |D| below
// 2^44 (about 1.76e13).  The approximate functional equation does work
// growing like sqrt(|D| prec), and the evaluation runs inside noexcept calls
// that cannot be interrupted, so without a cap a field with |D| near 2^64
// could run for hours.  At 2^44 the number of terms is about four times
// (sqrt(2^44 / 1e12) < 4.2) that at |D| about 1e12, which the slow tests
// exercise.
// The cap depends on |D| only, not on precision, so whether a field has the
// unconditional route stays a property of the order.  Fields at or above it
// fall back to Belabas-Friedman like any field the route does not handle.
constexpr ulong quadratic_route_max_abs_discriminant_bits = 44;

// Preconditions of the unconditional quadratic route: a maximal order of an
// explicit quadratic-backend field with |D| < 2^44 (see the cap above).
bool quadratic_residue_modulus(ulong& modulus,
                               flint::Fmpz& discriminant,
                               const Order& order) noexcept {
    const NumberField* field = order.parent();
    if (field == nullptr ||
        field->backend_kind() != NumberFieldBackendKind::quadratic) {
        return false;
    }

    flint::Fmpz conductor;
    if (!order.quadratic_conductor(flint::FmpzRef(conductor)) ||
        !flint::fmpz_is_one(conductor)) {
        return false;
    }

    flint::Fmpz abs_discriminant;
    if (!order.discriminant(flint::FmpzRef(discriminant))) {
        return false;
    }
    flint::fmpz_abs(flint::FmpzRef(abs_discriminant),
                    flint::FmpzConstRef(discriminant));
    // Test the size on the fmpz, so the check holds at any word size.
    if (::fmpz_bits(flint::FmpzConstRef(abs_discriminant).raw()) >
            quadratic_route_max_abs_discriminant_bits ||
        !flint::fmpz_abs_fits_ui(flint::FmpzConstRef(abs_discriminant))) {
        return false;
    }

    modulus = flint::fmpz_get_ui(flint::FmpzConstRef(abs_discriminant));
    return modulus != 0;
}

// L(1, chi_D) for the quadratic route, evaluated by FLINT's precision
// mapping at `afe_precision` bits, or at
// quadratic_residue_afe_precision(precision) when `afe_precision` is zero.
// Only the cost and the width of the ball depend on it: the tail bound and
// the per-term precisions are FLINT's at that precision, so the ball is a
// rigorous enclosure at any value.
bool quadratic_residue(flint::Arb& out,
                       const Order& order,
                       slong precision,
                       slong afe_precision = 0) noexcept {
    ulong modulus = 0;
    flint::Fmpz discriminant;
    if (precision <= 0 || afe_precision < 0 ||
        !quadratic_residue_modulus(modulus, discriminant, order)) {
        return false;
    }

    flint::Arb value;
    if (!quadratic_l1_afe(value, flint::FmpzConstRef(discriminant), modulus,
                          afe_precision > 0
                                  ? afe_precision
                                  : detail::quadratic_residue_afe_precision(
                                            precision)) ||
        !flint::arb_is_positive(value)) {
        return false;
    }

    flint::arb_set(flint::ArbRef(out), flint::ArbConstRef(value));
    return true;
}

bool class_regulator_product_from_residue(flint::ArbRef out,
                                          const Order& order,
                                          flint::ArbConstRef residue,
                                          slong precision,
                                          const DiagnosticsContext* diagnostics)
        noexcept {
    SILEX_PROFILE_SCOPE(
            diagnostics, DiagnosticsModule::unit_group,
            "unit_group.zeta_bf.class_regulator_product_from_residue");
    if (!supported_order(order, precision) ||
        !flint::arb_is_finite(residue) ||
        !flint::arb_is_positive(residue)) {
        return false;
    }

    const NumberField* field = order.parent();
    if (field == nullptr) {
        return false;
    }

    Signature sig;
    flint::Fmpz discriminant;
    flint::Fmpz roots;
    if (!sig.compute(*field) ||
        !root_of_unity_order(flint::FmpzRef(roots), *field) ||
        !order.discriminant(flint::FmpzRef(discriminant))) {
        return false;
    }

    flint::Fmpz abs_discriminant;
    flint::Arb product;
    flint::Arb denominator;
    flint::Arb pi;

    flint::fmpz_abs(flint::FmpzRef(abs_discriminant),
                    flint::FmpzConstRef(discriminant));
    flint::arb_set_fmpz(product, flint::FmpzConstRef(abs_discriminant));
    flint::arb_sqrt(product, product, precision);
    flint::arb_mul(product, product, residue, precision);
    flint::arb_mul_fmpz(product, product, flint::FmpzConstRef(roots),
                        precision);

    flint::arb_one(denominator);
    flint::arb_mul_2exp_si(denominator, denominator, sig.r1());
    flint::arb_const_pi(pi, precision);
    flint::arb_mul_2exp_si(pi, pi, 1);
    for (slong i = 0; i < sig.r2(); ++i) {
        flint::arb_mul(denominator, denominator, pi, precision);
    }

    flint::arb_div(product, product, denominator, precision);
    if (!flint::arb_is_finite(product) ||
        !flint::arb_is_positive(product)) {
        return false;
    }

    flint::arb_set(out, flint::ArbConstRef(product));
    return true;
}

slong bf_target_bits(slong precision) noexcept {
    slong bits = precision / 32;
    if (bits < 2) {
        bits = 2;
    }
    if (bits > kBfMaxTargetBits) {
        bits = kBfMaxTargetBits;
    }
    return bits;
}

void bf_target(flint::Arb& out, slong precision) noexcept {
    flint::arb_one(out);
    flint::arb_mul_2exp_si(out, out, -bf_target_bits(precision));
}

bool bf_radius_lt(const flint::Arb& value, const flint::Arb& target) noexcept {
    flint::Arb radius;
    flint::arb_get_rad_arb(radius, value);
    return flint::arb_lt(radius, target);
}

// Rounds `cutoff` up to the next multiple of 9, the only cutoffs the BF term
// accepts.  When that multiple is not representable, which happens only for
// cutoffs above the largest multiple of 9 in a ulong (for example a
// UWORD_MAX cap), it saturates to that largest multiple instead of wrapping.
ulong bf_adjust_cutoff(ulong cutoff) noexcept {
    const ulong remainder = cutoff % 9;
    if (remainder == 0) {
        return cutoff;
    }
    const ulong step = 9 - remainder;
    if (cutoff > UWORD_MAX - step) {
        return cutoff - remainder;
    }
    return cutoff + step;
}

// log(3 * cutoff), without overflowing the product for cutoffs above
// UWORD_MAX / 3.  Smaller cutoffs keep the direct single-log evaluation.
void bf_log_3cutoff(flint::Arb& out, ulong cutoff, slong precision) noexcept {
    if (cutoff <= UWORD_MAX / 3) {
        flint::arb_log_ui(out, 3 * cutoff, precision);
        return;
    }
    flint::Arb log_3;
    flint::arb_log_ui(log_3, 3, precision);
    flint::arb_log_ui(out, cutoff, precision);
    flint::arb_add(out, out, log_3, precision);
}

bool bf_next_cutoff(ulong& next, ulong cutoff, ulong max_cutoff) noexcept {
    if (cutoff >= max_cutoff) {
        next = bf_adjust_cutoff(max_cutoff);
        return false;
    }

    if (cutoff > UWORD_MAX / 2) {
        return false;
    }

    ulong candidate = 2 * cutoff;
    if (candidate > max_cutoff) {
        candidate = max_cutoff;
    }

    next = bf_adjust_cutoff(candidate);
    return next > cutoff;
}

bool bf_power_ui_less_than(ulong& out,
                           ulong base,
                           slong exponent,
                           ulong cutoff) noexcept {
    if (base < 2 || exponent <= 0 || cutoff <= 2) {
        return false;
    }

    const ulong limit = cutoff - 1;
    ulong value = 1;
    for (slong i = 0; i < exponent; ++i) {
        if (value > limit / base) {
            return false;
        }
        value *= base;
    }

    out = value;
    return true;
}

void bf_summand_ui(flint::Arb& out,
                   BfSummandScratch& scratch,
                   ulong norm_power,
                   slong exponent,
                   const flint::Arb& sqrt_cutoff_log_cutoff,
                   slong precision) noexcept {
    flint::arb_sqrt_ui(scratch.sqrt_norm_power, norm_power, precision);

    flint::arb_div_ui(scratch.term1, sqrt_cutoff_log_cutoff, norm_power,
                      precision);
    flint::arb_div_ui(scratch.term1, scratch.term1,
                      static_cast<ulong>(exponent), precision);

    flint::arb_div(scratch.term2, scratch.log_norm,
                   flint::ArbConstRef(scratch.sqrt_norm_power), precision);
    flint::arb_sub(out, scratch.term1, scratch.term2, precision);
}

bool bf_linear_factor_count_from_squarefree_nmod(
        slong& out,
        const flint::NmodPoly& reduced,
        ulong modulus) noexcept {
    const slong degree = nmod_poly_degree(reduced.raw());
    if (degree < 1) {
        return false;
    }
    if (degree == 1) {
        out = 1;
        return true;
    }

    // FLINT 3.5 nmod_poly/powmod_binexp.c and nmod_poly/gcd.c expose the
    // low-level kernels used by their owning-polynomial wrappers.  For the
    // profiled low degrees, fixed scratch storage avoids wrapper allocation
    // while FLINT still computes x^p mod f and gcd(f, x^p - x).
    if (degree <= kBfArrayLinearFactorMaxDegree) {
        constexpr std::size_t kScratchLength =
                static_cast<std::size_t>(
                        kBfArrayLinearFactorMaxDegree + 1);
        std::array<ulong, kScratchLength> x{};
        std::array<ulong, kScratchLength> frobenius{};
        std::array<ulong, kScratchLength> roots{};
        x[1] = 1;
        _nmod_poly_powmod_ui_binexp(
                frobenius.data(), x.data(), modulus,
                reduced.raw()->coeffs, reduced.raw()->length,
                reduced.raw()->mod);
        frobenius[1] =
                nmod_sub(frobenius[1], UWORD(1), reduced.raw()->mod);

        slong frobenius_length = degree;
        while (frobenius_length > 0 &&
               frobenius[static_cast<std::size_t>(
                           frobenius_length - 1)] == 0) {
            --frobenius_length;
        }
        if (frobenius_length == 0) {
            out = degree;
            return true;
        }

        const slong gcd_length = _nmod_poly_gcd(
                roots.data(), reduced.raw()->coeffs, reduced.raw()->length,
                frobenius.data(), frobenius_length, reduced.raw()->mod);
        out = gcd_length - 1;
        return out >= 0 && out <= degree;
    }

    flint::NmodPoly reverse(modulus);
    flint::NmodPoly inverse(modulus);
    flint::NmodPoly frobenius(modulus);
    flint::NmodPoly x(modulus);
    flint::NmodPoly roots(modulus);

    nmod_poly_reverse(reverse.raw(), reduced.raw(), reduced.raw()->length);
    nmod_poly_inv_series(inverse.raw(), reverse.raw(), reduced.raw()->length);
    nmod_poly_powmod_x_ui_preinv(frobenius.raw(), modulus, reduced.raw(),
                                 inverse.raw());

    nmod_poly_set_coeff_ui(x.raw(), 1, 1);
    nmod_poly_sub(frobenius.raw(), frobenius.raw(), x.raw());
    nmod_poly_gcd(roots.raw(), frobenius.raw(), reduced.raw());

    out = nmod_poly_degree(roots.raw());
    return out >= 0 && out <= degree;
}

// Word-size kernel for the number of roots of a squarefree monic
// polynomial f modulo a prime p, deg gcd(f, x^p - x), the same quantity
// bf_linear_factor_count_from_squarefree_nmod computes through FLINT.  It
// serves the batched counts of bf_fill_linear_factor_count_batch for degree
// d at most kWordFrobeniusMaxDegree and p below
// word_frobenius_prime_limit(d), the per-prime counts of
// bf_word_linear_factor_count_ui for d at least 3 in the same range, and
// the cubic residue degrees of bf_word_cubic_residue_degrees_ui.  x^p
// mod f comes from word_x_power_mod
// (residue_field/word_frobenius_internal.hpp), whose comment bounds every
// unreduced sum of the kernel; the Euclidean steps below form single
// products of residues, at most (p - 1)^2.
using detail::kWordFrobeniusMaxDegree;
using detail::word_frobenius_prime_limit;
using detail::word_modulus;
using detail::word_mulmod;
using detail::word_reduce;
using detail::word_square;
using detail::word_x_power_mod;
using detail::WordModulus;
using detail::WordSquare;

// Degree of gcd(a, b) for polynomials of degree `a_degree` and `b_degree`
// (b nonzero) with coefficients reduced modulo the prime, by the Euclidean
// algorithm; both arrays are overwritten.
template <slong Degree>
slong bf_word_gcd_degree(std::array<ulong, Degree + 1>& a,
                         slong a_degree,
                         std::array<ulong, Degree + 1>& b,
                         slong b_degree,
                         const WordModulus& modulus) noexcept {
    while (b_degree > 0) {
        const ulong inverse = n_invmod(
                b[static_cast<std::size_t>(b_degree)], modulus.n);
        while (a_degree >= b_degree) {
            const ulong quotient = word_mulmod(
                    a[static_cast<std::size_t>(a_degree)], inverse,
                    modulus);
            const slong shift = a_degree - b_degree;
            for (slong i = 0; i < b_degree; ++i) {
                ulong& coefficient = a[static_cast<std::size_t>(i + shift)];
                const ulong product = word_mulmod(
                        quotient, b[static_cast<std::size_t>(i)], modulus);
                coefficient = coefficient >= product
                                      ? coefficient - product
                                      : coefficient + modulus.n - product;
            }
            a[static_cast<std::size_t>(a_degree)] = 0;
            --a_degree;
            while (a_degree >= 0 &&
                   a[static_cast<std::size_t>(a_degree)] == 0) {
                --a_degree;
            }
        }
        std::swap(a, b);
        std::swap(a_degree, b_degree);
    }
    // A nonzero constant remainder means coprime inputs.
    return b_degree == 0 ? 0 : a_degree;
}

// The number of roots modulo the prime of f, deg gcd(f, x^p - x), from x^p
// mod f in `power` (overwritten).
template <slong Degree>
slong bf_word_linear_factor_count_from_frobenius(
        std::array<ulong, static_cast<std::size_t>(Degree)>& power,
        const ulong* f,
        const WordModulus& modulus) noexcept {
    constexpr std::size_t kDegree = static_cast<std::size_t>(Degree);
    const ulong n = modulus.n;
    power[1] = power[1] == 0 ? n - 1 : power[1] - 1;
    slong frobenius_degree = Degree - 1;
    while (frobenius_degree >= 0 &&
           power[static_cast<std::size_t>(frobenius_degree)] == 0) {
        --frobenius_degree;
    }
    if (frobenius_degree < 0) {
        return Degree;
    }
    std::array<ulong, kDegree + 1> a{};
    std::array<ulong, kDegree + 1> b{};
    for (std::size_t i = 0; i <= kDegree; ++i) {
        a[i] = f[i];
    }
    for (std::size_t i = 0; i < kDegree; ++i) {
        b[i] = power[i];
    }
    return bf_word_gcd_degree<Degree>(a, Degree, b, frobenius_degree,
                                      modulus);
}

// `f` holds the Degree + 1 coefficients of a monic polynomial reduced
// modulo `modulus.n`, squarefree modulo it.  Returns the number of its
// roots modulo the prime.
template <slong Degree, WordSquare Square = WordSquare::symmetric>
slong bf_word_linear_factor_count(const ulong* f,
                                  const WordModulus& modulus) noexcept {
    std::array<ulong, static_cast<std::size_t>(Degree)> power;
    word_x_power_mod<Degree, Square>(power, f, modulus.n, modulus);
    return bf_word_linear_factor_count_from_frobenius<Degree>(power, f,
                                                              modulus);
}

// The number of roots modulo the prime `p` of the monic polynomial with
// reduced coefficients `f` of degree `degree`, squarefree modulo p, or -1
// when the word kernel does not cover the degree or prime.
slong bf_word_linear_factor_count_dispatch(const ulong* f,
                                           slong degree,
                                           ulong p) noexcept {
    if (p < 2 || p >= word_frobenius_prime_limit(degree)) {
        return -1;
    }
    const WordModulus modulus = word_modulus(p);
    switch (degree) {
    case 1:
        return 1;
    case 2:
        return bf_word_linear_factor_count<2>(f, modulus);
    case 3:
        return bf_word_linear_factor_count<3>(f, modulus);
    case 4:
        return bf_word_linear_factor_count<4>(f, modulus);
    case 5:
        return bf_word_linear_factor_count<5>(f, modulus);
    case 6:
        return bf_word_linear_factor_count<6>(f, modulus);
    case 7:
        return bf_word_linear_factor_count<7>(f, modulus);
    case 8:
        return bf_word_linear_factor_count<8>(f, modulus);
    case 9:
        return bf_word_linear_factor_count<9>(f, modulus);
    case 10:
        return bf_word_linear_factor_count<10>(f, modulus);
    case 11:
        return bf_word_linear_factor_count<11>(f, modulus);
    case 12:
        return bf_word_linear_factor_count<12>(f, modulus);
    case 13:
        return bf_word_linear_factor_count<13>(f, modulus);
    case 14:
        return bf_word_linear_factor_count<14>(f, modulus);
    case 15:
        return bf_word_linear_factor_count<15>(f, modulus);
    case 16:
        return bf_word_linear_factor_count<16>(f, modulus);
    case 17:
        return bf_word_linear_factor_count<17>(f, modulus);
    case 18:
        return bf_word_linear_factor_count<18>(f, modulus);
    case 19:
        return bf_word_linear_factor_count<19>(f, modulus);
    case 20:
        return bf_word_linear_factor_count<20>(f, modulus);
    default:
        return -1;
    }
}

// Test support for ZetaBfTestEntry::word_square: both squarings of `power`
// when it has between 2 and kWordFrobeniusMaxDegree entries, each below
// the word kernel's prime limit for that degree minus one.
template <slong Degree>
bool bf_word_square_for_test(std::vector<ulong>& symmetric,
                             std::vector<ulong>& full,
                             const std::vector<ulong>& power) noexcept {
    constexpr std::size_t kDegree = static_cast<std::size_t>(Degree);
    if (power.size() != kDegree) {
        if constexpr (Degree < kWordFrobeniusMaxDegree) {
            return bf_word_square_for_test<Degree + 1>(symmetric, full,
                                                       power);
        } else {
            return false;
        }
    }
    const ulong limit = word_frobenius_prime_limit(Degree);
    std::array<ulong, kDegree> input{};
    for (std::size_t i = 0; i < kDegree; ++i) {
        if (power[i] > limit - 2) {
            return false;
        }
        input[i] = power[i];
    }
    std::array<ulong, 2 * kDegree - 1> symmetric_square{};
    std::array<ulong, 2 * kDegree - 1> full_square{};
    word_square<Degree, WordSquare::symmetric>(symmetric_square, input);
    word_square<Degree, WordSquare::full>(full_square, input);
    symmetric.assign(symmetric_square.begin(), symmetric_square.end());
    full.assign(full_square.begin(), full_square.end());
    return true;
}

// Test support for ZetaBfTestEntry::word_frobenius: x^p mod f and the root
// count by both squarings, for a monic `f` of degree 2 to
// kWordFrobeniusMaxDegree with coefficients reduced modulo the prime p
// below the word kernel's prime limit for the degree. `f` need not be
// squarefree: the returned "count" is then deg gcd(f, x^p - x), not a root
// count.
template <slong Degree>
bool bf_word_frobenius_for_test(std::vector<ulong>& symmetric,
                                std::vector<ulong>& full,
                                slong& symmetric_count,
                                slong& full_count,
                                const std::vector<ulong>& f,
                                ulong p) noexcept {
    constexpr std::size_t kDegree = static_cast<std::size_t>(Degree);
    if (f.size() != kDegree + 1) {
        if constexpr (Degree < kWordFrobeniusMaxDegree) {
            return bf_word_frobenius_for_test<Degree + 1>(
                    symmetric, full, symmetric_count, full_count, f, p);
        } else {
            return false;
        }
    }
    if (p < 2 || p >= word_frobenius_prime_limit(Degree) ||
        n_is_prime(p) == 0 || f[kDegree] != 1) {
        return false;
    }
    for (std::size_t i = 0; i < kDegree; ++i) {
        if (f[i] >= p) {
            return false;
        }
    }
    const WordModulus modulus = word_modulus(p);
    std::array<ulong, kDegree> symmetric_power{};
    std::array<ulong, kDegree> full_power{};
    word_x_power_mod<Degree, WordSquare::symmetric>(symmetric_power,
                                                    f.data(), modulus.n,
                                                    modulus);
    word_x_power_mod<Degree, WordSquare::full>(full_power, f.data(),
                                               modulus.n, modulus);
    symmetric.assign(symmetric_power.begin(), symmetric_power.end());
    full.assign(full_power.begin(), full_power.end());
    symmetric_count =
            bf_word_linear_factor_count<Degree, WordSquare::symmetric>(
                    f.data(), modulus);
    full_count = bf_word_linear_factor_count<Degree, WordSquare::full>(
            f.data(), modulus);
    return true;
}

bool bf_residue_degrees_from_small_squarefree_nmod(
        std::vector<slong>& out,
        const flint::NmodPoly& reduced,
        ulong modulus,
        const DiagnosticsContext* diagnostics) noexcept {
    const slong degree = nmod_poly_degree(reduced.raw());
    if (degree < 1 || degree > 3) {
        return false;
    }

    out.clear();
    out.reserve(static_cast<std::size_t>(degree));
    if (degree == 1) {
        out.push_back(1);
        return true;
    }

    SILEX_PROFILE_SCOPE(
            diagnostics, DiagnosticsModule::unit_group,
            "unit_group.zeta_bf.term.prime_decomposition_type.nmod."
            "small_degree_roots");
    slong root_count = -1;
    if (!bf_linear_factor_count_from_squarefree_nmod(
                root_count, reduced, modulus)) {
        return false;
    }
    if (degree == 2) {
        if (root_count == 0) {
            out.push_back(2);
            return true;
        }
        if (root_count == 2) {
            out.push_back(1);
            out.push_back(1);
            return true;
        }
        out.clear();
        return false;
    }

    if (root_count == 0) {
        out.push_back(3);
        return true;
    }
    if (root_count == 1) {
        out.push_back(1);
        out.push_back(2);
        return true;
    }
    if (root_count == 3) {
        out.push_back(1);
        out.push_back(1);
        out.push_back(1);
        return true;
    }

    out.clear();
    return false;
}

bool bf_reduce_defining_polynomial_nmod(
        flint::NmodPoly& out,
        const BfResidueDegreeContext& context,
        ulong modulus,
        const DiagnosticsContext* diagnostics) noexcept {
    if (context.defining_degree <= 0 ||
        context.defining_coefficients.size() !=
                static_cast<std::size_t>(context.defining_degree + 1) ||
        modulus < 2) {
        return false;
    }

    SILEX_PROFILE_SCOPE(
            diagnostics, DiagnosticsModule::unit_group,
            "unit_group.zeta_bf.term.prime_decomposition_type.nmod."
            "reduce_coefficients");
    for (slong i = 0; i <= context.defining_degree; ++i) {
        nmod_poly_set_coeff_ui(
                out.raw(), i,
                fmpz_fdiv_ui(context.defining_coefficients[
                                     static_cast<std::size_t>(i)]
                                     .raw(),
                             modulus));
    }
    return nmod_poly_degree(out.raw()) > 0;
}

// The residues -f_0, ..., -f_(Degree - 1) modulo p of the low coefficients
// of a monic f of degree `Degree` reduced modulo p, so that
// x^k = -(f_0 + ... + f_(Degree - 1) x^(Degree - 1)) x^(k - Degree) mod f.
template <slong Degree>
std::array<ulong, static_cast<std::size_t>(Degree)>
bf_word_negated_low_coefficients(
        const std::array<ulong, static_cast<std::size_t>(Degree) + 1>& f,
        ulong p) noexcept {
    std::array<ulong, static_cast<std::size_t>(Degree)> negated{};
    for (std::size_t i = 0; i < negated.size(); ++i) {
        negated[i] = f[i] == 0 ? 0 : p - f[i];
    }
    return negated;
}

// a b mod f for a, b of degree below Degree (at most 8), f monic of degree
// Degree with low coefficients negated in `negated`
// (bf_word_negated_low_coefficients), all reduced modulo p below
// word_frobenius_prime_limit(Degree) = 2^30.  Each unreduced coefficient of
// a b is a sum of at most Degree products of residues, at most
// 8 (p - 1)^2 < 2^63, and each folded value is at most
// (p - 1) + (p - 1)^2; both fit a word and word_reduce reduces them.  The
// coefficients 2 Degree - 2 down to Degree fold from the top down.
template <slong Degree>
std::array<ulong, static_cast<std::size_t>(Degree)> bf_word_mulmod(
        const std::array<ulong, static_cast<std::size_t>(Degree)>& a,
        const std::array<ulong, static_cast<std::size_t>(Degree)>& b,
        const std::array<ulong, static_cast<std::size_t>(Degree)>& negated,
        const WordModulus& modulus) noexcept {
    static_assert(Degree >= 2 && Degree <= 8);
    constexpr std::size_t kDegree = static_cast<std::size_t>(Degree);
    std::array<ulong, 2 * kDegree - 1> product{};
    for (std::size_t i = 0; i < kDegree; ++i) {
        for (std::size_t j = 0; j < kDegree; ++j) {
            product[i + j] += a[i] * b[j];
        }
    }
    for (ulong& coefficient : product) {
        coefficient = word_reduce(coefficient, modulus);
    }
    for (std::size_t k = 2 * kDegree - 2; k >= kDegree; --k) {
        const ulong top = product[k];
        for (std::size_t i = 0; i < kDegree; ++i) {
            ulong& coefficient = product[k - kDegree + i];
            coefficient = word_reduce(coefficient + top * negated[i], modulus);
        }
    }
    std::array<ulong, kDegree> out{};
    for (std::size_t i = 0; i < kDegree; ++i) {
        out[i] = product[i];
    }
    return out;
}

// h(g) mod f by Horner, ((h_(Degree - 1) g + h_(Degree - 2)) g + ...) g
// + h_0, with Degree - 1 products mod f (bf_word_mulmod); h, g and the
// result have degree below Degree.  With g = x^p mod f and h = x^(p^k)
// mod f, h(g) = h(x^p) = h(x)^p = x^(p^(k + 1)) mod f, as g = x^p mod f
// and a(x)^p = a(x^p) in F_p[x].
template <slong Degree>
std::array<ulong, static_cast<std::size_t>(Degree)> bf_word_compose_mod(
        const std::array<ulong, static_cast<std::size_t>(Degree)>& h,
        const std::array<ulong, static_cast<std::size_t>(Degree)>& g,
        const std::array<ulong, static_cast<std::size_t>(Degree)>& negated,
        const WordModulus& modulus) noexcept {
    constexpr std::size_t kDegree = static_cast<std::size_t>(Degree);
    const ulong p = modulus.n;
    std::array<ulong, kDegree> composed{};
    composed[0] = h[kDegree - 1];
    for (std::size_t k = kDegree - 1; k-- > 0;) {
        composed = bf_word_mulmod<Degree>(composed, g, negated, modulus);
        composed[0] = composed[0] + h[k] >= p ? composed[0] + h[k] - p
                                              : composed[0] + h[k];
    }
    return composed;
}

// Residue degrees of a monic quartic f, squarefree modulo a prime p below
// word_frobenius_prime_limit(4), from word-size arithmetic: `f` holds its
// five coefficients reduced modulo p, low to high.  Returns false, leaving
// `out` alone, where it does not decide (p at or above the limit, f not
// monic or a root count of 3, which a squarefree quartic cannot have);
// bf_residue_degrees_from_distinct_deg_nmod (FLINT) then decides.
//
// Distinct-degree factorization (Cohen, GTM 138, Section 3.4.3): for a
// squarefree f, gcd(f, x^p - x) is the product of the linear factors of f,
// and f divides x^(p^2) - x exactly when every irreducible factor of f has
// degree 1 or 2, since x^(p^d) - x is the product of the monic
// irreducibles over F_p of degree dividing d (Lidl and Niederreiter,
// Finite Fields, 2nd ed., 1997, Theorem 3.20).  For a quartic the root
// count r = deg gcd(f, x^p - x) fixes the degrees except at r = 0:
// r = 4 gives 1 1 1 1, r = 2 gives 1 1 2 and r = 1 gives 1 3; at r = 0
// the degrees are 2 2 when f divides x^(p^2) - x and 4 otherwise.  With
// g = x^p mod f, x^(p^2) = (x^p)^p = g(x)^p = g(x^p) = g(g) mod f, as
// a(x)^p = a(x^p) in F_p[x]; one composition of g with itself (three
// products mod f by Horner) replaces a second powering.
//
// The degrees are emitted in the order FLINT's nmod_poly_factor_distinct_deg
// (nmod_poly_factor/factor_distinct_deg.c, FLINT 3) gives them for a
// quartic, so callers see the same vector: its coarse step at n = 4
// (l = 2, m = 1) removes the product of the factors of degree 1 and 2 and
// inserts the irreducible remainder first, then its fine step inserts the
// linear part before the quadratic part.  So 1 3 comes out as {3, 1}, and
// 1 1 2 as {1, 1, 2}.
bool bf_word_quartic_residue_degrees(std::vector<slong>& out,
                                     const std::array<ulong, 5>& f,
                                     ulong p) noexcept {
    if (p < 2 || p >= word_frobenius_prime_limit(4) || f[4] != 1) {
        return false;
    }
    const WordModulus modulus = word_modulus(p);
    std::array<ulong, 4> g{};
    word_x_power_mod<4, WordSquare::symmetric>(g, f.data(), p, modulus);
    std::array<ulong, 4> frobenius = g;
    const slong roots = bf_word_linear_factor_count_from_frobenius<4>(
            frobenius, f.data(), modulus);
    switch (roots) {
    case 4:
        out.assign({1, 1, 1, 1});
        return true;
    case 2:
        out.assign({1, 1, 2});
        return true;
    case 1:
        out.assign({3, 1});
        return true;
    case 0:
        break;
    default:
        return false;
    }

    // g(g) = ((g3 g + g2) g + g1) g + g0 mod f.
    const std::array<ulong, 4> negated = bf_word_negated_low_coefficients<4>(
            f, p);
    const std::array<ulong, 4> composed =
            bf_word_compose_mod<4>(g, g, negated, modulus);
    if (composed[0] == 0 && composed[1] == 1 && composed[2] == 0 &&
        composed[3] == 0) {
        out.assign({2, 2});
    } else {
        out.assign({4});
    }
    return true;
}

// Residue degrees of a monic f of degree Degree, 5 to 8, squarefree modulo
// a prime p below word_frobenius_prime_limit(Degree) = 2^30, from
// word-size arithmetic: `f` holds its Degree + 1 coefficients reduced
// modulo p, low to high.  Returns false, leaving `out` alone, where it
// does not decide (p at or above the limit, f not monic, or counts no
// squarefree f has); bf_residue_degrees_from_distinct_deg_nmod (FLINT)
// then decides.
//
// Distinct-degree factorization (Cohen, GTM 138, Section 3.4.3): x^(p^k)
// - x is the product of the monic irreducibles over F_p of degree dividing
// k (Lidl and Niederreiter, Finite Fields, 2nd ed., 1997, Theorem 3.20),
// so for a squarefree f with n_d irreducible factors of degree d,
// N_k = deg gcd(f, x^(p^k) - x) = sum over d dividing k of d n_d, and
// n_k = (N_k - sum over d < k dividing k of d n_d) / k.  x^(p^k) mod f
// comes from g = x^p mod f by k - 1 compositions (bf_word_compose_mod) and
// N_k from the Euclidean gcd with f
// (bf_word_linear_factor_count_from_frobenius computes
// deg gcd(f, a - x) for any a mod f), with no polynomial division.  Once
// n_1, ..., n_(k-1) are known, every other factor has degree at least k,
// so remaining degree R below 2k is one irreducible factor of degree R
// and ends the loop (k <= Degree / 2 throughout); R below k is impossible
// for a squarefree f and declines.
//
// The degrees are emitted in the order FLINT's nmod_poly_factor_distinct_deg
// (nmod_poly_factor/factor_distinct_deg.c, FLINT 3.3 to 3.6) gives them,
// so callers see the same vector.  For 5 <= n <= 8 it takes l = 2 baby
// steps and m = 2 giant steps (l = ceil(n^beta) with
// beta = (1 - log 2 / log n) / 2, so n^beta = sqrt(n / 2), which is 2 at
// n = 8 in double arithmetic; m = ceil(n / (2 l))).  Its coarse step j
// (0, then 1) multiplies, for each next degree d while 2 d is at most the
// degree of the part v of f not yet removed, the interval polynomial
// x^(p^(2 j + 2)) - x^(p^(2 j + 2 - (d - 2 j))), takes its gcd with v,
// so the factors of degrees up to the last d taken, removes it from v,
// and stops once deg v < 2 (d + 1).  The irreducible remainder v, if any,
// is inserted first; then the fine step inserts the parts of the removed
// factors in increasing degree.  So the factor whose degree exceeds the
// last degree the coarse step covered comes first and the others follow
// in increasing order: 1 2 2 for n = 5 is {1, 2, 2} and 1 1 3 is {3, 1, 1};
// 1 3 4 for n = 8 is {4, 1, 3} (after the linear factor, deg v = 7 < 8, so
// the coarse step covers degree 3 but not 4), and 3 5 is {5, 3}.
template <slong Degree>
bool bf_word_residue_degrees(
        std::vector<slong>& out,
        const std::array<ulong, static_cast<std::size_t>(Degree) + 1>& f,
        ulong p) noexcept {
    static_assert(Degree >= 5 && Degree <= 8);
    constexpr std::size_t kDegree = static_cast<std::size_t>(Degree);
    if (p < 2 || p >= word_frobenius_prime_limit(Degree) || f[kDegree] != 1) {
        return false;
    }
    const WordModulus modulus = word_modulus(p);
    std::array<ulong, kDegree> g{};
    word_x_power_mod<Degree, WordSquare::symmetric>(g, f.data(), p, modulus);
    const std::array<ulong, kDegree> negated =
            bf_word_negated_low_coefficients<Degree>(f, p);

    // counts[d] = n_d.
    std::array<slong, kDegree + 1> counts{};
    std::array<ulong, kDegree> frobenius = g;  // x^(p^k) mod f
    slong remaining = Degree;
    for (slong k = 1; remaining > 0; ++k) {
        if (remaining < 2 * k) {
            if (remaining < k) {
                return false;
            }
            ++counts[static_cast<std::size_t>(remaining)];
            break;
        }
        if (k > 1) {
            frobenius = bf_word_compose_mod<Degree>(frobenius, g, negated,
                                                    modulus);
        }
        std::array<ulong, kDegree> difference = frobenius;
        slong part = bf_word_linear_factor_count_from_frobenius<Degree>(
                difference, f.data(), modulus);
        for (slong d = 1; d < k; ++d) {
            if (k % d == 0) {
                part -= d * counts[static_cast<std::size_t>(d)];
            }
        }
        if (part < 0 || part % k != 0 || part > remaining) {
            return false;
        }
        counts[static_cast<std::size_t>(k)] = part / k;
        remaining -= part;
    }

    // FLINT's coarse step (l = 2, m = 2): the last degree it covers.
    slong covered = 0;
    slong left = Degree;
    slong next = 1;
    for (slong step = 0; step < 2; ++step) {
        const slong first = covered + 1;
        for (slong baby = 0; baby < 2 && 2 * next <= left; ++baby, ++next) {
            covered = next;
        }
        for (slong d = first; d <= covered; ++d) {
            left -= d * counts[static_cast<std::size_t>(d)];
        }
        if (left < 2 * next) {
            break;
        }
    }
    if (left != 0 && counts[static_cast<std::size_t>(left)] != 1) {
        return false;
    }
    out.clear();
    if (left != 0) {
        out.push_back(left);
    }
    for (slong d = 1; d <= covered; ++d) {
        for (slong i = 0; i < counts[static_cast<std::size_t>(d)]; ++i) {
            out.push_back(d);
        }
    }
    return true;
}

// The word-size residue degrees (bf_word_residue_degrees) modulo the prime
// p of a monic integral polynomial of `degree` 5 to 8 with `coefficients`
// (low to high, degree + 1 of them), squarefree modulo p.  Returns false,
// leaving `out` alone, for other degrees, p at or above
// word_frobenius_prime_limit(degree), or where the word path does not
// decide.
template <slong Degree>
bool bf_word_residue_degrees_of_integer_polynomial(
        std::vector<slong>& out,
        const std::vector<flint::Fmpz>& coefficients,
        ulong p) noexcept {
    std::array<ulong, static_cast<std::size_t>(Degree) + 1> f{};
    for (std::size_t i = 0; i < f.size(); ++i) {
        f[i] = fmpz_fdiv_ui(coefficients[i].raw(), p);
    }
    return bf_word_residue_degrees<Degree>(out, f, p);
}

bool bf_word_residue_degrees_dispatch(
        std::vector<slong>& out,
        const std::vector<flint::Fmpz>& coefficients,
        slong degree,
        ulong p) noexcept {
    if (degree < 5 || degree > 8 ||
        coefficients.size() != static_cast<std::size_t>(degree + 1) ||
        p >= word_frobenius_prime_limit(degree)) {
        return false;
    }
    switch (degree) {
    case 5:
        return bf_word_residue_degrees_of_integer_polynomial<5>(
                out, coefficients, p);
    case 6:
        return bf_word_residue_degrees_of_integer_polynomial<6>(
                out, coefficients, p);
    case 7:
        return bf_word_residue_degrees_of_integer_polynomial<7>(
                out, coefficients, p);
    default:
        return bf_word_residue_degrees_of_integer_polynomial<8>(
                out, coefficients, p);
    }
}

// The residue degrees of the squarefree `reduced` (degree at least 1) from
// FLINT's distinct-degree factorization, each degree repeated for each
// irreducible factor of that degree, in the order of FLINT's factors.
// `degree_scratch` has at least deg(reduced) entries.
bool bf_residue_degrees_from_distinct_deg_nmod(
        std::vector<slong>& out,
        const flint::NmodPoly& reduced,
        std::vector<slong>& degree_scratch,
        const DiagnosticsContext* diagnostics) noexcept {
    flint::NmodPolyFactor factorization;
    slong* degree_data = degree_scratch.data();
    {
        SILEX_PROFILE_SCOPE(
                diagnostics, DiagnosticsModule::unit_group,
                "unit_group.zeta_bf.term.prime_decomposition_type.nmod."
                "factor_distinct_deg");
        nmod_poly_factor_distinct_deg(factorization.raw(), reduced.raw(),
                                      &degree_data);
    }
    if (factorization.raw()->num <= 0) {
        return false;
    }

    out.clear();
    out.reserve(static_cast<std::size_t>(nmod_poly_degree(reduced.raw())));
    for (slong i = 0; i < factorization.raw()->num; ++i) {
        const slong degree = degree_scratch[static_cast<std::size_t>(i)];
        const slong product_degree =
                nmod_poly_degree(factorization.raw()->p + i);
        if (degree <= 0 || product_degree <= 0 ||
            product_degree % degree != 0) {
            out.clear();
            return false;
        }

        const slong count = product_degree / degree;
        for (slong j = 0; j < count; ++j) {
            out.push_back(degree);
        }
    }
    return !out.empty();
}

// The residue degrees {1, 2} of a cubic defining polynomial f modulo an odd
// prime p at which the discriminant is a non-square, without x^p mod f.
// Returns false, and leaves `out` alone, for any other degree, for p = 2,
// and when the discriminant is a square or 0 modulo p; those primes keep
// the root count (bf_word_cubic_residue_degrees_ui, or
// bf_residue_degrees_from_small_squarefree_nmod at or above the word
// kernel's prime limit).  An order discriminant that is the square of an
// integer (a cyclic cubic) is a square modulo every p, so the context flag
// cubic_nonsquare_discriminant skips the Jacobi symbol for it.
//
// Stickelberger's theorem (R. G. Swan, Factorization of polynomials over
// finite fields, Pacific J. Math. 12 (1962), 1099-1106, Theorem 1, there
// credited to Stickelberger, 1897): for f monic with p-adic integral
// coefficients, of degree n, squarefree modulo p, with r irreducible
// factors modulo p, r = n mod 2 exactly when disc(f) is a square in Q_p.
// For p odd and disc(f) prime to p, disc(f) is a square in Q_p exactly
// when it is a square modulo p (Hensel's lemma), so
// (disc(f) / p) = (-1)^(n - r).  Here f is monic integral
// (bf_init_residue_degree_context) and the route's gate
// (bf_residue_degree_context_uses_defining_polynomial) has excluded p
// dividing the order discriminant or the equation-order index, so
// disc(f) = [O : Z[theta]]^2 disc(O) (Cohen, GTM 138, Proposition 4.4.4)
// is prime to p, f is squarefree modulo p, and (disc(f) / p) =
// (disc(O) / p).  With n = 3, (disc(O) / p) = -1 gives r = 2, and the only
// splitting of 3 into two parts is 1 + 2: one root, as the root count would
// find, returned as {1, 2} in the order of the root-count path.
bool bf_cubic_nonsquare_discriminant_residue_degrees_ui(
        std::vector<slong>& out,
        const BfResidueDegreeContext& context,
        ulong p) noexcept {
    if (!context.cubic_nonsquare_discriminant ||
        context.defining_degree != 3 || !context.has_order_discriminant ||
        p < 3 || (p & 1) == 0) {
        return false;
    }
    const ulong residue = fmpz_fdiv_ui(context.order_discriminant.raw(), p);
    if (residue == 0 || n_jacobi_unsigned(residue, p) != -1) {
        return false;
    }
    out.assign({1, 2});
    return true;
}

// `value` modulo p in [0, p), as fmpz_fdiv_ui, without its call for a
// small (non-mpz) integer.
ulong bf_fmpz_fdiv_ui_inline(const flint::Fmpz& value, ulong p) noexcept {
    const fmpz raw = *value.raw();
    if (COEFF_IS_MPZ(raw)) {
        return fmpz_fdiv_ui(value.raw(), p);
    }
    if (raw >= 0) {
        return static_cast<ulong>(raw) % p;
    }
    const ulong residue = (UWORD(0) - static_cast<ulong>(raw)) % p;
    return residue == 0 ? 0 : p - residue;
}

// The residue degrees of a cubic defining polynomial f modulo a prime p
// below word_frobenius_prime_limit(3), from its root count
// deg gcd(f, x^p - x) by the word-size kernel
// (bf_word_linear_factor_count<3>), the same quantity
// bf_linear_factor_count_from_squarefree_nmod computes through FLINT's
// _nmod_poly_powmod_ui_binexp and _nmod_poly_gcd (FLINT 3.5
// nmod_poly/powmod_binexp.c, nmod_poly/gcd.c) for the root-count path of
// bf_residue_degrees_from_small_squarefree_nmod.  Returns false, leaving
// `out` alone, for any other degree, for p at or above the limit, and for
// a root count other than 0, 1 or 3; those primes keep that path.
//
// f is monic integral (bf_init_residue_degree_context), so its leading
// coefficient is 1 modulo every p and is not reduced.  The route's gate
// (bf_residue_degree_context_uses_defining_polynomial) has excluded p
// dividing the order discriminant or the equation-order index, so f is
// squarefree modulo p (disc(f) = [O : Z[theta]]^2 disc(O), Cohen, GTM 138,
// Proposition 4.4.4) and splits into distinct monic irreducible factors
// whose degrees sum to 3.  The number of its roots in F_p is the number of
// linear factors, deg gcd(f, x^p - x), since x^p - x is the product of the
// x - a over F_p (Lidl and Niederreiter, Finite Fields, 2nd ed., 1997,
// Lemma 2.4).  Of the partitions of 3, {3} has no linear factor, {1, 2}
// one, and {1, 1, 1} three, so the count determines the degrees; the lists
// are those of the root-count path, in its order.  A count of 2 cannot
// occur for a squarefree cubic and falls back with it.
bool bf_word_cubic_residue_degrees_ui(std::vector<slong>& out,
                                      const BfResidueDegreeContext& context,
                                      ulong p) noexcept {
    if (context.defining_degree != 3 ||
        context.defining_coefficients.size() != 4 || p < 2 ||
        p >= word_frobenius_prime_limit(3)) {
        return false;
    }
    std::array<ulong, 4> f;
    for (std::size_t i = 0; i < 3; ++i) {
        f[i] = bf_fmpz_fdiv_ui_inline(context.defining_coefficients[i], p);
    }
    f[3] = 1;
    const slong count =
            bf_word_linear_factor_count<3>(f.data(), word_modulus(p));
    switch (count) {
    case 0:
        out.assign(1, 3);
        return true;
    case 1:
        out.assign({1, 2});
        return true;
    case 3:
        out.assign(3, 1);
        return true;
    default:
        return false;
    }
}

// `discriminant_character` false skips
// bf_cubic_nonsquare_discriminant_residue_degrees_ui, and `word_root_count`
// false skips bf_word_cubic_residue_degrees_ui, as test references.
bool bf_residue_degrees_from_equation_order_nmod(
        std::vector<slong>& out,
        const Order& order,
        const BfResidueDegreeContext& context,
        std::vector<slong>& degree_scratch,
        ulong modulus,
        const DiagnosticsContext* diagnostics,
        bool discriminant_character = true,
        bool word_root_count = true) noexcept {
    SILEX_PROFILE_SCOPE(
            diagnostics, DiagnosticsModule::unit_group,
            "unit_group.zeta_bf.term.prime_decomposition_type.nmod");
    if (degree_scratch.size() <
                static_cast<std::size_t>(context.defining_degree) ||
        modulus < 2) {
        return false;
    }
    if (discriminant_character &&
        bf_cubic_nonsquare_discriminant_residue_degrees_ui(out, context,
                                                           modulus)) {
        return true;
    }
    // A cubic below the word kernel's prime limit takes its degrees from
    // the word-size root count, before the order data's stored degrees,
    // which never hold a cubic's (see below).  `word_root_count` false
    // skips it, as a test reference.
    if (word_root_count &&
        bf_word_cubic_residue_degrees_ui(out, context, modulus)) {
        return true;
    }

    // The degrees depend only on the defining polynomial and p, so each
    // order data keeps those computed below, by the word path or the
    // distinct-degree factorization (same values, same order),
    // (OrderAccess::defining_polynomial_residue_degrees): the GRH
    // factor-base bound, the norm-bounded factor-base build and the
    // Belabas-Friedman sums over one order then factor each p once.  The
    // root count of degrees 1 to 3 is not stored.  Every caller has passed
    // the route's gate for p
    // (bf_residue_degree_context_uses_defining_polynomial), and `context`
    // was set up from `order` (bf_init_residue_degree_context).
    if (detail::OrderAccess::defining_polynomial_residue_degrees(
                out, order, modulus)) {
        return true;
    }

    // A defining polynomial of degree 4 to 8 below the word kernel's prime
    // limit takes the word-size degrees (bf_word_quartic_residue_degrees,
    // bf_word_residue_degrees_dispatch), stored like FLINT's.  The defining
    // polynomial is monic integral (bf_init_residue_degree_context) and p
    // divides neither the order discriminant nor the equation-order index,
    // so it is squarefree modulo p (disc(f) = [O : Z[theta]]^2 disc(O),
    // Cohen, GTM 138, Proposition 4.4.4).
    if (context.defining_degree == 4 &&
        context.defining_coefficients.size() == 5 &&
        modulus < word_frobenius_prime_limit(4)) {
        std::array<ulong, 5> f{};
        for (std::size_t i = 0; i < f.size(); ++i) {
            f[i] = fmpz_fdiv_ui(context.defining_coefficients[i].raw(),
                                modulus);
        }
        if (bf_word_quartic_residue_degrees(out, f, modulus)) {
            detail::OrderAccess::store_defining_polynomial_residue_degrees(
                    order, modulus, out);
            return true;
        }
    } else if (bf_word_residue_degrees_dispatch(
                       out, context.defining_coefficients,
                       context.defining_degree, modulus)) {
        detail::OrderAccess::store_defining_polynomial_residue_degrees(
                order, modulus, out);
        return true;
    }

    flint::NmodPoly reduced(modulus);
    if (!bf_reduce_defining_polynomial_nmod(reduced, context, modulus,
                                            diagnostics)) {
        return false;
    }

    if (bf_residue_degrees_from_small_squarefree_nmod(out, reduced, modulus,
                                                      diagnostics)) {
        return true;
    }
    if (!bf_residue_degrees_from_distinct_deg_nmod(out, reduced,
                                                   degree_scratch,
                                                   diagnostics)) {
        return false;
    }
    detail::OrderAccess::store_defining_polynomial_residue_degrees(
            order, modulus, out);
    return true;
}

bool bf_init_residue_degree_context(
        BfResidueDegreeContext& out,
        const Order& order,
        const FactorBase* residue_degree_base = nullptr) noexcept {
    const NumberField* field = order.parent();
    if (field == nullptr || !order.is_maximal() ||
        field->raw_flint_field() == nullptr ||
        !fmpq_poly_is_monic_integral(field->raw_flint_field()->pol)) {
        return false;
    }

    BfResidueDegreeContext next;
    next.defining_polynomial = field->raw_flint_field()->pol;
    next.defining_degree = fmpq_poly_degree(next.defining_polynomial);
    next.defining_coefficients.reserve(
            static_cast<std::size_t>(next.defining_degree + 1));
    for (slong i = 0; i <= next.defining_degree; ++i) {
        flint::Fmpz coeff;
        fmpq_poly_get_coeff_fmpz(coeff.raw(), next.defining_polynomial, i);
        next.defining_coefficients.push_back(std::move(coeff));
    }
    next.cyclotomic_index =
            detail::cyclotomic_defining_polynomial_index(*field);
    next.real_cyclotomic_index =
            next.cyclotomic_index != 0
                    ? 0
                    : detail::real_cyclotomic_defining_polynomial_index(
                              *field);
    if (!order.discriminant(flint::FmpzRef(next.order_discriminant))) {
        return false;
    }
    next.has_order_discriminant = true;
    next.has_defining_polynomial_route = true;
    next.cubic_nonsquare_discriminant =
            next.defining_degree == 3 &&
            fmpz_is_square(next.order_discriminant.raw()) == 0;

    if (!order.is_equation_order()) {
        // [O : Z[theta]], cached in the order data on first use, so repeated
        // contexts on one order compute it once.  For this maximal order the
        // cache takes it from disc(f) / disc(O) (OrderAccess::
        // equation_order_index), the same value as the order_index against
        // Order::equation_order of the parent field that this function built
        // before.
        if (!detail::OrderAccess::equation_order_index(
                    flint::FmpzRef(next.equation_index), order)) {
            return false;
        }
        next.check_equation_index = true;
    }

    if (residue_degree_base != nullptr &&
        residue_degree_base->is_defined() &&
        residue_degree_base->rational_prime_blocks_are_complete() &&
        same_order_parent(residue_degree_base->parent(), &order)) {
        next.residue_degree_base = residue_degree_base;
        next.has_complete_residue_degree_base = true;
    }

    out = std::move(next);
    return true;
}

bool bf_residue_degree_context_uses_defining_polynomial(
        const BfResidueDegreeContext& context,
        ulong p) noexcept {
    if (!context.has_defining_polynomial_route ||
        context.defining_polynomial == nullptr) {
        return false;
    }
    if (context.has_order_discriminant &&
        fmpz_fdiv_ui(context.order_discriminant.raw(), p) == 0) {
        return false;
    }
    return !context.check_equation_index ||
           fmpz_fdiv_ui(context.equation_index.raw(), p) != 0;
}

// The degrees of the irreducible factors of the defining polynomial modulo
// a prime `p` not dividing n, when it is exactly Phi_n
// (context.cyclotomic_index = n) or exactly psi_n
// (context.real_cyclotomic_index = n), in closed form.  Returns false, and
// leaves `out` alone, when neither index applies or p divides n; those
// primes keep the nmod path.
//
// Phi_n modulo p is a product of phi(n)/f distinct monic irreducible
// factors of degree f, the order of p modulo n (Lidl and Niederreiter,
// Finite Fields, 2nd ed., 1997, Theorem 2.47(ii)).
//
// psi_n, n >= 3, of degree d = phi(n) / 2: as for the linear count in
// bf_linear_residue_degree_count_from_defining_polynomial_ui, the roots of
// psi_n modulo p are the d distinct elements a_k = zeta^k + zeta^-k of an
// extension of F_p, for zeta of exact order n and k in (Z/n)^* up to sign,
// so psi_n is squarefree modulo p.  Frobenius sends a_k to
// a_k^p = zeta^(pk) + zeta^(-pk) = a_(pk).  The irreducible factors of a
// squarefree polynomial over F_p correspond to the Frobenius orbits on its
// roots, each of degree its orbit's length (Lidl and Niederreiter, Theorem
// 2.14: the roots of an irreducible polynomial of degree m over F_q are
// alpha, alpha^q, ..., alpha^(q^(m-1)), all distinct).  The orbit of a_k is the a_(p^j k);
// its length is the least f >= 1 with p^f k = +-k mod n, that is with
// p^f = +-1 mod n since k is invertible modulo n.  This f, the order of p in
// (Z/n)^* / {+-1}, does not depend on k, so psi_n modulo p is a product of
// d/f irreducible factors of degree f.  The case f = 1 is the linear count's
// p = +-1 mod n.
//
// Every factor has the same degree, so the list equals the distinct-degree
// factorisation's.  The loop bound is only a guard: f divides the order
// of (Z/n)^*, phi(n), for Phi_n, and that of (Z/n)^* / {+-1}, d, for psi_n,
// so f is at most the degree.
bool bf_cyclotomic_residue_degrees_ui(std::vector<slong>& out,
                                      const BfResidueDegreeContext& context,
                                      ulong p) noexcept {
    const bool real = context.cyclotomic_index == 0;
    const ulong n = real ? context.real_cyclotomic_index
                         : context.cyclotomic_index;
    const slong degree = context.defining_degree;
    if (n == 0 || p < 2 || n % p == 0 || degree <= 0) {
        return false;
    }

    const ulong residue = p % n;
    const ulong one = UWORD(1) % n;
    const ulong minus_one = n - 1;
    const ulong n_inverse = n_preinvert_limb(n);
    ulong power = residue;
    slong f = 1;
    while (power != one && !(real && power == minus_one)) {
        if (f >= degree) {
            return false;
        }
        power = n_mulmod2_preinv(power, residue, n, n_inverse);
        ++f;
    }
    if (degree % f != 0) {
        return false;
    }
    out.assign(static_cast<std::size_t>(degree / f), f);
    return true;
}

bool bf_residue_degrees_from_defining_polynomial_ui(
        std::vector<slong>& out,
        const BfResidueDegreeContext& context,
        const Order& order,
        std::vector<slong>& degree_scratch,
        ulong p,
        const DiagnosticsContext* diagnostics) noexcept {
    if (!bf_residue_degree_context_uses_defining_polynomial(context, p)) {
        return false;
    }
    if (bf_cyclotomic_residue_degrees_ui(out, context, p)) {
        return true;
    }

    return bf_residue_degrees_from_equation_order_nmod(
            out, order, context, degree_scratch, p, diagnostics);
}

// Linear factor counts of the defining polynomial for consecutive primes,
// computed in one pass by bf_fill_linear_factor_count_batch before a BF
// prime loop.  `primes` is increasing and holds only the primes the pass
// counted.
struct BfLinearFactorCountBatch {
    std::vector<ulong> primes;
    std::vector<slong> counts;
    std::size_t hint = 0;
};

// The per-prime kernel choice of
// bf_linear_residue_degree_count_from_defining_polynomial_ui.
enum class BfLinearFactorKernel { word_then_nmod, nmod };

// The number of distinct roots in F_p of the quadratic
// f = lead x^2 + b x + c modulo the prime `p`, given its coefficients
// reduced modulo p, in closed form: deg gcd(f, x^p - x), the count the nmod
// path computes with x^p mod f and a gcd.  Since x^p - x is the product of
// x - a over the elements a of F_p (Lidl and Niederreiter, Finite Fields,
// 2nd ed., 1997, Lemma 2.4) and has no repeated factor, gcd(f, x^p - x) is
// the product of x - a over the distinct roots a of f in F_p, so its degree
// is their number.  Returns false, and leaves `out` alone, unless
// lead = 1 and b, c are below p, so a quadratic that is not monic modulo p
// keeps the nmod path.
//
// For p = 2 the roots are found by evaluation: f(0) = c and
// f(1) = 1 + b + c.
//
// For odd p, completing the square gives
// f = (x + b/2)^2 - disc/4 with disc = b^2 - 4c, so the roots of f are
// x = -b/2 + s for the s in F_p with s^2 = disc/4, and their number is
// that of the square roots of disc/4.  When disc = 0 that is the single
// root s = 0 (f is then the square of x + b/2, a double root, counted
// once).  Otherwise disc/4 has two square roots +-s, distinct since p is
// odd, when it is a nonzero square modulo p, and none when it is not; the
// Legendre symbol (disc / p) = (disc/4 / p) is +1 or -1 in these two
// cases (its definition), so the count is 1 + (disc / p).  For odd prime p
// the Legendre symbol is the Jacobi symbol FLINT's n_jacobi_unsigned
// computes (its contract: any limb x, odd y).
bool bf_quadratic_linear_factor_count_ui(slong& out,
                                         ulong c,
                                         ulong b,
                                         ulong lead,
                                         ulong p) noexcept {
    if (lead != 1 || p < 2 || c >= p || b >= p) {
        return false;
    }
    if (p == 2) {
        out = static_cast<slong>(c == 0) +
              static_cast<slong>(((UWORD(1) + b + c) & 1) == 0);
        return true;
    }
    const ulong b_square = n_mulmod2(b, b, p);
    const ulong c_double = n_addmod(c, c, p);
    const ulong c_quadruple = n_addmod(c_double, c_double, p);
    const ulong discriminant = n_submod(b_square, c_quadruple, p);
    out = discriminant == 0
                  ? WORD(1)
                  : WORD(1) + n_jacobi_unsigned(discriminant, p);
    return true;
}

// The closed-form count of bf_quadratic_linear_factor_count_ui for the
// context's defining polynomial modulo `p`, when it has degree 2.
// Returns false, and leaves `out` alone, otherwise.
bool bf_quadratic_defining_polynomial_count_ui(
        slong& out,
        const BfResidueDegreeContext& context,
        ulong p) noexcept {
    if (context.defining_degree != 2 ||
        context.defining_coefficients.size() != 3) {
        return false;
    }
    return bf_quadratic_linear_factor_count_ui(
            out, fmpz_fdiv_ui(context.defining_coefficients[0].raw(), p),
            fmpz_fdiv_ui(context.defining_coefficients[1].raw(), p),
            fmpz_fdiv_ui(context.defining_coefficients[2].raw(), p), p);
}

// The number of roots modulo `p` of the defining polynomial by the word
// kernel, when its degree is at least 3 (degree 2 takes the closed form of
// bf_quadratic_linear_factor_count_ui) and within the word kernel's range,
// for bf_linear_residue_degree_count_from_defining_polynomial_ui.  For
// degrees 3 to kBfArrayLinearFactorMaxDegree it replaces FLINT's
// fixed-scratch path of bf_linear_factor_count_from_squarefree_nmod, and
// above that FLINT's nmod_poly_powmod_x_ui_preinv path; all compute the
// degree of the same gcd(f, x^p - x).
// The context's defining polynomial is monic and integral
// (bf_init_residue_degree_context), as the word kernel requires; the
// leading coefficient is checked anyway.  `p` does not divide the order
// discriminant, so the reduction is squarefree, as for the nmod path.
// Returns false, and leaves `out` alone, when the kernel does not apply.
bool bf_word_linear_factor_count_ui(slong& out,
                                    const BfResidueDegreeContext& context,
                                    ulong p,
                                    const DiagnosticsContext* diagnostics)
        noexcept {
    const slong degree = context.defining_degree;
    if (degree < 3 || degree > kWordFrobeniusMaxDegree ||
        p >= word_frobenius_prime_limit(degree) ||
        context.defining_coefficients.size() !=
                static_cast<std::size_t>(degree + 1)) {
        return false;
    }

    SILEX_PROFILE_SCOPE(
            diagnostics, DiagnosticsModule::unit_group,
            "unit_group.zeta_bf.term.prime_decomposition_type.word");
    std::array<ulong, static_cast<std::size_t>(
                              kWordFrobeniusMaxDegree + 1)>
            reduced{};
    for (slong i = 0; i <= degree; ++i) {
        reduced[static_cast<std::size_t>(i)] = fmpz_fdiv_ui(
                context.defining_coefficients[static_cast<std::size_t>(i)]
                        .raw(),
                p);
    }
    if (reduced[static_cast<std::size_t>(degree)] != 1) {
        return false;
    }
    const slong count =
            bf_word_linear_factor_count_dispatch(reduced.data(), degree, p);
    if (count < 0 || count > degree) {
        return false;
    }
    out = count;
    return true;
}

bool bf_linear_factor_count_batch_lookup(slong& out,
                                         BfLinearFactorCountBatch* batch,
                                         ulong p) noexcept {
    if (batch == nullptr || batch->primes.empty()) {
        return false;
    }
    std::size_t index = batch->hint;
    if (index >= batch->primes.size() || batch->primes[index] != p) {
        auto it = std::lower_bound(batch->primes.begin(),
                                   batch->primes.end(), p);
        if (it == batch->primes.end() || *it != p) {
            return false;
        }
        index = static_cast<std::size_t>(it - batch->primes.begin());
    }
    out = batch->counts[index];
    batch->hint = index + 1;
    return true;
}

// The number of linear factors of the defining polynomial modulo `p`, when
// the defining-polynomial route applies to `p`.  `cache`, when given, holds
// the counts already computed for this order (ZetaBfResidueDegreeCache);
// `batch`, when given, the counts of a batched pass over the primes.
//
// When the defining polynomial is exactly the cyclotomic polynomial Phi_n
// (context.cyclotomic_index = n), the count has a closed form.  For a prime
// p not dividing n, Phi_n modulo p is a product of phi(n)/k distinct monic
// irreducible factors of degree k, the order of p modulo n (Lidl and
// Niederreiter, Finite Fields, 2nd ed., 1997, Theorem 2.47(ii); in field
// terms, p splits in Q(zeta_n) into phi(n)/k primes of residue degree k,
// Washington, Introduction to Cyclotomic Fields, 2nd ed., 1997, Theorem
// 2.13).  So deg gcd(Phi_n, x^p - x) is phi(n), the degree, when
// p = 1 mod n, and 0 otherwise.  This is a fact about the polynomial
// modulo p alone, independent of the order.
// Primes dividing n keep the nmod path.  The discriminant check skips most
// of them, but not p = 2 for n = 2 mod 4, where 2 is unramified
// (Phi_n(x) = Phi_{n/2}(-x)).
//
// When it is instead exactly psi_n, the minimal polynomial of
// 2 cos(2 pi / n), n >= 3 (context.real_cyclotomic_index = n), the same
// holds with p = +-1 mod n.  Since x^d psi_n(x + 1/x) = Phi_n(x),
// d = phi(n) / 2, the roots of psi_n modulo a prime p not dividing n are
// the zeta^k + zeta^-k for zeta of exact order n and k coprime to n,
// 0 < k < n / 2, and they are distinct for n >= 3 (zeta^a + zeta^-a =
// zeta^b + zeta^-b forces zeta^a = zeta^b or zeta^a = zeta^-b).  Frobenius
// sends the root for k to the root for p k, so a root lies in F_p exactly
// when p k = +-k mod n, that is when p = +-1 mod n, for every k at once;
// the count is then d, the degree, and otherwise 0.  That the roots of
// Phi_n modulo p are the elements of exact order n is the definition of
// the cyclotomic polynomial Q_n together with Phi_n reducing to Q_n over
// F_p (Lidl and Niederreiter, Theorem 2.47(ii)); the
// derivation is the one SplitPrimeResultant::add_next_split_prime uses
// for its split-prime closed form.  Primes dividing n keep the nmod path,
// as for Phi_n.  The cache is read and written as for any other count.
//
// Otherwise the count is deg gcd(f, x^p - x) for the defining polynomial f
// reduced modulo p.  With `kernel` word_then_nmod, a quadratic f takes the
// closed form of bf_quadratic_linear_factor_count_ui, and a degree from 3
// to kWordFrobeniusMaxDegree with p below word_frobenius_prime_limit takes
// bf_word_linear_factor_count_dispatch, the kernel of the batched pass
// bf_fill_linear_factor_count_batch, in place of FLINT's x^p mod f and
// gcd in bf_linear_factor_count_from_squarefree_nmod.  All compute the degree
// of the same gcd, which is unique, so the count is the same; the tests
// compare them.  `kernel` nmod keeps the FLINT path for every prime, as a
// test reference.
bool bf_linear_residue_degree_count_from_defining_polynomial_ui(
        slong& out,
        const BfResidueDegreeContext& context,
        ulong p,
        const DiagnosticsContext* diagnostics,
        detail::ZetaBfResidueDegreeCache* cache,
        BfLinearFactorCountBatch* batch = nullptr,
        BfLinearFactorKernel kernel =
                BfLinearFactorKernel::word_then_nmod) noexcept {
    if (!bf_residue_degree_context_uses_defining_polynomial(context, p)) {
        return false;
    }
    if (bf_linear_factor_count_cache_lookup(out, cache, p, diagnostics)) {
        return true;
    }
    if (bf_linear_factor_count_batch_lookup(out, batch, p)) {
        bf_linear_factor_count_cache_store(cache, p, out);
        return true;
    }
    const ulong cyclotomic = context.cyclotomic_index;
    if (cyclotomic != 0 && cyclotomic % p != 0) {
        out = p % cyclotomic == 1 % cyclotomic ? context.defining_degree : 0;
        bf_linear_factor_count_cache_store(cache, p, out);
        return true;
    }
    const ulong real_cyclotomic = context.real_cyclotomic_index;
    if (real_cyclotomic != 0 && real_cyclotomic % p != 0) {
        const ulong residue = p % real_cyclotomic;
        out = residue == 1 || residue == real_cyclotomic - 1
                      ? context.defining_degree
                      : 0;
        bf_linear_factor_count_cache_store(cache, p, out);
        return true;
    }
    if (kernel == BfLinearFactorKernel::word_then_nmod &&
        bf_quadratic_defining_polynomial_count_ui(out, context, p)) {
        bf_linear_factor_count_cache_store(cache, p, out);
        return true;
    }
    if (kernel == BfLinearFactorKernel::word_then_nmod &&
        bf_word_linear_factor_count_ui(out, context, p, diagnostics)) {
        bf_linear_factor_count_cache_store(cache, p, out);
        return true;
    }

    SILEX_PROFILE_SCOPE(
            diagnostics, DiagnosticsModule::unit_group,
            "unit_group.zeta_bf.term.prime_decomposition_type.nmod");
    flint::NmodPoly reduced(p);
    if (!bf_reduce_defining_polynomial_nmod(reduced, context, p,
                                            diagnostics)) {
        return false;
    }

    SILEX_PROFILE_SCOPE(
            diagnostics, DiagnosticsModule::unit_group,
            "unit_group.zeta_bf.term.prime_decomposition_type.nmod."
            "cutoff_linear_factors");
    if (!bf_linear_factor_count_from_squarefree_nmod(out, reduced, p)) {
        return false;
    }
    bf_linear_factor_count_cache_store(cache, p, out);
    return true;
}

// Whether `cache` already holds the residue degrees or the linear factor
// count of `p`.
bool bf_residue_degree_cache_covers(
        const detail::ZetaBfResidueDegreeCache* cache, ulong p) noexcept {
    if (cache == nullptr) {
        return false;
    }
    const auto entry = std::lower_bound(
            cache->entries.begin(), cache->entries.end(), p,
            [](const detail::ZetaBfResidueDegreeCacheEntry& existing,
               ulong prime) {
                return existing.p < prime;
            });
    if (entry != cache->entries.end() && entry->p == p) {
        return true;
    }
    const auto count = std::lower_bound(
            cache->linear_factor_counts.begin(),
            cache->linear_factor_counts.end(), p,
            [](const detail::ZetaBfLinearFactorCountEntry& existing,
               ulong prime) {
                return existing.p < prime;
            });
    return count != cache->linear_factor_counts.end() && count->p == p;
}

// Counts, in one pass with the word kernel (the closed form of
// bf_quadratic_linear_factor_count_ui for a quadratic), the linear factors
// of the defining polynomial modulo every prime in [first, end) that the
// defining-polynomial route covers and `cache` does not, for
// bf_linear_residue_degree_count_from_defining_polynomial_ui.  The count is
// the per-prime quantity deg gcd(f, x^p - x); primes or degrees outside the
// word kernel are left to the per-prime path.  A cyclotomic or
// real-subfield cyclotomic defining polynomial (Phi_n or psi_n) gets no
// batch: the per-prime path counts it in closed form.
void bf_fill_linear_factor_count_batch(
        BfLinearFactorCountBatch& out,
        const BfResidueDegreeContext& context,
        ulong first,
        ulong end,
        const detail::ZetaBfResidueDegreeCache* cache,
        const DiagnosticsContext* diagnostics) noexcept {
    out.primes.clear();
    out.counts.clear();
    out.hint = 0;
    const slong degree = context.defining_degree;
    if (!context.has_defining_polynomial_route ||
        context.defining_polynomial == nullptr || degree < 1 ||
        degree > kWordFrobeniusMaxDegree ||
        context.defining_coefficients.size() !=
                static_cast<std::size_t>(degree + 1) ||
        context.cyclotomic_index != 0 ||
        context.real_cyclotomic_index != 0 || first >= end) {
        return;
    }

    SILEX_PROFILE_SCOPE(
            diagnostics, DiagnosticsModule::unit_group,
            "unit_group.zeta_bf.term.prime_decomposition_type."
            "linear_factor_batch");
    std::array<ulong, static_cast<std::size_t>(
                              kWordFrobeniusMaxDegree + 1)>
            reduced{};
    for (ulong p = first <= 2 ? UWORD(2) : n_nextprime(first - 1, 1);
         p < end && p < word_frobenius_prime_limit(degree);
         p = n_nextprime(p, 1)) {
        if (!bf_residue_degree_context_uses_defining_polynomial(context, p) ||
            bf_residue_degree_cache_covers(cache, p)) {
            continue;
        }
        for (slong i = 0; i <= degree; ++i) {
            reduced[static_cast<std::size_t>(i)] = fmpz_fdiv_ui(
                    context.defining_coefficients[static_cast<std::size_t>(i)]
                            .raw(),
                    p);
        }
        slong count = -1;
        if (degree != 2 ||
            !bf_quadratic_linear_factor_count_ui(count, reduced[0],
                                                 reduced[1], reduced[2], p)) {
            count = bf_word_linear_factor_count_dispatch(reduced.data(),
                                                         degree, p);
        }
        if (count < 0 || count > degree) {
            continue;
        }
        out.primes.push_back(p);
        out.counts.push_back(count);
    }
}

bool bf_residue_degrees_from_complete_factor_base(
        std::vector<slong>& out,
        const BfResidueDegreeContext& context,
        flint::FmpzConstRef p,
        const DiagnosticsContext* diagnostics) noexcept {
    if (!context.has_complete_residue_degree_base ||
        context.residue_degree_base == nullptr) {
        return false;
    }

    SILEX_PROFILE_SCOPE(
            diagnostics, DiagnosticsModule::unit_group,
            "unit_group.zeta_bf.term.prime_decomposition_type.factor_base");
    const FactorBase& base = *context.residue_degree_base;
    out.clear();
    for (slong block = 0; block < base.rational_prime_block_count();
         ++block) {
        flint::Fmpz rational_prime;
        slong length = 0;
        if (!base.rational_prime_block_data(
                    flint::FmpzRef(rational_prime), length, block)) {
            return false;
        }
        const int cmp = flint::fmpz_cmp(flint::FmpzConstRef(rational_prime),
                                        p);
        if (cmp > 0) {
            return false;
        }
        if (cmp != 0) {
            continue;
        }

        out.reserve(static_cast<std::size_t>(length));
        for (slong offset = 0; offset < length; ++offset) {
            slong index = -1;
            if (!base.rational_prime_block_index(index, block, offset)) {
                out.clear();
                return false;
            }
            const PrimeIdeal* prime = base.prime_at(index);
            if (prime == nullptr || prime->residue_degree() <= 0) {
                out.clear();
                return false;
            }
            out.push_back(prime->residue_degree());
        }
        return !out.empty();
    }
    return false;
}

// How bf_prime_residue_degrees_ui treats an index divisor that only
// decompose_prime_residue_degrees can type: `keep_ideals` builds and stores
// its decomposition in the order (detail::IndexDivisorMiss::
// store_decomposition), `degrees_only` reads only its residue degrees.
enum class BfIndexDivisorPrimes : unsigned char {
    keep_ideals,
    degrees_only,
};

// The mode for the Belabas-Friedman sums run after the factor-base bound
// search (log_inverse_residue, bf_add_prime_terms, bf_theorem7_add_prime).
// With a residue-degree cache, which keeps the degrees of every prime they
// type, a later call for p reads that cache before reaching
// decompose_prime_residue_degrees, so the order's index-divisor
// decomposition would serve only a decompose_prime of p, which then
// recomputes the same decomposition instead.  Without a cache each revisit
// of p reaches decompose_prime_residue_degrees again, and the stored
// decomposition makes those revisits cheap.  The factor-base bound search
// keeps the ideals: its cache lives only for the search, and these sums
// revisit its primes.  Either mode gives the same degrees in the same
// order.
BfIndexDivisorPrimes bf_index_divisor_primes(
        const detail::ZetaBfResidueDegreeCache* residue_degree_cache) noexcept {
    return residue_degree_cache != nullptr
                   ? BfIndexDivisorPrimes::degrees_only
                   : BfIndexDivisorPrimes::keep_ideals;
}

bool bf_prime_residue_degrees_ui(std::vector<slong>& out,
                                 const BfResidueDegreeContext& context,
                                 const Order& order,
                                 std::vector<slong>& degree_scratch,
                                 ulong p,
                                 const DiagnosticsContext* diagnostics,
                                 detail::ZetaBfResidueDegreeCache*
                                         residue_degree_cache,
                                 BfIndexDivisorPrimes index_divisor_primes)
        noexcept {
    if (p < 2) {
        return false;
    }
    if (bf_residue_degree_cache_lookup(out, residue_degree_cache, p,
                                       diagnostics)) {
        return true;
    }

    bool found = bf_residue_degrees_from_defining_polynomial_ui(
            out, context, order, degree_scratch, p, diagnostics);
    if (!found) {
        flint::Fmpz p_value;
        flint::fmpz_set_ui(flint::FmpzRef(p_value), p);
        found = bf_residue_degrees_from_complete_factor_base(
                out, context, flint::FmpzConstRef(p_value), diagnostics);
        if (!found) {
            SILEX_PROFILE_SCOPE(
                    diagnostics, DiagnosticsModule::unit_group,
                    "unit_group.zeta_bf.term.prime_decomposition_type."
                    "prime_ideal");
            // Only the decomposition type is needed: the degrees of
            // decompose_prime, read for index divisors from the order's
            // cached decomposition without rebuilding its ideals.
            std::vector<slong> degrees;
            if (!detail::decompose_prime_residue_degrees(
                        degrees, order, flint::FmpzConstRef(p_value),
                        index_divisor_primes ==
                                        BfIndexDivisorPrimes::degrees_only
                                ? detail::IndexDivisorMiss::degrees_only
                                : detail::IndexDivisorMiss::
                                          store_decomposition)) {
                return false;
            }
            for (const slong degree : degrees) {
                if (degree <= 0) {
                    out.clear();
                    return false;
                }
            }
            out.swap(degrees);
            found = true;
        }
    }

    if (!found || out.empty()) {
        return false;
    }
    bf_residue_degree_cache_store(residue_degree_cache, p, out, diagnostics);
    return true;
}

constexpr slong kFactorBaseBoundPrecision = WORD(64);

bool factor_base_bound_bdf_right_side(
        flint::Arb& out,
        const Order& order,
        const BfResidueDegreeContext& residue_context,
        std::vector<slong>& residue_degrees,
        std::vector<slong>& degree_scratch,
        detail::ZetaBfResidueDegreeCache& residue_degree_cache,
        slong degree,
        slong real_places,
        double x0,
        const DiagnosticsContext* diagnostics) noexcept {
    if (!std::isfinite(x0) || x0 < 2.0 ||
        x0 >= static_cast<double>(WORD_MAX)) {
        return false;
    }
    const double cutoff_double = std::ceil(x0);
    if (!std::isfinite(cutoff_double) || cutoff_double < 2.0 ||
        cutoff_double >= static_cast<double>(WORD_MAX)) {
        return false;
    }
    const ulong cutoff = static_cast<ulong>(cutoff_double);

    flint::Arb log_cutoff;
    flint::Arb sum;
    flint::Arb log_norm;
    flint::Arb sqrt_norm_power;
    flint::Arb scaled_log;
    flint::Arb ratio;
    flint::Arb weight;
    flint::Arb term;
    flint::arb_log_ui(log_cutoff, cutoff, kFactorBaseBoundPrecision);
    flint::arb_zero(flint::ArbRef(sum));

    for (ulong p = 2; p < cutoff; p = n_nextprime(p, 1)) {
        bool degrees_found = false;
        {
            SILEX_PROFILE_SCOPE(
                    diagnostics, DiagnosticsModule::class_group,
                    "class_group.bdf_factor_base_bound.right_side."
                    "residue_degrees");
            degrees_found = bf_prime_residue_degrees_ui(
                    residue_degrees, residue_context, order, degree_scratch,
                    p, diagnostics, &residue_degree_cache,
                    BfIndexDivisorPrimes::keep_ideals);
        }
        if (!degrees_found) {
            return false;
        }
        for (slong residue_degree : residue_degrees) {
            ulong norm = 0;
            if (!bf_power_ui_less_than(norm, p, residue_degree, cutoff)) {
                continue;
            }

            flint::arb_log_ui(log_norm, norm,
                              kFactorBaseBoundPrecision);
            ulong norm_power = 1;
            for (slong exponent = 1;
                 norm_power <= (cutoff - 1) / norm;
                 ++exponent) {
                norm_power *= norm;
                flint::arb_sqrt_ui(sqrt_norm_power, norm_power,
                                   kFactorBaseBoundPrecision);
                flint::arb_mul_ui(scaled_log, log_norm,
                                  static_cast<ulong>(exponent),
                                  kFactorBaseBoundPrecision);
                flint::arb_div(ratio, scaled_log, log_cutoff,
                               kFactorBaseBoundPrecision);
                flint::arb_one(weight);
                flint::arb_sub(weight, weight, ratio,
                               kFactorBaseBoundPrecision);
                flint::arb_div(term, log_norm, sqrt_norm_power,
                               kFactorBaseBoundPrecision);
                flint::arb_mul(term, term, weight,
                               kFactorBaseBoundPrecision);
                flint::arb_add(sum, sum, term,
                               kFactorBaseBoundPrecision);
            }
        }
    }

    flint::Arb pi;
    flint::Arb pi_squared;
    flint::Arb catalan;
    flint::Arb archimedean;
    flint::Arb doubled_sum;
    flint::arb_const_pi(pi, kFactorBaseBoundPrecision);
    flint::arb_sqr(pi_squared, pi, kFactorBaseBoundPrecision);
    flint::arb_mul_ui(pi_squared, pi_squared,
                      static_cast<ulong>(degree),
                      kFactorBaseBoundPrecision);
    flint::arb_div_ui(pi_squared, pi_squared, UWORD(2),
                      kFactorBaseBoundPrecision);
    // The real-place term 4 r1 G (G Catalan's constant).  With r1 = 0 it is
    // an exact zero, the value `catalan` already holds, so G is not
    // evaluated.
    if (real_places != 0) {
        ::arb_const_catalan(catalan.raw(), kFactorBaseBoundPrecision);
        flint::arb_mul_ui(catalan, catalan,
                          static_cast<ulong>(4 * real_places),
                          kFactorBaseBoundPrecision);
    }
    flint::arb_add(archimedean, pi_squared, catalan,
                   kFactorBaseBoundPrecision);
    flint::arb_div(archimedean, archimedean, log_cutoff,
                   kFactorBaseBoundPrecision);
    flint::arb_mul_2exp_si(doubled_sum, sum, 1);
    flint::arb_sub(out, doubled_sum, archimedean,
                   kFactorBaseBoundPrecision);
    return flint::arb_is_finite(out);
}

// The Belabas-Diaz y Diaz-Friedman search (source anchor in
// docs/reference/algorithms_and_sources.rst): the smallest integer cutoff T
// at which the Arb comparison proves the criterion of BDF 2008, Section 3,
// found as reference buch2.c:Buchall_param (2.17.3, lines 3810-3817) finds
// LIMC2: doubling from 2 until the criterion holds, then an exact
// bisection on the integers.  `evaluations` counts the evaluations of the
// criterion's right side.  Unlike the reference GRHchk, which compares
// doubles with a 1e-8 slack, every comparison here is an Arb comparison,
// and the result is not clamped to the reference 4 log^2 |D| (the caller
// takes the minimum with Bach's bound instead).
//
// The right side is monotone in T (below), so the bisection finds the
// smallest such T.  This replaces the reference FactorBaseBound.jl
// `_factor_base_bound_bdf(O, 100.0, 100.0)` search (doubling from 100, then
// a dichotomy down to a step below 100), whose result was never below
// about 50.
//
// When `stop_bound` is given, the search stops as soon as the criterion
// fails at a cutoff already at least `stop_bound`, and reports `stopped`.
// The right side never decreases as the cutoff T grows: each weight
// 1 - m log N / log T grows with T, a new term enters with weight zero, and
// -(pi^2 n / 2 + 4 G r1) / log T grows with T.  So every cutoff where the
// criterion holds, and in particular the bound the full search returns,
// lies above every cutoff where it fails, hence above `stop_bound`: stopping
// there leaves min(BDF, stop_bound) unchanged.  This is not the literal rule
// of BDF 2008, Section 3, which stops once the doubled T passes
// 12 log^2 |D|; that rule can lose a smaller valid T that the bisection
// would find.  A comparison that cannot be decided at a cutoff at least
// `stop_bound` ends the search as `failed`, so with a stop bound of at least
// 2, `found` returns a bound at most `stop_bound`.
//
// `undecided_cutoff` is a test fault (0 in production, where no cutoff
// equals it): at that cutoff the right side is widened to contain the
// target, so that its comparison cannot be decided.
detail::BdfSearchOutcome factor_base_bound_bdf_search_impl(
        flint::FmpzRef out,
        const Order& order,
        const flint::Fmpz* stop_bound,
        const DiagnosticsContext* diagnostics,
        slong& evaluations,
        ulong undecided_cutoff) noexcept {
    using detail::BdfSearchOutcome;
    if (out.raw() == nullptr || !order.is_maximal() || order.degree() <= 0) {
        return BdfSearchOutcome::failed;
    }
    const NumberField* field = order.parent();
    if (field == nullptr) {
        return BdfSearchOutcome::failed;
    }

    Signature signature;
    flint::Fmpz discriminant;
    flint::Fmpz abs_discriminant;
    BfResidueDegreeContext residue_context;
    bool setup_ready = false;
    {
        SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                            "class_group.bdf_factor_base_bound.setup");
        setup_ready = signature.compute(*field) &&
                      order.discriminant(flint::FmpzRef(discriminant)) &&
                      bf_init_residue_degree_context(residue_context, order);
    }
    if (!setup_ready) {
        return BdfSearchOutcome::failed;
    }
    flint::fmpz_abs(flint::FmpzRef(abs_discriminant),
                    flint::FmpzConstRef(discriminant));
    if (flint::fmpz_sgn(flint::FmpzConstRef(abs_discriminant)) <= 0) {
        return BdfSearchOutcome::failed;
    }

    flint::Arb target;
    flint::Arb log_discriminant;
    flint::Arb euler;
    flint::Arb pi;
    flint::Arb log_eight_pi;
    flint::Arb degree_term;
    flint::Arb real_term;
    flint::arb_log_fmpz(log_discriminant,
                        flint::FmpzConstRef(abs_discriminant),
                        kFactorBaseBoundPrecision);
    ::arb_const_euler(euler.raw(), kFactorBaseBoundPrecision);
    flint::arb_const_pi(pi, kFactorBaseBoundPrecision);
    flint::arb_mul_ui(log_eight_pi, pi, UWORD(8),
                      kFactorBaseBoundPrecision);
    flint::arb_log(log_eight_pi, log_eight_pi,
                   kFactorBaseBoundPrecision);
    flint::arb_add(degree_term, euler, log_eight_pi,
                   kFactorBaseBoundPrecision);
    flint::arb_mul_ui(degree_term, degree_term,
                      static_cast<ulong>(order.degree()),
                      kFactorBaseBoundPrecision);
    flint::arb_mul_ui(real_term, pi,
                      static_cast<ulong>(signature.r1()),
                      kFactorBaseBoundPrecision);
    flint::arb_div_ui(real_term, real_term, UWORD(2),
                      kFactorBaseBoundPrecision);
    flint::arb_sub(target, log_discriminant, degree_term,
                   kFactorBaseBoundPrecision);
    flint::arb_sub(target, target, real_term,
                   kFactorBaseBoundPrecision);
    if (!flint::arb_is_finite(target)) {
        return BdfSearchOutcome::failed;
    }

    std::vector<slong> residue_degrees;
    residue_degrees.reserve(static_cast<std::size_t>(order.degree()));
    std::vector<slong> degree_scratch(static_cast<std::size_t>(
            FLINT_MAX(order.degree(), WORD(1))));
    detail::ZetaBfResidueDegreeCache residue_degree_cache;
    flint::Arb right_side;
    // Evaluates the right side at the integer cutoff t >= 2 (exact as a
    // double: t stays below 2^52 here).
    const auto evaluate = [&](ulong t) noexcept {
        // One call per evaluation of the right side.
        SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                            "class_group.bdf_factor_base_bound.evaluate");
        ++evaluations;
        if (!factor_base_bound_bdf_right_side(
                    right_side, order, residue_context, residue_degrees,
                    degree_scratch, residue_degree_cache, order.degree(),
                    signature.r1(), static_cast<double>(t), diagnostics)) {
            return false;
        }
        if (t == undecided_cutoff) {
            ::arb_union(right_side.raw(), right_side.raw(), target.raw(),
                        kFactorBaseBoundPrecision);
        }
        return true;
    };
    // True when the cutoff t is at least `stop_bound`.
    const auto past_stop = [&](ulong t) noexcept {
        return stop_bound != nullptr &&
               flint::fmpz_cmp_ui(flint::FmpzConstRef(*stop_bound), t) <= 0;
    };
    // True when the criterion fails at the cutoff t just evaluated and that
    // cutoff is at least `stop_bound`.
    const auto failed_past_stop = [&](ulong t) noexcept {
        return flint::arb_lt(right_side, target) && past_stop(t);
    };
    constexpr ulong kMaximumCutoff = UWORD(1) << 52;

    // Doubling from 2, as the reference doubles from max(c2 log^2 |D|, 1) = 1 with
    // the default Bach constants.  A cutoff where the comparison cannot be
    // decided ends the search (`failed`, so the caller takes Bach's bound).
    ulong low = 1;  // T = 1 sums nothing and divides by log 1 = 0: fails.
    ulong high = 2;
    for (;;) {
        if (!evaluate(high)) {
            return BdfSearchOutcome::failed;
        }
        if (flint::arb_gt(right_side, target)) {
            break;
        }
        if (!flint::arb_lt(right_side, target)) {
            return BdfSearchOutcome::failed;
        }
        if (failed_past_stop(high)) {
            return BdfSearchOutcome::stopped;
        }
        if (high >= kMaximumCutoff) {
            return BdfSearchOutcome::failed;
        }
        low = high;
        high *= 2;
    }

    // Exact bisection on the integers, as the reference.  The criterion holds at
    // `high`, and `low` is 1 or a cutoff where it was not certified.  A
    // cutoff where the comparison cannot be decided counts as not certified,
    // so `high` always is a cutoff where the Arb comparison proves the
    // criterion; since the right side does not decrease with the cutoff,
    // `high` ends as the smallest integer cutoff where it holds, unless an
    // undecided comparison (a near-tie at 64 bits) moved `low` past it.
    // Such a comparison at a cutoff at least `stop_bound` ends the search
    // (`failed`): continuing would move `low` there and return a bound above
    // `stop_bound`, so the caller takes `stop_bound` either way, and
    // `failed` lets it note the undecided comparison.  Below `stop_bound`,
    // `low` moves past it and the search goes on.
    while (high - low > 1) {
        const ulong middle = low + (high - low) / 2;
        if (!evaluate(middle)) {
            return BdfSearchOutcome::failed;
        }
        if (flint::arb_gt(right_side, target)) {
            high = middle;
            continue;
        }
        if (failed_past_stop(middle)) {
            return BdfSearchOutcome::stopped;
        }
        if (past_stop(middle)) {
            return BdfSearchOutcome::failed;
        }
        low = middle;
    }

    flint::fmpz_set_ui(out, high);
    return BdfSearchOutcome::found;
}

detail::BdfSearchOutcome factor_base_bound_bdf_search(
        flint::FmpzRef out,
        const Order& order,
        const flint::Fmpz* stop_bound,
        const DiagnosticsContext* diagnostics,
        slong* evaluations = nullptr,
        ulong undecided_cutoff = 0) noexcept {
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                        "class_group.bdf_factor_base_bound");
    slong count = 0;
    const detail::BdfSearchOutcome outcome =
            factor_base_bound_bdf_search_impl(out, order, stop_bound,
                                              diagnostics, count,
                                              undecided_cutoff);
    if (evaluations != nullptr) {
        *evaluations = count;
    }
    return outcome;
}

bool factor_base_bound_bach(flint::FmpzRef out,
                                  const Order& order) noexcept {
    if (out.raw() == nullptr || !order.is_maximal() || order.degree() <= 0) {
        return false;
    }
    flint::Fmpz discriminant;
    flint::Fmpz abs_discriminant;
    if (!order.discriminant(flint::FmpzRef(discriminant))) {
        return false;
    }
    flint::fmpz_abs(flint::FmpzRef(abs_discriminant),
                    flint::FmpzConstRef(discriminant));
    if (flint::fmpz_sgn(flint::FmpzConstRef(abs_discriminant)) <= 0) {
        return false;
    }

    flint::Arb bound;
    flint::Arb rounded;
    flint::arb_log_fmpz(bound, flint::FmpzConstRef(abs_discriminant),
                        kFactorBaseBoundPrecision);
    flint::arb_sqr(bound, bound, kFactorBaseBoundPrecision);
    flint::arb_mul_ui(bound, bound,
                      order.degree() == 2 ? UWORD(6) : UWORD(12),
                      kFactorBaseBoundPrecision);
    ::arb_ceil(rounded.raw(), bound.raw(), kFactorBaseBoundPrecision);
    return ::arb_get_unique_fmpz(out.raw(), rounded.raw()) != 0;
}

// The GRH generation bound of `grh_factor_base_bound_impl` (below) once
// Bach's bound `bach` is known: min(BDF, Bach), or `bach` alone when the BDF
// criterion cannot be computed or decided.  A test entry passes a value below
// Bach's bound here (see ZetaTestEntry::grh_factor_base_bound_with_stop),
// and may set the test fault `undecided_cutoff` of the BDF search (0 in
// production).
bool grh_factor_base_bound_from_bach(flint::FmpzRef out,
                                     const Order& order,
                                     const flint::Fmpz& bach,
                                     const DiagnosticsContext* diagnostics,
                                     bool* bach_selected,
                                     ulong undecided_cutoff = 0) noexcept {
    flint::Fmpz bdf;
    // Bach's bound alone is used when the Belabas-Diaz y Diaz-Friedman
    // criterion cannot be computed or decided: a non-monic defining
    // polynomial (its residue-degree route needs a monic integral one), a
    // residue-degree failure, an Arb comparison that cannot decide, or a
    // search past the cutoff limit of 2^52.  Bach 1990, Theorem 4 (and the
    // remark following it in degree two) holds without the BDF value, and BDF 2008,
    // Section 3, itself takes Bach's bound once its search passes it.  The
    // search also stops once the criterion fails at a cutoff at least Bach's
    // bound; the BDF bound would then exceed Bach's (see
    // `factor_base_bound_bdf_search_impl`), so the result is unchanged.  A
    // comparison that cannot be decided at such a cutoff ends the search as
    // a failure, with the note below, and the result is Bach's bound, as it
    // would be with any BDF bound the search could still return above it.
    const detail::BdfSearchOutcome bdf_outcome =
            factor_base_bound_bdf_search(flint::FmpzRef(bdf), order, &bach,
                                         diagnostics, nullptr,
                                         undecided_cutoff);
    const bool bdf_computed = bdf_outcome == detail::BdfSearchOutcome::found;
    // The generation basis records only that Bach's bound was used; this
    // note tells a BDF failure apart from a BDF bound above Bach's.
    if (bdf_outcome == detail::BdfSearchOutcome::failed) {
        SILEX_LOG(diagnostics, DiagnosticsModule::class_group,
                  LogLevel::detail,
                  "BDF generation bound could not be computed or decided; "
                  "using Bach's bound");
    }
    const bool use_bach =
            !bdf_computed ||
            flint::fmpz_cmp(flint::FmpzConstRef(bdf),
                            flint::FmpzConstRef(bach)) > 0;
    flint::fmpz_set(out, use_bach ? flint::FmpzConstRef(bach)
                                  : flint::FmpzConstRef(bdf));
    if (bach_selected != nullptr) {
        *bach_selected = use_bach;
    }
    if (flint::fmpz_is_zero(out)) {
        flint::fmpz_one(out);
    }
    return flint::fmpz_sgn(out) > 0;
}

bool grh_factor_base_bound_impl(
        flint::FmpzRef out,
        const Order& order,
        const DiagnosticsContext* diagnostics,
        bool* bach_selected) noexcept {
    flint::Fmpz bach;
    if (!factor_base_bound_bach(flint::FmpzRef(bach), order)) {
        return false;
    }
    return grh_factor_base_bound_from_bach(out, order, bach, diagnostics,
                                           bach_selected);
}

double tail_residue_backtransform(long R1,
                        long R2,
                        double rK,
                        long C,
                        double C2,
                        double C3,
                        double r1K,
                        double r2K,
                        double logC,
                        double logC2,
                        double logC3) noexcept {
    const double rQ = 1.83787706641;
    const double r1Q = 1.98505372441;
    const double r2Q = 1.07991541347;
    return std::fabs(
            (R1 + R2 - 1) *
                    (12 * logC3 + 4 * logC2 - 9 * logC - 6) /
                    (2 * C * logC3) +
            (rK - rQ) * (6 * logC2 + 5 * logC + 2) / (C * logC3) -
            R2 * (6 * logC2 + 11 * logC + 6) / (C2 * logC2) -
            2 * (r1K - r1Q) * (3 * logC2 + 4 * logC + 2) /
                    (C2 * logC3) +
            (R1 + R2 - 1) *
                    (12 * logC3 + 40 * logC2 + 45 * logC + 18) /
                    (6 * C3 * logC3) +
            (r2K - r2Q) * (2 * logC2 + 3 * logC + 2) /
                    (C3 * logC3));
}

double tail_residue(long R1,
                    long R2,
                    double al2K,
                    double rKm,
                    double rKM,
                    double r1Km,
                    double r1KM,
                    double r2Km,
                    double r2KM,
                    double C,
                    long i) noexcept {
    static constexpr double tab[] = {
            0.50409264803,    0.26205336997,    0.14815491171,
            0.08770540561,    0.05347651832,    0.03328934284,
            0.02104510690,    0.01346475900,    0.00869778586,
            0.00566279855,    0.00371111950,    0.00244567837,
            0.00161948049,    0.00107686891,    0.00071868750,
            0.00048119961,    0.00032312188,    0.00021753772,
            0.00014679818,    9.9272855581E-5,  6.7263969995E-5,
            4.5656812967E-5,  3.1041124593E-5,  2.1136011590E-5,
            1.4411645381E-5,  9.8393304088E-6,  6.7257395409E-6,
            4.6025878272E-6,  3.1529719271E-6,  2.1620490021E-6,
            1.4839266071E-6};
    const double logC = std::log(C);
    const double logC2 = logC * logC;
    const double logC3 = logC * logC2;
    const double C2 = C * C;
    const double C3 = C * C2;
    const double E1 = i > 30 ? 0 : tab[i];
    // Preserve the source analytic-tail call order and C conversions.
    const double back1 = tail_residue_backtransform(
            static_cast<long>(rKm), static_cast<long>(r1KM), r2Km,
            static_cast<long>(C), C2, C3, static_cast<double>(R1),
            static_cast<double>(R2), logC, logC2, logC3);
    const double back2 = tail_residue_backtransform(
            static_cast<long>(rKM), static_cast<long>(r1Km), r2KM,
            static_cast<long>(C), C2, C3, static_cast<double>(R1),
            static_cast<double>(R2), logC, logC2, logC3);
    return al2K * ((33 * logC2 + 22 * logC + 8) /
                           (8 * logC3 * std::sqrt(C)) +
                   15 * E1 / 16) +
           std::max(back1, back2) / 2 +
           ((R1 + R2 - 1) * 4 * C + R2) * (C2 + 6 * logC) /
                   (4 * C2 * C2 * logC2);
}

long prime_needed(long N, long R1, long R2, double logD) noexcept {
    const double lim = 0.25;
    const double al2K = 0.3526 * logD - 0.8212 * N + 4.5007;
    const double rKm = -1.0155 * logD + 2.1042 * N - 8.3419;
    const double rKM = -0.5 * logD + 1.2076 * N + 1;
    const double r1Km = -logD + 1.4150 * N;
    const double r1KM = -logD + 1.9851 * N;
    const double r2Km = -logD + 0.9151 * N;
    const double r2KM = -logD + 1.0800 * N;
    long Cmin = 3;
    long Cmax = 3;
    long i = 0;
    while (tail_residue(R1, R2, al2K, rKm, rKM, r1Km, r1KM, r2Km,
                        r2KM, Cmax, i) > lim) {
        Cmin = Cmax;
        if (Cmax > (LONG_MAX / 2)) {
            return 0;
        }
        Cmax *= 2;
        ++i;
    }
    --i;
    while (Cmax - Cmin > 1) {
        const long t = (Cmin + Cmax) / 2;
        if (tail_residue(R1, R2, al2K, rKm, rKM, r1Km, r1KM, r2Km,
                         r2KM, t, i) > lim) {
            Cmin = t;
        } else {
            Cmax = t;
        }
    }
    return Cmax;
}

bool log_inverse_residue(double& out,
                              const Order& order,
                              ulong limc,
                              const DiagnosticsContext* diagnostics,
                              detail::ZetaBfResidueDegreeCache*
                                      residue_degree_cache = nullptr)
        noexcept {
    if (limc < 3) {
        return false;
    }

    const double log_limc = std::log(static_cast<double>(limc));
    const double log_limc2 = log_limc * log_limc;
    if (!std::isfinite(log_limc) || log_limc <= 0 || log_limc2 <= 0) {
        return false;
    }

    double denc = 1 / (std::pow(static_cast<double>(limc), 3.0) *
                       log_limc * log_limc2);
    const double c2 = (log_limc2 + 3 * log_limc / 2 + 1) * denc;
    denc *= limc;
    const double c1 = (3 * log_limc2 + 4 * log_limc + 2) * denc;
    denc *= limc;
    const double c0 = (3 * log_limc2 + 5 * log_limc / 2 + 1) * denc;
    if (!std::isfinite(c0) || !std::isfinite(c1) || !std::isfinite(c2)) {
        return false;
    }

    BfResidueDegreeContext residue_context;
    if (!bf_init_residue_degree_context(residue_context, order)) {
        return false;
    }

    std::vector<slong> residue_degrees;
    residue_degrees.reserve(static_cast<std::size_t>(order.degree()));
    std::vector<slong> degree_scratch(static_cast<std::size_t>(
            FLINT_MAX(order.degree(), WORD(1))));
    std::vector<slong> degree_counts(
            static_cast<std::size_t>(order.degree() + 1));

    double log_inverse_residue_sum = 0;
    {
        SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::unit_group,
                            "unit_group.inverse_residue.prime_loop");
        for (ulong p = 2;; p = n_nextprime(p, 1)) {
            const double p_double = static_cast<double>(p);
            const double logp = std::log(p_double);
            const long limp = static_cast<long>(log_limc / logp);
            if (limp < 1) {
                break;
            }

            {
                SILEX_PROFILE_SCOPE(
                        diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.inverse_residue.prime_decomposition_type");
                if (!bf_prime_residue_degrees_ui(
                            residue_degrees, residue_context, order,
                            degree_scratch, p, diagnostics,
                            residue_degree_cache,
                            bf_index_divisor_primes(residue_degree_cache))) {
                    return false;
                }
            }

            std::fill(degree_counts.begin(), degree_counts.end(), WORD(0));
            for (slong degree : residue_degrees) {
                if (degree <= 0 ||
                    degree >= static_cast<slong>(degree_counts.size())) {
                    return false;
                }
                ++degree_counts[static_cast<std::size_t>(degree)];
            }

            log_inverse_residue_sum += 1 / p_double;
            double NPk = p_double;
            for (long k = 2; k <= limp; ++k) {
                NPk *= p_double;
                log_inverse_residue_sum += 1 / (k * NPk);
            }

            long addpsi = limp;
            const double p2_double = p_double * p_double;
            double addpsi1 =
                    p_double * (std::pow(p_double, limp) - 1) /
                    (p_double - 1);
            double addpsi2 =
                    p2_double * (std::pow(p2_double, limp) - 1) /
                    (p2_double - 1);
            for (slong degree = 1;
                 degree < static_cast<slong>(degree_counts.size());
                 ++degree) {
                const slong count =
                        degree_counts[static_cast<std::size_t>(degree)];
                if (count == 0 || degree > limp) {
                    continue;
                }

                const double NP = std::pow(p_double, degree);
                double inverse_residue_term = 1 / NP;
                const long kmax = limp / degree;
                double NPk_degree = NP;
                for (long k = 2; k <= kmax; ++k) {
                    NPk_degree *= NP;
                    inverse_residue_term += 1 / (k * NPk_degree);
                }

                const double NP2 = NP * NP;
                log_inverse_residue_sum -= count * inverse_residue_term;
                addpsi -= static_cast<long>(count * degree * kmax);
                addpsi1 -= count *
                           (degree * NP *
                            (std::pow(NP, static_cast<double>(kmax)) - 1) /
                            (NP - 1));
                addpsi2 -= count *
                           (degree * NP2 *
                            (std::pow(NP2, static_cast<double>(kmax)) - 1) /
                            (NP2 - 1));
            }

            log_inverse_residue_sum -= (addpsi * c0 - addpsi1 * c1 + addpsi2 * c2) * logp;
            if (!std::isfinite(log_inverse_residue_sum)) {
                return false;
            }
        }
    }

    out = log_inverse_residue_sum;
    return std::isfinite(out);
}

bool class_regulator_product_estimate_impl(
        flint::ArbRef out,
        const Order& order,
        slong precision,
        const DiagnosticsContext* diagnostics,
        detail::ZetaBfResidueDegreeCache* residue_degree_cache = nullptr,
        flint::Fmpz* torsion_order = nullptr,
        Element* torsion_generator = nullptr)
        noexcept {
    SILEX_PROFILE_SCOPE(
            diagnostics, DiagnosticsModule::unit_group,
            "unit_group.inverse_residue.class_regulator_product_estimate");
    if (!supported_order(order, precision) ||
        ((torsion_order == nullptr) != (torsion_generator == nullptr))) {
        return false;
    }

    if (order.degree() == 1) {
        flint::arb_set_si(out, 1);
        return true;
    }

    const NumberField* field = order.parent();
    if (field == nullptr) {
        return false;
    }

    Signature sig;
    flint::Fmpz discriminant;
    flint::Fmpz abs_discriminant;
    flint::Fmpz roots;
    Element roots_generator(*field);
    // The source relation-completion setup computes nfrootsof1 once before
    // compute_inverse_residue and carries the result to final unit publication.
    if (!sig.compute(*field) ||
        !roots_generator.is_defined() ||
        !roots_of_unity(flint::FmpzRef(roots), roots_generator, *field) ||
        !order.discriminant(flint::FmpzRef(discriminant))) {
        return false;
    }

    flint::fmpz_abs(flint::FmpzRef(abs_discriminant),
                    flint::FmpzConstRef(discriminant));
    const double absD =
            flint::fmpz_get_d(flint::FmpzConstRef(abs_discriminant));
    const double roots_count = flint::fmpz_get_d(flint::FmpzConstRef(roots));
    if (!std::isfinite(absD) || absD <= 0 || !std::isfinite(roots_count) ||
        roots_count <= 0) {
        return false;
    }

    const double logD = std::log(absD);
    const long limres = prime_needed(
            static_cast<long>(order.degree()), static_cast<long>(sig.r1()),
            static_cast<long>(sig.r2()), logD);
    if (limres < 3) {
        return false;
    }

    double log_inverse_residue_sum = 0;
    if (!log_inverse_residue(log_inverse_residue_sum, order,
                                  static_cast<ulong>(limres), diagnostics,
                                  residue_degree_cache)) {
        return false;
    }

    static constexpr double kPi = 3.141592653589793238462643383279502884;
    const double log_invhr =
            (sig.r1() + sig.r2()) * std::log(2.0) +
            sig.r2() * std::log(kPi) - 0.5 * logD -
            std::log(roots_count) + log_inverse_residue_sum;
    const double product = std::exp(-log_invhr);
    if (!std::isfinite(product) || product <= 0) {
        return false;
    }

    flint::arb_set_d(out, product);
    if (!flint::arb_is_finite(flint::ArbConstRef(out.raw())) ||
        !flint::arb_is_positive(flint::ArbConstRef(out.raw()))) {
        return false;
    }
    if (torsion_generator != nullptr) {
        if ((!torsion_generator->has_parent(*field) &&
             !torsion_generator->define(*field)) ||
            !torsion_generator->set(roots_generator)) {
            return false;
        }
        flint::fmpz_set(flint::FmpzRef(*torsion_order),
                        flint::FmpzConstRef(roots));
    }
    return true;
}

void bf_reset_residue_degree_coefficients(
        std::vector<slong>& coefficients) noexcept {
    for (slong& coefficient : coefficients) {
        coefficient = 0;
    }
}

bool bf_accumulate_weighted_prime_powers(
        flint::Arb& sum,
        flint::Arb& term,
        flint::Arb& weighted_term,
        BfSummandScratch& summand_scratch,
        ulong rational_prime,
        const std::vector<slong>& degree_coefficients,
        slong coefficient_sign,
        ulong cutoff,
        const flint::Arb& sqrt_cutoff_log_cutoff,
        slong precision) noexcept {
    if (coefficient_sign != 1 && coefficient_sign != -1) {
        return false;
    }

    for (slong degree = 1;
         degree < static_cast<slong>(degree_coefficients.size()); ++degree) {
        const slong coefficient =
                coefficient_sign *
                degree_coefficients[static_cast<std::size_t>(degree)];
        if (coefficient == 0) {
            continue;
        }

        ulong norm = 0;
        if (!bf_power_ui_less_than(norm, rational_prime, degree, cutoff)) {
            continue;
        }

        flint::arb_log_ui(summand_scratch.log_norm, norm, precision);
        const slong abs_coefficient =
                coefficient < 0 ? -coefficient : coefficient;
        ulong norm_power = norm;
        const ulong limit = cutoff - 1;
        for (slong exponent = 1;; ++exponent) {
            bf_summand_ui(term, summand_scratch, norm_power, exponent,
                          sqrt_cutoff_log_cutoff, precision);

            const flint::Arb* addend = &term;
            if (abs_coefficient != 1) {
                flint::arb_mul_ui(weighted_term, term,
                                  static_cast<ulong>(abs_coefficient),
                                  precision);
                addend = &weighted_term;
            }

            if (coefficient > 0) {
                flint::arb_add(sum, sum, *addend, precision);
            } else {
                flint::arb_sub(sum, sum, *addend, precision);
            }

            if (norm_power > limit / norm) {
                break;
            }
            norm_power *= norm;
        }
    }
    return true;
}

bool bf_add_prime_terms(flint::Arb& sum,
                        const Order& order,
                        const BfResidueDegreeContext& residue_context,
                        std::vector<slong>& residue_degrees,
                        std::vector<slong>& degree_scratch,
                        std::vector<slong>& degree_coefficients,
                        BfPrimeTermScratch& scratch,
                        ulong rational_prime,
                        ulong cutoff,
                        ulong cutoff_div_9,
                        const flint::Arb& sqrt_cutoff_log_cutoff,
                        const flint::Arb& sqrt_cutoff9_log_cutoff9,
                        slong precision,
                        const DiagnosticsContext* diagnostics,
                        detail::ZetaBfResidueDegreeCache*
                                residue_degree_cache = nullptr,
                        BfLinearFactorCountBatch* linear_factor_batch =
                                nullptr) noexcept {
    slong linear_factor_count = -1;
    bool have_complete_residue_degrees = false;
    bool have_linear_factor_count = false;

    {
        SILEX_PROFILE_SCOPE(
                diagnostics, DiagnosticsModule::unit_group,
                "unit_group.zeta_bf.term.prime_decomposition_type");
        const bool only_degree_one_contributes =
                cutoff > 1 &&
                rational_prime > (cutoff - 1) / rational_prime;
        if (only_degree_one_contributes) {
            have_complete_residue_degrees =
                    bf_residue_degree_cache_lookup(
                            residue_degrees, residue_degree_cache,
                            rational_prime, diagnostics);
            if (!have_complete_residue_degrees) {
                have_linear_factor_count =
                        bf_linear_residue_degree_count_from_defining_polynomial_ui(
                                linear_factor_count, residue_context,
                                rational_prime, diagnostics,
                                residue_degree_cache, linear_factor_batch);
            }
        }
        if (!have_complete_residue_degrees &&
            !have_linear_factor_count) {
            if (!bf_prime_residue_degrees_ui(
                        residue_degrees, residue_context, order,
                        degree_scratch, rational_prime, diagnostics,
                        residue_degree_cache,
                        bf_index_divisor_primes(residue_degree_cache))) {
                return false;
            }
            have_complete_residue_degrees = true;
        }
    }

    bf_reset_residue_degree_coefficients(degree_coefficients);
    if (degree_coefficients.size() > 1) {
        degree_coefficients[1] -= 1;
    }
    if (have_linear_factor_count) {
        if (degree_coefficients.size() <= 1 ||
            linear_factor_count < 0 ||
            linear_factor_count > order.degree()) {
            return false;
        }
        // Higher residue degrees have norms outside both BF sums.
        degree_coefficients[1] += linear_factor_count;
    } else {
        if (!have_complete_residue_degrees) {
            return false;
        }
        for (slong residue_degree : residue_degrees) {
            if (residue_degree <= 0 ||
                residue_degree >=
                        static_cast<slong>(degree_coefficients.size())) {
                return false;
            }
            ++degree_coefficients[static_cast<std::size_t>(residue_degree)];
        }
    }

    {
        SILEX_PROFILE_SCOPE(
                diagnostics, DiagnosticsModule::unit_group,
                "unit_group.zeta_bf.term.weighted_prime_powers");
        if (!bf_accumulate_weighted_prime_powers(
                    sum, scratch.term, scratch.weighted_term,
                    scratch.summand, rational_prime, degree_coefficients, 1,
                    cutoff,
                    sqrt_cutoff_log_cutoff, precision)) {
            return false;
        }
    }

    if (rational_prime >= cutoff_div_9) {
        return true;
    }

    {
        SILEX_PROFILE_SCOPE(
                diagnostics, DiagnosticsModule::unit_group,
                "unit_group.zeta_bf.term.weighted_quotient_prime_powers");
        if (!bf_accumulate_weighted_prime_powers(
                    sum, scratch.term, scratch.weighted_term,
                    scratch.summand, rational_prime, degree_coefficients, -1,
                    cutoff_div_9,
                    sqrt_cutoff9_log_cutoff9, precision)) {
            return false;
        }
    }

    return true;
}

bool bf_term(flint::Arb& out,
             const Order& order,
             ulong cutoff,
             slong precision,
             const DiagnosticsContext* diagnostics,
             const FactorBase* residue_degree_base = nullptr,
             detail::ZetaBfResidueDegreeCache* residue_degree_cache = nullptr)
        noexcept {
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.zeta_bf.term");
    if (residue_degree_cache != nullptr) {
        residue_degree_cache->lookup_hint = 0;
        residue_degree_cache->linear_factor_count_hint = 0;
    }
    cutoff = bf_adjust_cutoff(cutoff);
    const ulong cutoff_div_9 = cutoff / 9;
    if (cutoff_div_9 < 2) {
        return false;
    }

    flint::Arb sum;
    flint::Arb sqrt_cutoff;
    flint::Arb log_cutoff;
    flint::Arb sqrt_cutoff_log_cutoff;
    flint::Arb sqrt_cutoff9;
    flint::Arb log_cutoff9;
    flint::Arb sqrt_cutoff9_log_cutoff9;
    flint::Arb log_3cutoff;
    flint::Arb factor;
    BfResidueDegreeContext residue_context;
    std::vector<slong> residue_degrees;
    residue_degrees.reserve(static_cast<std::size_t>(order.degree()));
    std::vector<slong> residue_degree_coefficients(
            static_cast<std::size_t>(order.degree() + 1));
    BfPrimeTermScratch prime_term_scratch;
    bf_init_residue_degree_context(residue_context, order,
                                   residue_degree_base);
    std::vector<slong> degree_scratch(static_cast<std::size_t>(
            FLINT_MAX(order.degree(), WORD(1))));
    // Only degree-one primes contribute for p^2 >= cutoff; their linear
    // factor counts come from one batched pass.
    BfLinearFactorCountBatch linear_factor_batch;
    bf_fill_linear_factor_count_batch(
            linear_factor_batch, residue_context, n_sqrt(cutoff - 1) + 1,
            cutoff, residue_degree_cache, diagnostics);

    flint::arb_zero(sum);
    {
        SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::unit_group,
                            "unit_group.zeta_bf.term.setup");
        flint::arb_set_ui(sqrt_cutoff, cutoff);
        flint::arb_sqrt(sqrt_cutoff, sqrt_cutoff, precision);
        flint::arb_log_ui(log_cutoff, cutoff, precision);
        flint::arb_mul(sqrt_cutoff_log_cutoff, sqrt_cutoff, log_cutoff,
                       precision);

        flint::arb_set_ui(sqrt_cutoff9, cutoff_div_9);
        flint::arb_sqrt(sqrt_cutoff9, sqrt_cutoff9, precision);
        flint::arb_log_ui(log_cutoff9, cutoff_div_9, precision);
        flint::arb_mul(sqrt_cutoff9_log_cutoff9, sqrt_cutoff9, log_cutoff9,
                       precision);
    }

    {
        SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::unit_group,
                            "unit_group.zeta_bf.term.prime_loop");
        for (ulong p = 2; p < cutoff; p = n_nextprime(p, 1)) {
            if (!bf_add_prime_terms(sum, order, residue_context,
                                    residue_degrees, degree_scratch,
                                    residue_degree_coefficients,
                                    prime_term_scratch, p, cutoff, cutoff_div_9,
                                    sqrt_cutoff_log_cutoff,
                                    sqrt_cutoff9_log_cutoff9, precision,
                                    diagnostics, residue_degree_cache,
                                    &linear_factor_batch)) {
                return false;
            }
        }
    }

    {
        SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::unit_group,
                            "unit_group.zeta_bf.term.final_scale");
        bf_log_3cutoff(log_3cutoff, cutoff, precision);
        flint::arb_mul(factor, sqrt_cutoff, log_3cutoff, precision);
        flint::arb_mul_2exp_si(factor, factor, 1);
        flint::arb_inv(factor, factor, precision);
        flint::arb_mul_ui(factor, factor, 3, precision);
        flint::arb_mul(out, factor, sum, precision);
    }
    return flint::arb_is_finite(out);
}

void bf_const_decimal(flint::Arb& out,
                      ulong numerator,
                      ulong denominator,
                      slong precision) noexcept {
    flint::arb_set_ui(out, numerator);
    flint::arb_div_ui(out, out, denominator, precision);
}

bool bf_error_bound(flint::Arb& out,
                    const Order& order,
                    ulong cutoff,
                    slong precision,
                    const DiagnosticsContext* diagnostics) noexcept {
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.zeta_bf.error_bound");
    cutoff = bf_adjust_cutoff(cutoff);
    if (cutoff < kBfMinCutoff || cutoff / 9 <= 1) {
        return false;
    }

    flint::Fmpz discriminant;
    flint::Fmpz abs_discriminant;
    if (!order.discriminant(flint::FmpzRef(discriminant))) {
        return false;
    }
    flint::fmpz_abs(flint::FmpzRef(abs_discriminant),
                    flint::FmpzConstRef(discriminant));
    if (flint::fmpz_cmp_ui(flint::FmpzConstRef(abs_discriminant), 1) <= 0) {
        return false;
    }

    flint::Arb log_discriminant;
    flint::Arb sqrt_log_discriminant;
    flint::Arb sqrt_cutoff;
    flint::Arb log_3cutoff;
    flint::Arb log_cutoff9;
    flint::Arb c1;
    flint::Arb c2;
    flint::Arb c4;
    flint::Arb a1;
    flint::Arb a2;
    flint::Arb a3;
    flint::Arb a4;
    flint::Arb temp;

    flint::arb_log_fmpz(log_discriminant,
                        flint::FmpzConstRef(abs_discriminant), precision);
    flint::arb_sqrt(sqrt_log_discriminant, log_discriminant, precision);
    flint::arb_set_ui(sqrt_cutoff, cutoff);
    flint::arb_sqrt(sqrt_cutoff, sqrt_cutoff, precision);
    bf_log_3cutoff(log_3cutoff, cutoff, precision);
    flint::arb_log_ui(log_cutoff9, cutoff / 9, precision);

    bf_const_decimal(c1, 2324, 1000, precision);
    bf_const_decimal(c2, 388, 100, precision);
    bf_const_decimal(c4, 426, 100, precision);

    flint::arb_mul(a1, c1, log_discriminant, precision);
    flint::arb_mul(temp, sqrt_cutoff, log_3cutoff, precision);
    flint::arb_div(a1, a1, temp, precision);

    flint::arb_div(a2, c2, flint::ArbConstRef(log_cutoff9), precision);
    flint::arb_add_ui(a2, a2, 1, precision);

    flint::arb_inv(a3, sqrt_log_discriminant, precision);
    flint::arb_mul_2exp_si(a3, a3, 1);
    flint::arb_add_ui(a3, a3, 1, precision);
    flint::arb_mul(a3, a3, a3, precision);

    flint::arb_mul(a4, sqrt_cutoff, log_discriminant, precision);
    flint::arb_inv(a4, a4, precision);
    flint::arb_mul(a4, a4, c4, precision);
    flint::arb_mul_ui(a4, a4, static_cast<ulong>(order.degree() - 1),
                      precision);

    flint::arb_mul(temp, a2, a3, precision);
    flint::arb_add(temp, temp, a4, precision);
    flint::arb_mul(out, a1, temp, precision);
    return flint::arb_is_finite(out) && flint::arb_is_positive(out);
}

bool bf_select_cutoff(ulong& out,
                      const Order& order,
                      const flint::Arb& target,
                      ulong max_cutoff,
                      bool require_target,
                      slong precision,
                      const DiagnosticsContext* diagnostics) noexcept {
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.zeta_bf.select_cutoff");
    ulong cutoff = bf_adjust_cutoff(kBfMinCutoff);
    max_cutoff = bf_adjust_cutoff(max_cutoff);
    if (max_cutoff < cutoff) {
        return false;
    }

    flint::Arb error_bound;
    for (;;) {
        if (!bf_error_bound(error_bound, order, cutoff, precision,
                            diagnostics)) {
            return false;
        }

        if (flint::arb_lt(error_bound, target)) {
            out = cutoff;
            return true;
        }

        if (cutoff >= max_cutoff) {
            if (!require_target) {
                out = cutoff;
                return true;
            }
            return false;
        }

        ulong next = 0;
        if (!bf_next_cutoff(next, cutoff, max_cutoff)) {
            return false;
        }
        cutoff = next;
    }
}

void bf_validation_targets(flint::Arb& validation_error,
                                 flint::Arb& tail_target,
                                 flint::Arb& numerical_radius_target,
                                 slong precision) noexcept {
    // reference src/NumFieldOrd/NfOrd/Clgp.jl validates with 0.6931 / 2,
    // and Zeta.jl:_residue_approx_bf reserves 2^-20 of that radius for
    // numerical evaluation of the BF term.
    flint::Fmpq error;
    flint::fmpq_set_si(error, WORD(6931), UWORD(20000));
    flint::arb_set_fmpq(validation_error, error, precision);
    flint::arb_one(numerical_radius_target);
    flint::arb_mul_2exp_si(numerical_radius_target,
                           numerical_radius_target,
                           -kValidationReserveBits);
    flint::arb_sub(tail_target, validation_error,
                   numerical_radius_target, precision);
}

bool bf_select_validation_cutoff(
        ulong& out,
        const Order& order,
        const flint::Arb& tail_target,
        ulong max_cutoff,
        slong precision,
        const DiagnosticsContext* diagnostics) noexcept {
    SILEX_PROFILE_SCOPE(
            diagnostics, DiagnosticsModule::unit_group,
            "unit_group.zeta_bf.zeta_validation.select_cutoff");
    ulong lower = bf_adjust_cutoff(kBfMinCutoff);
    max_cutoff = bf_adjust_cutoff(max_cutoff);
    if (max_cutoff < lower) {
        return false;
    }

    flint::Arb error_bound;
    if (!bf_error_bound(error_bound, order, lower, precision,
                        diagnostics)) {
        return false;
    }
    if (flint::arb_lt(error_bound, tail_target)) {
        out = lower;
        return true;
    }

    ulong upper = lower;
    for (;;) {
        if (!bf_next_cutoff(upper, lower, max_cutoff)) {
            return false;
        }
        if (!bf_error_bound(error_bound, order, upper, precision,
                            diagnostics)) {
            return false;
        }
        if (flint::arb_lt(error_bound, tail_target)) {
            break;
        }
        lower = upper;
    }

    // The doubling search above establishes an invalid/valid bracket.
    // Refine on the only cutoffs accepted by the BF term, multiples of 9,
    // retaining rigorous Arb comparisons at every candidate.
    ulong lower_index = lower / UWORD(9);
    ulong upper_index = upper / UWORD(9);
    while (upper_index - lower_index > 1) {
        const ulong middle_index =
                lower_index + (upper_index - lower_index) / 2;
        const ulong middle = UWORD(9) * middle_index;
        if (!bf_error_bound(error_bound, order, middle, precision,
                            diagnostics)) {
            return false;
        }
        if (flint::arb_lt(error_bound, tail_target)) {
            upper_index = middle_index;
        } else {
            lower_index = middle_index;
        }
    }

    out = UWORD(9) * upper_index;
    return true;
}

bool zeta_class_regulator_product_validation_impl(
        flint::ArbRef out,
        flint::ArbRef error_bound_out,
        ulong& cutoff_out,
        slong& work_precision_out,
        const Order& order,
        ulong max_cutoff,
        slong precision,
        const DiagnosticsContext* diagnostics,
        const FactorBase* residue_degree_base = nullptr,
        detail::ZetaBfResidueDegreeCache* residue_degree_cache = nullptr)
        noexcept {
    SILEX_PROFILE_SCOPE(
            diagnostics, DiagnosticsModule::unit_group,
            "unit_group.zeta_bf.zeta_validation.class_regulator_product");
    if (!supported_order(order, precision) || order.degree() <= 2 ||
        max_cutoff == 0) {
        return false;
    }

    slong work_precision = kValidationInitialWorkPrecision;
    ulong cutoff = 0;
    flint::Arb validation_error;
    flint::Arb tail_target;
    flint::Arb numerical_radius_target;
    bf_validation_targets(validation_error, tail_target,
                                numerical_radius_target, work_precision);
    if (!bf_select_validation_cutoff(
                cutoff, order, tail_target, max_cutoff, work_precision,
                diagnostics)) {
        return false;
    }

    flint::Arb term;
    flint::Arb log_residue;
    flint::Arb error_bound;
    for (;;) {
        bf_validation_targets(validation_error, tail_target,
                                    numerical_radius_target,
                                    work_precision);
        if (!bf_term(term, order, cutoff, work_precision, diagnostics,
                     residue_degree_base, residue_degree_cache) ||
            !bf_error_bound(error_bound, order, cutoff, work_precision,
                            diagnostics)) {
            return false;
        }

        flint::arb_set(flint::ArbRef(log_residue),
                       flint::ArbConstRef(term));
        flint::arb_add_error(log_residue, error_bound);
        if (bf_radius_lt(term, numerical_radius_target) &&
            bf_radius_lt(log_residue, validation_error)) {
            break;
        }

        if (work_precision >= kBfMaxWorkPrecision) {
            return false;
        }
        work_precision =
                FLINT_MIN(2 * work_precision, kBfMaxWorkPrecision);
    }

    flint::Arb residue;
    flint::Arb product;
    flint::Arb log_product;
    flint::arb_exp(residue, log_residue, precision);
    if (!flint::arb_is_finite(residue) ||
        !flint::arb_is_positive(residue) ||
        !class_regulator_product_from_residue(
                flint::ArbRef(product), order,
                flint::ArbConstRef(residue), precision, diagnostics)) {
        return false;
    }

    // The consumer proves an integer index from log(hR), so validate the
    // radius after the residue-to-hR conversion as well as before it.
    bf_validation_targets(validation_error, tail_target,
                                numerical_radius_target, precision);
    flint::arb_log(log_product, product, precision);
    if (!flint::arb_is_finite(log_product) ||
        !bf_radius_lt(log_product, validation_error)) {
        return false;
    }

    flint::arb_set(out, flint::ArbConstRef(product));
    flint::arb_set(error_bound_out,
                   flint::ArbConstRef(error_bound));
    cutoff_out = cutoff;
    work_precision_out = work_precision;
    return true;
}

bool bf_log_residue_cutoff(flint::ArbRef out,
                           const Order& order,
                           ulong max_cutoff,
                           bool require_target,
                           flint::ArbRef* audit_error_bound,
                           ulong* audit_cutoff,
                           slong* audit_work_precision,
                           slong precision,
                           const DiagnosticsContext* diagnostics,
                           const FactorBase* residue_degree_base = nullptr,
                           detail::ZetaBfResidueDegreeCache*
                                   residue_degree_cache = nullptr)
        noexcept {
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.zeta_bf.log_residue_cutoff");
    if (!supported_order(order, precision) || order.degree() <= 1) {
        return false;
    }

    flint::Arb value;
    flint::Arb error_bound;
    flint::Arb target;
    bf_target(target, precision);

    ulong cutoff = 0;
    slong work_precision = FLINT_MAX(precision + 64, WORD(192));
    if (!bf_select_cutoff(cutoff, order, target, max_cutoff, require_target,
                          work_precision, diagnostics)) {
        return false;
    }

    {
        SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::unit_group,
                            "unit_group.zeta_bf.refine_loop");
        for (;;) {
            if (!bf_term(value, order, cutoff, work_precision, diagnostics,
                         residue_degree_base, residue_degree_cache) ||
                !bf_error_bound(error_bound, order, cutoff, work_precision,
                                diagnostics)) {
                return false;
            }

            if (bf_radius_lt(value, target) ||
                bf_radius_lt(value, error_bound)) {
                break;
            }

            if (work_precision >= kBfMaxWorkPrecision) {
                return false;
            }
            work_precision =
                    FLINT_MIN(2 * work_precision, kBfMaxWorkPrecision);
        }
    }

    {
        SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::unit_group,
                            "unit_group.zeta_bf.add_error");
        flint::arb_add_error(value, error_bound);
    }
    if (!flint::arb_is_finite(value)) {
        return false;
    }

    if (audit_error_bound != nullptr) {
        flint::arb_set(*audit_error_bound, flint::ArbConstRef(error_bound));
    }
    if (audit_cutoff != nullptr) {
        *audit_cutoff = cutoff;
    }
    if (audit_work_precision != nullptr) {
        *audit_work_precision = work_precision;
    }

    flint::arb_set(out, flint::ArbConstRef(value));
    return true;
}

// The Belabas-Friedman log residue of a degree-two `grh` request: as
// bf_log_residue_cutoff, at the work precision of the default route, but
// with the cutoff of the validation target instead of the one of the
// precision target (bf_target).  The cutoff is the least multiple of 9
// whose Theorem 1 truncation bound
// (Belabas-Friedman 2015, Theorem 1, bf_error_bound) is below
// 0.6931/2 - 2^-20 (bf_validation_targets, from reference
// src/NumFieldOrd/NfOrd/Clgp.jl and Zeta.jl:_residue_approx_bf), found by
// bf_select_validation_cutoff as for the degree >= 3 validation enclosure.
// The term is refined until its numerical radius is below the reserved
// 2^-20, and the value is accepted only when the radius of the log residue
// is below 0.6931/2: an absolute error below (1/2) log 2 is what the
// analytic index-one test needs (Belabas-Friedman 2015, p. 1, footnote 1).
// Returns false, writing nothing, when no cutoff up to `max_cutoff` reaches
// the target or the value is not that narrow; the caller then takes the
// precision-target route.
bool bf_log_residue_validation_target(flint::ArbRef out,
                                      const Order& order,
                                      ulong max_cutoff,
                                      flint::ArbRef& audit_error_bound,
                                      ulong& audit_cutoff,
                                      slong& audit_work_precision,
                                      slong precision,
                                      const DiagnosticsContext* diagnostics,
                                      const FactorBase* residue_degree_base,
                                      detail::ZetaBfResidueDegreeCache*
                                              residue_degree_cache) noexcept {
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.zeta_bf.validation_target_log_residue");
    if (!supported_order(order, precision) || order.degree() <= 1) {
        return false;
    }

    slong work_precision = FLINT_MAX(precision + 64, WORD(192));
    flint::Arb validation_error;
    flint::Arb tail_target;
    flint::Arb numerical_radius_target;
    bf_validation_targets(validation_error, tail_target,
                          numerical_radius_target, work_precision);
    ulong cutoff = 0;
    if (!bf_select_validation_cutoff(cutoff, order, tail_target, max_cutoff,
                                     work_precision, diagnostics)) {
        return false;
    }

    flint::Arb value;
    flint::Arb error_bound;
    for (;;) {
        if (!bf_term(value, order, cutoff, work_precision, diagnostics,
                     residue_degree_base, residue_degree_cache) ||
            !bf_error_bound(error_bound, order, cutoff, work_precision,
                            diagnostics)) {
            return false;
        }
        if (bf_radius_lt(value, numerical_radius_target)) {
            break;
        }
        if (work_precision >= kBfMaxWorkPrecision) {
            return false;
        }
        work_precision = FLINT_MIN(2 * work_precision, kBfMaxWorkPrecision);
        bf_validation_targets(validation_error, tail_target,
                              numerical_radius_target, work_precision);
    }

    flint::arb_add_error(value, error_bound);
    if (!flint::arb_is_finite(value) ||
        !bf_radius_lt(value, validation_error)) {
        return false;
    }

    flint::arb_set(audit_error_bound, flint::ArbConstRef(error_bound));
    audit_cutoff = cutoff;
    audit_work_precision = work_precision;
    flint::arb_set(out, flint::ArbConstRef(value));
    return true;
}

// `audit`, when given, receives the audit data of the evaluation; it is
// written only on success.  `validation_target` selects, for a degree-two
// `grh` request, the cutoff of the validation target
// (bf_log_residue_validation_target) where that target is reached up to the
// default maximum; otherwise, and in every other case, the cutoff is the
// one of the precision target (bf_target), or the default maximum when
// that target is not reached.
bool bf_log_residue_default(flint::ArbRef out,
                            const Order& order,
                            slong precision,
                            const DiagnosticsContext* diagnostics,
                            const FactorBase* residue_degree_base = nullptr,
                            detail::ZetaBfResidueDegreeCache*
                                    residue_degree_cache = nullptr,
                            detail::ZetaBfRouteAudit* audit = nullptr,
                            bool validation_target = false)
        noexcept {
    if (validation_target) {
        flint::Arb error_bound;
        flint::ArbRef error_bound_ref(error_bound);
        ulong cutoff = 0;
        slong work_precision = 0;
        if (bf_log_residue_validation_target(
                    out, order, kBfDefaultMaxCutoff, error_bound_ref, cutoff,
                    work_precision, precision, diagnostics,
                    residue_degree_base, residue_degree_cache)) {
            if (audit != nullptr) {
                flint::arb_set(flint::ArbRef(audit->error_bound),
                               flint::ArbConstRef(error_bound));
                audit->cutoff = cutoff;
                audit->max_cutoff = kBfDefaultMaxCutoff;
                audit->requested_precision = precision;
                audit->work_precision = work_precision;
            }
            return true;
        }
        SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                            "unit_group.zeta_bf.validation_target_"
                            "unavailable");
    }
    if (audit == nullptr) {
        return bf_log_residue_cutoff(out, order, kBfDefaultMaxCutoff, false,
                                     nullptr, nullptr, nullptr, precision,
                                     diagnostics, residue_degree_base,
                                     residue_degree_cache);
    }
    flint::ArbRef audit_error_bound(audit->error_bound);
    ulong cutoff = 0;
    slong work_precision = 0;
    if (!bf_log_residue_cutoff(out, order, kBfDefaultMaxCutoff, false,
                               &audit_error_bound, &cutoff, &work_precision,
                               precision, diagnostics, residue_degree_base,
                               residue_degree_cache)) {
        return false;
    }
    audit->cutoff = cutoff;
    audit->max_cutoff = kBfDefaultMaxCutoff;
    audit->requested_precision = precision;
    audit->work_precision = work_precision;
    return true;
}

// The grh index-one route: a Belabas-Friedman log residue whose error is
// only small enough for the analytic index-one test, with the cutoff chosen
// by Belabas-Friedman 2015, Theorem 7 (p. 12) instead of Theorem 1.
//
// Target.  The index-one test needs an error below (1/2) log 2
// (Belabas-Friedman 2015, p. 1, footnote 1); this route aims at 1/4, the
// value of the reference buch2.c:primeneeded (`lim = 0.25`).  As in the
// reference Zeta.jl:_residue_approx_bf, 2^-20 of the target is reserved
// for the numerical radius of the BF term, the cutoff is the least one
// whose truncation bound is below the rest, and the term starts at 64 bits
// and doubles.  The grh index bound also asks this route for a narrower
// value, a target 1/q with q > 4 (analytic_index_bound_for_validation); the
// bound and the cutoff rule are the same.
//
// Theorem 7 (same hypotheses as Theorem 1: GRH for zeta_K and zeta_Q; any
// X > 9 and sigma > 1):
//   |log kappa_K - f_K(X)| <= 2.324 (2 sigma - 1) / (sqrt(X) log(3X))
//       * ( delta(K, sigma, X) (1 + 3.88 / log(X/9))
//           + 4.26 (n - 1) beta(log(X/9)) / ((2 sigma - 1) sqrt(X)) ),
//   delta(K, sigma, X) = log D + (C/2 + 1 - log(4 pi)/2) / (2 sigma - 1)
//       + 2/(sigma - 1) + 2/sigma - 2 sum_{N p < X} log N p / (N p^sigma - 1)
//       - n (log(2 pi) - Psi(sigma)) - r (Psi((sigma + 1)/2) - Psi(sigma/2))/2,
// with C Euler's constant, r the number of real places, the sum over prime
// ideals p of norm below X, and beta from (16) (p. 8):
//   beta(t) = (1/2) (1/2 + 1/t) e^t log((e^t + 1)/(e^t - 1)).
// sigma = 1 + 1/sqrt(log D) is the choice the paper suggests (p. 13); it is
// rounded to an exact binary value so that the bound is evaluated at one
// sigma.
constexpr ulong kBfIndexOneTargetDenominator =
        detail::kZetaBfIndexOneLogRadiusDenominator;
constexpr slong kBfIndexOneBoundPrecision = WORD(64);

// The index-one targets for log-radius denominator q: the total radius
// 1/q, the 2^-20 reserved for the numerical radius of the BF term, and the
// Theorem 7 tail target 1/q - 2^-20.
void bf_index_one_targets(flint::Arb& target,
                          flint::Arb& numerical_radius_target,
                          flint::Arb& tail_target,
                          ulong log_radius_denominator) noexcept {
    flint::arb_one(target);
    flint::arb_div_ui(target, target, log_radius_denominator,
                      kBfIndexOneBoundPrecision);
    flint::arb_one(numerical_radius_target);
    flint::arb_mul_2exp_si(numerical_radius_target, numerical_radius_target,
                           -kValidationReserveBits);
    flint::arb_sub(tail_target, target, numerical_radius_target,
                   kBfIndexOneBoundPrecision);
}

struct BfTheorem7Context {
    flint::Arb sigma_scale;     // 2 sigma - 1
    flint::Arb delta_constant;  // delta(K, sigma, X) without the prime sum
    flint::Arb sigma;
    slong degree = 0;
};

bool bf_theorem7_init(BfTheorem7Context& out,
                      const Order& order,
                      slong precision) noexcept {
    const NumberField* field = order.parent();
    Signature sig;
    flint::Fmpz discriminant;
    if (field == nullptr || !sig.compute(*field) ||
        !order.discriminant(flint::FmpzRef(discriminant))) {
        return false;
    }
    flint::Fmpz abs_discriminant;
    flint::fmpz_abs(flint::FmpzRef(abs_discriminant),
                    flint::FmpzConstRef(discriminant));
    if (flint::fmpz_cmp_ui(flint::FmpzConstRef(abs_discriminant), 1) <= 0) {
        return false;
    }

    flint::Arb log_discriminant;
    flint::Arb temp;
    flint::Arb sum;
    flint::arb_log_fmpz(log_discriminant,
                        flint::FmpzConstRef(abs_discriminant), precision);

    // sigma = 1 + 1/sqrt(log D), rounded to the exact midpoint.
    flint::arb_sqrt(temp, log_discriminant, precision);
    flint::arb_inv(temp, temp, precision);
    flint::arb_add_ui(temp, temp, 1, precision);
    ::arb_get_mid_arb(out.sigma.raw(), temp.raw());
    flint::Arb one;
    flint::arb_one(one);
    if (!flint::arb_is_finite(out.sigma) || !flint::arb_gt(out.sigma, one)) {
        return false;
    }

    flint::arb_mul_2exp_si(out.sigma_scale, out.sigma, 1);
    ::arb_sub_ui(out.sigma_scale.raw(), out.sigma_scale.raw(), 1, precision);

    // (C/2 + 1 - log(4 pi)/2) / (2 sigma - 1)
    flint::Arb pi;
    flint::Arb log_four_pi;
    flint::arb_const_pi(pi, precision);
    flint::arb_mul_ui(log_four_pi, pi, 4, precision);
    flint::arb_log(log_four_pi, log_four_pi, precision);
    ::arb_const_euler(sum.raw(), precision);
    flint::arb_sub(sum, sum, log_four_pi, precision);
    flint::arb_mul_2exp_si(sum, sum, -1);
    flint::arb_add_ui(sum, sum, 1, precision);
    flint::arb_div(sum, sum, out.sigma_scale, precision);
    flint::arb_add(sum, sum, log_discriminant, precision);

    // + 2/(sigma - 1) + 2/sigma
    ::arb_sub_ui(temp.raw(), out.sigma.raw(), 1, precision);
    flint::arb_inv(temp, temp, precision);
    flint::arb_mul_2exp_si(temp, temp, 1);
    flint::arb_add(sum, sum, temp, precision);
    flint::arb_inv(temp, out.sigma, precision);
    flint::arb_mul_2exp_si(temp, temp, 1);
    flint::arb_add(sum, sum, temp, precision);

    // The digamma values depend on sigma and the precision only, so a
    // repeated computation for the same field reads them from the
    // per-thread memo.
    const detail::ZetaBfTheorem7Digammas& digammas =
            detail::zeta_bf_theorem7_digammas(out.sigma, precision);

    // - n (log(2 pi) - Psi(sigma))
    flint::arb_mul_2exp_si(temp, pi, 1);
    flint::arb_log(temp, temp, precision);
    flint::arb_sub(temp, temp, digammas.digamma_sigma, precision);
    flint::arb_mul_ui(temp, temp, static_cast<ulong>(order.degree()),
                      precision);
    flint::arb_sub(sum, sum, temp, precision);

    // - r (Psi((sigma + 1)/2) - Psi(sigma/2)) / 2
    flint::arb_sub(temp, digammas.digamma_half_sigma_plus_half,
                   digammas.digamma_half_sigma, precision);
    flint::arb_mul_ui(temp, temp, static_cast<ulong>(sig.r1()), precision);
    flint::arb_mul_2exp_si(temp, temp, -1);
    flint::arb_sub(sum, sum, temp, precision);

    flint::arb_set(out.delta_constant, sum);
    out.degree = order.degree();
    return flint::arb_is_finite(out.delta_constant);
}

// Adds `count` log N / (N^sigma - 1) to `sum`.
void bf_theorem7_add_prime_ideals(flint::Arb& sum,
                                  const BfTheorem7Context& context,
                                  ulong norm,
                                  ulong count,
                                  slong precision) noexcept {
    flint::Arb log_norm;
    flint::Arb denominator;
    flint::arb_log_ui(log_norm, norm, precision);
    flint::arb_mul(denominator, log_norm, context.sigma, precision);
    flint::arb_exp(denominator, denominator, precision);
    ::arb_sub_ui(denominator.raw(), denominator.raw(), 1, precision);
    flint::arb_div(log_norm, log_norm, denominator, precision);
    flint::arb_mul_ui(log_norm, log_norm, count, precision);
    flint::arb_add(sum, sum, log_norm, precision);
}

// The Theorem 7 bound at `cutoff` (a multiple of 9 above 9), where
// `prime_sum` is the sum over prime ideals of norm below `cutoff`.  Fails
// unless delta and the bound are finite and positive.
bool bf_theorem7_error_bound(flint::Arb& out,
                             const BfTheorem7Context& context,
                             ulong cutoff,
                             const flint::Arb& prime_sum,
                             slong precision) noexcept {
    if (cutoff % 9 != 0 || cutoff / 9 < 2) {
        return false;
    }
    const ulong ratio = cutoff / 9;  // e^t for t = log(X/9)

    flint::Arb delta;
    flint::arb_mul_2exp_si(delta, prime_sum, 1);
    flint::arb_sub(delta, context.delta_constant, delta, precision);
    if (!flint::arb_is_finite(delta) || !flint::arb_is_positive(delta)) {
        return false;
    }

    flint::Arb sqrt_cutoff;
    flint::Arb log_ratio;
    flint::Arb temp;
    flint::Arb beta;
    flint::Arb constant;
    flint::arb_sqrt_ui(sqrt_cutoff, cutoff, precision);
    flint::arb_log_ui(log_ratio, ratio, precision);

    // delta (1 + 3.88 / log(X/9))
    bf_const_decimal(constant, 388, 100, precision);
    flint::arb_div(temp, constant, log_ratio, precision);
    flint::arb_add_ui(temp, temp, 1, precision);
    flint::arb_mul(delta, delta, temp, precision);

    // beta(t) = (1/2)(1/2 + 1/t) (X/9) log((X/9 + 1)/(X/9 - 1))
    flint::arb_log_ui(beta, ratio + 1, precision);
    flint::arb_log_ui(temp, ratio - 1, precision);
    flint::arb_sub(beta, beta, temp, precision);
    flint::arb_mul_ui(beta, beta, ratio, precision);
    flint::arb_inv(temp, log_ratio, precision);
    ::arb_set_d(constant.raw(), 0.5);
    flint::arb_add(temp, temp, constant, precision);
    flint::arb_mul(beta, beta, temp, precision);
    flint::arb_mul_2exp_si(beta, beta, -1);

    // + 4.26 (n - 1) beta / ((2 sigma - 1) sqrt(X))
    bf_const_decimal(constant, 426, 100, precision);
    flint::arb_mul(beta, beta, constant, precision);
    flint::arb_mul_ui(beta, beta, static_cast<ulong>(context.degree - 1),
                      precision);
    flint::arb_mul(temp, context.sigma_scale, sqrt_cutoff, precision);
    flint::arb_div(beta, beta, temp, precision);
    flint::arb_add(delta, delta, beta, precision);

    // * 2.324 (2 sigma - 1) / (sqrt(X) log(3X))
    bf_const_decimal(constant, 2324, 1000, precision);
    flint::arb_mul(delta, delta, constant, precision);
    flint::arb_mul(delta, delta, context.sigma_scale, precision);
    bf_log_3cutoff(temp, cutoff, precision);
    flint::arb_mul(temp, temp, sqrt_cutoff, precision);
    flint::arb_div(out, delta, temp, precision);
    return flint::arb_is_finite(out) && flint::arb_is_positive(out);
}

// A double-precision screen for the Theorem 7 cutoff scan.  At each cutoff
// the scan needs only to know whether the bound is below the tail target;
// most steps are far above it.  The screen computes a lower bound for the
// exact Theorem 7 value B(X) in double precision and skips the Arb
// evaluation of bf_theorem7_error_bound when that lower bound, with a
// safety margin, is above the target's upper bound.  It never accepts a
// cutoff: every accepted cutoff is still the one whose Arb bound is below
// the target, so the selected cutoff, the bound and the prime sum are those
// of the unscreened scan.
//
// Lower bound.  With t = log(X/9) and r = X/9 (an integer at least 2),
//   B(X) = 2.324 ((2 sigma - 1) delta (1 + 3.88/t)
//                 + 4.26 (n - 1) beta(t) / sqrt(X)) / (sqrt(X) log(3X))
// (bf_theorem7_error_bound).  The screen replaces 2 sigma - 1 and delta by
// lower bounds of their balls, rounded down to doubles (arf_get_d with
// ARF_RND_FLOOR, a directed rounding), and beta(t) by 1/2 + 1/t, which is a
// lower bound because r log((r + 1)/(r - 1)) = 2 r artanh(1/r) >= 2.  Every
// term is then nonnegative and nondecreasing in the replaced quantities, so
// the same expression with exact logarithms, square roots and decimal
// constants, B_lo, satisfies B_lo <= B(X).
//
// Rounding.  The double evaluation of B_lo has 3 decimal constants rounded
// to nearest, 2 libm logarithms, one correctly rounded square root and
// about 15 rounded operations on positive values (X < 2^32 and 3X are
// exact; the inputs above are exact doubles).  With libm's log within a few
// ulps, its relative error is below 30 * 2^-52 < 2^-47.  The threshold is
// the target's upper bound T_hi (rounded up, ARF_RND_CEIL) times
// (1 + 2^-30), itself rounded at most 2^-53 relative.  So B_d > threshold
// gives B(X) >= B_lo >= B_d (1 - 2^-47) > T_hi (1 + 2^-30)(1 - 2^-53)
// (1 - 2^-47) > T_hi: the exact bound is above every point of the target,
// and since the Arb ball contains the exact bound, arb_lt(bound, target) is
// false.  The 2^-30 margin is 2^17 times the error bound, so it holds even
// if libm's log were wrong by thousands of ulps.
//
// Failure semantics.  The screen computes delta's ball exactly as
// bf_theorem7_error_bound does and fails where it fails (delta not finite
// or not positive), so that failure, the one a large prime sum reaches, is
// unchanged.  It skips only when delta's ball has relative width below
// 2^-20, the precision is at least 64 bits and X < 2^32; the other factors
// of the bound are then positive balls of relative radius near 2^-precision
// (1/log(X/9), with log(X/9) >= log 2, and beta, whose log difference is at
// least 2/r > 2^-28 against radii near 2^-precision log r), so the Arb bound
// at a skipped step would have been finite and positive, and the scan would
// have moved on (an Arb accuracy property of arb_log_ui, not a documented
// contract; a violation could only let the screened scan succeed where the
// unscreened one fails, at a cutoff still accepted on its Arb bound).
struct BfTheorem7Screen {
    bool enabled = false;
    double sigma_scale_lower = 0.0;  // lower bound of 2 sigma - 1
    double beta_coefficient = 0.0;   // 4.26 (n - 1)
    double threshold = 0.0;          // T_hi (1 + 2^-30)
};

constexpr slong kBfScreenMinPrecision = WORD(64);
constexpr ulong kBfScreenMaxCutoff = UWORD(1) << 32;

void bf_theorem7_screen_init(BfTheorem7Screen& out,
                             const BfTheorem7Context& context,
                             const flint::Arb& tail_target,
                             slong precision) noexcept {
    out.enabled = false;
    if (precision < kBfScreenMinPrecision || context.degree < 1 ||
        !flint::arb_is_finite(tail_target) ||
        !flint::arb_is_finite(context.sigma_scale)) {
        return;
    }
    flint::Arf bound;
    flint::arb_get_ubound_arf(bound, tail_target, precision);
    const double target_upper = flint::arf_get_d(bound, ARF_RND_CEIL);
    flint::arb_get_lbound_arf(bound, context.sigma_scale, precision);
    const double sigma_scale_lower = flint::arf_get_d(bound, ARF_RND_FLOOR);
    if (!std::isfinite(target_upper) || !(target_upper > 0.0) ||
        !std::isfinite(sigma_scale_lower) || !(sigma_scale_lower > 0.0)) {
        return;
    }
    out.sigma_scale_lower = sigma_scale_lower;
    out.beta_coefficient = 4.26 * static_cast<double>(context.degree - 1);
    out.threshold = target_upper * (1.0 + std::ldexp(1.0, -30));
    out.enabled = std::isfinite(out.threshold);
}

enum class BfTheorem7ScreenResult { evaluate, skip, fail };

// Screens the Theorem 7 bound at `cutoff` (see BfTheorem7Screen): `skip`
// when the bound is certainly above the target, `fail` where
// bf_theorem7_error_bound fails on delta, and `evaluate` otherwise.
BfTheorem7ScreenResult bf_theorem7_screen(const BfTheorem7Screen& screen,
                                          const BfTheorem7Context& context,
                                          ulong cutoff,
                                          const flint::Arb& prime_sum,
                                          slong precision) noexcept {
    if (!screen.enabled || cutoff % 9 != 0 || cutoff / 9 < 2 ||
        cutoff >= kBfScreenMaxCutoff) {
        return BfTheorem7ScreenResult::evaluate;
    }
    flint::Arb delta;
    flint::arb_mul_2exp_si(delta, prime_sum, 1);
    flint::arb_sub(delta, context.delta_constant, delta, precision);
    if (!flint::arb_is_finite(delta) || !flint::arb_is_positive(delta)) {
        return BfTheorem7ScreenResult::fail;
    }
    flint::Arf bound;
    flint::arb_get_lbound_arf(bound, delta, precision);
    const double delta_lower = flint::arf_get_d(bound, ARF_RND_FLOOR);
    flint::arb_get_ubound_arf(bound, delta, precision);
    const double delta_upper = flint::arf_get_d(bound, ARF_RND_CEIL);
    if (!(delta_lower > 0.0) ||
        !(delta_upper <= delta_lower * (1.0 + std::ldexp(1.0, -20)))) {
        return BfTheorem7ScreenResult::evaluate;
    }

    const double x = static_cast<double>(cutoff);
    const double log_ratio = std::log(static_cast<double>(cutoff / 9));
    const double sqrt_cutoff = std::sqrt(x);
    const double log_3cutoff = std::log(3.0 * x);
    const double inner =
            screen.sigma_scale_lower * delta_lower *
                    (1.0 + 3.88 / log_ratio) +
            screen.beta_coefficient * (0.5 + 1.0 / log_ratio) / sqrt_cutoff;
    const double lower = 2.324 * inner / (sqrt_cutoff * log_3cutoff);
    return lower > screen.threshold ? BfTheorem7ScreenResult::skip
                                    : BfTheorem7ScreenResult::evaluate;
}

// Adds the prime ideals above `p` with norm below `cutoff` to `prime_sum`,
// and queues those with norm p^f >= p^2 below `max_cutoff` in `pending`.
// The residue degrees come from the same sources as bf_add_prime_terms,
// with `max_cutoff` in place of the BF cutoff.
bool bf_theorem7_add_prime(flint::Arb& prime_sum,
                           std::vector<std::pair<ulong, ulong>>& pending,
                           const BfTheorem7Context& context,
                           const Order& order,
                           const BfResidueDegreeContext& residue_context,
                           std::vector<slong>& residue_degrees,
                           std::vector<slong>& degree_scratch,
                           ulong p,
                           ulong max_cutoff,
                           slong precision,
                           const DiagnosticsContext* diagnostics,
                           detail::ZetaBfResidueDegreeCache*
                                   residue_degree_cache) noexcept {
    SILEX_PROFILE_SCOPE(
            diagnostics, DiagnosticsModule::unit_group,
            "unit_group.zeta_bf.index_one.prime_decomposition_type");
    slong linear_factor_count = -1;
    bool have_complete_residue_degrees = false;
    const bool only_degree_one_contributes = p > (max_cutoff - 1) / p;
    if (only_degree_one_contributes) {
        have_complete_residue_degrees = bf_residue_degree_cache_lookup(
                residue_degrees, residue_degree_cache, p, diagnostics);
        if (!have_complete_residue_degrees &&
            bf_linear_residue_degree_count_from_defining_polynomial_ui(
                    linear_factor_count, residue_context, p, diagnostics,
                    residue_degree_cache)) {
            if (linear_factor_count < 0 ||
                linear_factor_count > order.degree()) {
                return false;
            }
            if (linear_factor_count > 0) {
                bf_theorem7_add_prime_ideals(
                        prime_sum, context, p,
                        static_cast<ulong>(linear_factor_count), precision);
            }
            return true;
        }
    }
    if (!have_complete_residue_degrees &&
        !bf_prime_residue_degrees_ui(
                residue_degrees, residue_context, order, degree_scratch, p,
                diagnostics, residue_degree_cache,
                bf_index_divisor_primes(residue_degree_cache))) {
        return false;
    }

    ulong degree_one_count = 0;
    for (slong residue_degree : residue_degrees) {
        if (residue_degree <= 0 || residue_degree > order.degree()) {
            return false;
        }
        if (residue_degree == 1) {
            ++degree_one_count;
            continue;
        }
        ulong norm = 0;
        if (bf_power_ui_less_than(norm, p, residue_degree, max_cutoff)) {
            pending.emplace_back(norm, UWORD(1));
        }
    }
    if (degree_one_count > 0) {
        bf_theorem7_add_prime_ideals(prime_sum, context, p,
                                     degree_one_count, precision);
    }
    return true;
}

// The least cutoff X (a multiple of 9, from kBfMinCutoff up to
// `max_cutoff`) whose Theorem 7 bound is below `tail_target`, scanning the
// prime ideals in order of norm.  `prime_sum_limit`, when nonzero, stops the
// scan at that cutoff instead and reports its bound whatever its size (the
// test entry).  `prime_sum_out`, when given, receives on success the prime
// ideal sum at the selected cutoff.  The scan is deterministic: the same
// order, `max_cutoff` and `precision` give the same bound at every cutoff,
// whatever the target.  Steps the double-precision screen proves above the
// target (BfTheorem7Screen) are not evaluated in Arb; `screen_steps` false
// evaluates every step (the test entry compares the two), and
// `screened_steps`, when given, receives the number of skipped steps.
bool bf_select_theorem7_cutoff(ulong& cutoff_out,
                               flint::Arb& bound_out,
                               const Order& order,
                               const flint::Arb& tail_target,
                               ulong max_cutoff,
                               ulong prime_sum_limit,
                               slong precision,
                               const DiagnosticsContext* diagnostics,
                               const FactorBase* residue_degree_base,
                               detail::ZetaBfResidueDegreeCache*
                                       residue_degree_cache,
                               flint::Arb* prime_sum_out = nullptr,
                               bool screen_steps = true,
                               ulong* screened_steps = nullptr) noexcept {
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.zeta_bf.index_one.select_cutoff");
    ulong cutoff = bf_adjust_cutoff(kBfMinCutoff);
    max_cutoff = bf_adjust_cutoff(max_cutoff);
    if (prime_sum_limit != 0) {
        if (prime_sum_limit % 9 != 0 || prime_sum_limit / 9 < 2) {
            return false;
        }
        cutoff = prime_sum_limit;
        max_cutoff = prime_sum_limit;
    }
    if (max_cutoff < cutoff) {
        return false;
    }

    BfTheorem7Context context;
    if (!bf_theorem7_init(context, order, precision)) {
        return false;
    }
    BfTheorem7Screen screen;
    if (screen_steps && prime_sum_limit == 0) {
        bf_theorem7_screen_init(screen, context, tail_target, precision);
    }
    if (screened_steps != nullptr) {
        *screened_steps = 0;
    }
    BfResidueDegreeContext residue_context;
    bf_init_residue_degree_context(residue_context, order,
                                   residue_degree_base);
    std::vector<slong> residue_degrees;
    residue_degrees.reserve(static_cast<std::size_t>(order.degree()));
    std::vector<slong> degree_scratch(static_cast<std::size_t>(
            FLINT_MAX(order.degree(), WORD(1))));
    std::vector<std::pair<ulong, ulong>> pending;
    if (residue_degree_cache != nullptr) {
        residue_degree_cache->lookup_hint = 0;
        residue_degree_cache->linear_factor_count_hint = 0;
    }

    flint::Arb prime_sum;
    flint::Arb bound;
    flint::arb_zero(prime_sum);
    ulong p = 2;
    for (;;) {
        for (; p < cutoff; p = n_nextprime(p, 1)) {
            if (!bf_theorem7_add_prime(prime_sum, pending, context, order,
                                       residue_context, residue_degrees,
                                       degree_scratch, p, max_cutoff,
                                       precision, diagnostics,
                                       residue_degree_cache)) {
                return false;
            }
        }
        for (std::size_t i = 0; i < pending.size();) {
            if (pending[i].first < cutoff) {
                bf_theorem7_add_prime_ideals(prime_sum, context,
                                             pending[i].first,
                                             pending[i].second, precision);
                pending[i] = pending.back();
                pending.pop_back();
            } else {
                ++i;
            }
        }

        const BfTheorem7ScreenResult screened = bf_theorem7_screen(
                screen, context, cutoff, prime_sum, precision);
        if (screened == BfTheorem7ScreenResult::fail) {
            return false;
        }
        if (screened == BfTheorem7ScreenResult::skip) {
            if (screened_steps != nullptr) {
                ++*screened_steps;
            }
            if (cutoff >= max_cutoff) {
                return false;
            }
            cutoff += 9;
            continue;
        }
        if (!bf_theorem7_error_bound(bound, context, cutoff, prime_sum,
                                     precision)) {
            return false;
        }
        if (prime_sum_limit != 0 || flint::arb_lt(bound, tail_target)) {
            cutoff_out = cutoff;
            flint::arb_set(bound_out, bound);
            if (prime_sum_out != nullptr) {
                flint::arb_set(*prime_sum_out, prime_sum);
            }
            return true;
        }
        if (cutoff >= max_cutoff) {
            return false;
        }
        cutoff += 9;
    }
}

// The grh index-one log residue: f_K(X) at the Theorem 7 cutoff plus that
// bound, with a total radius below 1/`log_radius_denominator` (1/4 for the
// coarse index-one test; a larger denominator gives a narrower value at a
// larger cutoff).  Fails, without writing `audit`, when the denominator is
// below 4 or no cutoff up to the default maximum reaches the target.
bool bf_log_residue_index_one(flint::ArbRef out,
                              detail::ZetaBfRouteAudit& audit,
                              const Order& order,
                              slong precision,
                              const DiagnosticsContext* diagnostics,
                              const FactorBase* residue_degree_base,
                              detail::ZetaBfResidueDegreeCache*
                                      residue_degree_cache,
                              ulong log_radius_denominator) noexcept {
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.zeta_bf.index_one.log_residue");
    if (!supported_order(order, precision) || order.degree() <= 1 ||
        log_radius_denominator < kBfIndexOneTargetDenominator) {
        return false;
    }

    flint::Arb target;
    flint::Arb numerical_radius_target;
    flint::Arb tail_target;
    bf_index_one_targets(target, numerical_radius_target, tail_target,
                         log_radius_denominator);

    ulong cutoff = 0;
    flint::Arb error_bound;
    flint::Arb prime_sum;
    if (!bf_select_theorem7_cutoff(cutoff, error_bound, order, tail_target,
                                   kBfDefaultMaxCutoff, 0,
                                   kBfIndexOneBoundPrecision, diagnostics,
                                   residue_degree_base,
                                   residue_degree_cache, &prime_sum)) {
        return false;
    }

    flint::Arb value;
    slong work_precision = kValidationInitialWorkPrecision;
    for (;;) {
        if (!bf_term(value, order, cutoff, work_precision, diagnostics,
                     residue_degree_base, residue_degree_cache)) {
            return false;
        }
        if (bf_radius_lt(value, numerical_radius_target)) {
            break;
        }
        if (work_precision >= kBfMaxWorkPrecision) {
            return false;
        }
        work_precision = FLINT_MIN(2 * work_precision, kBfMaxWorkPrecision);
    }

    flint::arb_add_error(value, error_bound);
    if (!flint::arb_is_finite(value) || !bf_radius_lt(value, target)) {
        return false;
    }

    flint::arb_set(out, flint::ArbConstRef(value));
    flint::arb_set(audit.error_bound, error_bound);
    audit.cutoff = cutoff;
    audit.max_cutoff = kBfDefaultMaxCutoff;
    audit.requested_precision = precision;
    audit.work_precision = work_precision;
    flint::arb_set(audit.theorem7_prime_sum, prime_sum);
    audit.theorem7_log_radius_denominator = log_radius_denominator;
    return true;
}

// Adds to `sum` an upper bound for the sum of log N / (N^sigma - 1) over
// the prime ideals of norm N in [lower, upper), lower >= 3.  Above a prime
// p there are at most n prime ideals of norm p and at most floor(n/f) of
// norm p^f, as their degrees e f sum to n; prime powers p^f with f >= 2
// are added one by one with that count.  The primes themselves are counted
// in blocks [a, b) with b about a (1 + 1/64), each prime bounded by the
// value at a: g(m) = log m / (m^sigma - 1) decreases for m >= 3 and
// sigma > 1, since m g'(m) (m^sigma - 1)^2 = m^sigma (1 - sigma log m) - 1
// is negative there.  Stops, returning false, once `sum` certainly exceeds
// `limit`.
bool bf_theorem7_add_prime_ideal_tail_bound(flint::Arb& sum,
                                            const BfTheorem7Context& context,
                                            ulong lower,
                                            ulong upper,
                                            const flint::Arb& limit,
                                            slong precision) noexcept {
    if (lower < 3 || upper <= lower) {
        return lower >= 3;
    }
    const ulong degree = static_cast<ulong>(context.degree);
    // Prime powers p^f, f >= 2: only p below sqrt(upper).
    for (ulong p = 2; p <= (upper - 1) / p; p = n_nextprime(p, 1)) {
        ulong norm = p;
        for (ulong f = 2; f <= degree && norm <= (upper - 1) / p; ++f) {
            norm *= p;
            if (norm >= lower) {
                bf_theorem7_add_prime_ideals(sum, context, norm, degree / f,
                                             precision);
            }
        }
    }
    // Primes, by blocks.
    ulong p = n_nextprime(lower - 1, 1);
    for (ulong block = lower; block < upper && p < upper;) {
        const ulong block_end =
                block + FLINT_MIN(block / 64 + 1, upper - block);
        ulong count = 0;
        for (; p < block_end; p = n_nextprime(p, 1)) {
            ++count;
        }
        if (count > 0) {
            bf_theorem7_add_prime_ideals(sum, context, block, count * degree,
                                         precision);
            if (flint::arb_gt(sum, limit)) {
                return false;
            }
        }
        block = block_end;
    }
    return true;
}

// See detail::zeta_bf_index_one_target_unreachable.  The Theorem 7 bound
// B(X) is the product of 2.324 (2 sigma - 1) / (sqrt(X) log(3X)) and
// delta(X) (1 + 3.88 / log(X/9)) + 4.26 (n - 1) beta(log(X/9)) /
// ((2 sigma - 1) sqrt(X)) (Belabas-Friedman 2015, Theorem 7, p. 12; see
// the comment above kBfIndexOneTargetDenominator).  For X <= X_m the first
// factor and 1 + 3.88 / log(X/9) are at least their values at X_m, the beta
// term is positive, and delta(X) = delta_0 - 2 S(X) is at least
// delta_0 - 2 S(X_m) >= delta_0 - 2 (S(X_c) + T) because S does not
// decrease.  So when that lower bound is positive, B(X) is at least the
// bound below on [X_c, X_m].  Below X_c the scan of a call with this
// denominator computes the same balls as the call that selected X_c, none
// of which was below that call's target; that target's ball lies above
// this one's (checked), so none is below this one either.  (Balls here are
// those of the scan evaluating every step; its step screen only skips
// steps whose exact bound is above the target, which selects the same
// cutoff.)
bool bf_index_one_target_unreachable(
        const Order& order,
        const detail::ZetaBfRouteAudit& index_one_audit,
        ulong log_radius_denominator,
        const DiagnosticsContext* diagnostics) noexcept {
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.zeta_bf.index_one.target_unreachable");
    const ulong max_cutoff = bf_adjust_cutoff(kBfDefaultMaxCutoff);
    const ulong coarse_denominator =
            index_one_audit.theorem7_log_radius_denominator;
    const ulong coarse_cutoff = index_one_audit.cutoff;
    if (order.degree() <= 1 ||
        coarse_denominator < kBfIndexOneTargetDenominator ||
        log_radius_denominator <= coarse_denominator ||
        log_radius_denominator >=
                detail::kZetaBfIndexOneLogRadiusDenominatorLimit ||
        index_one_audit.max_cutoff != kBfDefaultMaxCutoff ||
        coarse_cutoff < bf_adjust_cutoff(kBfMinCutoff) ||
        coarse_cutoff % 9 != 0 || coarse_cutoff > max_cutoff ||
        !flint::arb_is_finite(index_one_audit.theorem7_prime_sum) ||
        !flint::arb_is_nonnegative(index_one_audit.theorem7_prime_sum.raw())) {
        return false;
    }

    const slong precision = kBfIndexOneBoundPrecision;
    flint::Arb target;
    flint::Arb numerical_radius_target;
    flint::Arb coarse_tail_target;
    flint::Arb tail_target;
    bf_index_one_targets(target, numerical_radius_target, coarse_tail_target,
                         coarse_denominator);
    bf_index_one_targets(target, numerical_radius_target, tail_target,
                         log_radius_denominator);
    if (!flint::arb_is_positive(tail_target) ||
        !flint::arb_lt(tail_target, coarse_tail_target)) {
        return false;
    }

    BfTheorem7Context context;
    if (!bf_theorem7_init(context, order, precision)) {
        return false;
    }

    // factor = 2.324 (2 sigma - 1) (1 + 3.88 / log(X_m/9))
    //          / (sqrt(X_m) log(3 X_m))
    flint::Arb factor;
    flint::Arb temp;
    flint::Arb constant;
    flint::arb_log_ui(temp, max_cutoff / 9, precision);
    bf_const_decimal(constant, 388, 100, precision);
    flint::arb_div(factor, constant, temp, precision);
    flint::arb_add_ui(factor, factor, 1, precision);
    bf_const_decimal(constant, 2324, 1000, precision);
    flint::arb_mul(factor, factor, constant, precision);
    flint::arb_mul(factor, factor, context.sigma_scale, precision);
    bf_log_3cutoff(temp, max_cutoff, precision);
    flint::arb_sqrt_ui(constant, max_cutoff, precision);
    flint::arb_mul(temp, temp, constant, precision);
    flint::arb_div(factor, factor, temp, precision);
    if (!flint::arb_is_finite(factor) || !flint::arb_is_positive(factor)) {
        return false;
    }

    // The bound reaches the target only if T is at most
    // (delta_0 - 2 S(X_c) - target / factor) / 2; past that, stop.
    flint::Arb limit;
    flint::arb_div(limit, tail_target, factor, precision);
    flint::arb_mul_2exp_si(temp, index_one_audit.theorem7_prime_sum, 1);
    flint::arb_add(limit, limit, temp, precision);
    flint::arb_sub(limit, context.delta_constant, limit, precision);
    flint::arb_mul_2exp_si(limit, limit, -1);
    if (!flint::arb_is_finite(limit) || !flint::arb_is_positive(limit)) {
        return false;
    }

    flint::Arb tail_sum;
    flint::arb_zero(tail_sum);
    if (!bf_theorem7_add_prime_ideal_tail_bound(tail_sum, context,
                                                coarse_cutoff, max_cutoff,
                                                limit, precision)) {
        return false;
    }

    // factor (delta_0 - 2 (S(X_c) + T)) >= target, on the whole balls.
    flint::Arb delta;
    flint::arb_add(delta, index_one_audit.theorem7_prime_sum, tail_sum,
                   precision);
    flint::arb_mul_2exp_si(delta, delta, 1);
    flint::arb_sub(delta, context.delta_constant, delta, precision);
    if (!flint::arb_is_finite(delta) || !flint::arb_is_positive(delta)) {
        return false;
    }
    flint::arb_mul(delta, delta, factor, precision);
    if (!flint::arb_is_finite(delta) ||
        ::arb_ge(delta.raw(), tail_target.raw()) == 0) {
        return false;
    }
    SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.zeta_bf.index_one.target_unreachable."
                        "proven");
    return true;
}

}  // namespace

// `unconditional`, when given, reports the route that produced the residue:
// true for degree one and for the quadratic L(1, chi) route, both of which
// are unconditional, and false for the Belabas-Friedman fallback, whose
// error bound assumes GRH (Belabas-Friedman 2015, Theorem 1).  `bf_audit`,
// when given, receives the audit data of that fallback; it is written only
// when the call succeeds on the fallback route.
//
// `accept_grh_residue` is set by callers serving a `grh` request, which
// accepts a GRH-conditional hR.  It skips the quadratic L(1, chi) route and
// takes the Belabas-Friedman residue in every degree above one, as the
// reference `Clgp.jl:_class_unit_group` does through `zeta_log_residue`
// (Zeta.jl) for every degree including two.  The L(1, chi) sum costs about sqrt(|D|)
// terms, the Belabas-Friedman residue a cutoff set by the precision; and the
// unconditionality it buys is not used by a `grh` result.  `unconditional`
// is then false, as on the fallback route.
bool zeta_residue_impl(flint::ArbRef out,
                       const Order& order,
                       slong precision,
                       const DiagnosticsContext* diagnostics,
                       const FactorBase* residue_degree_base = nullptr,
                       detail::ZetaBfResidueDegreeCache*
                               residue_degree_cache = nullptr,
                       bool* unconditional = nullptr,
                       detail::ZetaBfRouteAudit* bf_audit = nullptr,
                       bool accept_grh_residue = false,
                       slong quadratic_afe_precision = 0)
        noexcept {
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.zeta_bf.residue");
    if (unconditional != nullptr) {
        *unconditional = false;
    }
    if (!supported_order(order, precision)) {
        return false;
    }

    flint::Arb result;
    bool route_unconditional = true;
    detail::ZetaBfRouteAudit local_audit;
    if (order.degree() == 1) {
        flint::arb_one(result);
    } else if (accept_grh_residue ||
               !quadratic_residue(result, order, precision,
                                  quadratic_afe_precision)) {
        // An explicit L(1, chi) precision asks for the quadratic route
        // alone (detail::real_quadratic_class_regulator_product_for_index_test
        // in src/class_group/class_group.cpp), so there is no fallback.
        if (quadratic_afe_precision != 0) {
            return false;
        }
        route_unconditional = false;
        // A degree-two grh request takes the cutoff of the validation
        // target (an error below 0.6931/2 - 2^-20, reference Clgp.jl),
        // enough for the analytic index-one test, instead of the precision
        // target (bf_target, 2^-4 at precision 128), which on large real
        // quadratic discriminants is not reached below the default maximum
        // cutoff, so that route ran to it (bf_log_residue_validation_target;
        // a user decision, 2026-10-31).  The value is wider; of its audit
        // only the cutoff and the error bound change.  Degree two was
        // outside the validation enclosure
        // (validation_bf_max_cutoff_for_options, ensure_validation) because that enclosure serves `proven`
        // requests in degree >= 3, where no unconditional hR exists; a
        // `proven` quadratic request keeps the unconditional L(1, chi)
        // route, and degree one is exact.  A grh request already takes the
        // Belabas-Friedman residue here in degree two; the enclosure itself
        // stays off for grh, as it would also turn off the coarse and
        // refined index-one values (ensure_index_one).
        const bool validation_target =
                accept_grh_residue && order.degree() == 2;
        flint::Arb log_residue;
        if (!bf_log_residue_default(flint::ArbRef(log_residue),
                                    order, precision, diagnostics,
                                    residue_degree_base,
                                    residue_degree_cache,
                                    bf_audit != nullptr ? &local_audit
                                                        : nullptr,
                                    validation_target)) {
            return false;
        }
        flint::arb_exp(result, log_residue, precision);
        if (!flint::arb_is_finite(result) ||
            !flint::arb_is_positive(result)) {
            return false;
        }
    }

    flint::arb_set(out, flint::ArbConstRef(result));
    if (unconditional != nullptr) {
        *unconditional = route_unconditional;
    }
    if (bf_audit != nullptr && !route_unconditional) {
        *bf_audit = std::move(local_audit);
    }
    return true;
}

bool zeta_residue(flint::ArbRef out,
                  const Order& order,
                  slong precision) noexcept {
    return zeta_residue_impl(out, order, precision, nullptr);
}

bool zeta_log_residue(flint::ArbRef out,
                      const Order& order,
                      slong precision) noexcept {
    if (!supported_order(order, precision)) {
        return false;
    }

    flint::Arb result;
    if (order.degree() == 1) {
        flint::arb_zero(result);
    } else {
        flint::Arb residue;
        if (quadratic_residue(residue, order, precision)) {
            if (!flint::arb_is_finite(residue) ||
                !flint::arb_is_positive(residue)) {
                return false;
            }
            flint::arb_log(result, residue, precision);
            if (!flint::arb_is_finite(result)) {
                return false;
            }
        } else if (!bf_log_residue_default(flint::ArbRef(result),
                                           order, precision, nullptr)) {
            return false;
        }
    }

    flint::arb_set(out, flint::ArbConstRef(result));
    return true;
}

bool zeta_log_residue_bf(flint::ArbRef out,
                         const Order& order,
                         ulong max_cutoff,
                         slong precision) noexcept {
    return bf_log_residue_cutoff(out, order, max_cutoff, true, nullptr,
                                 nullptr, nullptr, precision, nullptr);
}

bool zeta_log_residue_bf_audit(flint::ArbRef out,
                               flint::ArbRef error_bound,
                               ulong& cutoff,
                               slong& work_precision,
                               const Order& order,
                               ulong max_cutoff,
                               slong precision) noexcept {
    flint::ArbRef audit_error_bound(error_bound);
    return bf_log_residue_cutoff(out, order, max_cutoff, true,
                                 &audit_error_bound, &cutoff,
                                 &work_precision, precision, nullptr);
}

std::optional<ZetaBfAuditResult> zeta_log_residue_bf_audit(
        const Order& order,
        ulong max_cutoff,
        slong precision) noexcept {
    ZetaBfAuditResult result;
    if (!zeta_log_residue_bf_audit(flint::ArbRef(result.value),
                                   flint::ArbRef(result.error_bound),
                                   result.cutoff, result.work_precision,
                                   order, max_cutoff, precision)) {
        return std::nullopt;
    }
    return result;
}

bool zeta_residue_bf(flint::ArbRef out,
                     const Order& order,
                     ulong max_cutoff,
                     slong precision) noexcept {
    if (precision <= 0) {
        return false;
    }

    flint::Arb log_residue;
    if (!zeta_log_residue_bf(flint::ArbRef(log_residue),
                             order, max_cutoff, precision)) {
        return false;
    }

    flint::arb_exp(log_residue, log_residue, precision);
    if (!flint::arb_is_finite(log_residue) ||
        !flint::arb_is_positive(log_residue)) {
        return false;
    }

    flint::arb_set(out, flint::ArbConstRef(log_residue));
    return true;
}

bool zeta_residue_bf_audit(flint::ArbRef out,
                           flint::ArbRef error_bound,
                           ulong& cutoff,
                           slong& work_precision,
                           const Order& order,
                           ulong max_cutoff,
                           slong precision) noexcept {
    if (precision <= 0) {
        return false;
    }

    // Audit metadata goes to locals and is published with the value only
    // after every step succeeds, so a failure leaves all outputs unchanged.
    flint::Arb log_residue;
    flint::Arb local_error_bound;
    ulong local_cutoff = 0;
    slong local_work_precision = 0;
    flint::ArbRef audit_error_bound(local_error_bound);
    if (!bf_log_residue_cutoff(flint::ArbRef(log_residue), order,
                               max_cutoff, true, &audit_error_bound,
                               &local_cutoff, &local_work_precision,
                               precision, nullptr)) {
        return false;
    }

    flint::arb_exp(log_residue, log_residue, precision);
    if (!flint::arb_is_finite(log_residue) ||
        !flint::arb_is_positive(log_residue)) {
        return false;
    }

    // Publish `out` last so that an aliased call (`out == error_bound`)
    // ends up holding the value, matching every other audit path.
    flint::arb_set(error_bound, flint::ArbConstRef(local_error_bound));
    cutoff = local_cutoff;
    work_precision = local_work_precision;
    flint::arb_set(out, flint::ArbConstRef(log_residue));
    return true;
}

std::optional<ZetaBfAuditResult> zeta_residue_bf_audit(
        const Order& order,
        ulong max_cutoff,
        slong precision) noexcept {
    ZetaBfAuditResult result;
    if (!zeta_residue_bf_audit(flint::ArbRef(result.value),
                               flint::ArbRef(result.error_bound),
                               result.cutoff, result.work_precision,
                               order, max_cutoff, precision)) {
        return std::nullopt;
    }
    return result;
}

bool zeta_class_regulator_product_impl(
        flint::ArbRef out,
        const Order& order,
        slong precision,
        const DiagnosticsContext* diagnostics,
        const FactorBase* residue_degree_base = nullptr,
        detail::ZetaBfResidueDegreeCache* residue_degree_cache = nullptr,
        bool* unconditional = nullptr,
        detail::ZetaBfRouteAudit* bf_audit = nullptr,
        bool accept_grh_residue = false,
        slong quadratic_afe_precision = 0)
        noexcept {
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.zeta_bf.class_regulator_product");
    if (unconditional != nullptr) {
        *unconditional = false;
    }
    if (!supported_order(order, precision)) {
        return false;
    }

    flint::Arb result;
    bool route_unconditional = true;
    detail::ZetaBfRouteAudit local_audit;
    if (order.degree() == 1) {
        flint::arb_one(result);
    } else {
        flint::Arb residue;
        if (!zeta_residue_impl(flint::ArbRef(residue), order, precision,
                               diagnostics, residue_degree_base,
                               residue_degree_cache, &route_unconditional,
                               bf_audit != nullptr ? &local_audit
                                                   : nullptr,
                               accept_grh_residue,
                               quadratic_afe_precision) ||
            !class_regulator_product_from_residue(
                    flint::ArbRef(result), order, flint::ArbConstRef(residue),
                    precision, diagnostics)) {
            return false;
        }
    }

    flint::arb_set(out, flint::ArbConstRef(result));
    if (unconditional != nullptr) {
        *unconditional = route_unconditional;
    }
    if (bf_audit != nullptr && !route_unconditional) {
        *bf_audit = std::move(local_audit);
    }
    return true;
}

bool zeta_class_regulator_product(flint::ArbRef out,
                                  const Order& order,
                                  slong precision) noexcept {
    return zeta_class_regulator_product_impl(out, order, precision, nullptr);
}

bool zeta_class_regulator_product_bf(flint::ArbRef out,
                                     const Order& order,
                                     ulong max_cutoff,
                                     slong precision) noexcept {
    if (!supported_order(order, precision)) {
        return false;
    }

    if (order.degree() == 1) {
        flint::arb_set_si(out, 1);
        return true;
    }

    flint::Arb residue;
    return zeta_residue_bf(flint::ArbRef(residue), order, max_cutoff,
                           precision) &&
           class_regulator_product_from_residue(
                   out, order, flint::ArbConstRef(residue), precision,
                   nullptr);
}

bool zeta_class_regulator_product_bf_audit_impl(
        flint::ArbRef out,
        flint::ArbRef error_bound,
        ulong& cutoff,
        slong& work_precision,
        const Order& order,
        ulong max_cutoff,
        slong precision,
        const DiagnosticsContext* diagnostics,
        const FactorBase* residue_degree_base = nullptr,
        detail::ZetaBfResidueDegreeCache* residue_degree_cache = nullptr)
        noexcept {
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.zeta_bf.class_regulator_product_audit");
    if (!supported_order(order, precision)) {
        return false;
    }

    if (order.degree() == 1) {
        flint::arb_zero(error_bound);
        cutoff = 0;
        work_precision = precision;
        flint::arb_set_si(out, 1);
        return true;
    }

    // Audit metadata and the product go to locals and are published only
    // after every step succeeds, so a failure leaves all outputs unchanged.
    flint::Arb log_residue;
    flint::Arb product;
    flint::Arb local_error_bound;
    ulong local_cutoff = 0;
    slong local_work_precision = 0;
    flint::ArbRef audit_error_bound(local_error_bound);
    {
        SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::unit_group,
                            "unit_group.zeta_bf.audit_log_residue");
        if (!bf_log_residue_cutoff(flint::ArbRef(log_residue), order,
                                   max_cutoff, true, &audit_error_bound,
                                   &local_cutoff, &local_work_precision,
                                   precision, diagnostics,
                                   residue_degree_base,
                                   residue_degree_cache)) {
            return false;
        }
    }

    {
        SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::unit_group,
                            "unit_group.zeta_bf.exp_residue");
        flint::arb_exp(log_residue, log_residue, precision);
    }
    if (!flint::arb_is_finite(log_residue) ||
        !flint::arb_is_positive(log_residue)) {
        return false;
    }

    if (!class_regulator_product_from_residue(
                flint::ArbRef(product), order,
                flint::ArbConstRef(log_residue), precision, diagnostics)) {
        return false;
    }

    // Publish `out` last so that an aliased call (`out == error_bound`)
    // ends up holding the value, matching every other audit path.
    flint::arb_set(error_bound, flint::ArbConstRef(local_error_bound));
    cutoff = local_cutoff;
    work_precision = local_work_precision;
    flint::arb_set(out, flint::ArbConstRef(product));
    return true;
}

bool zeta_class_regulator_product_bf_audit(flint::ArbRef out,
                                           flint::ArbRef error_bound,
                                           ulong& cutoff,
                                           slong& work_precision,
                                           const Order& order,
                                           ulong max_cutoff,
                                           slong precision) noexcept {
    return zeta_class_regulator_product_bf_audit_impl(
            out, error_bound, cutoff, work_precision, order, max_cutoff,
            precision, nullptr);
}

std::optional<ZetaBfAuditResult> zeta_class_regulator_product_bf_audit(
        const Order& order,
        ulong max_cutoff,
        slong precision) noexcept {
    ZetaBfAuditResult result;
    if (!zeta_class_regulator_product_bf_audit(
                flint::ArbRef(result.value),
                flint::ArbRef(result.error_bound),
                result.cutoff, result.work_precision,
                order, max_cutoff, precision)) {
        return std::nullopt;
    }
    return result;
}

}  // namespace silex

namespace silex::detail {

namespace {

// The three digamma evaluations of bf_theorem7_init, with the argument
// balls and operations it used inline: Psi(sigma), Psi(sigma/2) and
// Psi(1/2 + sigma/2), the last argument rounded to `precision`.
void zeta_bf_theorem7_digammas_uncached(ZetaBfTheorem7Digammas& out,
                                        const flint::Arb& sigma,
                                        slong precision) noexcept {
    ::arb_digamma(out.digamma_sigma.raw(), sigma.raw(), precision);
    flint::Arb half_sigma;
    flint::arb_mul_2exp_si(half_sigma, sigma, -1);
    ::arb_digamma(out.digamma_half_sigma.raw(), half_sigma.raw(), precision);
    flint::Arb x;
    ::arb_set_d(x.raw(), 0.5);
    flint::arb_add(x, x, half_sigma, precision);
    ::arb_digamma(out.digamma_half_sigma_plus_half.raw(), x.raw(), precision);
}

// Memo of the Theorem 7 digamma values.  bf_theorem7_init evaluates them
// once per index-one or validation bound, at sigma = 1 + 1/sqrt(log D)
// rounded to an exact value, so a repeated class-group computation for the
// same field asks for the same three values again.
//
// Exactness: an entry is keyed by the sigma ball (midpoint and radius,
// compared with arb_equal) and the precision.  They determine the three
// argument balls, and Arb is deterministic, so a hit gives bit for bit the
// balls that recomputation would give.
//
// Lifetime and thread safety: as for the Zimmert Satz 2 and Satz 3 memos
// (factor_base/factor_base.cpp, unit/unit.cpp) and the Hensel data memos
// (element/hensel.cpp), the memo is thread_local, so a thread only sees
// entries it computed itself, no locking is needed, and entries are
// released when the thread exits.  It holds
// kZetaBfTheorem7DigammaCacheCapacity entries, replaced round-robin once
// full.  The reference zeta_bf_theorem7_digammas returns is read only by
// bf_theorem7_init, which makes FLINT calls only and does not reach the
// memo again before it is done with it.
struct ZetaBfTheorem7DigammaCacheEntry {
    flint::Arb sigma;
    slong precision = 0;
    ZetaBfTheorem7Digammas values;
};

constexpr std::size_t kZetaBfTheorem7DigammaCacheCapacity = 8;

struct ZetaBfTheorem7DigammaCache {
    std::array<ZetaBfTheorem7DigammaCacheEntry,
               kZetaBfTheorem7DigammaCacheCapacity>
            entries;
    std::size_t size = 0;
    std::size_t next_replacement = 0;
};

}  // namespace

const ZetaBfTheorem7Digammas& zeta_bf_theorem7_digammas(
        const flint::Arb& sigma,
        slong precision) noexcept {
    thread_local ZetaBfTheorem7DigammaCache cache;
    for (std::size_t i = 0; i < cache.size; ++i) {
        const ZetaBfTheorem7DigammaCacheEntry& entry = cache.entries[i];
        if (entry.precision == precision &&
            ::arb_equal(entry.sigma.raw(), sigma.raw()) != 0) {
            return entry.values;
        }
    }
    ZetaBfTheorem7Digammas values;
    zeta_bf_theorem7_digammas_uncached(values, sigma, precision);
    std::size_t slot = cache.size;
    if (cache.size < kZetaBfTheorem7DigammaCacheCapacity) {
        ++cache.size;
    } else {
        slot = cache.next_replacement;
        cache.next_replacement = (cache.next_replacement + 1) %
                                 kZetaBfTheorem7DigammaCacheCapacity;
    }
    ZetaBfTheorem7DigammaCacheEntry& entry = cache.entries[slot];
    flint::arb_set(entry.sigma, sigma);
    entry.precision = precision;
    entry.values = std::move(values);
    return entry.values;
}

bool DefiningPolynomialResidueDegrees::init(const Order& order) noexcept {
    ready_ = false;
    BfResidueDegreeContext context;
    if (!bf_init_residue_degree_context(context, order)) {
        return false;
    }
    std::vector<slong> scratch(
            static_cast<std::size_t>(context.defining_degree));
    context_ = std::move(context);
    degree_scratch_.swap(scratch);
    ready_ = true;
    return true;
}

bool DefiningPolynomialResidueDegrees::residue_degrees(
        std::vector<slong>& out,
        const Order& order,
        ulong p) noexcept {
    return ready_ && p >= 2 &&
           bf_residue_degrees_from_defining_polynomial_ui(
                   out, context_, order, degree_scratch_, p, nullptr);
}

bool grh_factor_base_bound_with_diagnostics(
        flint::FmpzRef out,
        const Order& order,
        const DiagnosticsContext* diagnostics,
        bool* bach_selected) noexcept {
    return grh_factor_base_bound_impl(out, order, diagnostics,
                                      bach_selected);
}

BdfSearchOutcome grh_bdf_factor_base_bound_search(
        flint::FmpzRef out,
        const Order& order,
        const flint::Fmpz* stop_bound,
        const DiagnosticsContext* diagnostics,
        slong* evaluations) noexcept {
    return factor_base_bound_bdf_search(out, order, stop_bound, diagnostics,
                                        evaluations);
}

bool zeta_class_regulator_product_with_diagnostics(
        flint::ArbRef out,
        const Order& order,
        slong precision,
        const DiagnosticsContext* diagnostics,
        const FactorBase* residue_degree_base,
        ZetaBfResidueDegreeCache* residue_degree_cache,
        bool* unconditional,
        ZetaBfRouteAudit* bf_audit,
        bool accept_grh_residue,
        slong quadratic_afe_precision) noexcept {
    return zeta_class_regulator_product_impl(out, order, precision,
                                            diagnostics,
                                            residue_degree_base,
                                            residue_degree_cache,
                                            unconditional, bf_audit,
                                            accept_grh_residue,
                                            quadratic_afe_precision);
}

slong quadratic_residue_afe_precision(slong precision) noexcept {
    return FLINT_MAX(precision + 64, 128);
}

bool zeta_unconditional_route_available(const Order& order) noexcept {
    if (!order.has_basis() || !order.is_maximal()) {
        return false;
    }
    if (order.degree() == 1) {
        return true;
    }
    ulong modulus = 0;
    flint::Fmpz discriminant;
    return quadratic_residue_modulus(modulus, discriminant, order);
}

bool zeta_class_regulator_product_bf_audit_with_diagnostics(
        flint::ArbRef out,
        flint::ArbRef error_bound,
        ulong& cutoff,
        slong& work_precision,
        const Order& order,
        ulong max_cutoff,
        slong precision,
        const DiagnosticsContext* diagnostics,
        const FactorBase* residue_degree_base,
        ZetaBfResidueDegreeCache* residue_degree_cache) noexcept {
    return zeta_class_regulator_product_bf_audit_impl(
            out, error_bound, cutoff, work_precision, order, max_cutoff,
            precision, diagnostics, residue_degree_base,
            residue_degree_cache);
}

bool zeta_class_regulator_product_validation_with_diagnostics(
        flint::ArbRef out,
        flint::ArbRef error_bound,
        ulong& cutoff,
        slong& work_precision,
        const Order& order,
        ulong max_cutoff,
        slong precision,
        const DiagnosticsContext* diagnostics,
        const FactorBase* residue_degree_base,
        ZetaBfResidueDegreeCache* residue_degree_cache) noexcept {
    return zeta_class_regulator_product_validation_impl(
            out, error_bound, cutoff, work_precision, order, max_cutoff,
            precision, diagnostics, residue_degree_base,
            residue_degree_cache);
}

bool zeta_class_regulator_product_index_one_with_diagnostics(
        flint::ArbRef out,
        ZetaBfRouteAudit& audit,
        const Order& order,
        slong precision,
        const DiagnosticsContext* diagnostics,
        const FactorBase* residue_degree_base,
        ZetaBfResidueDegreeCache* residue_degree_cache,
        ulong log_radius_denominator) noexcept {
    SILEX_PROFILE_SCOPE(
            diagnostics, DiagnosticsModule::unit_group,
            "unit_group.zeta_bf.index_one.class_regulator_product");
    if (!supported_order(order, precision) || order.degree() <= 1) {
        return false;
    }

    flint::Arb log_residue;
    ZetaBfRouteAudit local_audit;
    if (!bf_log_residue_index_one(flint::ArbRef(log_residue), local_audit,
                                  order, precision, diagnostics,
                                  residue_degree_base, residue_degree_cache,
                                  log_radius_denominator)) {
        return false;
    }

    flint::Arb residue;
    flint::Arb product;
    flint::arb_exp(residue, log_residue, precision);
    if (!flint::arb_is_finite(residue) ||
        !flint::arb_is_positive(residue) ||
        !class_regulator_product_from_residue(
                flint::ArbRef(product), order,
                flint::ArbConstRef(residue), precision, diagnostics)) {
        return false;
    }

    flint::arb_set(out, flint::ArbConstRef(product));
    audit = std::move(local_audit);
    return true;
}

bool ZetaTestEntry::bf_theorem7_error_bound(flint::ArbRef out,
                                  const Order& order,
                                  ulong cutoff,
                                  slong precision) noexcept {
    if (!supported_order(order, precision) || order.degree() <= 1) {
        return false;
    }
    ulong selected = 0;
    flint::Arb bound;
    flint::Arb unused_target;
    if (!bf_select_theorem7_cutoff(selected, bound, order, unused_target,
                                   cutoff, cutoff, precision, nullptr,
                                   nullptr, nullptr)) {
        return false;
    }
    flint::arb_set(out, flint::ArbConstRef(bound));
    return true;
}

bool ZetaTestEntry::bf_theorem7_cutoff_scan(ulong& cutoff,
                                            flint::ArbRef bound,
                                            flint::ArbRef prime_sum,
                                            ulong& screened_steps,
                                            const Order& order,
                                            const flint::Arb& tail_target,
                                            ulong max_cutoff,
                                            bool screen) noexcept {
    if (!supported_order(order, kBfIndexOneBoundPrecision) ||
        order.degree() <= 1) {
        return false;
    }
    ulong selected = 0;
    flint::Arb selected_bound;
    flint::Arb selected_sum;
    if (!bf_select_theorem7_cutoff(
                selected, selected_bound, order, tail_target, max_cutoff, 0,
                kBfIndexOneBoundPrecision, nullptr, nullptr, nullptr,
                &selected_sum, screen, &screened_steps)) {
        return false;
    }
    cutoff = selected;
    flint::arb_set(bound, flint::ArbConstRef(selected_bound));
    flint::arb_set(prime_sum, flint::ArbConstRef(selected_sum));
    return true;
}

bool zeta_bf_index_one_target_unreachable(
        const Order& order,
        const ZetaBfRouteAudit& index_one_audit,
        ulong log_radius_denominator,
        const DiagnosticsContext* diagnostics) noexcept {
    return supported_order(order, kBfIndexOneBoundPrecision) &&
           bf_index_one_target_unreachable(order, index_one_audit,
                                           log_radius_denominator,
                                           diagnostics);
}

bool zeta_bf_audit_cutoff_available(const Order& order,
                                    ulong max_cutoff,
                                    slong precision) noexcept {
    if (!supported_order(order, precision) || max_cutoff == 0) {
        return false;
    }
    if (order.degree() == 1) {
        return true;
    }

    flint::Arb target;
    bf_target(target, precision);
    ulong cutoff = 0;
    const slong work_precision = FLINT_MAX(precision + 64, WORD(192));
    return bf_select_cutoff(cutoff, order, target, max_cutoff, true,
                            work_precision, nullptr);
}

bool ZetaBfTestEntry::word_square(std::vector<ulong>& symmetric,
                                  std::vector<ulong>& full,
                                  const std::vector<ulong>& power) noexcept {
    symmetric.clear();
    full.clear();
    return bf_word_square_for_test<2>(symmetric, full, power);
}

bool ZetaBfTestEntry::word_frobenius(std::vector<ulong>& symmetric,
                                     std::vector<ulong>& full,
                                     slong& symmetric_count,
                                     slong& full_count,
                                     const std::vector<ulong>& f,
                                     ulong p) noexcept {
    symmetric.clear();
    full.clear();
    symmetric_count = -1;
    full_count = -1;
    return bf_word_frobenius_for_test<2>(symmetric, full, symmetric_count,
                                         full_count, f, p);
}

bool ZetaBfTestEntry::quartic_residue_degrees(
        std::vector<slong>& word,
        std::vector<slong>& flint_degrees,
        const std::vector<ulong>& f,
        ulong p) noexcept {
    word.clear();
    flint_degrees.clear();
    if (p < 2 || f.size() != 5 || f[4] != 1) {
        return false;
    }
    std::array<ulong, 5> coefficients{};
    flint::NmodPoly reduced(p);
    for (std::size_t i = 0; i < coefficients.size(); ++i) {
        if (f[i] >= p) {
            return false;
        }
        coefficients[i] = f[i];
        nmod_poly_set_coeff_ui(reduced.raw(), static_cast<slong>(i), f[i]);
    }
    if (!bf_word_quartic_residue_degrees(word, coefficients, p)) {
        word.clear();
    }
    std::vector<slong> degree_scratch(4);
    if (!bf_residue_degrees_from_distinct_deg_nmod(
                flint_degrees, reduced, degree_scratch, nullptr)) {
        flint_degrees.clear();
    }
    return true;
}

namespace {

template <slong Degree>
bool bf_word_residue_degrees_for_test(std::vector<slong>& word,
                                      const std::vector<ulong>& f,
                                      ulong p) noexcept {
    std::array<ulong, static_cast<std::size_t>(Degree) + 1> coefficients{};
    for (std::size_t i = 0; i < coefficients.size(); ++i) {
        coefficients[i] = f[i];
    }
    return bf_word_residue_degrees<Degree>(word, coefficients, p);
}

}  // namespace

bool ZetaBfTestEntry::word_residue_degrees(std::vector<slong>& word,
                                           std::vector<slong>& flint_degrees,
                                           const std::vector<ulong>& f,
                                           ulong p) noexcept {
    word.clear();
    flint_degrees.clear();
    if (p < 2 || f.size() < 6 || f.size() > 9 || f.back() != 1) {
        return false;
    }
    const slong degree = static_cast<slong>(f.size()) - 1;
    flint::NmodPoly reduced(p);
    for (std::size_t i = 0; i < f.size(); ++i) {
        if (f[i] >= p) {
            return false;
        }
        nmod_poly_set_coeff_ui(reduced.raw(), static_cast<slong>(i), f[i]);
    }
    bool decided = false;
    switch (degree) {
    case 5:
        decided = bf_word_residue_degrees_for_test<5>(word, f, p);
        break;
    case 6:
        decided = bf_word_residue_degrees_for_test<6>(word, f, p);
        break;
    case 7:
        decided = bf_word_residue_degrees_for_test<7>(word, f, p);
        break;
    default:
        decided = bf_word_residue_degrees_for_test<8>(word, f, p);
        break;
    }
    if (!decided) {
        word.clear();
    }
    std::vector<slong> degree_scratch(static_cast<std::size_t>(degree));
    if (!bf_residue_degrees_from_distinct_deg_nmod(
                flint_degrees, reduced, degree_scratch, nullptr)) {
        flint_degrees.clear();
    }
    return true;
}

bool ZetaBfTestEntry::quadratic_linear_factor_count(slong& closed_form_count,
                                                    slong& nmod_count,
                                                    ulong c,
                                                    ulong b,
                                                    ulong lead,
                                                    ulong p) noexcept {
    closed_form_count = -1;
    nmod_count = -1;
    if (p < 2) {
        return false;
    }
    slong closed_form = -1;
    if (bf_quadratic_linear_factor_count_ui(closed_form, c, b, lead, p)) {
        closed_form_count = closed_form;
    }
    flint::NmodPoly reduced(p);
    nmod_poly_set_coeff_ui(reduced.raw(), 0, c % p);
    nmod_poly_set_coeff_ui(reduced.raw(), 1, b % p);
    nmod_poly_set_coeff_ui(reduced.raw(), 2, lead % p);
    slong nmod = -1;
    if (bf_linear_factor_count_from_squarefree_nmod(nmod, reduced, p)) {
        nmod_count = nmod;
    }
    return true;
}

bool ZetaBfTestEntry::linear_factor_counts(
        std::vector<ulong>& primes,
        std::vector<slong>& batch_counts,
        std::vector<slong>& per_prime_counts,
        std::vector<slong>& nmod_counts,
        const Order& order,
        ulong first,
        ulong end) noexcept {
    primes.clear();
    batch_counts.clear();
    per_prime_counts.clear();
    nmod_counts.clear();
    if (!order.has_basis() || !order.is_maximal()) {
        return false;
    }

    BfResidueDegreeContext context;
    bf_init_residue_degree_context(context, order);
    context.cyclotomic_index = 0;
    context.real_cyclotomic_index = 0;
    BfLinearFactorCountBatch batch;
    bf_fill_linear_factor_count_batch(batch, context, first, end, nullptr,
                                      nullptr);
    for (ulong p = first <= 2 ? UWORD(2) : n_nextprime(first - 1, 1);
         p < end; p = n_nextprime(p, 1)) {
        slong batch_count = -1;
        if (!bf_residue_degree_context_uses_defining_polynomial(context, p) ||
            !bf_linear_factor_count_batch_lookup(batch_count, &batch, p)) {
            batch_count = -1;
        }
        slong per_prime_count = -1;
        if (!bf_linear_residue_degree_count_from_defining_polynomial_ui(
                    per_prime_count, context, p, nullptr, nullptr)) {
            per_prime_count = -1;
        }
        slong nmod_count = -1;
        if (!bf_linear_residue_degree_count_from_defining_polynomial_ui(
                    nmod_count, context, p, nullptr, nullptr, nullptr,
                    BfLinearFactorKernel::nmod)) {
            nmod_count = -1;
        }
        primes.push_back(p);
        batch_counts.push_back(batch_count);
        per_prime_counts.push_back(per_prime_count);
        nmod_counts.push_back(nmod_count);
    }
    return true;
}

bool ZetaBfTestEntry::cyclotomic_linear_factor_counts(
        ulong& cyclotomic_index,
        ulong& real_cyclotomic_index,
        std::size_t& batch_size,
        std::vector<ulong>& primes,
        std::vector<slong>& counts,
        std::vector<slong>& word_counts,
        std::vector<slong>& nmod_counts,
        const Order& order,
        ulong first,
        ulong end) noexcept {
    cyclotomic_index = 0;
    real_cyclotomic_index = 0;
    batch_size = 0;
    primes.clear();
    counts.clear();
    word_counts.clear();
    nmod_counts.clear();
    if (!order.has_basis() || !order.is_maximal()) {
        return false;
    }

    BfResidueDegreeContext context;
    BfResidueDegreeContext reference;
    if (!bf_init_residue_degree_context(context, order) ||
        !bf_init_residue_degree_context(reference, order)) {
        return false;
    }
    cyclotomic_index = context.cyclotomic_index;
    real_cyclotomic_index = context.real_cyclotomic_index;
    reference.cyclotomic_index = 0;
    reference.real_cyclotomic_index = 0;
    BfLinearFactorCountBatch batch;
    bf_fill_linear_factor_count_batch(batch, context, first, end, nullptr,
                                      nullptr);
    batch_size = batch.primes.size();
    BfLinearFactorCountBatch word_batch;
    bf_fill_linear_factor_count_batch(word_batch, reference, first, end,
                                      nullptr, nullptr);
    for (ulong p = first <= 2 ? UWORD(2) : n_nextprime(first - 1, 1);
         p < end; p = n_nextprime(p, 1)) {
        slong count = -1;
        if (!bf_linear_residue_degree_count_from_defining_polynomial_ui(
                    count, context, p, nullptr, nullptr, &batch)) {
            count = -1;
        }
        slong word_count = -1;
        if (!bf_residue_degree_context_uses_defining_polynomial(reference,
                                                                p) ||
            !bf_linear_factor_count_batch_lookup(word_count, &word_batch,
                                                 p)) {
            word_count = -1;
        }
        slong nmod_count = -1;
        if (!bf_linear_residue_degree_count_from_defining_polynomial_ui(
                    nmod_count, reference, p, nullptr, nullptr, nullptr,
                    BfLinearFactorKernel::nmod)) {
            nmod_count = -1;
        }
        primes.push_back(p);
        counts.push_back(count);
        word_counts.push_back(word_count);
        nmod_counts.push_back(nmod_count);
    }
    return true;
}

bool ZetaBfTestEntry::cyclotomic_residue_degrees(
        ulong& cyclotomic_index,
        ulong& real_cyclotomic_index,
        std::vector<ulong>& primes,
        std::vector<std::vector<slong>>& degrees,
        std::vector<std::vector<slong>>& nmod_degrees,
        const Order& order,
        ulong first,
        ulong end) noexcept {
    cyclotomic_index = 0;
    real_cyclotomic_index = 0;
    primes.clear();
    degrees.clear();
    nmod_degrees.clear();
    if (!order.has_basis() || !order.is_maximal()) {
        return false;
    }

    BfResidueDegreeContext context;
    BfResidueDegreeContext reference;
    if (!bf_init_residue_degree_context(context, order) ||
        !bf_init_residue_degree_context(reference, order)) {
        return false;
    }
    cyclotomic_index = context.cyclotomic_index;
    real_cyclotomic_index = context.real_cyclotomic_index;
    reference.cyclotomic_index = 0;
    reference.real_cyclotomic_index = 0;
    std::vector<slong> degree_scratch(static_cast<std::size_t>(
            FLINT_MAX(order.degree(), WORD(1))));
    for (ulong p = first <= 2 ? UWORD(2) : n_nextprime(first - 1, 1);
         p < end; p = n_nextprime(p, 1)) {
        std::vector<slong> closed_form;
        if (!bf_residue_degrees_from_defining_polynomial_ui(
                    closed_form, context, order, degree_scratch, p,
                    nullptr)) {
            closed_form.clear();
        }
        std::vector<slong> nmod;
        if (!bf_residue_degrees_from_defining_polynomial_ui(
                    nmod, reference, order, degree_scratch, p, nullptr)) {
            nmod.clear();
        }
        primes.push_back(p);
        degrees.push_back(std::move(closed_form));
        nmod_degrees.push_back(std::move(nmod));
    }
    return true;
}

// The reference degrees skip both the non-square discriminant shortcut and
// the word-size cubic root count (bf_word_cubic_residue_degrees_ui), so
// they come from FLINT's root count or distinct-degree factorization.
bool ZetaBfTestEntry::cubic_residue_degrees(
        std::vector<ulong>& primes,
        std::vector<std::vector<slong>>& degrees,
        std::vector<std::vector<slong>>& reference_degrees,
        std::vector<std::vector<slong>>& shortcut_degrees,
        const Order& order,
        ulong first,
        ulong end) noexcept {
    primes.clear();
    degrees.clear();
    reference_degrees.clear();
    shortcut_degrees.clear();
    if (!order.has_basis() || !order.is_maximal()) {
        return false;
    }

    BfResidueDegreeContext context;
    if (!bf_init_residue_degree_context(context, order) ||
        !context.has_defining_polynomial_route) {
        return false;
    }
    std::vector<slong> degree_scratch(static_cast<std::size_t>(
            FLINT_MAX(order.degree(), WORD(1))));
    for (ulong p = first <= 2 ? UWORD(2) : n_nextprime(first - 1, 1);
         p < end; p = n_nextprime(p, 1)) {
        std::vector<slong> route;
        if (!bf_residue_degrees_from_defining_polynomial_ui(
                    route, context, order, degree_scratch, p, nullptr)) {
            route.clear();
        }
        std::vector<slong> reference;
        if (!bf_residue_degree_context_uses_defining_polynomial(context,
                                                                p) ||
            !bf_residue_degrees_from_equation_order_nmod(
                    reference, order, context, degree_scratch, p, nullptr,
                    false, false)) {
            reference.clear();
        }
        std::vector<slong> shortcut;
        if (!bf_cubic_nonsquare_discriminant_residue_degrees_ui(
                    shortcut, context, p)) {
            shortcut.clear();
        }
        primes.push_back(p);
        degrees.push_back(std::move(route));
        reference_degrees.push_back(std::move(reference));
        shortcut_degrees.push_back(std::move(shortcut));
    }
    return true;
}

bool class_regulator_product_estimate_with_diagnostics(
        flint::ArbRef out,
        const Order& order,
        slong precision,
        const DiagnosticsContext* diagnostics,
        ZetaBfResidueDegreeCache* residue_degree_cache,
        flint::Fmpz* torsion_order,
        Element* torsion_generator) noexcept {
    return class_regulator_product_estimate_impl(out, order, precision,
                                                     diagnostics,
                                                     residue_degree_cache,
                                                     torsion_order,
                                                     torsion_generator);
}

int quadratic_character(flint::FmpzConstRef discriminant, ulong n) noexcept {
    flint::Fmpz zn;
    flint::fmpz_set_ui(flint::FmpzRef(zn), n);
    return flint::fmpz_kronecker(discriminant, flint::FmpzConstRef(zn));
}

QuadraticCharacterTable::QuadraticCharacterTable(
        flint::FmpzConstRef discriminant,
        ulong max_entries,
        ulong segment_length) noexcept
    : discriminant_(discriminant),
      max_entries_(FLINT_MIN(max_entries, UWORD_MAX - 4)),
      segment_length_(FLINT_MAX(segment_length, ulong(1))) {
}

void QuadraticCharacterTable::store(ulong n, int chi) noexcept {
    const unsigned code = chi < 0 ? 2u : static_cast<unsigned>(chi);
    packed_[n >> 2] = static_cast<unsigned char>(
            packed_[n >> 2] | (code << ((n & 3) * 2)));
}

int QuadraticCharacterTable::value_slow(ulong n) noexcept {
    if (n == 0 || n > max_entries_) {
        ++symbol_calls_;
        return quadratic_character(discriminant_, n);
    }
    while (filled_ < n) {
        extend();
    }
    return stored(n);
}

// One segment lo..hi after the values already held: the smallest prime
// factor p <= sqrt(m) of each composite m there is marked by the primes up
// to sqrt(hi), and chi(m) = chi(p) chi(m / p) reads two values below m.
// An unmarked m (1 or a prime) takes the symbol itself.
void QuadraticCharacterTable::extend() noexcept {
    const ulong lo = filled_ + 1;
    const ulong hi = lo - 1 + FLINT_MIN(segment_length_, max_entries_ - filled_);
    // Grow geometrically but never past the bytes max_entries values take,
    // so the allocation stays within the documented bound.
    const std::size_t needed = static_cast<std::size_t>(hi / 4 + 1);
    if (needed > packed_.capacity()) {
        const std::size_t cap =
                static_cast<std::size_t>(max_entries_ / 4 + 1);
        packed_.reserve(FLINT_MIN(FLINT_MAX(2 * packed_.capacity(), needed),
                                  cap));
    }
    packed_.resize(needed, 0);

    const ulong root = n_sqrt(hi);
    for (ulong c = small_primes_through_ + 1; c <= root; ++c) {
        if (n_is_prime(c) != 0) {
            small_primes_.push_back(c);
        }
    }
    small_primes_through_ = FLINT_MAX(small_primes_through_, root);

    factor_.assign(hi - lo + 1, 0);
    for (const ulong p : small_primes_) {
        if (p > root) {
            break;
        }
        ulong m = FLINT_MAX(p * p, ((lo + p - 1) / p) * p);
        for (; m <= hi; m += p) {
            if (factor_[m - lo] == 0) {
                factor_[m - lo] = p;
            }
        }
    }

    for (ulong m = lo; m <= hi; ++m) {
        const ulong p = factor_[m - lo];
        int chi;
        if (p == 0) {
            ++symbol_calls_;
            chi = quadratic_character(discriminant_, m);
        } else {
            chi = stored(p) * stored(m / p);
        }
        store(m, chi);
    }
    filled_ = hi;
}

bool quadratic_dirichlet_l1(flint::ArbRef out,
                            flint::FmpzConstRef discriminant,
                            slong precision,
                            QuadraticAfeStepAudit* audit) noexcept {
    flint::Fmpz abs_discriminant;
    flint::fmpz_abs(flint::FmpzRef(abs_discriminant), discriminant);
    if (!flint::fmpz_abs_fits_ui(flint::FmpzConstRef(abs_discriminant))) {
        return false;
    }
    const ulong q =
            flint::fmpz_get_ui(flint::FmpzConstRef(abs_discriminant));
    flint::Arb value;
    if (!quadratic_l1_afe(value, discriminant, q, precision, audit)) {
        return false;
    }
    flint::arb_set(out, flint::ArbConstRef(value));
    return true;
}

bool quadratic_dirichlet_l1_with_tolerance(flint::ArbRef out,
                                           flint::FmpzConstRef discriminant,
                                           slong log2_tolerance,
                                           slong precision,
                                           QuadraticAfeStepAudit* audit)
        noexcept {
    flint::Fmpz abs_discriminant;
    flint::fmpz_abs(flint::FmpzRef(abs_discriminant), discriminant);
    if (!flint::fmpz_abs_fits_ui(flint::FmpzConstRef(abs_discriminant))) {
        return false;
    }
    const ulong q =
            flint::fmpz_get_ui(flint::FmpzConstRef(abs_discriminant));
    flint::Arb value;
    if (!quadratic_l1_afe_with_tolerance(value, discriminant, q,
                                         log2_tolerance, precision, audit)) {
        return false;
    }
    flint::arb_set(out, flint::ArbConstRef(value));
    return true;
}

bool ZetaTestEntry::grh_factor_base_bound_with_stop(
        flint::FmpzRef out,
        const Order& order,
        const flint::Fmpz& stop_bound,
        const DiagnosticsContext* diagnostics,
        bool* bach_selected,
        ulong undecided_cutoff) noexcept {
    return grh_factor_base_bound_from_bach(out, order, stop_bound,
                                           diagnostics, bach_selected,
                                           undecided_cutoff);
}

BdfSearchOutcome ZetaTestEntry::bdf_search_with_undecided_cutoff(
        flint::FmpzRef out,
        const Order& order,
        const flint::Fmpz* stop_bound,
        ulong undecided_cutoff,
        slong* evaluations) noexcept {
    return factor_base_bound_bdf_search(out, order, stop_bound, nullptr,
                                        evaluations, undecided_cutoff);
}

bool ZetaTestEntry::quadratic_afe_gamma_stepped(flint::ArbVec& out,
                                 QuadraticAfeGammaStepCount& count,
                                 ulong shift,
                                 ulong q,
                                 ulong first,
                                 ulong max_block,
                                 double target,
                                 slong prec,
                                 slong guard,
                                 QuadraticAfeStepFault fault) noexcept {
    count = QuadraticAfeGammaStepCount{};
    if (shift > 2 || q < 1 || first < 1 || out.length() <= 0 || prec <= 0 ||
        guard < 0 ||
        static_cast<ulong>(out.length()) > UWORD_MAX - first) {
        return false;
    }
    QuadraticAfeGammaStepper stepper(shift, q);
    stepper.always_step();
    if (max_block != 0) {
        stepper.set_max_block(max_block);
    }
    const double anchor_target = target - static_cast<double>(guard);
    const slong anchor_prec = prec + guard;
    const slong zprec = anchor_prec + 64;
    flint::Arb z;
    flint::Arb value;
    // `fault` on every block; the counters of `audit` at `shift` are
    // copied to `count` at the end.
    QuadraticAfeStepAudit audit;
    audit.fault = fault;
    for (slong i = 0; i < out.length(); ++i) {
        const ulong n = first + static_cast<ulong>(i);
        // The branches of `quadratic_afe_sum`, every index visited.
        if (stepper.active() && n == stepper.next_anchor()) {
            stepper.evaluate(value, n, anchor_target, anchor_prec);
            ++count.stepped_values;
            if (stepper.plan(n, anchor_target)) {
                quadratic_afe_start_block(stepper, n, value, anchor_prec,
                                          shift, &audit);
            } else {
                stepper.stop();
            }
        } else if (stepper.active()) {
            stepper.evaluate(value, n, target, prec);
            ++count.stepped_values;
        } else if (!stepper.exhausted() && stepper.plan(n, anchor_target)) {
            quadratic_afe_gamma_direct(value, z, shift, n, q, anchor_prec,
                                       zprec);
            quadratic_afe_start_block(stepper, n, value, anchor_prec, shift,
                                      &audit);
        } else {
            quadratic_afe_gamma_direct(value, z, shift, n, q, prec, zprec);
        }
        ::arb_set(out.data() + i, value.raw());
    }
    count.blocks = audit.blocks[shift];
    count.rejected_radius = audit.rejected_radius[shift];
    count.rejected_step = audit.rejected_step[shift];
    count.rejected_truncation = audit.rejected_truncation[shift];
    return true;
}

bool ZetaTestEntry::quadratic_afe_gamma_step_block(QuadraticAfeGammaStepBlock& block,
                                    mag_struct* truncation,
                                    ulong shift,
                                    ulong q,
                                    ulong n,
                                    double target,
                                    slong prec,
                                    flint::ArbVec* coefficients) noexcept {
    block = QuadraticAfeGammaStepBlock{};
    if (shift > 2 || q < 1 || n < 1 || prec <= 0) {
        return false;
    }
    QuadraticAfeGammaStepper stepper(shift, q);
    stepper.always_step();
    if (!stepper.plan(n, target)) {
        return false;
    }
    flint::Arb z;
    flint::Arb value;
    quadratic_afe_gamma_direct(value, z, shift, n, q, prec, prec + 64);
    if (!stepper.start(n, value, prec)) {
        return false;
    }
    block.block = stepper.block();
    block.terms = stepper.terms();
    block.radius_exponent = stepper.radius_exponent();
    mag_set(truncation, stepper.truncation());
    if (coefficients != nullptr) {
        flint::ArbVec copy(stepper.terms());
        for (slong m = 0; m < stepper.terms(); ++m) {
            ::arb_set(copy.data() + m, stepper.coefficients() + m);
        }
        *coefficients = std::move(copy);
    }
    return true;
}

}  // namespace silex::detail
