#include "order_unit_internal.hpp"

#include "../unit/unit_internal.hpp"

#include <flint/arb_mat.h>
#include <flint/fmpz_lll.h>
#include <flint/fmpz_mat.h>
#include <flint/ulong_extras.h>

#include <silex/element.hpp>
#include <silex/flint/arb_mat.hpp>
#include <silex/flint/arf.hpp>
#include <silex/flint/fmpq.hpp>
#include <silex/flint/fmpz_mat.hpp>
#include <silex/order.hpp>
#include <silex/order_element.hpp>
#include <silex/signature.hpp>

namespace silex::detail {
namespace {

// Search radii R_k = n (11/10)^k, k = 1, 2, ..., up to 60 n, and the work
// caps of one pass.  These are cost choices only: every B the search
// returns is certified (REG-t2min-regulator-bound, Evaluation procedure,
// step 2), whichever radius it stops at, and a smaller B only weakens the
// bound (Monotonicity).
constexpr slong kT2RadiusNumerator = 11;
constexpr slong kT2RadiusDenominator = 10;
constexpr slong kT2RadiusMaxFactor = 60;
constexpr slong kT2PassLeafCap = slong(1) << 15;
constexpr slong kT2PassStepCap = slong(1) << 21;
// T2MinimumScheduleCut: a pass that reached at least this many lattice
// points and enumeration steps per prime up to its index bound ends the
// schedule.  A cost choice only (any B is certified): on the class/unit
// benchmark rows a prime of the proven unit-index scan costs about 40 to 45
// times as many instructions as a point or step of the enumeration
// (pure_x6_plus_5, random_d6_h8_s64_proven).
constexpr slong kT2MinimumCutWorkPerPrime = 32;
// The order's Minkowski rows are rounded at this scale for LLL only; the
// enumeration runs on the Arb rows of the LLL-transformed basis.
constexpr slong kT2LllScaleBits = 64;

// One certified Fincke-Pohst pass over the order lattice with the T2 form
// Gram = L L^T, in the coordinates c of the reduced basis
// transform * (order basis).  Every lattice point with exact T2 below the
// current radius reaches leaf(): a branch or a point is dropped only when
// its partial sum of squares is certainly >= the radius.  Only one of
// +-alpha is visited (the last nonzero coordinate is positive); T2, |N|
// and being a root of unity agree on both.
struct T2ShortUnitPass {
    const arb_mat_struct* cholesky = nullptr;
    const fmpz_mat_struct* transform = nullptr;
    const Order* order = nullptr;
    const fmpz* torsion_exponent = nullptr;
    // Certified T2 below `previous` was classified by the previous pass.
    const arb_struct* previous = nullptr;
    slong precision = 0;

    flint::Arb radius;
    flint::FmpzMat coeffs{1, 1};
    flint::FmpzMat order_coords{1, 1};
    slong leaves = 0;
    slong steps = 0;
    bool failed = false;
    // A unit of O with T2 below the radius that was not shown to be a root
    // of unity; the radius is lowered to the least lower endpoint of the T2
    // of such units.
    bool found_unit = false;

    bool leaf(const arb_t t2) noexcept;
    void recurse(slong k, const arb_t accumulated, bool higher_zero) noexcept;
};

// REG-t2min-regulator-bound, Evaluation procedure, step 2(c): alpha is
// shown in exact arithmetic not to be a non-torsion unit when |N(alpha)| != 1
// or alpha^w = 1 (w >= 1, so alpha is a root of unity).  Otherwise the
// radius drops to the lower endpoint of T2(alpha).
bool T2ShortUnitPass::leaf(const arb_t t2) noexcept {
    if (++leaves > kT2PassLeafCap) {
        failed = true;
        return false;
    }
    if (previous != nullptr && arb_lt(t2, previous) != 0) {
        return true;
    }

    fmpz_mat_mul(order_coords.raw(), coeffs.raw(), transform);
    OrderElement order_element(*order);
    Element element(*order->parent());
    flint::Fmpq norm;
    if (!order_element.is_defined() || !element.is_defined() ||
        !order_element.set_coordinates(flint::FmpzMatConstRef(order_coords)) ||
        !order_element.get_element(element) ||
        !element.norm(flint::FmpqRef(norm.raw()))) {
        failed = true;
        return false;
    }
    if (fmpz_is_one(fmpq_denref(norm.raw())) == 0 ||
        fmpz_is_pm1(fmpq_numref(norm.raw())) == 0) {
        return true;
    }

    Element power(*order->parent());
    if (!power.is_defined() ||
        !power.pow_fmpz(element, flint::FmpzConstRef(torsion_exponent))) {
        failed = true;
        return false;
    }
    if (power.equal_si(1)) {
        return true;
    }

    flint::Arf lower;
    arb_get_lbound_arf(lower.raw(), t2, precision);
    if (arf_is_finite(lower.raw()) == 0) {
        failed = true;
        return false;
    }
    if (arf_cmp(lower.raw(), arb_midref(radius.raw())) < 0) {
        arb_set_arf(radius.raw(), lower.raw());
    }
    found_unit = true;
    return true;
}

void T2ShortUnitPass::recurse(slong k,
                              const arb_t accumulated,
                              bool higher_zero) noexcept {
    const slong dimension = arb_mat_nrows(cholesky);
    flint::Arb remaining;
    flint::Arf remaining_upper;
    arb_sub(remaining.raw(), radius.raw(), accumulated, precision);
    arb_get_ubound_arf(remaining_upper.raw(), remaining.raw(), precision);
    if (arf_is_nan(remaining_upper.raw()) != 0 ||
        arf_is_inf(remaining_upper.raw()) != 0) {
        failed = true;
        return;
    }
    // accumulated >= radius certainly: every point below is at least as far.
    if (arf_sgn(remaining_upper.raw()) <= 0) {
        return;
    }

    const arb_struct* diag = arb_mat_entry(cholesky, k, k);
    if (arb_is_positive(diag) == 0) {
        failed = true;
        return;
    }

    flint::Arb delta;
    flint::Arb term;
    for (slong i = k + 1; i < dimension; ++i) {
        arb_mul_fmpz(term.raw(), arb_mat_entry(cholesky, i, k),
                     fmpz_mat_entry(coeffs.raw(), 0, i), precision);
        arb_add(delta.raw(), delta.raw(), term.raw(), precision);
    }

    // Every integer c with (diag c + delta)^2 < remaining lies within
    // sqrt(remaining_upper) / diag of -delta / diag.
    flint::Arb center;
    flint::Arb half_width;
    flint::Arb end;
    flint::Arf end_bound;
    flint::Fmpz lower;
    flint::Fmpz upper;
    arb_neg(center.raw(), delta.raw());
    arb_div(center.raw(), center.raw(), diag, precision);
    arb_set_arf(half_width.raw(), remaining_upper.raw());
    arb_sqrt(half_width.raw(), half_width.raw(), precision);
    arb_div(half_width.raw(), half_width.raw(), diag, precision);
    arb_sub(end.raw(), center.raw(), half_width.raw(), precision);
    arb_get_lbound_arf(end_bound.raw(), end.raw(), precision);
    if (arf_is_finite(end_bound.raw()) == 0) {
        failed = true;
        return;
    }
    arf_get_fmpz(lower.raw(), end_bound.raw(), ARF_RND_CEIL);
    arb_add(end.raw(), center.raw(), half_width.raw(), precision);
    arb_get_ubound_arf(end_bound.raw(), end.raw(), precision);
    if (arf_is_finite(end_bound.raw()) == 0) {
        failed = true;
        return;
    }
    arf_get_fmpz(upper.raw(), end_bound.raw(), ARF_RND_FLOOR);
    if (higher_zero && fmpz_sgn(lower.raw()) < 0) {
        fmpz_zero(lower.raw());
    }
    if (fmpz_cmp(lower.raw(), upper.raw()) > 0) {
        return;
    }

    flint::Fmpz width;
    fmpz_sub(width.raw(), upper.raw(), lower.raw());
    if (fmpz_cmp_si(width.raw(), kT2PassStepCap - steps) >= 0) {
        failed = true;
        return;
    }

    flint::Arb y;
    flint::Arb next;
    flint::Fmpz current;
    fmpz_set(current.raw(), lower.raw());
    for (; fmpz_cmp(current.raw(), upper.raw()) <= 0;
         fmpz_add_ui(current.raw(), current.raw(), 1)) {
        if (++steps > kT2PassStepCap) {
            failed = true;
            return;
        }
        arb_mul_fmpz(y.raw(), diag, current.raw(), precision);
        arb_add(y.raw(), y.raw(), delta.raw(), precision);
        arb_sqr(y.raw(), y.raw(), precision);
        arb_add(next.raw(), accumulated, y.raw(), precision);
        // Dropped only when next >= radius certainly.
        if (arb_ge(next.raw(), radius.raw()) != 0) {
            continue;
        }
        fmpz_set(fmpz_mat_entry(coeffs.raw(), 0, k), current.raw());
        const bool zero_here = fmpz_is_zero(current.raw()) != 0;
        if (k == 0) {
            if (!(higher_zero && zero_here) && !leaf(next.raw())) {
                return;
            }
        } else {
            recurse(k - 1, next.raw(), higher_zero && zero_here);
            if (failed) {
                return;
            }
        }
    }
    fmpz_zero(fmpz_mat_entry(coeffs.raw(), 0, k));
}

// The Cholesky factor of the T2 Gram matrix of an LLL-reduced basis
// transform * (order basis), with transform unimodular (checked exactly).
bool t2_reduced_cholesky(flint::ArbMat& cholesky,
                         flint::FmpzMat& transform,
                         const Order& order,
                         slong precision) noexcept {
    const slong n = order.degree();
    flint::ArbMat rows(n, n);
    if (n <= 0 || !order_minkowski_embedding_rows(flint::ArbMatRef(rows),
                                                  order, precision)) {
        return false;
    }

    flint::FmpzMat scaled(n, n);
    flint::Arf entry;
    for (slong i = 0; i < n; ++i) {
        for (slong j = 0; j < n; ++j) {
            arf_mul_2exp_si(entry.raw(),
                            arb_midref(arb_mat_entry(rows.raw(), i, j)),
                            kT2LllScaleBits);
            if (arf_is_finite(entry.raw()) == 0) {
                return false;
            }
            arf_get_fmpz(fmpz_mat_entry(scaled.raw(), i, j), entry.raw(),
                         ARF_RND_NEAR);
        }
    }
    transform = flint::FmpzMat(n, n);
    fmpz_mat_one(transform.raw());
    fmpz_lll_t context;
    fmpz_lll_context_init_default(context);
    fmpz_lll(scaled.raw(), transform.raw(), context);
    flint::Fmpz determinant;
    fmpz_mat_det(determinant.raw(), transform.raw());
    if (fmpz_is_pm1(determinant.raw()) == 0) {
        fmpz_mat_one(transform.raw());
    }

    flint::ArbMat exact_transform(n, n);
    flint::ArbMat reduced(n, n);
    flint::ArbMat reduced_transpose(n, n);
    flint::ArbMat gram(n, n);
    arb_mat_set_fmpz_mat(exact_transform.raw(), transform.raw());
    arb_mat_mul(reduced.raw(), exact_transform.raw(), rows.raw(), precision);
    arb_mat_transpose(reduced_transpose.raw(), reduced.raw());
    arb_mat_mul(gram.raw(), reduced.raw(), reduced_transpose.raw(), precision);
    cholesky = flint::ArbMat(n, n);
    return arb_mat_cho(cholesky.raw(), gram.raw(), precision) != 0;
}

}  // namespace

bool order_t2_unit_minimum_bound(flint::FmpqRef out,
                                 const Order& order,
                                 flint::FmpzConstRef torsion_order,
                                 slong precision,
                                 T2MinimumScheduleCut* cut) noexcept {
    if (!order.is_defined() || order.parent() == nullptr ||
        !order.has_basis() || precision <= 0 ||
        fmpz_sgn(torsion_order.raw()) <= 0) {
        return false;
    }
    const slong n = order.degree();
    if (n < 2) {
        return false;
    }

    flint::ArbMat cholesky(1, 1);
    flint::FmpzMat transform(1, 1);
    if (!t2_reduced_cholesky(cholesky, transform, order, precision)) {
        return false;
    }

    flint::Fmpq radius;
    flint::Fmpq ratio;
    flint::Fmpq last;
    fmpq_set_si(radius.raw(), n, 1);
    fmpq_set_si(ratio.raw(), kT2RadiusNumerator, kT2RadiusDenominator);
    fmpq_set_si(last.raw(), n * kT2RadiusMaxFactor, 1);
    bool have_previous = false;
    flint::Arb previous_ball;
    if (cut != nullptr) {
        cut->cut = false;
    }
    // The cut is open until an evaluated index bound exceeds
    // cut->max_index_bound; cut_primes is the prime count of the last
    // evaluated index bound (zero before the first).
    bool cut_open = cut != nullptr && cut->subgroup_regulator != nullptr &&
                    cut->ceiling_primes > 0 && cut->max_index_bound >= 1;
    slong cut_primes = 0;

    for (;;) {
        fmpq_mul(radius.raw(), radius.raw(), ratio.raw());
        T2ShortUnitPass pass;
        pass.cholesky = cholesky.raw();
        pass.transform = transform.raw();
        pass.order = &order;
        pass.torsion_exponent = torsion_order.raw();
        pass.previous = have_previous ? previous_ball.raw() : nullptr;
        pass.precision = precision;
        pass.coeffs = flint::FmpzMat(1, n);
        pass.order_coords = flint::FmpzMat(1, n);
        // The pass runs on a dyadic point at most R_k, so that its pruning
        // tests compare against the radius exactly.
        flint::Arb radius_ball;
        flint::Arf radius_lower;
        arb_set_fmpq(radius_ball.raw(), radius.raw(), precision);
        arb_get_lbound_arf(radius_lower.raw(), radius_ball.raw(), precision);
        if (arf_is_finite(radius_lower.raw()) == 0) {
            break;
        }
        arb_set_arf(pass.radius.raw(), radius_lower.raw());
        flint::Arb zero;
        pass.recurse(n - 1, zero.raw(), true);
        if (pass.failed) {
            break;
        }
        if (pass.found_unit || fmpq_cmp(radius.raw(), last.raw()) >= 0) {
            // B = the final radius: R_k, or lower when a unit was found.
            arf_get_fmpq(out.raw(), arb_midref(pass.radius.raw()));
            return true;
        }
        // No unit has T2 below this pass's radius, so B = that radius is
        // certified, as for the last complete pass below.
        const slong work = pass.leaves + pass.steps;
        if (cut_open &&
            work >= kT2MinimumCutWorkPerPrime *
                            (cut_primes > 0 ? cut_primes
                                            : cut->ceiling_primes)) {
            flint::Fmpq bound;
            flint::Fmpz index_bound;
            arf_get_fmpq(bound.raw(), arb_midref(pass.radius.raw()));
            cut_open =
                    regulator_lower_bound_t2_minimum(
                            flint::ArbRef(cut->lower), cut->r1, cut->r2,
                            flint::FmpqConstRef(bound.raw()), precision) &&
                    unit_index_bound_from_regulator_quotient(
                            flint::FmpzRef(index_bound),
                            flint::ArbConstRef(cut->subgroup_regulator),
                            flint::ArbConstRef(cut->lower), precision) &&
                    fmpz_cmp_si(index_bound.raw(), cut->max_index_bound) <= 0;
            if (cut_open) {
                const ulong index = fmpz_get_ui(index_bound.raw());
                cut_primes = index < 2 ? 1 : static_cast<slong>(
                                                     n_prime_pi(index));
                if (work >= kT2MinimumCutWorkPerPrime * cut_primes) {
                    fmpq_set(out.raw(), bound.raw());
                    cut->cut = true;
                    return true;
                }
            }
        }
        // Certified T2 below this pass's radius need not be classified again.
        arb_set(previous_ball.raw(), pass.radius.raw());
        have_previous = true;
    }

    // A pass ran out of work or precision: the last complete pass, if any,
    // certified its radius.
    if (!have_previous) {
        return false;
    }
    arf_get_fmpq(out.raw(), arb_midref(previous_ball.raw()));
    return true;
}

bool order_t2_minimum_regulator_lower_bound(
        flint::ArbRef out,
        const Order& order,
        flint::FmpzConstRef torsion_order,
        slong precision,
        T2MinimumScheduleCut* cut) noexcept {
    if (!order.is_defined() || order.parent() == nullptr) {
        return false;
    }
    Signature signature;
    if (!signature.compute(*order.parent())) {
        return false;
    }
    if (signature.r1() + signature.r2() < 2) {
        return false;
    }
    if (cut != nullptr) {
        cut->r1 = signature.r1();
        cut->r2 = signature.r2();
    }
    flint::Fmpq bound;
    if (!order_t2_unit_minimum_bound(flint::FmpqRef(bound.raw()), order,
                                     torsion_order, precision, cut)) {
        return false;
    }
    if (cut != nullptr && cut->cut) {
        // The schedule stopped at a pass that evaluated the bound at B.
        arb_set(out.raw(), cut->lower.raw());
        return true;
    }
    return regulator_lower_bound_t2_minimum(
            out, signature.r1(), signature.r2(),
            flint::FmpqConstRef(bound.raw()), precision);
}

bool order_t2_minimum_regulator_ceiling(flint::ArbRef out,
                                        const Order& order,
                                        slong precision) noexcept {
    if (!order.is_defined() || order.parent() == nullptr) {
        return false;
    }
    Signature signature;
    if (!signature.compute(*order.parent())) {
        return false;
    }
    const slong n = signature.degree();
    if (signature.r1() + signature.r2() < 2) {
        return false;
    }
    // The last radius of the order_t2_unit_minimum_bound schedule.
    flint::Fmpq radius;
    flint::Fmpq ratio;
    flint::Fmpq last;
    fmpq_set_si(radius.raw(), n, 1);
    fmpq_set_si(ratio.raw(), kT2RadiusNumerator, kT2RadiusDenominator);
    fmpq_set_si(last.raw(), n * kT2RadiusMaxFactor, 1);
    do {
        fmpq_mul(radius.raw(), radius.raw(), ratio.raw());
    } while (fmpq_cmp(radius.raw(), last.raw()) < 0);
    return regulator_lower_bound_t2_minimum(
            out, signature.r1(), signature.r2(),
            flint::FmpqConstRef(radius.raw()), precision);
}

}  // namespace silex::detail
