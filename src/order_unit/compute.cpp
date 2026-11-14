#include <silex/order_unit.hpp>

#include "compute_internal.hpp"
#include "class_unit_transaction_internal.hpp"
#include "compact_reconstruction_bound_internal.hpp"
#include "relation_unit_internal.hpp"
#include "precision_cap_internal.hpp"
#include "order_unit_internal.hpp"
#include "../class_group/class_group_certification_internal.hpp"
#include "../class_group/class_group_internal.hpp"
#include "../class_group/relation_saturation_internal.hpp"
#include "../factored_element/compact_reconstruction_internal.hpp"
#include "../factored_element/factor_screen_hash_internal.hpp"
#include "../embedding/embedding_internal.hpp"
#include "../factored_element/wide_factored_internal.hpp"
#include "../lat/certified_lll_internal.hpp"
#include "../lat/flatter_backend_internal.hpp"
#include "../lat/fplll_backend_internal.hpp"
#include "../order/order_internal.hpp"
#include "../unit/unit_internal.hpp"

#include <flint/arb_mat.h>
#include <flint/fmpq_mat.h>

#include <silex/class_group.hpp>
#include <silex/flint/arf.hpp>
#include <silex/flint/fmpq_mat.hpp>
#include <silex/flint/fmpz_lll.hpp>
#include <silex/signature.hpp>
#include <silex/unit.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace silex {

namespace detail {

// Defined below.  torsion_log_bound encloses the torsion-test bound
// log(1 + log(n) / (6 n^2)) for a unit of a degree-n field;
// torsion_status_from_logs is the per-place test of
// unit_candidate_torsion_status on an enclosure `logs` of the product-mode
// log embedding of a unit (places r1 and later complex, holding
// 2 log|sigma|): torsion when every |log|sigma|| lies at most `bound`.
bool torsion_log_bound(flint::Arb& out,
                       slong& log_precision,
                       slong degree) noexcept;
void torsion_status_from_logs(RelationTorsionStatus& status,
                              const flint::ArbVec& logs,
                              slong r1,
                              const flint::Arb& bound,
                              slong precision) noexcept;

struct RelationUnitCandidateSortKey {
    flint::Arf max_log_upper;
    std::size_t original_index = 0;
};

namespace {

// Encloses the product-mode log embedding of `unit` at `precision`, the row
// compact_log_matrix computes for it.  Like compact_log_matrix it passes no
// diagnostics context.  A row from `memo` (when non-null) is either the row a
// fresh call would compute or a stored higher-precision row rounded to
// `precision` (see memoized_factored_log_embedding).
bool incremental_log_row(flint::ArbVec& out,
                         const FactoredElement& unit,
                         EmbeddingContext& embeddings,
                         slong places,
                         slong precision,
                         FactoredLogMemo* memo) noexcept {
    flint::ArbVec row(places);
    if (!memoized_factored_log_embedding(flint::ArbVecRef(row), memo, unit,
                                         embeddings,
                                         LogEmbeddingMode::product,
                                         precision)) {
        return false;
    }
    out = std::move(row);
    return true;
}

void incremental_row_dot(flint::Arb& out,
                         const flint::ArbVec& left,
                         const flint::ArbVec& right,
                         slong precision) noexcept {
    ::arb_dot(out.raw(), nullptr, 0, left.data(), 1, right.data(), 1,
              left.length(), precision);
}

using IncrementalLogState = IncrementalUnitContext::LogState;

// What incremental_independence_at leaves, for an accepted candidate, to
// extend the Gram inverse of its log state: enclosures of G^{-1} L v and of
// the Schur complement (see incremental_gram_bordered_inverse).
struct IncrementalGramBorder {
    flint::ArbVec inverse_projection{0};
    flint::Arb complement;
    bool available = false;
};

// The memo of `context` at `precision`, created empty on first use.
std::size_t incremental_log_state(IncrementalUnitContext& context,
                                  slong precision) noexcept {
    for (std::size_t i = 0; i < context.log_states.size(); ++i) {
        if (context.log_states[i].precision == precision) {
            return i;
        }
    }
    context.log_states.emplace_back();
    context.log_states.back().precision = precision;
    return context.log_states.size() - 1;
}

// Brings `state` to the first `kept` units of `context`: their log rows,
// and enclosures of the inverse and the determinant of their Gram matrix.
// False when a row or a certified inverse is not available at this
// precision.
bool incremental_prepare(IncrementalLogState& state,
                         const IncrementalUnitContext& context,
                         slong kept,
                         EmbeddingContext& embeddings,
                         slong places) noexcept {
    const slong precision = state.precision;
    while (static_cast<slong>(state.rows.size()) < kept) {
        flint::ArbVec row(0);
        if (!incremental_log_row(row, context.units[state.rows.size()],
                                 embeddings, places, precision,
                                 context.log_memo)) {
            return false;
        }
        state.rows.push_back(std::move(row));
    }
    if (state.gram_units == kept) {
        return true;
    }

    state.gram_units = -1;
    state.gram_bordered = false;
    flint::ArbMat gram(kept, kept);
    flint::ArbMat inverse(kept, kept);
    flint::Arb determinant;
    flint::Arb entry;
    for (slong i = 0; i < kept; ++i) {
        for (slong j = 0; j <= i; ++j) {
            incremental_row_dot(entry,
                                state.rows[static_cast<std::size_t>(i)],
                                state.rows[static_cast<std::size_t>(j)],
                                precision);
            arb_set(arb_mat_entry(gram.raw(), i, j), entry.raw());
            arb_set(arb_mat_entry(gram.raw(), j, i), entry.raw());
        }
    }
    if (kept == 0) {
        arb_one(determinant.raw());
    } else {
        if (arb_mat_inv(inverse.raw(), gram.raw(), precision) == 0) {
            return false;
        }
        arb_mat_det(determinant.raw(), gram.raw(), precision);
        if (!flint::arb_is_positive(determinant)) {
            return false;
        }
    }
    state.gram_inverse.swap(inverse);
    state.gram_determinant.swap(determinant);
    state.gram_units = kept;
    return true;
}

// A working precision at which the incremental test should decide, from a
// ball `determinant` it left undecided at `precision`: zero when there is no
// estimate.  Only a cost estimate, never a decision.  The ball decides
// "dependent" once its upper endpoint is below compact_independent's lower
// bound B, and "independent" once it is positive; an undecided ball
// contains zero, and when the true determinant is positive it is at least
// B.  So both outcomes are decided once the radius falls below about B/2.
// The radius of a ball computed at working precision p scales like 2^-p
// (rows, Gram entries and the inverse all come from p-bit ball
// arithmetic), so a radius of 2^e at `precision` reaches B = 2^b near
// precision + e - b.  On cyclotomic_real_31_deg15, B is about 2^-305 and a
// dependent candidate's radius about 2^-56 at 128 bits, so the first
// doubling precision that decides is 512, not 256 (the target step in
// add_independent_unit decides it at 448).
slong incremental_decision_precision(const flint::Arb& determinant,
                                     slong places,
                                     slong degree,
                                     slong precision) noexcept {
    flint::Arb lower_bound;
    if (!flint::arb_is_finite(determinant) ||
        mag_is_zero(arb_radref(determinant.raw())) != 0 ||
        !compact_independence_lower_bound(lower_bound, degree, places - 1,
                                          precision)) {
        return 0;
    }
    flint::Arf radius;
    flint::Arf bound;
    arf_set_mag(radius.raw(), arb_radref(determinant.raw()));
    ::arb_get_lbound_arf(bound.raw(), lower_bound.raw(), precision);
    if (!flint::arf_is_finite(radius) || !flint::arf_is_finite(bound) ||
        arf_sgn(bound.raw()) <= 0) {
        return 0;
    }
    // radius < 2^radius_exponent and 2^(bound_exponent - 1) <= bound.
    const slong radius_exponent = ::arf_abs_bound_lt_2exp_si(radius.raw());
    const slong bound_exponent = ::arf_abs_bound_lt_2exp_si(bound.raw());
    constexpr slong limit = WORD(1) << 40;
    if (radius_exponent <= -limit || radius_exponent >= limit ||
        bound_exponent <= -limit || bound_exponent >= limit) {
        return 0;
    }
    const slong gap = radius_exponent - (bound_exponent - 1);
    return gap > 0 ? precision + gap : 0;
}

// The precision the incremental test tries after an undecided ball whose
// incremental_decision_precision is `target`: target plus
// kIncrementalTargetSlackBits, rounded up to a whole number of limbs, or
// zero when there is no target.  A cost choice, never a decision.  The
// target is where the radius would reach 2^(bound_exponent - 1), between
// B/2 and B, while a decision needs a radius below about B/2, and the
// radius scales like 2^-p only roughly; the slack covers both.  With 32
// bits, the dependent candidates of real_37_deg18 (target 525 from 128
// bits) go to 576 bits instead of the doubling step 1024, and those of
// cyclotomic_real_31_deg15 (targets 380 to 406) to 448 instead of 512;
// all of them decide there.  Tests may replace the slack through
// IncrementalTargetTestSeams.
constexpr slong kIncrementalTargetSlackBits = 32;

slong incremental_target_precision(slong target) noexcept {
    const slong forced = IncrementalTargetTestSeams::forced_slack();
    const slong slack = forced == IncrementalTargetTestSeams::kOff
                                ? kIncrementalTargetSlackBits
                                : forced;
    // incremental_decision_precision gives targets below 2^41 or zero.
    constexpr slong limit = WORD(1) << 42;
    if (target <= 0 || target >= limit || slack <= -limit ||
        slack >= limit || target + slack <= 0) {
        return 0;
    }
    const slong padded = target + slack;
    return (padded + FLINT_BITS - 1) / FLINT_BITS * FLINT_BITS;
}

// The relation step of the incremental test, for an undecided ball: sets
// `dependent` when it proves the candidate u = context.units.back()
// dependent on the kept units u_1, ..., u_k, and otherwise leaves it false
// (the test then goes on as without this step).  `inverse_projection` and
// `row` are the enclosures of w = G^{-1} L v and of v = l(u) that
// incremental_independence_at computed at the precision of `state`, whose
// rows enclose l(u_1), ..., l(u_k); l is the product-mode log embedding.
//
// Guess.  For a dependent candidate, v = sum_i w_i l(u_i) and the w_i are
// rational (log rows of units span a lattice, so dependence over R is
// dependence over Q).  dependent_relation_rational_candidate, the
// rational-relation reconstruction that add_dependent_unit uses, turns the
// balls of w into integers
// (c_1, ..., c_k, m) with c_i = -m a_i, a_i the simplest rational in ball i
// and m >= 1 the lcm of their denominators.  The guess needs no
// denominator bound for soundness, since only the check below decides; the
// bound passed is the largest slong, so no candidate is refused for its
// size (a larger m only widens the ball of l(z) below).
//
// Check (soundness under rounding).  z = u^m prod_i u_i^{c_i} is a unit of
// the same field, and l is a homomorphism, so
// l(z) = m l(u) + sum_i c_i l(u_i) exactly.  The ball `logs` is computed from
// the enclosures of l(u) and l(u_i) by arb_mul_fmpz and arb_addmul_fmpz,
// which are inclusion monotone with exact integer factors, so it contains
// l(z) whatever the rounding.  torsion_status_from_logs is the per-place
// test of unit_candidate_torsion_status (the torsion
// test of docs/reference/algorithms_and_sources.rst): it reports
// torsion only when every |log|sigma(z)|| (halving the product-mode entry
// at a complex place) is at most a ball containing
// log(1 + log(n) / (6 n^2)), n the field degree, so then
// max |sigma(z)| <= 1 + log(n) / (6 n^2).  Dobrowolski (1978): a nonzero
// algebraic integer of degree d that is not a root of unity has
// max |sigma(z)| > 1 + log(d) / (6 d^2).  The degree d of z divides n; for
// d = 1, z = +-1 is a root of unity, and for 2 <= d <= n,
// log(d) / (6 d^2) >= log(n) / (6 n^2) because log(x) / x^2 decreases for
// x >= 2.  So z is a root of unity, l(z) = 0, and
// m l(u) = -sum_i c_i l(u_i) with m >= 1: l(u) lies in the span of the kept
// rows, the true Gram determinant of the k + 1 rows is zero, and
// "dependent" is the true answer, the one compact_independent gives
// whenever it decides (its rule calls an exact zero dependent).  Any
// failure, an empty guess, or a non-torsion or inconclusive check proves
// nothing and leaves `dependent` false.  This rests on the same hypothesis
// as compact_independent's lower bound: the entries of context.units are
// units.  Tests can force the guess to fail or perturb it through
// IncrementalRelationTestSeams.
void incremental_relation_dependent(bool& dependent,
                                    const flint::ArbVec& inverse_projection,
                                    const flint::ArbVec& row,
                                    const IncrementalLogState& state,
                                    EmbeddingContext& embeddings,
                                    slong places,
                                    slong degree) noexcept {
    dependent = false;
    const slong kept = inverse_projection.length();
    const slong precision = state.precision;
    const IncrementalRelationTestSeams::Mode mode =
            IncrementalRelationTestSeams::forced_mode();
    if (kept <= 0 || row.length() != places ||
        static_cast<slong>(state.rows.size()) < kept ||
        mode == IncrementalRelationTestSeams::Mode::fail_reconstruction) {
        return;
    }
    Signature sig;
    if (embeddings.is_set()) {
        sig = embeddings.signature();
    } else if (embeddings.parent() == nullptr ||
               !signature(sig, *embeddings.parent())) {
        return;
    }
    if (sig.r1() + sig.r2() != places) {
        return;
    }

    flint::ArbMat coordinates(kept, 1);
    for (slong i = 0; i < kept; ++i) {
        arb_set(arb_mat_entry(coordinates.raw(), i, 0),
                inverse_projection.data() + i);
    }
    flint::FmpzMat relation(1, kept + 1);
    bool found = false;
    if (!dependent_relation_rational_candidate(found, relation, coordinates,
                                               WORD_MAX) ||
        !found) {
        return;
    }
    fmpz* const exponent = ::fmpz_mat_entry(relation.raw(), 0, kept);
    if (mode == IncrementalRelationTestSeams::Mode::perturb_relation) {
        fmpz_add_ui(exponent, exponent, 1);
    }

    // logs = m v + sum_i c_i l(u_i), an enclosure of l(z).
    flint::ArbVec logs(places);
    for (slong j = 0; j < places; ++j) {
        arb_ptr entry = logs.data() + j;
        arb_mul_fmpz(entry, row.data() + j, exponent, precision);
        for (slong i = 0; i < kept; ++i) {
            arb_addmul_fmpz(
                    entry,
                    state.rows[static_cast<std::size_t>(i)].data() + j,
                    ::fmpz_mat_entry(relation.raw(), 0, i), precision);
        }
    }

    slong bound_precision = precision;
    flint::Arb bound;
    if (!torsion_log_bound(bound, bound_precision, degree)) {
        return;
    }
    RelationTorsionStatus status = RelationTorsionStatus::inconclusive;
    torsion_status_from_logs(status, logs, sig.r1(), bound, precision);
    dependent = status == RelationTorsionStatus::torsion;
}

// The incremental test at the precision of `state` for the last entry of
// context.units against the ones before it.  Returns true only when it
// decides, with the answer in `independent`; `row` receives the
// candidate's log row when one was computed.  When it does not decide,
// `target_precision` receives incremental_decision_precision of the
// enclosure, or zero.  When it decides "independent", `border` receives
// what the accept path needs to extend the Gram inverse of `state`.  When
// the ball is undecided it first tries incremental_relation_dependent, and
// a dependent candidate decided that way sets `by_relation`.
bool incremental_independence_at(bool& independent,
                                 bool& by_relation,
                                 slong& target_precision,
                                 flint::ArbVec& row,
                                 IncrementalGramBorder& border,
                                 IncrementalLogState& state,
                                 const IncrementalUnitContext& context,
                                 EmbeddingContext& embeddings,
                                 slong places,
                                 slong degree) noexcept {
    independent = false;
    by_relation = false;
    target_precision = 0;
    const slong precision = state.precision;
    const slong kept = static_cast<slong>(context.units.size()) - 1;
    if (!incremental_prepare(state, context, kept, embeddings, places) ||
        !incremental_log_row(row, context.units.back(), embeddings, places,
                             precision, context.log_memo)) {
        return false;
    }

    flint::ArbVec projection(kept);
    flint::ArbVec inverse_projection(kept);
    flint::Arb norm;
    flint::Arb complement;
    flint::Arb determinant;
    incremental_row_dot(norm, row, row, precision);
    for (slong i = 0; i < kept; ++i) {
        ::arb_dot(projection.data() + i, nullptr, 0,
                  state.rows[static_cast<std::size_t>(i)].data(), 1,
                  row.data(), 1, places, precision);
    }
    for (slong i = 0; i < kept; ++i) {
        ::arb_dot(inverse_projection.data() + i, nullptr, 0,
                  arb_mat_entry(state.gram_inverse.raw(), i, 0), 1,
                  projection.data(), 1, kept, precision);
    }
    // complement = norm - projection . inverse_projection
    ::arb_dot(complement.raw(), norm.raw(), 1, projection.data(), 1,
              inverse_projection.data(), 1, kept, precision);
    arb_mul(determinant.raw(), state.gram_determinant.raw(),
            complement.raw(), precision);

    bool decided = false;
    if (!compact_independence_from_gram_determinant(
                decided, independent, determinant, places, degree,
                precision)) {
        return false;
    }
    if (!decided) {
        bool dependent = false;
        incremental_relation_dependent(dependent, inverse_projection, row,
                                       state, embeddings, places, degree);
        if (dependent) {
            by_relation = true;
            return true;
        }
        target_precision = incremental_decision_precision(
                determinant, places, degree, precision);
    } else if (independent) {
        border.inverse_projection = std::move(inverse_projection);
        arb_swap(border.complement.raw(), complement.raw());
        border.available = true;
    }
    return decided;
}

// The incremental independence test for the last entry of context.units
// against the ones before it, at compact_independent's working precisions
// (precision doubled up to precision_doubling_cap, as
// precision_doubling_allowed permits) and at precisions between them that
// incremental_target_precision estimates, in the order described in the
// body; the cap diagnostics are left to compact_independent.  Returns true
// only when it decides, with the answer in `independent`, the decision
// precision in `decided_precision`, and the candidate's log row at that
// precision in `row`.  Every decision is the true answer (below), so the
// precisions tried and their order change only the cost, and the test
// tries every precision plain doubling tries.
//
// Soundness under rounding.  Let L be the true k x places matrix of log
// rows of the kept units, v the true row of the candidate, G = L L^T,
// g = L v and c = v.v.  If G is invertible, the Schur complement
// determinant identity (Horn and Johnson, Matrix Analysis, 2nd ed., 0.8.5)
// gives
//     det [[G, g], [g^T, c]] = det(G) (c - g^T G^{-1} g),
// and the left side is the Gram determinant det(M M^T), M = [L; v], that
// compact_independent tests.  At each working precision every factor is
// computed in ball arithmetic from enclosures: the rows from
// logarithmic_embedding (the call compact_log_matrix makes), the Gram
// entries, g and c from arb_dot, G^{-1} from arb_mat_inv, and det(G) from
// arb_mat_det, or both from incremental_gram_bordered_inverse after an
// accepted unit (its own soundness note shows they enclose the same true
// values).  arb_mat_inv returns zero unless it proves the ball matrix,
// and so the true G, invertible, and otherwise encloses the true inverse;
// the test is then skipped at that precision.  Ball operations are
// inclusion monotone, so the computed ball contains the true Gram
// determinant of the k + 1 rows whatever the rounding, and no step uses a
// midpoint as if it were exact.  compact_independence_from_gram_determinant
// applies compact_independent's rule and lower bound to that ball, and the
// rule is sound for any enclosure of the true determinant: below the lower
// bound or exactly zero means dependent, positive means independent.  A
// dependent decision by incremental_relation_dependent is also the true
// answer (its soundness note).  So a
// decision here is the true answer, which is also the answer
// compact_independent gives whenever it decides.  When this test does not
// decide before the cap (or a row, inverse or bound is unavailable), the
// caller runs compact_independent itself, unchanged.
bool incremental_independence(bool& independent,
                              bool& by_relation,
                              slong& decided_precision,
                              flint::ArbVec& row,
                              IncrementalGramBorder& border,
                              IncrementalUnitContext& context,
                              EmbeddingContext& embeddings,
                              slong precision) noexcept {
    independent = false;
    by_relation = false;
    decided_precision = 0;
    border.available = false;
    const slong kept = static_cast<slong>(context.units.size()) - 1;
    slong places = 0;
    const slong degree = context.field->degree();
    if (kept < 0 || precision <= 0 || !compact_places(places, embeddings) ||
        kept + 1 >= places || degree <= 1) {
        return false;
    }

    // The doubling precisions are precision * 2^k up to the cap, as in
    // compact_independent.  The loop starts at context.reject_precision
    // when that lies in their range (the previous dependent candidate in
    // this context decided there; a Silex cost choice), and otherwise at
    // `precision`.  After an undecided ball with target precision t
    // (incremental_decision_precision), it skips the doubling precisions
    // below t and tries incremental_target_precision(t) when that lies
    // below the next doubling precision it has not tried; if that is still
    // undecided, it continues as after any undecided ball: it skips the
    // doubling precisions below the new estimate (except the last) and goes
    // on to the next doubling precision (plain doubling), with no second
    // target step in between.  It tries the skipped
    // doubling precisions next and the ones below the start last, so it
    // tries every precision the plain doubling loop tries.
    const auto decide_at = [&](slong work_precision,
                               slong& target_precision) noexcept {
        const std::size_t index =
                incremental_log_state(context, work_precision);
        if (incremental_independence_at(independent, by_relation,
                                        target_precision, row, border,
                                        context.log_states[index],
                                        context, embeddings, places,
                                        degree)) {
            decided_precision = work_precision;
            return true;
        }
        return false;
    };
    const char* const cap_reason =
            "incremental independence stopped at the precision cap";
    const slong cap = precision_doubling_cap(precision);
    std::vector<slong> ladder{precision};
    while (precision_doubling_allowed(ladder.back(), cap, nullptr,
                                      cap_reason)) {
        ladder.push_back(ladder.back() * 2);
    }
    slong work_precision = precision;
    if (context.reject_precision > precision &&
        context.reject_precision <= ladder.back()) {
        work_precision = context.reject_precision;
    }
    // ladder[next] is the first doubling precision above work_precision;
    // the ones up to it that are below work_precision are tried last.
    std::size_t next = 0;
    while (next < ladder.size() && ladder[next] < work_precision) {
        ++next;
    }
    std::vector<slong> below(ladder.begin(),
                             ladder.begin() +
                                     static_cast<std::ptrdiff_t>(next));
    if (next < ladder.size() && ladder[next] == work_precision) {
        ++next;
    }
    std::vector<slong> deferred;
    bool target_step = false;
    for (;;) {
        slong target_precision = 0;
        if (decide_at(work_precision, target_precision)) {
            return true;
        }
        // The last precision is never skipped, as in the doubling loop.
        while (next + 1 < ladder.size() && ladder[next] < target_precision) {
            deferred.push_back(ladder[next]);
            ++next;
        }
        if (next >= ladder.size()) {
            break;
        }
        const slong step = incremental_target_precision(target_precision);
        if (!target_step && step > work_precision && step < ladder[next]) {
            work_precision = step;
            target_step = true;
        } else {
            work_precision = ladder[next];
            ++next;
            target_step = false;
        }
    }
    deferred.insert(deferred.end(), below.begin(), below.end());
    for (const slong deferred_precision : deferred) {
        slong target_precision = 0;
        if (decide_at(deferred_precision, target_precision)) {
            return true;
        }
    }
    return false;
}

// Marks every log state whose Gram enclosures came from
// incremental_gram_bordered_inverse for a full recompute from its rows.
// Returns true when there was one.
bool discard_bordered_gram_states(IncrementalUnitContext& context) noexcept {
    bool discarded = false;
    for (IncrementalLogState& state : context.log_states) {
        if (state.gram_bordered) {
            state.gram_units = -1;
            state.gram_bordered = false;
            discarded = true;
        }
    }
    return discarded;
}

#if defined(SILEX_ENABLE_DEBUG_CHECKS) && SILEX_ENABLE_DEBUG_CHECKS
// True unless compact_independent, the B-bound path, decides the last unit
// independent.  As in incremental_independence_agrees, an undecided
// compact_independent (precision cap or failed embedding) does not
// contradict the relation decision, so it passes.
bool incremental_relation_dependence_confirmed(
        EmbeddingContext& embeddings,
        FactoredElementSpan units,
        slong precision) noexcept {
    bool direct = true;
    return !compact_independent(direct, embeddings, units, precision) ||
           !direct;
}

// True unless compact_independent decides the other way.
bool incremental_independence_agrees(bool independent,
                                     EmbeddingContext& embeddings,
                                     FactoredElementSpan units,
                                     slong precision) noexcept {
    bool direct = false;
    return !compact_independent(direct, embeddings, units, precision) ||
           direct == independent;
}
#endif

}  // namespace

// Soundness under rounding.  Let L be the true k x places matrix of log rows
// of the kept units, v the true row of an accepted unit, G = L L^T,
// p = L v, c = v.v, w = G^{-1} p and s = c - p^T w.  G is a Gram matrix,
// so it and G^{-1} are symmetric and p^T G^{-1} = w^T.  When G is
// invertible and s != 0, the block inverse of the bordered Gram matrix
// (Horn and Johnson, Matrix Analysis, 2nd ed., 0.7.3, with Schur
// complement s of G) is
//     [[G, p], [p^T, c]]^{-1} = [[G^{-1} + w w^T / s, -w / s],
//                                [-w^T / s,            1 / s]],
// and its determinant is det(G) s (0.8.5).  The inputs are balls that
// contain G^{-1}, det(G), w and s: `inverse` and `determinant` come from
// arb_mat_inv and arb_mat_det of a ball Gram matrix containing G (or from
// this function one unit earlier), and incremental_independence_at
// computes w and s with arb_dot from those balls and from ball rows that
// contain L and v.  Every output entry is computed from these balls by
// arb_inv, arb_mul, arb_add and arb_neg, which are inclusion monotone and
// round outward, so each output ball contains the corresponding entry of
// the formula evaluated at the true values, that is, the true bordered
// inverse and determinant, whatever the rounding.  Several entries reuse
// the same balls (w, 1/s) independently; that only widens the enclosures,
// it cannot exclude the true value.  The upper triangle is the mirror of
// the lower one: the true bordered inverse is symmetric, so the ball for
// entry (i, j) also contains entry (j, i).  The formula needs s != 0, which
// is proved by requiring the complement ball to be positive (arb_inv of a
// ball containing zero would give an infinite ball anyway).  The function
// also requires positive determinant balls, as incremental_prepare does
// for arb_mat_det, so the result satisfies the same contract as a full
// recompute: enclosures of the inverse and a positive enclosure of the
// determinant of the Gram matrix of the k + 1 rows.  It encloses the same
// true values as arb_mat_inv and arb_mat_det of the k + 1 rows, usually
// with wider radii; a test that does not decide on them falls back to the
// full recompute (add_independent_unit).  Every decision is a true answer;
// it can differ from a full recompute only by deciding a candidate that
// the full recompute leaves undecided at the precision cap.
bool incremental_gram_bordered_inverse(flint::ArbMat& inverse_out,
                                       flint::Arb& determinant_out,
                                       const flint::ArbMat& inverse,
                                       const flint::Arb& determinant,
                                       const flint::ArbVec& inverse_projection,
                                       const flint::Arb& complement,
                                       slong precision) noexcept {
    const slong kept = arb_mat_nrows(inverse.raw());
    if (precision <= 0 || arb_mat_ncols(inverse.raw()) != kept ||
        inverse_projection.length() != kept ||
        !flint::arb_is_positive(complement) ||
        !flint::arb_is_positive(determinant)) {
        return false;
    }
    flint::Arb reciprocal;
    arb_inv(reciprocal.raw(), complement.raw(), precision);
    // scaled = w / s
    flint::ArbVec scaled(kept);
    for (slong i = 0; i < kept; ++i) {
        arb_mul(scaled.data() + i, inverse_projection.data() + i,
                reciprocal.raw(), precision);
    }
    flint::ArbMat next(kept + 1, kept + 1);
    for (slong i = 0; i < kept; ++i) {
        for (slong j = 0; j <= i; ++j) {
            arb_ptr entry = arb_mat_entry(next.raw(), i, j);
            arb_mul(entry, inverse_projection.data() + i, scaled.data() + j,
                    precision);
            arb_add(entry, entry, arb_mat_entry(inverse.raw(), i, j),
                    precision);
            arb_set(arb_mat_entry(next.raw(), j, i), entry);
        }
        arb_ptr border_entry = arb_mat_entry(next.raw(), kept, i);
        arb_neg(border_entry, scaled.data() + i);
        arb_set(arb_mat_entry(next.raw(), i, kept), border_entry);
    }
    arb_set(arb_mat_entry(next.raw(), kept, kept), reciprocal.raw());
    flint::Arb next_determinant;
    arb_mul(next_determinant.raw(), determinant.raw(), complement.raw(),
            precision);
    if (arb_mat_is_finite(next.raw()) == 0 ||
        !flint::arb_is_positive(next_determinant)) {
        return false;
    }
    inverse_out.swap(next);
    determinant_out.swap(next_determinant);
    return true;
}

bool IncrementalUnitContext::define(const NumberField& parent,
                                    slong rank) noexcept {
    if (rank <= 0) {
        return false;
    }
    field = &parent;
    target_rank = rank;
    units.clear();
    units.reserve(static_cast<std::size_t>(rank));
    full_rank = false;
    log_states.clear();
    reject_precision = 0;
    incremental_decisions = 0;
    fallback_decisions = 0;
    relation_decisions = 0;
    return true;
}

bool IncrementalUnitContext::add_independent_unit(
        bool& changed,
        const FactoredElement& candidate,
        EmbeddingContext& embeddings,
        slong precision,
        const DiagnosticsContext* diagnostics) noexcept {
    changed = false;
    if (field == nullptr || target_rank <= 0 || full_rank ||
        precision <= 0 || candidate.parent() == nullptr ||
        !candidate.parent()->has_same_data(*field)) {
        return false;
    }

    units.emplace_back(*field);
    if (!units.back().is_defined() || !units.back().set(candidate)) {
        units.pop_back();
        return false;
    }

    bool independent = false;
    bool by_relation = false;
    slong decided_precision = 0;
    flint::ArbVec row(0);
    IncrementalGramBorder border;
    bool decided = incremental_independence(independent, by_relation,
                                            decided_precision, row, border,
                                            *this, embeddings, precision);
    // A test that did not decide on bordered Gram enclosures is retested on
    // recomputed enclosures before compact_independent.  Decisions remain
    // true answers.
    if (!decided && discard_bordered_gram_states(*this)) {
        decided = incremental_independence(independent, by_relation,
                                           decided_precision, row, border,
                                           *this, embeddings, precision);
    }
    if (decided && by_relation) {
        ++incremental_decisions;
        ++relation_decisions;
        SILEX_DEBUG_CHECK(
                diagnostics, DiagnosticsModule::unit_group,
                DebugLevel::expensive,
                "relation-decided dependent candidate is not independent "
                "by compact_independent",
                incremental_relation_dependence_confirmed(
                        embeddings,
                        FactoredElementSpan(units.data(), units.size()),
                        precision));
    } else if (decided) {
        ++incremental_decisions;
        SILEX_DEBUG_CHECK(
                diagnostics, DiagnosticsModule::unit_group,
                DebugLevel::expensive,
                "incremental independence agrees with compact_independent",
                incremental_independence_agrees(
                        independent, embeddings,
                        FactoredElementSpan(units.data(), units.size()),
                        precision));
    } else {
        ++fallback_decisions;
        if (!compact_independent(independent, embeddings,
                                 FactoredElementSpan(units.data(),
                                                     units.size()),
                                 precision, diagnostics, log_memo)) {
            independent = false;
        }
    }
    if (!independent) {
        if (decided_precision > 0) {
            reject_precision = decided_precision;
        }
        units.pop_back();
        return true;
    }

    changed = true;
    full_rank = static_cast<slong>(units.size()) == target_rank;
    if (decided_precision > 0) {
        IncrementalLogState& state = log_states[incremental_log_state(
                *this, decided_precision)];
        if (state.rows.size() + 1 == units.size()) {
            state.rows.push_back(std::move(row));
            // The test at decided_precision just used this state's Gram
            // enclosures for the units before the accepted one; extend them
            // to it (soundness note at incremental_gram_bordered_inverse)
            // instead of recomputing them on the next call.  A full-rank
            // context takes no more candidates, so it skips the update.
            const slong count = static_cast<slong>(units.size());
            if (!full_rank && border.available &&
                state.gram_units + 1 == count) {
                flint::ArbMat inverse(0, 0);
                flint::Arb determinant;
                if (incremental_gram_bordered_inverse(
                            inverse, determinant, state.gram_inverse,
                            state.gram_determinant, border.inverse_projection,
                            border.complement, state.precision)) {
                    state.gram_inverse.swap(inverse);
                    state.gram_determinant.swap(determinant);
                    state.gram_units = count;
                    state.gram_bordered = true;
                }
            }
        }
    }
    return true;
}

slong order_unit_candidate_used_count(
        const RelationUnitCandidateBatchState& state) noexcept {
    return static_cast<slong>(state.relations_used.size());
}

bool unit_candidate_has_unused_relations(
        const RelationUnitCandidateBatchState& state) noexcept {
    return order_unit_candidate_used_count(state) <
           state.extra_relation_count;
}

slong unit_not_larger_bound(
        const RelationUnitCandidateBatchState& state,
        slong rank) noexcept {
    return min_slong(min_slong(WORD(20), state.extra_relation_count), rank);
}

slong gcd_slong(slong a, slong b) noexcept {
    while (b != 0) {
        const slong t = a % b;
        a = b;
        b = t;
    }
    return a < 0 ? -a : a;
}

ulong validation_bf_max_cutoff_for_options(
        const Order& order,
        const ClassGroupComputeOptions& options) noexcept {
    return options.requested_certification == CertificationMode::proven &&
                   order.degree() > 2
            ? options.zeta_bf_max_cutoff
            : 0;
}

bool seed_validation_cache_from_finish_product(
        AnalyticClassRegulatorCache& analytic_cache,
        const ClassGroupContext& class_group,
        const Order& order,
        slong precision,
        const DiagnosticsContext* diagnostics) noexcept {
    if (precision <= 0) {
        return false;
    }

    flint::Arb analytic_hR;
    slong product_precision = 0;
    if (!class_group.analytic_finish_product(
                flint::ArbRef(analytic_hR), product_precision) ||
        product_precision < precision ||
        !flint::arb_is_finite(analytic_hR) ||
        !flint::arb_is_positive(analytic_hR)) {
        return false;
    }

    // The source pipeline computes invhr from the inverse residue before the relation
    // loop and accepts it through reconstruct_regulator/bad_check.  The reference-contract
    // route publishes that same accepted product as class-group route state;
    // reuse it for the following validation estimate instead of recomputing
    // the generic zeta product for the same order.
    analytic_cache.seed(order, flint::ArbConstRef(analytic_hR),
                        product_precision);
    SILEX_PROFILE_EVENT(
            diagnostics, DiagnosticsModule::unit_group,
            "unit_group.validation_analytic_index_bound.seed_finish_product");
    return true;
}

bool rank_zero_torsion(flint::FmpzRef best_order,
                       OrderElement& best_generator,
                       const Order& order) noexcept {
    const NumberField* field = order.parent();
    if (field == nullptr ||
        !same_order_parent(best_generator.parent(), &order)) {
        return false;
    }

    flint::Fmpz discriminant;
    if (order.is_maximal() && order.degree() == 2 &&
        order.discriminant(flint::FmpzRef(discriminant)) &&
        flint::fmpz_sgn(flint::FmpzConstRef(discriminant)) < 0 &&
        !flint::fmpz_equal_si(flint::FmpzConstRef(discriminant), -3) &&
        !flint::fmpz_equal_si(flint::FmpzConstRef(discriminant), -4)) {
        // reference quad.c:quadunitindex and Silex C's quadratic roots-of-unity
        // path isolate discriminants -3 and -4 as the only exceptional
        // imaginary quadratic fields.  A maximal order in every other case
        // has exactly {1, -1} as its torsion subgroup.
        flint::fmpz_set_ui(best_order, 2);
        return best_generator.set_si(-1);
    }

    flint::Fmpz field_order;
    Element root(*field);
    Element power(*field);
    if (!root.is_defined() || !power.is_defined() ||
        !roots_of_unity(flint::FmpzRef(field_order), root, *field) ||
        !flint::fmpz_fits_si(flint::FmpzConstRef(field_order))) {
        return false;
    }

    const slong n = flint::fmpz_get_si(flint::FmpzConstRef(field_order));
    if (n == 2) {
        // mu(K) = {1, -1} (e.g. every field with a real place, degree one
        // included), and -1 lies in every order: the loop below would end
        // with the same order and generator.
        flint::fmpz_set_ui(best_order, 2);
        return best_generator.set_si(-1);
    }
    if (n <= 0 || !best_generator.one()) {
        return false;
    }

    // The result is the first power of largest order that lies in the
    // order, so a power whose order does not exceed the best so far cannot
    // change it and is not tested.  Otherwise only membership may skip a
    // power: a coordinate computation that fails makes the whole call fail
    // rather than silently leaving that root out, which would under-claim
    // the torsion.  The integral coordinates of a new best power set the
    // generator directly, without a second coordinate computation.
    flint::FmpqMat coordinates(1, order.degree());
    flint::FmpzMat integral(1, order.degree());
    slong best = 1;
    for (slong k = 0; k < n; ++k) {
        const slong ord = n / gcd_slong(n, k);
        if (ord <= best) {
            continue;
        }
        if (!compute_power(power, root, k) ||
            !order.coordinates(flint::FmpqMatRef(coordinates), power)) {
            return false;
        }
        if (fmpq_mat_get_fmpz_mat(integral.raw(), coordinates.raw()) != 0) {
            best = ord;
            if (!best_generator.set_coordinates(
                        flint::FmpzMatConstRef(integral))) {
                return false;
            }
        }
    }

    flint::fmpz_set_si(best_order, best);
    return true;
}

std::uint64_t factored_log_memo_fingerprint(
        const FactoredElement& value) noexcept {
    // FNV-1a over the length and exponents; it only screens entries, and
    // every match is confirmed by comparing the factors.
    std::uint64_t hash = UINT64_C(14695981039346656037);
    const auto mix = [&hash](std::uint64_t word) noexcept {
        hash ^= word;
        hash *= UINT64_C(1099511628211);
    };
    const auto entries = value.factors();
    mix(static_cast<std::uint64_t>(entries.size()));
    for (const auto& entry : entries) {
        mix(static_cast<std::uint64_t>(entry.exponent));
    }
    return hash;
}

bool factored_log_memo_matches(FactoredLogMemo& memo,
                               const FactoredLogMemoEntry& entry,
                               const FactoredElement& value) noexcept {
    const auto entries = value.factors();
    if (entries.size() != entry.exponents.size() ||
        entries.size() != entry.factor_indices.size()) {
        return false;
    }
    for (std::size_t i = 0; i < entries.size(); ++i) {
        if (entries[i].exponent != entry.exponents[i]) {
            return false;
        }
        // A stored factor copied from a factor of the same origin is equal
        // to it; otherwise compare (Element::equal also requires the same
        // parent field), or reuse the comparison of the same two origins.
        const std::size_t stored = entry.factor_indices[i];
        const std::uint64_t origin =
                FactoredElementAccess::factor_origin(value, i);
        if (memo.factor_origins[stored] != origin &&
            !memo.origin_pairs.equal(entries[i].factor, origin,
                                     memo.factors[stored],
                                     memo.factor_origins[stored])) {
            return false;
        }
    }
    return true;
}

namespace {

constexpr std::size_t kFactoredLogMemoEmptySlot =
        std::numeric_limits<std::size_t>::max();

// Places factor `index` in the first empty slot probed from its hash.
void factored_log_memo_table_insert(FactoredLogMemo& memo,
                                    std::size_t index) noexcept {
    const std::size_t mask = memo.factor_table.size() - 1;
    std::size_t slot =
            static_cast<std::size_t>(memo.factor_hashes[index]) & mask;
    while (memo.factor_table[slot] != kFactoredLogMemoEmptySlot) {
        slot = (slot + 1) & mask;
    }
    memo.factor_table[slot] = index;
}

// factored_log_memo_factor_index for `element` with screen hash `hash` and
// origin `origin` (0: none, matching no stored origin).
bool factored_log_memo_factor_index_hashed(std::size_t& index,
                                           FactoredLogMemo& memo,
                                           const Element& element,
                                           std::uint64_t hash,
                                           std::uint64_t origin) noexcept {
    const NumberField* field = element.parent();
    if (!element.is_defined() || field == nullptr) {
        return false;
    }
    if (memo.factor_table.empty()) {
        memo.factor_table.assign(16, kFactoredLogMemoEmptySlot);
    }
    const std::size_t mask = memo.factor_table.size() - 1;
    std::size_t slot = static_cast<std::size_t>(hash) & mask;
    for (;;) {
        const std::size_t stored = memo.factor_table[slot];
        if (stored == kFactoredLogMemoEmptySlot) {
            break;
        }
        if (memo.factor_hashes[stored] == hash &&
            ((origin != 0 && memo.factor_origins[stored] == origin) ||
             memo.factors[stored].equal(element))) {
            index = stored;
            return true;
        }
        slot = (slot + 1) & mask;
    }
    Element copy(*field);
    if (!copy.is_defined() || !copy.set(element)) {
        return false;
    }
    // Grow to keep the table at most half full.
    const bool grow =
            2 * (memo.factors.size() + 1) > memo.factor_table.size();
    if (grow && memo.factor_table.size() >
                        std::numeric_limits<std::size_t>::max() / 4) {
        return false;
    }
    memo.factors.push_back(std::move(copy));
    memo.factor_hashes.push_back(hash);
    memo.factor_origins.push_back(origin);
    index = memo.factors.size() - 1;
    if (grow) {
        memo.factor_table.assign(2 * memo.factor_table.size(),
                                 kFactoredLogMemoEmptySlot);
        for (std::size_t i = 0; i < memo.factors.size(); ++i) {
            factored_log_memo_table_insert(memo, i);
        }
    } else {
        memo.factor_table[slot] = index;
    }
    return true;
}

}  // namespace

bool factored_log_memo_factor_index(std::size_t& index,
                                    FactoredLogMemo& memo,
                                    const Element& element) noexcept {
    const NumberField* field = element.parent();
    if (!element.is_defined() || field == nullptr) {
        return false;
    }
    return factored_log_memo_factor_index_hashed(
            index, memo, element,
            factor_screen_hash(element, field->raw_flint_field()), 0);
}

bool factored_log_memo_factor_index(std::size_t& index,
                                    FactoredLogMemo& memo,
                                    const FactoredElement& value,
                                    std::size_t position) noexcept {
    const auto entries = value.factors();
    if (position >= entries.size()) {
        return false;
    }
    return factored_log_memo_factor_index_hashed(
            index, memo, entries[position].factor,
            FactoredElementAccess::factor_hash(value, position),
            FactoredElementAccess::factor_origin(value, position));
}

bool factored_log_memo_add_entry(FactoredLogMemoEntry*& out,
                                 FactoredLogMemo& memo,
                                 const FactoredElement& value,
                                 std::uint64_t fingerprint) noexcept {
    out = nullptr;
    const auto entries = value.factors();
    FactoredLogMemoEntry entry;
    entry.fingerprint = fingerprint;
    entry.factor_indices.reserve(entries.size());
    entry.exponents.reserve(entries.size());
    for (std::size_t k = 0; k < entries.size(); ++k) {
        std::size_t index = 0;
        if (!factored_log_memo_factor_index(index, memo, value, k)) {
            return false;
        }
        entry.factor_indices.push_back(index);
        entry.exponents.push_back(entries[k].exponent);
    }
    memo.entries.push_back(std::move(entry));
    out = &memo.entries.back();
    return true;
}

bool memoized_factored_log_embedding(
        flint::ArbVecRef out,
        FactoredLogMemo* memo,
        const FactoredElement& value,
        EmbeddingContext& embeddings,
        LogEmbeddingMode mode,
        slong precision,
        const DiagnosticsContext* diagnostics) noexcept {
    if (memo == nullptr) {
        return value.logarithmic_embedding(out, embeddings, mode, precision,
                                           diagnostics);
    }

    std::uint64_t version = 0;
    const bool have_version =
            embedding_log_cache_version(version, embeddings);
    const std::uint64_t fingerprint = factored_log_memo_fingerprint(value);
    FactoredLogMemoEntry* found = nullptr;
    for (FactoredLogMemoEntry& entry : memo->entries) {
        if (entry.fingerprint == fingerprint &&
            factored_log_memo_matches(*memo, entry, value)) {
            found = &entry;
            break;
        }
    }
    if (found != nullptr && have_version) {
        for (const FactoredLogMemoValue& result : found->results) {
            if (result.mode == mode && result.precision == precision &&
                result.cache_version == version &&
                result.logs.length() == out.length()) {
                SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::element,
                                    "element.factored.log_memo.hit");
                ++memo->hits;
                return out.set_from(flint::ArbVecConstRef(result.logs));
            }
        }

        // No result at this precision: serve the stored result of the same
        // mode, cache version and length at the smallest higher precision,
        // each entry rounded to `precision`.  It encloses the same quantity:
        // the entry, the mode and the version fix the element, the vector
        // log |sigma_i(value)| (twice that at a complex place in product
        // mode) and the factor logs it was summed from, and the stored ball
        // contains that vector.  arb_set_round only adds its rounding error
        // to the radius, so the rounded ball contains the stored one.  It is
        // not the ball a fresh call at `precision` would return: a fresh
        // call's radius is set by the accuracy of the factor logs read at
        // `precision`, which can be far below `precision` bits, while the
        // stored result carries the accuracy of its own precision, so the
        // served ball is usually the tighter one.  The certified callers
        // (torsion test, regulator and independence bounds, the log-matrix
        // precision loops) use the ball only through enclosure tests (sign,
        // containment, upper and lower bounds), which stay sound for any
        // ball containing the vector, so a tighter one can change a radius
        // (the published regulator_radius) but not a value.  The ordering
        // and reduction heuristics (the candidate sort key, the log cutoff
        // matrices) read midpoints and bounds and may choose differently on
        // a near tie; their results are checked as for any other choice.
        // The served result is not stored, and the embedding cache and
        // context are left untouched.
        const FactoredLogMemoValue* higher = nullptr;
        for (const FactoredLogMemoValue& result : found->results) {
            if (result.mode == mode && result.precision > precision &&
                result.cache_version == version &&
                result.logs.length() == out.length() &&
                (higher == nullptr ||
                 result.precision < higher->precision)) {
                higher = &result;
            }
        }
        if (higher != nullptr) {
            SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::element,
                                "element.factored.log_memo.rounded_hit");
            ++memo->hits;
            for (slong i = 0; i < out.length(); ++i) {
                ::arb_set_round(out.data() + i, higher->logs.data() + i,
                                precision);
            }
            return true;
        }
    }

    if (!FactoredElementAccess::logarithmic_embedding(
                value, out, embeddings, mode, precision, diagnostics,
                &memo->origin_pairs)) {
        return false;
    }

    // Store only when no cached factor log changed during the call, so a
    // later call under the same version repeats it exactly.
    std::uint64_t version_after = 0;
    if (!have_version ||
        !embedding_log_cache_version(version_after, embeddings) ||
        version_after != version) {
        return true;
    }
    if (found == nullptr &&
        !factored_log_memo_add_entry(found, *memo, value, fingerprint)) {
        return true;
    }
    // Results under an older cache version can no longer be returned.
    std::erase_if(found->results,
                  [version](const FactoredLogMemoValue& result) noexcept {
                      return result.cache_version != version;
                  });
    FactoredLogMemoValue result(out.length());
    result.mode = mode;
    result.precision = precision;
    result.cache_version = version;
    if (!result.logs.set_from(flint::ArbVecConstRef(out.data(),
                                                    out.length()))) {
        return true;
    }
    found->results.push_back(std::move(result));
    ++memo->stores;
    SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::element,
                        "element.factored.log_memo.store");
    return true;
}

bool unit_candidate_log_key(RelationUnitCandidateSortKey& out,
                                  const FactoredElement& candidate,
                                  EmbeddingContext& embeddings,
                                  FactoredLogMemo* memo,
                                  std::size_t original_index) noexcept {
    slong places = 0;
    if (!compact_places(places, embeddings) || places <= 0) {
        return false;
    }

    flint::ArbVec logs(places);
    if (!memoized_factored_log_embedding(
                flint::ArbVecRef(logs), memo, candidate, embeddings,
                LogEmbeddingMode::product,
                kUnitCandidateSortPrecision)) {
        return false;
    }

    flint::Arb absolute;
    flint::Arf upper;
    bool have_key = false;
    for (slong i = 0; i < places; ++i) {
        flint::arb_abs(flint::ArbRef(absolute),
                       flint::ArbConstRef(logs.data() + i));
        flint::arb_get_ubound_arf(
                upper, absolute, kUnitCandidateSortPrecision);
        if (!flint::arf_is_finite(upper)) {
            return false;
        }
        if (!have_key || flint::arf_cmp(upper, out.max_log_upper) > 0) {
            flint::arf_set(out.max_log_upper, upper.raw());
            have_key = true;
        }
    }

    out.original_index = original_index;
    return have_key;
}

bool sort_unit_candidates_by_log_height(
        std::vector<FactoredElement>& candidates,
        EmbeddingContext& embeddings,
        FactoredLogMemo* memo) noexcept {
    if (candidates.size() < 2) {
        return true;
    }

    std::vector<RelationUnitCandidateSortKey> keys(candidates.size());
    std::vector<std::size_t> order(candidates.size());
    for (std::size_t i = 0; i < candidates.size(); ++i) {
        if (!unit_candidate_log_key(keys[i], candidates[i], embeddings,
                                    memo, i)) {
            return false;
        }
        order[i] = i;
    }

    std::sort(order.begin(), order.end(),
              [&](std::size_t left, std::size_t right) noexcept {
                  const int cmp = flint::arf_cmp(keys[left].max_log_upper,
                                                 keys[right].max_log_upper);
                  if (cmp != 0) {
                      return cmp < 0;
                  }
                  return keys[left].original_index <
                         keys[right].original_index;
              });

    std::vector<FactoredElement> sorted;
    sorted.reserve(candidates.size());
    for (std::size_t index : order) {
        sorted.push_back(std::move(candidates[index]));
    }
    candidates.swap(sorted);
    return true;
}

bool torsion_log_bound(flint::Arb& out,
                             slong& log_precision,
                             slong degree) noexcept {
    if (degree <= 0 || log_precision <= 0) {
        return false;
    }

    flint::Arb log_degree;
    flint::Arb term;
    flint::Arb one_plus_term;
    flint::Arb log_bound;
    flint::Arb neg_log_bound;
    flint::Arb log_two;
    flint::Arb ratio;
    flint::Arf upper;
    const ulong degree_ui = static_cast<ulong>(degree);
    const slong input_precision =
            max_slong(log_precision, kTorsionStartPrecision);

    flint::arb_log_ui(log_degree, degree_ui, input_precision);
    flint::arb_div_ui(term, log_degree, 6, input_precision);
    flint::arb_div_ui(term, term, degree_ui, input_precision);
    flint::arb_div_ui(term, term, degree_ui, input_precision);
    flint::arb_add_ui(one_plus_term, term, 1, input_precision);
    flint::arb_log(out, one_plus_term, input_precision);
    if (!flint::arb_is_positive(out)) {
        return false;
    }

    flint::arb_log(log_bound, out, input_precision);
    flint::arb_neg(neg_log_bound, log_bound);
    flint::arb_log_ui(log_two, 2, input_precision);
    flint::arb_div(ratio, neg_log_bound, log_two, input_precision);
    if (!flint::arb_is_positive(ratio)) {
        return false;
    }

    flint::arb_get_ubound_arf(upper, ratio, input_precision);
    if (!flint::arf_is_finite(upper)) {
        return false;
    }
    const double precision_estimate = flint::arf_get_d(upper, ARF_RND_CEIL);
    if (!std::isfinite(precision_estimate) || precision_estimate < 0.0 ||
        precision_estimate >
                static_cast<double>(std::numeric_limits<slong>::max() - 2)) {
        return false;
    }
    log_precision = static_cast<slong>(precision_estimate) + 2;
    if (log_precision < kTorsionStartPrecision) {
        log_precision = kTorsionStartPrecision;
    }
    return true;
}

void torsion_status_from_logs(RelationTorsionStatus& status,
                              const flint::ArbVec& logs,
                              slong r1,
                              const flint::Arb& bound,
                              slong precision) noexcept {
    status = RelationTorsionStatus::inconclusive;
    const slong places = logs.length();
    if (places <= 0) {
        return;
    }
    flint::Arb value;
    flint::Arb difference;
    slong small_places = 0;
    for (slong i = 0; i < places; ++i) {
        flint::arb_abs(flint::ArbRef(value),
                       flint::ArbConstRef(logs.data() + i));
        if (i >= r1) {
            flint::arb_div_ui(value, value, 2, precision);
        }
        if (flint::arb_is_positive(value)) {
            status = RelationTorsionStatus::non_torsion;
            return;
        }
        flint::arb_sub(difference, bound, value, precision);
        if (flint::arb_is_nonnegative(difference.raw())) {
            ++small_places;
        } else {
            status = RelationTorsionStatus::inconclusive;
            return;
        }
    }

    status = small_places == places ? RelationTorsionStatus::torsion
                                    : RelationTorsionStatus::inconclusive;
}

bool unit_candidate_torsion_status(
        RelationTorsionStatus& status,
        RelationUnitExtractionState& extraction_state,
        const FactoredElement& candidate,
        EmbeddingContext& embeddings) noexcept {
    status = RelationTorsionStatus::inconclusive;

    const NumberField* field = embeddings.parent();
    if (field == nullptr || candidate.parent() == nullptr ||
        !candidate.parent()->has_same_data(*field)) {
        return false;
    }

    Signature sig;
    if (embeddings.is_set()) {
        sig = embeddings.signature();
    } else if (!signature(sig, *field)) {
        return false;
    }

    const slong degree = sig.degree();
    const slong places = sig.r1() + sig.r2();
    slong log_precision = extraction_state.torsion_precision;
    flint::Arb bound;
    if (places <= 0 ||
        !torsion_log_bound(bound, log_precision, degree)) {
        return false;
    }

    flint::ArbVec logs(places);
    if (!memoized_factored_log_embedding(
                flint::ArbVecRef(logs), &extraction_state.factored_log_memo,
                candidate, embeddings, LogEmbeddingMode::product,
                log_precision)) {
        return false;
    }
    extraction_state.torsion_precision =
            max_slong(extraction_state.torsion_precision, log_precision);

    torsion_status_from_logs(status, logs, sig.r1(), bound, log_precision);
    return true;
}

bool normalized_log_cutoff_row(flint::ArbMat& out,
                                     slong row,
                                     const FactoredElement& value,
                                     EmbeddingContext& embeddings,
                                     slong precision,
                                     const DiagnosticsContext* diagnostics,
                                     FactoredLogMemo* memo)
        noexcept {
    Signature sig;
    if (embeddings.is_set()) {
        sig = embeddings.signature();
    } else if (embeddings.parent() == nullptr ||
               !signature(sig, *embeddings.parent())) {
        return false;
    }

    const slong places = sig.r1() + sig.r2();
    const slong rank = places - 1;
    if (precision <= 0 || row < 0 ||
        row >= flint::arb_mat_nrows_value(out) ||
        flint::arb_mat_ncols_value(out) != rank || rank <= 0 ||
        value.parent() == nullptr || embeddings.parent() == nullptr ||
        !value.parent()->has_same_data(*embeddings.parent())) {
        return false;
    }

    flint::ArbVec logs(places);
    if (!memoized_factored_log_embedding(
                flint::ArbVecRef(logs), memo, value, embeddings,
                LogEmbeddingMode::product, precision, diagnostics)) {
        return false;
    }

    flint::Arb sum;
    flint::Arb average;
    flint::Arb correction;
    flint::arb_zero(sum);
    for (slong j = 0; j < places; ++j) {
        flint::arb_add(sum, sum, logs.data() + j, precision);
    }
    flint::arb_div_ui(average, sum, static_cast<ulong>(sig.degree()),
                      precision);

    for (slong j = 0; j < rank; ++j) {
        if (j < sig.r1()) {
            flint::arb_set(correction, average);
        } else {
            flint::arb_mul_ui(correction, average, 2, precision);
        }
        ::arb_sub(arb_mat_entry(out.raw(), row, j),
                  logs.data() + j, correction.raw(), precision);
    }
    return true;
}

bool normalized_log_cutoff_matrix(
        flint::ArbMat& out,
        const std::vector<FactoredElement>& values,
        EmbeddingContext& embeddings,
        slong precision,
        const DiagnosticsContext* diagnostics,
        FactoredLogMemo* memo) noexcept {
    if (flint::arb_mat_nrows_value(out) !=
                static_cast<slong>(values.size()) ||
        precision <= 0) {
        return false;
    }
    for (slong i = 0; i < static_cast<slong>(values.size()); ++i) {
        if (!normalized_log_cutoff_row(
                    out, i, values[static_cast<std::size_t>(i)],
                    embeddings, precision, diagnostics, memo)) {
            return false;
        }
    }
    return true;
}

bool unit_log_cutoff_matrix(
        flint::ArbMat& out,
        const std::vector<FactoredElement>& units,
        EmbeddingContext& embeddings,
        slong precision,
        const DiagnosticsContext* diagnostics,
        FactoredLogMemo* memo) noexcept {
    const slong rank = static_cast<slong>(units.size());
    slong places = 0;
    if (rank <= 0 || precision <= 0 ||
        !compact_places(places, embeddings) || places != rank + 1 ||
        flint::arb_mat_nrows_value(out) != rank ||
        flint::arb_mat_ncols_value(out) != rank) {
        return false;
    }

    // reference reduce_mod_units inverts _conj_log_mat_cutoff(U.units, p), which
    // uses the first r raw conjugate-log columns.  Only the value rows are
    // normalized by _conj_arb_log_matrix_normalise_cutoff.
    flint::ArbVec logs(places);
    for (slong i = 0; i < rank; ++i) {
        if (!memoized_factored_log_embedding(
                    flint::ArbVecRef(logs), memo,
                    units[static_cast<std::size_t>(i)], embeddings,
                    LogEmbeddingMode::product, precision, diagnostics)) {
            return false;
        }
        for (slong j = 0; j < rank; ++j) {
            arb_set(arb_mat_entry(out.raw(), i, j), logs.data() + j);
        }
    }
    return true;
}

bool copy_unit_generators(std::vector<FactoredElement>& out,
                                const OrderUnitGroup& group) noexcept {
    const Order* order = group.parent();
    const NumberField* field = order == nullptr ? nullptr : order->parent();
    const slong rank = group.free_rank();
    if (!group.is_set() || field == nullptr || rank <= 0) {
        return false;
    }

    out.clear();
    out.reserve(static_cast<std::size_t>(rank));
    for (slong i = 0; i < rank; ++i) {
        out.emplace_back(*field);
        if (!group.free_generator(out.back(), i)) {
            return false;
        }
    }
    return true;
}

bool round_arb_to_nearest_fmpz(flint::FmpzRef out,
                                     const arb_struct* value,
                                     slong precision) noexcept {
    if (value == nullptr || precision <= 0) {
        return false;
    }

    flint::Arf midpoint;
    flint::arf_set(midpoint, arb_midref(value));
    if (!flint::arf_is_finite(midpoint)) {
        return false;
    }
    flint::arf_get_fmpz(out, midpoint, ARF_RND_NEAR);

    flint::Arb rounded;
    flint::Arb difference;
    flint::Arb absolute;
    flint::Arb half;
    flint::arb_set_fmpz(rounded, flint::FmpzConstRef(out.raw()));
    flint::arb_sub(difference, value, rounded, precision);
    flint::arb_abs(absolute, difference);
    flint::arb_set_ui(half, 1);
    flint::arb_div_ui(half, half, 2, precision);
    return flint::arb_lt(absolute, half);
}

// Approximate rounding of an Arb ball to an integer, porting the reference
// approximate rounding (docs/reference/algorithms_and_sources.rst).  With
// upper = ceil(upper bound) and lower = floor(lower bound) it forms
// lower - upper and compares that with sqrt(|value|).  Since lower <= upper
// the difference is never positive, so the comparison never rejects: a wide
// ball rounds to div(upper + lower, 2).  This sign is faithful to the
// reference and is kept because the published unit basis depends on it.
//
// Intentional deviation: the reference has no finiteness test, while Silex
// fails here for a non-finite input and for a non-finite sqrt(|value|).
// arb_abs keeps the radius, and arb_sqrt returns an indeterminate ball when
// that |value| ball contains negative numbers, so rounding fails for a ball
// with 0 strictly inside it, for example 0 +/- 1/2, where the reference
// returns 0.  An exact 0, or a ball such as 1/2 +/- 1/2 whose endpoint is 0,
// still rounds.
bool round_arb_approx_fmpz(flint::FmpzRef out,
                                 const arb_struct* value,
                                 slong precision) noexcept {
    if (value == nullptr || precision <= 0 || !arb_is_finite(value)) {
        return false;
    }

    flint::Arf upper_bound;
    flint::Arf lower_bound;
    flint::Fmpz upper;
    flint::Fmpz lower;
    arb_get_ubound_arf(upper_bound.raw(), value, precision);
    arb_get_lbound_arf(lower_bound.raw(), value, precision);
    if (!flint::arf_is_finite(upper_bound) ||
        !flint::arf_is_finite(lower_bound)) {
        return false;
    }
    flint::arf_get_fmpz(upper, upper_bound, ARF_RND_CEIL);
    flint::arf_get_fmpz(lower, lower_bound, ARF_RND_FLOOR);

    flint::Fmpz source_width;
    fmpz_sub(source_width.raw(), lower.raw(), upper.raw());
    flint::Arb width;
    flint::Arb absolute;
    flint::Arb allowed;
    arb_set_fmpz(width.raw(), source_width.raw());
    arb_abs(absolute.raw(), value);
    arb_sqrt(allowed.raw(), absolute.raw(), precision);
    if (!arb_is_finite(allowed.raw()) ||
        arb_gt(width.raw(), allowed.raw())) {
        return false;
    }

    flint::Fmpz sum;
    fmpz_add(sum.raw(), upper.raw(), lower.raw());
    fmpz_tdiv_q_2exp(out.raw(), sum.raw(), 1);
    return true;
}

// True when `value` is finite with radius at most 0.1, the radius up to which
// the reference rounding of an Arb ball, Nemo
// Base.round(::Type{ZZRingElem}, ::ArbFieldElem), rounds a ball to the integer
// nearest its midpoint (docs/reference/algorithms_and_sources.rst).
bool arb_is_narrow(const arb_struct* value) noexcept {
    if (value == nullptr || !arb_is_finite(value)) {
        return false;
    }
    flint::Arf radius;
    arf_set_mag(radius.raw(), arb_radref(value));
    arf_mul_ui(radius.raw(), radius.raw(), 10, ARF_PREC_EXACT, ARF_RND_DOWN);
    return arf_cmp_si(radius.raw(), 1) <= 0;
}

// True when `value` has radius at most 0.1 and contains a half-integer
// n + 1/2.  Then no rounding of `value` to a nearest integer can be
// certified.  The ball holds an exact tie, or a near-tie that a higher
// precision would move off the half-integer.
bool arb_is_narrow_half_integer_tie(const arb_struct* value) noexcept {
    if (!arb_is_narrow(value)) {
        return false;
    }

    // With radius at most 0.1, 2 * value spans less than one, so the only
    // integer it can contain is the one nearest its midpoint.
    flint::Arb doubled;
    arb_mul_2exp_si(doubled.raw(), value, 1);
    flint::Fmpz nearest;
    ::arf_get_fmpz(nearest.raw(), arb_midref(doubled.raw()), ARF_RND_NEAR);
    return fmpz_is_odd(nearest.raw()) != 0 &&
           arb_contains_fmpz(doubled.raw(), nearest.raw()) != 0;
}

slong next_precision_bucket(slong precision) noexcept {
    if (precision <= 0) {
        return precision;
    }

    slong bucket = 1;
    while (bucket <= precision) {
        if (bucket > std::numeric_limits<slong>::max() / 2) {
            return bucket;
        }
        bucket *= 2;
    }
    return bucket;
}

enum class UnitReductionPrecisionEventKind {
    start,
    selected,
    inverse_work,
    inverse_hit,
};

void profile_reduce_precision(
        const DiagnosticsContext* diagnostics,
        UnitReductionPrecisionEventKind kind,
        slong precision) noexcept {
    if (kind == UnitReductionPrecisionEventKind::start) {
        if (precision <= 32) {
            SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                                "unit_group.reduce_mod_units.precision.start.le32");
        } else if (precision <= 64) {
            SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                                "unit_group.reduce_mod_units.precision.start.le64");
        } else if (precision <= 128) {
            SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                                "unit_group.reduce_mod_units.precision.start.le128");
        } else if (precision <= 256) {
            SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                                "unit_group.reduce_mod_units.precision.start.le256");
        } else if (precision <= 512) {
            SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                                "unit_group.reduce_mod_units.precision.start.le512");
        } else {
            SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                                "unit_group.reduce_mod_units.precision.start.gt512");
        }
        return;
    }

    if (kind == UnitReductionPrecisionEventKind::selected) {
        if (precision <= 32) {
            SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                                "unit_group.reduce_mod_units.precision.selected.le32");
        } else if (precision <= 64) {
            SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                                "unit_group.reduce_mod_units.precision.selected.le64");
        } else if (precision <= 128) {
            SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                                "unit_group.reduce_mod_units.precision.selected.le128");
        } else if (precision <= 256) {
            SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                                "unit_group.reduce_mod_units.precision.selected.le256");
        } else if (precision <= 512) {
            SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                                "unit_group.reduce_mod_units.precision.selected.le512");
        } else {
            SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                                "unit_group.reduce_mod_units.precision.selected.gt512");
        }
        return;
    }

    if (kind == UnitReductionPrecisionEventKind::inverse_work) {
        if (precision <= 32) {
            SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                                "unit_group.reduce_mod_units.precision.inverse_work.le32");
        } else if (precision <= 64) {
            SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                                "unit_group.reduce_mod_units.precision.inverse_work.le64");
        } else if (precision <= 128) {
            SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                                "unit_group.reduce_mod_units.precision.inverse_work.le128");
        } else if (precision <= 256) {
            SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                                "unit_group.reduce_mod_units.precision.inverse_work.le256");
        } else if (precision <= 512) {
            SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                                "unit_group.reduce_mod_units.precision.inverse_work.le512");
        } else {
            SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                                "unit_group.reduce_mod_units.precision.inverse_work.gt512");
        }
        return;
    }

    if (precision <= 32) {
        SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                            "unit_group.reduce_mod_units.precision.inverse_hit.le32");
    } else if (precision <= 64) {
        SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                            "unit_group.reduce_mod_units.precision.inverse_hit.le64");
    } else if (precision <= 128) {
        SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                            "unit_group.reduce_mod_units.precision.inverse_hit.le128");
    } else if (precision <= 256) {
        SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                            "unit_group.reduce_mod_units.precision.inverse_hit.le256");
    } else if (precision <= 512) {
        SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                            "unit_group.reduce_mod_units.precision.inverse_hit.le512");
    } else {
        SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                            "unit_group.reduce_mod_units.precision.inverse_hit.gt512");
    }
}

void profile_reduce_stored_precision(
        const DiagnosticsContext* diagnostics,
        slong precision) noexcept {
    if (precision <= 16) {
        SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                            "unit_group.reduce_stored_units.precision.le16");
    } else if (precision <= 32) {
        SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                            "unit_group.reduce_stored_units.precision.le32");
    } else if (precision <= 64) {
        SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                            "unit_group.reduce_stored_units.precision.le64");
    } else if (precision <= 128) {
        SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                            "unit_group.reduce_stored_units.precision.le128");
    } else if (precision <= 256) {
        SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                            "unit_group.reduce_stored_units.precision.le256");
    } else {
        SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                            "unit_group.reduce_stored_units.precision.gt256");
    }
}

bool reduce_mod_units_start_precision(
        slong& out,
        const std::vector<FactoredElement>& values,
        const OrderUnitGroup& group,
        EmbeddingContext& embeddings,
        slong start_precision,
        FactoredLogMemo* memo) noexcept {
    const DiagnosticsContext* diagnostics = group.diagnostics();
    out = start_precision;
    profile_reduce_precision(
            diagnostics, UnitReductionPrecisionEventKind::start,
            start_precision);
    const slong rank = group.free_rank();
    if (values.empty() || rank <= 0) {
        return true;
    }

    flint::Arb regulator;
    if (!group.regulator(flint::ArbRef(regulator)) ||
        !flint::arb_is_finite(regulator) ||
        !flint::arb_is_positive(regulator)) {
        return true;
    }

    flint::ArbMat value_logs(static_cast<slong>(values.size()), rank);
    {
        SILEX_PROFILE_SCOPE(
                diagnostics, DiagnosticsModule::unit_group,
                "unit_group.reduce_mod_units.start_value_log_matrix");
        if (!normalized_log_cutoff_matrix(
                    value_logs, values, embeddings, start_precision,
                    diagnostics, memo)) {
            return false;
        }
    }

    flint::Arb max_norm;
    flint::Arb row_sum;
    flint::Arb square;
    flint::Arb row_norm;
    bool have_norm = false;
    for (slong i = 0; i < static_cast<slong>(values.size()); ++i) {
        flint::arb_zero(row_sum);
        for (slong j = 0; j < rank; ++j) {
            arb_mul(square.raw(), arb_mat_entry(value_logs.raw(), i, j),
                    arb_mat_entry(value_logs.raw(), i, j), start_precision);
            flint::arb_add(row_sum, row_sum, square, start_precision);
        }
        arb_sqrt(row_norm.raw(), row_sum.raw(), start_precision);
        if (!have_norm) {
            flint::arb_set(max_norm, row_norm);
            have_norm = true;
        } else {
            arb_max(max_norm.raw(), max_norm.raw(), row_norm.raw(),
                    start_precision);
        }
    }
    if (!have_norm) {
        return true;
    }

    flint::Arb regulator_root;
    flint::Arb bound;
    arb_root_ui(regulator_root.raw(), regulator.raw(),
                static_cast<ulong>(rank), start_precision);
    arb_div(bound.raw(), max_norm.raw(), regulator_root.raw(),
            start_precision);
    if (!arb_is_finite(bound.raw())) {
        return true;
    }

    const slong bits = arb_bits(bound.raw());
    if (bits > out) {
        out = bits;
    }
    out = next_precision_bucket(out);
    profile_reduce_precision(
            diagnostics, UnitReductionPrecisionEventKind::selected, out);
    return out > 0;
}

bool coordinate_rows_stop_at_half_integer_tie(const flint::ArbMat& rows,
                                              slong precision) noexcept {
    // A wide coordinate ball that defeats the approximate rounding, such as
    // a small nonzero coordinate whose ball still contains 0, may round at a
    // higher precision, so only narrow balls may block the rounding here.
    const slong len = arb_mat_nrows(rows.raw());
    const slong rank = arb_mat_ncols(rows.raw());
    bool tie = false;
    flint::Fmpz rounded;
    for (slong i = 0; i < len; ++i) {
        for (slong j = 0; j < rank; ++j) {
            const arb_struct* entry = arb_mat_entry(rows.raw(), i, j);
            if (arb_is_narrow_half_integer_tie(entry)) {
                tie = true;
            }
            if (!round_arb_approx_fmpz(flint::FmpzRef(rounded), entry,
                                       precision) &&
                !arb_is_narrow(entry)) {
                return false;
            }
        }
    }
    return tie;
}

bool reduction_coordinates(flint::FmpzMat& out,
                                 const std::vector<FactoredElement>& values,
                                 const OrderUnitGroup& group,
                                 EmbeddingContext& embeddings,
                                 bool& exact,
                                 bool& half_integer_tie,
                                 slong precision,
                                 const flint::ArbMat* unit_log_inverse,
                                 FactoredLogMemo* memo)
        noexcept {
    exact = false;
    half_integer_tie = false;
    const slong len = static_cast<slong>(values.size());
    const slong rank = group.free_rank();
    if (len < 0 || rank <= 0 ||
        flint::fmpz_mat_nrows(flint::FmpzMatRef(out)) != len ||
        flint::fmpz_mat_ncols(flint::FmpzMatRef(out)) != rank ||
        precision <= 0) {
        return false;
    }

    flint::ArbMat value_logs(len, rank);
    const DiagnosticsContext* diagnostics = group.diagnostics();
    {
        SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::unit_group,
                            "unit_group.reduce_mod_units.value_log_matrix");
        if (!normalized_log_cutoff_matrix(
                    value_logs, values, embeddings, precision, diagnostics,
                    memo)) {
            return false;
        }
    }

    flint::ArbMat coordinate_rows(len, rank);
    if (unit_log_inverse != nullptr) {
        if (flint::arb_mat_nrows_value(*unit_log_inverse) != rank ||
            flint::arb_mat_ncols_value(*unit_log_inverse) != rank) {
            return false;
        }
        arb_mat_mul(coordinate_rows.raw(), value_logs.raw(),
                    unit_log_inverse->raw(), precision);
    } else {
        std::vector<FactoredElement> units;
        if (!copy_unit_generators(units, group)) {
            return false;
        }

        flint::ArbMat unit_logs(rank, rank);
        flint::ArbMat system(rank, rank);
        {
            SILEX_PROFILE_SCOPE(
                    diagnostics, DiagnosticsModule::unit_group,
                    "unit_group.reduce_mod_units.fallback_unit_log_matrix");
            if (!unit_log_cutoff_matrix(
                        unit_logs, units, embeddings, precision,
                        diagnostics, memo)) {
                return false;
            }
        }
        arb_mat_transpose(system.raw(), unit_logs.raw());

        flint::ArbMat rhs(rank, 1);
        flint::ArbMat coordinates(rank, 1);
        for (slong i = 0; i < len; ++i) {
            for (slong j = 0; j < rank; ++j) {
                arb_set(arb_mat_entry(rhs.raw(), j, 0),
                        arb_mat_entry(value_logs.raw(), i, j));
            }
            if (!arb_mat_solve(coordinates.raw(), system.raw(), rhs.raw(),
                               precision)) {
                return false;
            }
            for (slong j = 0; j < rank; ++j) {
                arb_set(arb_mat_entry(coordinate_rows.raw(), i, j),
                        arb_mat_entry(coordinates.raw(), j, 0));
            }
        }
    }

    flint::FmpzMat candidate(len, rank);
    bool exact_rounding = true;
    for (slong i = 0; exact_rounding && i < len; ++i) {
        for (slong j = 0; j < rank; ++j) {
            exact_rounding = round_arb_to_nearest_fmpz(
                    flint::fmpz_mat_entry(candidate, i, j),
                    arb_mat_entry(coordinate_rows.raw(), i, j), precision);
            if (!exact_rounding) {
                break;
            }
        }
    }
    // Intentional deviation from the reference Clgp/Map.jl:reduce_mod_units
    // (v0.38.6): when exact rounding fails, the reference computes
    // round_approx, doubles the precision and takes an unconditional
    // continue, so the approximate coefficients are never applied.  Silex
    // returns them (exact = false) and the caller applies them and retries
    // at the same precision (up to kReduceModUnitsApproximateRetries
    // times).  Callers also reduce relation generators and
    // unit candidates, so the argument is not about a unit basis only: each
    // output is its input times an exact product of the current unit
    // generators, hence the same principal ideal and, with the current units,
    // the same group.  Correctness does not depend on which coefficients are
    // applied; the published generators can differ from the reference's.
    // Kept by decision so published outputs stay stable
    // (docs/development/source_fidelity.rst).
    if (!exact_rounding) {
        for (slong i = 0; i < len; ++i) {
            for (slong j = 0; j < rank; ++j) {
                if (!round_arb_approx_fmpz(
                            flint::fmpz_mat_entry(candidate, i, j),
                            arb_mat_entry(coordinate_rows.raw(), i, j),
                            precision)) {
                    half_integer_tie =
                            coordinate_rows_stop_at_half_integer_tie(
                                    coordinate_rows, precision);
                    return false;
                }
            }
        }
    }

    exact = exact_rounding;
    out = std::move(candidate);
    return true;
}

bool fmpz_matrix_is_zero(const flint::FmpzMat& matrix) noexcept {
    const slong rows = flint::fmpz_mat_nrows(matrix);
    const slong cols = flint::fmpz_mat_ncols(matrix);
    for (slong i = 0; i < rows; ++i) {
        for (slong j = 0; j < cols; ++j) {
            if (!flint::fmpz_is_zero(flint::fmpz_mat_entry(matrix, i, j))) {
                return false;
            }
        }
    }
    return true;
}

namespace {

// One factor of a reduced value before it is stored: factor `index` of
// `source` with exponent `exponent`, and that factor's screen hash and
// origin.
struct PendingUnitFactor {
    const FactoredElement* source = nullptr;
    std::size_t index = 0;
    slong exponent = 0;
    std::uint64_t hash = 0;
    std::uint64_t origin = 0;
};

// Stores in `out` (empty on entry) the factors of `pending` with equal
// factors merged: one entry per distinct factor, in order of first
// occurrence, holding that first occurrence (with its origin and screen
// hash) and the sum of the exponents of its equal entries; a factor whose
// exponents cancel is left out.  Factors are equal as in the factored log
// embedding's merge (src/factored_element/factored_element.cpp,
// distinct_factor_indices): equal screen hash, then equal origin or
// Element::equal.  The log sum takes one term per distinct factor with a
// nonzero merged exponent, in order of first occurrence, so the merged list
// gives the same terms in the same order with the same exponents.
//
// Sets `merged` false, with `out` unchanged, when an exponent sum does not
// fit an slong, every exponent cancels, or the bucket count guard trips; the caller then stores `pending`
// as it is.  False when a factor cannot be stored.
bool push_merged_unit_factors(FactoredElement& out,
                              bool& merged,
                              std::vector<PendingUnitFactor>& pending)
        noexcept {
    merged = false;
    const std::size_t count = pending.size();
    std::size_t buckets = 1;
    while (buckets < 2 * count) {
        if (buckets > std::numeric_limits<std::size_t>::max() / 4) {
            return true;
        }
        buckets *= 2;
    }
    constexpr std::size_t empty = std::numeric_limits<std::size_t>::max();
    std::vector<std::size_t> table(buckets, empty);
    std::vector<std::size_t> first;
    std::vector<slong> sums;
    for (std::size_t i = 0; i < count; ++i) {
        PendingUnitFactor& entry = pending[i];
        entry.hash = FactoredElementAccess::factor_hash(*entry.source,
                                                        entry.index);
        entry.origin = FactoredElementAccess::factor_origin(*entry.source,
                                                            entry.index);
        std::size_t slot =
                static_cast<std::size_t>(entry.hash) & (buckets - 1);
        for (;;) {
            const std::size_t distinct = table[slot];
            if (distinct == empty) {
                table[slot] = first.size();
                first.push_back(i);
                sums.push_back(entry.exponent);
                break;
            }
            const PendingUnitFactor& held = pending[first[distinct]];
            if (held.hash == entry.hash &&
                (held.origin == entry.origin ||
                 held.source->factors()[held.index].factor.equal(
                         entry.source->factors()[entry.index].factor))) {
                const slong sum = sums[distinct];
                const slong add = entry.exponent;
                if ((add > 0 &&
                     sum > std::numeric_limits<slong>::max() - add) ||
                    (add < 0 &&
                     sum < std::numeric_limits<slong>::min() - add)) {
                    return true;
                }
                sums[distinct] = sum + add;
                break;
            }
            slot = (slot + 1) & (buckets - 1);
        }
    }

    std::size_t terms = 0;
    for (const slong sum : sums) {
        if (sum != 0) {
            ++terms;
        }
    }
    if (terms == 0) {
        return true;
    }
    for (std::size_t d = 0; d < first.size(); ++d) {
        if (sums[d] == 0) {
            continue;
        }
        const PendingUnitFactor& entry = pending[first[d]];
        if (!FactoredElementAccess::push_factor(out, *entry.source,
                                                entry.index, sums[d])) {
            return false;
        }
    }
    merged = true;
    return true;
}

// Row `row` of apply_unit_reduction when a scaled generator exponent does
// not fit an slong: stores in `out` (empty on entry) input * prod_j
// g_j^(-c_j), c_j = coefficients[row, j], with equal factors merged as in
// push_merged_unit_factors (one entry per distinct factor, in order of first
// occurrence over the input's factors and then those of g_0, g_1, ...,
// holding that first occurrence and the sum of the exponents of its equal
// entries; a factor whose exponents cancel is left out, so an empty `out`
// is the value 1).  The scaled exponents and their sums are fmpz, as the
// reference forms this product with exponents of any size (Clgp/Map.jl
// reduce_mod_units multiplies FacElem values, whose exponents are
// ZZRingElem; Misc/FactoredElem.jl).  Sets `fits` false, with `out`
// unchanged, when a merged exponent does not fit an slong (a
// FactoredElement cannot hold that value) or the bucket count would
// overflow.  The caller has checked that every -c_j fits an slong.  False
// when a generator or factor cannot be loaded or stored.
bool push_wide_reduced_unit_factors(FactoredElement& out,
                                    bool& fits,
                                    const FactoredElement& input,
                                    std::vector<FactoredElement>& generators,
                                    std::vector<bool>& generator_loaded,
                                    const OrderUnitGroup& group,
                                    const flint::FmpzMat& coefficients,
                                    slong row) noexcept {
    fits = false;
    std::vector<PendingUnitFactor> pending;
    std::vector<flint::Fmpz> exponents;
    const std::size_t input_length = input.factors().size();
    for (std::size_t k = 0; k < input_length; ++k) {
        pending.push_back(PendingUnitFactor{&input, k, 0, 0, 0});
        exponents.emplace_back();
        ::fmpz_set_si(exponents.back().raw(), input.factors()[k].exponent);
    }
    const slong rank = static_cast<slong>(generators.size());
    for (slong j = 0; j < rank; ++j) {
        const flint::FmpzConstRef coefficient =
                flint::fmpz_mat_entry(coefficients, row, j);
        if (flint::fmpz_is_zero(coefficient)) {
            continue;
        }
        const std::size_t index = static_cast<std::size_t>(j);
        if (!generator_loaded[index]) {
            if (!group.free_generator(generators[index], j)) {
                return false;
            }
            generator_loaded[index] = true;
        }
        const FactoredElement& generator = generators[index];
        const auto generator_entries = generator.factors();
        for (std::size_t k = 0; k < generator_entries.size(); ++k) {
            if (generator_entries[k].exponent == 0) {
                continue;
            }
            pending.push_back(PendingUnitFactor{&generator, k, 0, 0, 0});
            exponents.emplace_back();
            ::fmpz_mul_si(exponents.back().raw(), coefficient.raw(),
                        generator_entries[k].exponent);
            ::fmpz_neg(exponents.back().raw(), exponents.back().raw());
        }
    }

    const std::size_t count = pending.size();
    std::size_t buckets = 1;
    while (buckets < 2 * count) {
        if (buckets > std::numeric_limits<std::size_t>::max() / 4) {
            return true;
        }
        buckets *= 2;
    }
    constexpr std::size_t empty = std::numeric_limits<std::size_t>::max();
    std::vector<std::size_t> table(buckets, empty);
    std::vector<std::size_t> first;
    std::vector<flint::Fmpz> sums;
    for (std::size_t i = 0; i < count; ++i) {
        PendingUnitFactor& entry = pending[i];
        entry.hash = FactoredElementAccess::factor_hash(*entry.source,
                                                        entry.index);
        entry.origin = FactoredElementAccess::factor_origin(*entry.source,
                                                            entry.index);
        std::size_t slot =
                static_cast<std::size_t>(entry.hash) & (buckets - 1);
        for (;;) {
            const std::size_t distinct = table[slot];
            if (distinct == empty) {
                table[slot] = first.size();
                first.push_back(i);
                sums.emplace_back();
                ::fmpz_set(sums.back().raw(), exponents[i].raw());
                break;
            }
            const PendingUnitFactor& held = pending[first[distinct]];
            if (held.hash == entry.hash &&
                (held.origin == entry.origin ||
                 held.source->factors()[held.index].factor.equal(
                         entry.source->factors()[entry.index].factor))) {
                ::fmpz_add(sums[distinct].raw(), sums[distinct].raw(),
                         exponents[i].raw());
                break;
            }
            slot = (slot + 1) & (buckets - 1);
        }
    }

    for (const flint::Fmpz& sum : sums) {
        if (::fmpz_fits_si(sum.raw()) == 0) {
            return true;
        }
    }
    for (std::size_t d = 0; d < first.size(); ++d) {
        if (::fmpz_is_zero(sums[d].raw()) != 0) {
            continue;
        }
        const PendingUnitFactor& entry = pending[first[d]];
        const slong exponent = ::fmpz_get_si(sums[d].raw());
        if (!FactoredElementAccess::push_factor(out, *entry.source,
                                                entry.index, exponent)) {
            return false;
        }
    }
    fits = true;
    return true;
}

}  // namespace

bool apply_unit_reduction(std::vector<FactoredElement>& values,
                          const OrderUnitGroup& group,
                          const flint::FmpzMat& coefficients,
                          bool* unchanged) noexcept {
    if (unchanged != nullptr) {
        *unchanged = false;
    }
    const Order* order = group.parent();
    const NumberField* field = order == nullptr ? nullptr : order->parent();
    const slong len = static_cast<slong>(values.size());
    const slong rank = group.free_rank();
    if (!group.is_set() || field == nullptr || rank <= 0 ||
        flint::fmpz_mat_nrows(coefficients) != len ||
        flint::fmpz_mat_ncols(coefficients) != rank) {
        return false;
    }

    // value_i * prod_j g_j^(-c_ij).  The factors of value_i and of each g_j
    // with c_ij != 0, the latter with exponents scaled by -c_ij, are
    // collected in that order, the order in which free_generator, pow_si,
    // multiply and set would concatenate them, and equal factors are then
    // merged (push_merged_unit_factors).  The generators of a relation unit
    // group are long products of a few distinct relation elements, so the
    // concatenated list repeats them many times; the merged list holds each
    // once, as the reference's reduce_mod_units does by multiplying
    // FacElem values (Clgp/Map.jl, Misc/FactoredElem.jl mul!; the order of
    // first occurrence is ours), and its log embedding takes the same
    // terms.  A row with c_i = 0 keeps value_i's list.  When the merge does
    // not apply (an exponent sum past slong, or everything cancels), the
    // concatenated list is stored.  When a scaled exponent c_ij * e does not
    // fit an slong, where the concatenating path (pow_si) fails, the row is
    // the same merged product formed with fmpz exponents
    // (push_wide_reduced_unit_factors), as the reference's exponents have
    // any size.
    //
    // When some -c_ij is past slong, Silex does not form the reduced
    // product, and a merged exponent past slong cannot be held in a
    // FactoredElement; either returns true with `values` unchanged and
    // *unchanged set.  Intentional deviation: the reference's exponents have
    // any size, so it always stores the reduced values; here each value
    // keeps its own factorization, which is the same unit, only not reduced
    // modulo the group.  False when a generator or factor cannot be copied
    // or stored.  Each generator is copied once, on first use.
    std::vector<FactoredElement> generators;
    generators.reserve(static_cast<std::size_t>(rank));
    for (slong j = 0; j < rank; ++j) {
        generators.emplace_back(*field);
    }
    std::vector<bool> generator_loaded(static_cast<std::size_t>(rank), false);

    std::vector<FactoredElement> reduced;
    reduced.reserve(values.size());
    std::vector<PendingUnitFactor> pending;
    flint::Fmpz scaled;
    for (slong i = 0; i < len; ++i) {
        const FactoredElement& input = values[static_cast<std::size_t>(i)];
        pending.clear();
        const std::size_t input_length = input.factors().size();
        for (std::size_t k = 0; k < input_length; ++k) {
            pending.push_back(PendingUnitFactor{
                    &input, k, input.factors()[k].exponent, 0, 0});
        }
        bool wide = false;
        for (slong j = 0; !wide && j < rank; ++j) {
            const flint::FmpzConstRef coefficient =
                    flint::fmpz_mat_entry(coefficients, i, j);
            if (flint::fmpz_is_zero(coefficient)) {
                continue;
            }

            flint::Fmpz exponent;
            flint::fmpz_neg(flint::FmpzRef(exponent), coefficient);
            if (!flint::fmpz_fits_si(flint::FmpzConstRef(exponent))) {
                if (unchanged != nullptr) {
                    *unchanged = true;
                }
                return true;
            }

            const std::size_t index = static_cast<std::size_t>(j);
            if (!generator_loaded[index]) {
                if (!group.free_generator(generators[index], j)) {
                    return false;
                }
                generator_loaded[index] = true;
            }
            const FactoredElement& generator = generators[index];
            const auto generator_entries = generator.factors();
            for (std::size_t k = 0; k < generator_entries.size(); ++k) {
                flint::fmpz_set_si(flint::FmpzRef(scaled),
                                   generator_entries[k].exponent);
                flint::fmpz_mul(flint::FmpzRef(scaled),
                                flint::FmpzConstRef(scaled),
                                flint::FmpzConstRef(exponent));
                if (!flint::fmpz_fits_si(flint::FmpzConstRef(scaled))) {
                    wide = true;
                    break;
                }
                const slong factor_exponent =
                        flint::fmpz_get_si(flint::FmpzConstRef(scaled));
                if (factor_exponent != 0) {
                    pending.push_back(PendingUnitFactor{
                            &generator, k, factor_exponent, 0, 0});
                }
            }
        }

        reduced.emplace_back(*field);
        FactoredElement& value = reduced.back();
        if (wide) {
            // A scaled exponent past slong: the rest of row i keeps the
            // -c_ij exit above, then the row is formed with fmpz exponents.
            bool fits = true;
            for (slong j = 0; fits && j < rank; ++j) {
                flint::Fmpz exponent;
                flint::fmpz_neg(flint::FmpzRef(exponent),
                                flint::fmpz_mat_entry(coefficients, i, j));
                fits = flint::fmpz_fits_si(flint::FmpzConstRef(exponent));
            }
            if (fits &&
                !push_wide_reduced_unit_factors(value, fits, input,
                                                generators, generator_loaded,
                                                group, coefficients, i)) {
                return false;
            }
            if (!fits) {
                if (unchanged != nullptr) {
                    *unchanged = true;
                }
                return true;
            }
            continue;
        }
        if (pending.size() == input_length) {
            // No generator factor: value_i unchanged (its list is shared).
            if (!value.set(input)) {
                return false;
            }
            continue;
        }
        bool merged = false;
        if (!push_merged_unit_factors(value, merged, pending)) {
            return false;
        }
        if (merged) {
            continue;
        }
        // push_factor keeps each factor's origin and screen hash, so the
        // log of the reduced value hashes and matches it cheaply.
        if (!value.set(input)) {
            return false;
        }
        for (std::size_t k = input_length; k < pending.size(); ++k) {
            const PendingUnitFactor& entry = pending[k];
            if (!FactoredElementAccess::push_factor(value, *entry.source,
                                                    entry.index,
                                                    entry.exponent)) {
                return false;
            }
        }
    }

    values = std::move(reduced);
    return true;
}

bool scaled_log_matrix(flint::FmpzMat& out,
                             const std::vector<FactoredElement>& units,
                             EmbeddingContext& embeddings,
                             slong& precision,
                             FactoredLogMemo* memo) noexcept {
    if (precision <= 0 || units.empty() ||
        embeddings.parent() == nullptr) {
        return false;
    }

    slong places = 0;
    if (!compact_places(places, embeddings) ||
        flint::fmpz_mat_nrows(out) != static_cast<slong>(units.size()) ||
        flint::fmpz_mat_ncols(out) != places) {
        return false;
    }

    for (;;) {
        bool too_low = false;
        for (slong i = 0; i < static_cast<slong>(units.size()); ++i) {
            flint::ArbVec logs(places);
            if (!memoized_factored_log_embedding(
                        flint::ArbVecRef(logs), memo,
                        units[static_cast<std::size_t>(i)], embeddings,
                        LogEmbeddingMode::product, precision)) {
                return false;
            }
            for (slong j = 0; j < places; ++j) {
                if (mag_get_d(arb_radref(logs.data() + j)) > 1.0e-9) {
                    too_low = true;
                    break;
                }
                arf_get_fmpz_fixed_si(
                        flint::fmpz_mat_entry(out, i, j).raw(),
                        arb_midref(logs.data() + j), -precision);
            }
            if (too_low) {
                break;
            }
        }
        if (!too_low) {
            return true;
        }
        if (precision > (WORD(1) << 29)) {
            return false;
        }
        precision *= 2;
    }
}

bool row_norm_product_bits(flint_bitcnt_t& out,
                                 const flint::FmpzMat& matrix) noexcept {
    const slong rows = flint::fmpz_mat_nrows(matrix);
    const slong cols = flint::fmpz_mat_ncols(matrix);
    flint::Fmpz product;
    flint::Fmpz norm;
    flint::fmpz_one(flint::FmpzRef(product));
    for (slong i = 0; i < rows; ++i) {
        flint::fmpz_zero(flint::FmpzRef(norm));
        for (slong j = 0; j < cols; ++j) {
            const flint::FmpzConstRef entry =
                    flint::fmpz_mat_entry(matrix, i, j);
            flint::fmpz_addmul(flint::FmpzRef(norm), entry, entry);
        }
        flint::fmpz_mul(flint::FmpzRef(product),
                        flint::FmpzConstRef(product),
                        flint::FmpzConstRef(norm));
    }
    out = fmpz_bits(product.raw());
    return true;
}

void profile_unit_lll_backend(const DiagnosticsContext* diagnostics,
                                    const char* label) noexcept {
    (void)label;
    SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group, label);
}

bool unit_transform_is_unimodular(
        const flint::FmpzMat& transform) noexcept {
    if (flint::fmpz_mat_nrows(transform) !=
        flint::fmpz_mat_ncols(transform)) {
        return false;
    }
    flint::Fmpz det;
    flint::fmpz_mat_det(flint::FmpzRef(det),
                        flint::FmpzMatConstRef(transform));
    return flint::fmpz_is_pm1(flint::FmpzConstRef(det));
}

bool unit_transform_matches_scaled(
        const flint::FmpzMat& transform,
        const flint::FmpzMat& scaled,
        const flint::FmpzMat& reduced) noexcept {
    if (flint::fmpz_mat_nrows(transform) !=
                flint::fmpz_mat_nrows(scaled) ||
        flint::fmpz_mat_ncols(transform) !=
                flint::fmpz_mat_nrows(scaled) ||
        flint::fmpz_mat_nrows(reduced) !=
                flint::fmpz_mat_nrows(scaled) ||
        flint::fmpz_mat_ncols(reduced) !=
                flint::fmpz_mat_ncols(scaled)) {
        return false;
    }
    flint::FmpzMat expected(flint::fmpz_mat_nrows(scaled),
                            flint::fmpz_mat_ncols(scaled));
    flint::fmpz_mat_mul(flint::FmpzMatRef(expected),
                        flint::FmpzMatConstRef(transform),
                        flint::FmpzMatConstRef(scaled));
    return flint::fmpz_mat_equal(flint::FmpzMatConstRef(expected),
                                 flint::FmpzMatConstRef(reduced));
}

bool unit_lll_result_is_valid(
        const flint::FmpzMat& reduced,
        const flint::FmpzMat& transform,
        const flint::FmpzMat& scaled) noexcept {
    return unit_transform_is_unimodular(transform) &&
           unit_transform_matches_scaled(transform, scaled, reduced);
}

bool reduce_unit_log_rows_with_flatter(
        flint::FmpzMat& reduced,
        flint::FmpzMat& transform,
        const flint::FmpzMat& scaled,
        const DiagnosticsContext* diagnostics) noexcept {
    const slong rows = flint::fmpz_mat_nrows(scaled);
    const slong cols = flint::fmpz_mat_ncols(scaled);
    if (rows <= 0 || cols <= 0 || flint::fmpz_mat_rank(scaled) != rows) {
        return false;
    }

    // reference's FLATTER backend is a column-image reducer.  Stored units need row
    // LLL, so transpose into that contract and transpose the square transform
    // back before applying it to the unit basis.
    flint::FmpzMat transposed(cols, rows);
    flint::FmpzMat reduced_transposed(cols, rows);
    flint::FmpzMat column_transform(rows, rows);
    flint::fmpz_mat_transpose(flint::FmpzMatRef(transposed),
                              flint::FmpzMatConstRef(scaled));
    const lat::detail::FlatterLllResult result =
            lat::detail::flatter_column_lll_transform(
                    flint::FmpzMatRef(reduced_transposed),
                    flint::FmpzMatRef(column_transform),
                    flint::FmpzMatConstRef(transposed), 1.02, 1);
    if (result.status != lat::detail::FlatterBackendStatus::success ||
        result.rank != rows) {
        profile_unit_lll_backend(
                diagnostics,
                result.status ==
                                lat::detail::FlatterBackendStatus::unavailable
                        ? "unit_group.reduce_stored_units.lll_backend."
                          "flatter_unavailable"
                        : "unit_group.reduce_stored_units.lll_backend."
                          "flatter_failed");
        return false;
    }

    flint::fmpz_mat_transpose(flint::FmpzMatRef(reduced),
                              flint::FmpzMatConstRef(reduced_transposed));
    flint::fmpz_mat_transpose(flint::FmpzMatRef(transform),
                              flint::FmpzMatConstRef(column_transform));
    if (!unit_lll_result_is_valid(reduced, transform, scaled)) {
        profile_unit_lll_backend(
                diagnostics,
                "unit_group.reduce_stored_units.lll_backend."
                "flatter_rejected");
        return false;
    }

    profile_unit_lll_backend(
            diagnostics,
            "unit_group.reduce_stored_units.lll_backend.flatter");
    return true;
}

bool reduce_unit_log_rows_with_fplll(
        flint::FmpzMat& reduced,
        flint::FmpzMat& transform,
        const flint::FmpzMat& scaled,
        const DiagnosticsContext* diagnostics) noexcept {
    const lat::detail::FplllLllResult result =
            lat::detail::fplll_row_lll_transform(
                    flint::FmpzMatRef(reduced), flint::FmpzMatRef(transform),
                    flint::FmpzMatConstRef(scaled), 0.99);
    if (result.status != lat::detail::FplllBackendStatus::success) {
        profile_unit_lll_backend(
                diagnostics,
                result.status == lat::detail::FplllBackendStatus::unavailable
                        ? "unit_group.reduce_stored_units.lll_backend."
                          "fplll_unavailable"
                        : "unit_group.reduce_stored_units.lll_backend."
                          "fplll_failed");
        return false;
    }
    if (!unit_lll_result_is_valid(reduced, transform, scaled)) {
        profile_unit_lll_backend(
                diagnostics,
                "unit_group.reduce_stored_units.lll_backend.fplll_rejected");
        return false;
    }

    profile_unit_lll_backend(
            diagnostics, "unit_group.reduce_stored_units.lll_backend.fplll");
    return true;
}

lat::detail::CertifiedLllRoute reduce_unit_log_rows_with_flint(
        flint::FmpzMat& reduced,
        flint::FmpzMat& transform,
        const flint::FmpzMat& scaled,
        const DiagnosticsContext* diagnostics) noexcept {
    flint::fmpz_mat_set(flint::FmpzMatRef(reduced),
                        flint::FmpzMatConstRef(scaled));
    flint::fmpz_mat_one(flint::FmpzMatRef(transform));
    flint::FmpzLll lll;
    // fmpz_lll's result through the shared certified first phase
    // (certified_lll_internal.hpp): FLINT's first phase with an exact
    // reducedness certificate in place of FLINT's multiprecision check of
    // the phase output, and plain fmpz_lll on the restored input otherwise.
    const lat::detail::CertifiedLllRoute route =
            lat::detail::certified_fmpz_lll(reduced.raw(), transform.raw(),
                                            flint::FmpzLllConstRef(lll));
    profile_unit_lll_backend(
            diagnostics, "unit_group.reduce_stored_units.lll_backend.flint");
    return route;
}

bool reduce_unit_log_rows(flint::FmpzMat& reduced,
                                flint::FmpzMat& transform,
                                const flint::FmpzMat& scaled,
                                const DiagnosticsContext* diagnostics)
        noexcept {
#if defined(SILEX_WITH_FLATTER) && SILEX_WITH_FLATTER
    if (reduce_unit_log_rows_with_flatter(reduced, transform, scaled,
                                               diagnostics)) {
        return true;
    }
#endif
#if defined(SILEX_WITH_FPLLL) && SILEX_WITH_FPLLL
    if (reduce_unit_log_rows_with_fplll(reduced, transform, scaled,
                                             diagnostics)) {
        return true;
    }
#endif

    reduce_unit_log_rows_with_flint(reduced, transform, scaled,
                                          diagnostics);
    return unit_lll_result_is_valid(reduced, transform, scaled);
}

// True when some exponent of `unit` times `entry` does not fit in slong,
// the only way FactoredElement::pow_si fails on a defined unit and entry.
bool factored_power_overflows(const FactoredElement& unit,
                              flint::FmpzConstRef entry) noexcept {
    flint::Fmpz scaled;
    for (const auto& factor : unit.factors()) {
        fmpz_mul_si(scaled.raw(), entry.raw(), factor.exponent);
        if (fmpz_fits_si(scaled.raw()) == 0) {
            return true;
        }
    }
    return false;
}

bool transform_factored_units(std::vector<FactoredElement>& units,
                              const flint::FmpzMat& transform,
                              bool& overflowed) noexcept {
    overflowed = false;
    const slong rank = static_cast<slong>(units.size());
    if (rank <= 0 || flint::fmpz_mat_nrows(transform) != rank ||
        flint::fmpz_mat_ncols(transform) != rank ||
        units.front().parent() == nullptr) {
        return false;
    }

    const NumberField& field = *units.front().parent();
    std::vector<FactoredElement> transformed;
    transformed.reserve(units.size());
    for (slong i = 0; i < rank; ++i) {
        transformed.emplace_back(field);
        if (!transformed.back().is_defined() || !transformed.back().one()) {
            return false;
        }
        for (slong j = 0; j < rank; ++j) {
            const flint::FmpzConstRef entry =
                    flint::fmpz_mat_entry(transform, i, j);
            if (flint::fmpz_is_zero(entry)) {
                continue;
            }
            if (!flint::fmpz_fits_si(entry)) {
                overflowed = true;
                return false;
            }

            FactoredElement power(field);
            const FactoredElement& unit = units[static_cast<std::size_t>(j)];
            if (!power.pow_si(unit, flint::fmpz_get_si(entry))) {
                overflowed = factored_power_overflows(unit, entry);
                return false;
            }
            if (!transformed.back().multiply(transformed.back(), power)) {
                return false;
            }
        }
        transformed.back().normalize();
    }

    units = std::move(transformed);
    return true;
}

// Rebuilds word-size units equal to the rows of `wide`, each as a single
// field element with exponent one.
//
// Source trace: the bounded compact reconstruction ports the second reference, version 2.17.3,
// src/basemath/buch2.c `vec_chinese_units` (1214-1240): one batch-wide
// coordinate bound log2Mbound + log2fubound (1180-1212), then CRT over
// machine-word primes in `chinese_unit` / `FlxqX_chinese_unit` (1026-1100),
// whose exponent matrix has integers of any size.  The units are units of
// the maximal order, so the bound holds for each of them.
//
// Deviation from the first reference: it keeps the transformed units as FacElem with
// ZZRingElem exponents (FactoredElem.jl:339-365, Reduction.jl:88-112) and
// never expands them here.  Silex's public FactoredElement has word-size
// exponents, so the group keeps the wide form privately and its free
// generators are these rebuilt, equal units.
bool rebuild_wide_unit_generators(std::vector<FactoredElement>& out,
                                  const Order& order,
                                  const WideFactoredUnits& wide,
                                  EmbeddingContext& embeddings,
                                  const DiagnosticsContext* diagnostics)
        noexcept {
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.reduce_stored_units.rebuild_wide");
    flint::Fmpz coordinate_bound;
    CompactCoordinateBoundReport bound_report;
    std::vector<Element> reconstructed;
    BoundedCompactReconstructionReport reconstruction_report;
    if (!compact_unit_coordinate_bound(bound_report,
                                       flint::FmpzRef(coordinate_bound), order,
                                       wide, embeddings) ||
        !bounded_compact_reconstruct(reconstruction_report, reconstructed,
                                     order, wide,
                                     flint::FmpzConstRef(coordinate_bound))) {
        return false;
    }

    const NumberField* field = order.parent();
    if (field == nullptr ||
        static_cast<slong>(reconstructed.size()) !=
                flint::fmpz_mat_nrows(wide.exponents)) {
        return false;
    }
    std::vector<FactoredElement> candidate;
    candidate.reserve(reconstructed.size());
    for (const Element& value : reconstructed) {
        candidate.emplace_back(*field);
        if (!candidate.back().is_defined() ||
            !candidate.back().set_element(value)) {
            return false;
        }
    }
    out.swap(candidate);
    return true;
}

// Word-size units for the rows of `wide` whose exponents all fit in slong:
// the merged formal products themselves, as a FacElem dictionary holds them.
bool wide_units_to_factored(std::vector<FactoredElement>& out,
                            const WideFactoredUnits& wide,
                            const NumberField& field) noexcept {
    const slong rows = flint::fmpz_mat_nrows(wide.exponents);
    std::vector<FactoredElement> candidate;
    candidate.reserve(static_cast<std::size_t>(rows));
    for (slong i = 0; i < rows; ++i) {
        candidate.emplace_back(field);
        if (!candidate.back().is_defined() || !candidate.back().one()) {
            return false;
        }
        for (std::size_t k = 0; k < wide.bases.size(); ++k) {
            const fmpz* exponent = fmpz_mat_entry(wide.exponents.raw(), i,
                                                  static_cast<slong>(k));
            if (fmpz_is_zero(exponent) != 0) {
                continue;
            }
            if (fmpz_fits_si(exponent) == 0 ||
                !candidate.back().push(wide.bases[k],
                                       fmpz_get_si(exponent))) {
                return false;
            }
        }
    }
    out.swap(candidate);
    return true;
}

// Applies the unit-basis transform when its exponents overflow slong in
// transform_factored_units.  The transform is exact with integer exponents
// of any size, as reference `_transform` (FactoredElem.jl:339-365).  When the
// merged exponents fit in slong, `units` gets those products and has_wide is
// false; otherwise `units` gets the rebuilt word-size units and `wide` the
// wide form, with has_wide true.
//
// With rebuild_fitting, merged exponents that fit in slong are rebuilt too:
// `units` gets the equal word-size units of rebuild_wide_unit_generators and
// has_wide stays false, since nothing is wider than slong.  If that rebuild
// fails, `units` gets the merged products as without rebuild_fitting.
bool transform_factored_units_wide(std::vector<FactoredElement>& units,
                                   WideFactoredUnits& wide, bool& has_wide,
                                   const flint::FmpzMat& transform,
                                   const Order& order,
                                   EmbeddingContext& embeddings,
                                   const DiagnosticsContext* diagnostics,
                                   bool rebuild_fitting) noexcept {
    const NumberField* field = order.parent();
    WideFactoredUnits transformed;
    std::vector<FactoredElement> next;
    if (field == nullptr ||
        !wide_factored_units_transform(
                transformed,
                std::span<const FactoredElement>(units.data(), units.size()),
                flint::FmpzMatConstRef(transform))) {
        return false;
    }
    if (!wide_factored_units_exceed_slong(transformed)) {
        if (rebuild_fitting &&
            rebuild_wide_unit_generators(next, order, transformed, embeddings,
                                         diagnostics)) {
            units.swap(next);
            has_wide = false;
            return true;
        }
        if (rebuild_fitting) {
            SILEX_PROFILE_EVENT(
                    diagnostics, DiagnosticsModule::unit_group,
                    "unit_group.reduce_stored_units.rebuild_size_failed");
        }
        if (!wide_units_to_factored(next, transformed, *field)) {
            return false;
        }
        units.swap(next);
        has_wide = false;
        return true;
    }
    if (!rebuild_wide_unit_generators(next, order, transformed, embeddings,
                                      diagnostics)) {
        return false;
    }
    units.swap(next);
    wide.bases.swap(transformed.bases);
    wide.exponents.swap(transformed.exponents);
    has_wide = true;
    return true;
}

// Silex cost cutoff, not a source rule: the total factor count of the
// stored units above which reduce_stored_units_vector rebuilds them as single
// field elements with exponent one.  Neither reference sets such a count:
// reference `reduce` (Reduction.jl:88-112) keeps the transformed FacElem
// units, and the second reference keeps units as an exponent matrix and
// expands them by `vec_chinese_units` (buch2.c 1214-1240) when asked.
// FactoredElement does not merge repeated bases, so each unit-basis transform
// can multiply the factor count by up to the rank, and every later log
// embedding and transform is linear in that count.  The rebuilt units are
// equal to the factored ones, so the cutoff changes no unit, group or
// regulator value; it changes how the stored generators are written, and so
// the regulator enclosure computed from them, whose radius may change.
//
// The value is measured, not derived.  Since apply_unit_reduction merges
// equal factors, the stored units reach a given count later than they did
// with concatenated lists, and the earlier value 20000 no longer rebuilt
// lists that were cheaper to rebuild than to keep: on the grh class/unit
// benchmark corpus (degree at most 40), 5000 cuts the user-space
// instructions of cyclotomic_52_phi24 by 21% and of cyclotomic_real_31_deg15
// by 21% against 20000, rebuilds the 7041-factor generators of
// cyclotomic_35_phi24 (whose evaluation cost about 0.5 s) at 0.5% more
// instructions, and leaves no row slower than with concatenated lists and
// the old value.  Lower values rebuild more final lists, which costs some
// rows up to 4% more instructions for a further corpus gain under 1%.
constexpr std::size_t kStoredUnitRebuildFactorCount = 5000;

std::size_t factored_units_length(
        std::span<const FactoredElement> units) noexcept {
    std::size_t total = 0;
    for (const FactoredElement& unit : units) {
        const slong length = unit.length();
        if (length > 0) {
            total += static_cast<std::size_t>(length);
        }
    }
    return total;
}

// The factor count transform_factored_units would produce: it concatenates
// the factors of every unit j with a nonzero entry transform[i, j] in row i.
std::size_t transformed_factored_units_length(
        std::span<const FactoredElement> units,
        const flint::FmpzMat& transform) noexcept {
    const slong rank = static_cast<slong>(units.size());
    std::size_t total = 0;
    for (slong i = 0; i < rank; ++i) {
        for (slong j = 0; j < rank; ++j) {
            const slong length = units[static_cast<std::size_t>(j)].length();
            if (length > 0 &&
                !flint::fmpz_is_zero(flint::fmpz_mat_entry(transform, i, j))) {
                total += static_cast<std::size_t>(length);
            }
        }
    }
    return total;
}

// Rebuilds `units` in place as the equal single field elements of
// rebuild_wide_unit_generators when their factor count exceeds
// kStoredUnitRebuildFactorCount.  `rebuilt` is false, and `units` unchanged,
// below the cutoff or when the rebuild fails; the factored units stay valid.
void rebuild_large_stored_units(bool& rebuilt,
                                std::vector<FactoredElement>& units,
                                const Order& order,
                                EmbeddingContext& embeddings,
                                const DiagnosticsContext* diagnostics)
        noexcept {
    rebuilt = false;
    if (factored_units_length(std::span<const FactoredElement>(
                units.data(), units.size())) <=
        kStoredUnitRebuildFactorCount) {
        return;
    }
    SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.reduce_stored_units.rebuild_size");
    const slong rank = static_cast<slong>(units.size());
    flint::FmpzMat identity(rank, rank);
    fmpz_mat_one(identity.raw());
    WideFactoredUnits merged;
    std::vector<FactoredElement> next;
    if (!wide_factored_units_transform(
                merged,
                std::span<const FactoredElement>(units.data(), units.size()),
                flint::FmpzMatConstRef(identity)) ||
        !rebuild_wide_unit_generators(next, order, merged, embeddings,
                                      diagnostics)) {
        SILEX_PROFILE_EVENT(
                diagnostics, DiagnosticsModule::unit_group,
                "unit_group.reduce_stored_units.rebuild_size_failed");
        return;
    }
    units.swap(next);
    rebuilt = true;
}

bool reduce_stored_units_vector(bool& changed,
                                      std::vector<FactoredElement>& units,
                                      WideFactoredUnits& wide,
                                      bool& has_wide,
                                      const Order& order,
                                      EmbeddingContext& embeddings,
                                      slong precision,
                                      const DiagnosticsContext* diagnostics,
                                      FactoredLogMemo* memo)
        noexcept {
    changed = false;
    has_wide = false;
    if (units.empty()) {
        return true;
    }
    if (precision <= 0 || embeddings.parent() == nullptr) {
        return false;
    }

    slong work_precision = precision;
    for (;;) {
        profile_reduce_stored_precision(diagnostics, work_precision);
        slong places = 0;
        if (!compact_places(places, embeddings)) {
            return false;
        }
        flint::FmpzMat scaled(static_cast<slong>(units.size()), places);
        bool scaled_ok = false;
        {
            SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::unit_group,
                                "unit_group.compute_with_relation_class_group.unit_extraction.scaled_log_matrix");
            scaled_ok = scaled_log_matrix(scaled, units, embeddings,
                                          work_precision, memo);
        }
        if (!scaled_ok) {
            return false;
        }

        flint::FmpzMat reduced(flint::fmpz_mat_nrows(scaled),
                               flint::fmpz_mat_ncols(scaled));
        flint::FmpzMat transform(flint::fmpz_mat_nrows(scaled),
                                 flint::fmpz_mat_nrows(scaled));
        if (!reduce_unit_log_rows(reduced, transform, scaled,
                                        diagnostics)) {
            return false;
        }
        if (fmpz_mat_is_one(transform.raw()) != 0) {
            SILEX_PROFILE_EVENT(
                    diagnostics, DiagnosticsModule::unit_group,
                    "unit_group.reduce_stored_units.transform_identity");
            // The basis is already reduced, but units adjoined since the
            // last reduction may have pushed the factor count past the
            // cutoff.
            bool rebuilt = false;
            rebuild_large_stored_units(rebuilt, units, order, embeddings,
                                       diagnostics);
            if (rebuilt) {
                changed = true;
                has_wide = false;
            }
            return true;
        }
        SILEX_PROFILE_EVENT(
                diagnostics, DiagnosticsModule::unit_group,
                "unit_group.reduce_stored_units.transform_nonidentity");

        flint_bitcnt_t before_bits = 0;
        flint_bitcnt_t after_bits = 0;
        if (!row_norm_product_bits(before_bits, scaled) ||
            !row_norm_product_bits(after_bits, reduced)) {
            return false;
        }
        // Past the cutoff the transform goes through the merged wide form
        // and its rebuild instead of materializing the concatenated factor
        // lists (see kStoredUnitRebuildFactorCount).
        const bool rebuild_size =
                transformed_factored_units_length(
                        std::span<const FactoredElement>(units.data(),
                                                         units.size()),
                        transform) > kStoredUnitRebuildFactorCount;
        bool overflowed = false;
        if (!rebuild_size &&
            transform_factored_units(units, transform, overflowed)) {
            has_wide = false;
        } else if (!rebuild_size && !overflowed) {
            return false;
        } else {
            SILEX_PROFILE_EVENT(
                    diagnostics, DiagnosticsModule::unit_group,
                    rebuild_size
                            ? "unit_group.reduce_stored_units.rebuild_size"
                            : "unit_group.reduce_stored_units.transform_wide");
            if (!transform_factored_units_wide(units, wide, has_wide,
                                               transform, order, embeddings,
                                               diagnostics, rebuild_size)) {
                return false;
            }
        }
        changed = true;
        if (after_bits >= before_bits) {
            SILEX_PROFILE_EVENT(
                    diagnostics, DiagnosticsModule::unit_group,
                    "unit_group.reduce_stored_units.norm_bits_not_improved");
            return true;
        }
        SILEX_PROFILE_EVENT(
                diagnostics, DiagnosticsModule::unit_group,
                "unit_group.reduce_stored_units.norm_bits_improved");
    }
}

bool reduce_stored_relation_units(bool& changed,
                               OrderUnitGroup& group,
                               EmbeddingContext& embeddings,
                               slong precision,
                               FactoredLogMemo* memo) noexcept {
    changed = false;
    if (!group.is_set() || group.free_rank() <= 0) {
        return true;
    }

    const Order* order = group.parent();
    if (order == nullptr || order->parent() == nullptr) {
        return false;
    }

    std::vector<FactoredElement> units;
    WideFactoredUnits wide;
    bool has_wide = false;
    if (!copy_unit_generators(units, group) ||
        !reduce_stored_units_vector(changed, units, wide, has_wide, *order,
                                    embeddings, precision,
                                    group.diagnostics(), memo)) {
        return false;
    }
    if (!changed) {
        return true;
    }

    OrderUnitGroup reduced(*order);
    reduced.set_diagnostics(group.diagnostics());
    if (has_wide) {
        // The rebuilt units equal the transformed ones; the group keeps the
        // wide form and stores the rebuilt units as its generators.
        if (!reduced.is_defined() ||
            !OrderUnitGroupAccess::set_units_with_wide_form(
                    reduced, *order,
                    FactoredElementSpan(units.data(), units.size()), wide,
                    embeddings, precision, memo)) {
            return false;
        }
        group.swap(reduced);
        return true;
    }
    // The reduction changes the basis, not the order, so the group's torsion
    // is passed as the cache instead of recomputing it; set_units still
    // checks it with cached_torsion_is_valid.
    flint::Fmpz torsion_order;
    OrderElement torsion_generator(*order);
    if (!reduced.is_defined() || !torsion_generator.is_defined() ||
        !group.torsion_order(flint::FmpzRef(torsion_order)) ||
        !group.torsion_generator(torsion_generator) ||
        !order_unit_group_set_units_internal(
                reduced, *order,
                FactoredElementSpan(units.data(), units.size()), embeddings,
                // reference assigns `U.units = reduce(U.units, p)` directly.  The
                // reduction is a unit-basis transform of already stored units,
                // so keep public validation out of this internal path.
                precision, true, &torsion_order, &torsion_generator, memo)) {
        return false;
    }
    group.swap(reduced);
    return true;
}

bool reconstruct_native_unit_log_generators(
        std::vector<FactoredElement>& out,
        const Order& order,
        std::span<const FactoredElement> generators,
        EmbeddingContext& embeddings,
        const DiagnosticsContext* diagnostics) noexcept {
    // reference vec_chinese_units derives one batch-wide coordinate bound before
    // reconstructing the complete compact fundamental-unit basis.
    flint::Fmpz coordinate_bound;
    CompactCoordinateBoundReport bound_report;
    {
        SILEX_PROFILE_SCOPE(
                diagnostics, DiagnosticsModule::unit_group,
                "unit_group.reduce_mod_units.expand_unit_generators."
                "coordinate_bound");
        if (!compact_unit_coordinate_bound(
                    bound_report, flint::FmpzRef(coordinate_bound), order,
                    FactoredElementSpan(generators.data(), generators.size()),
                    embeddings)) {
            return false;
        }
    }

    std::vector<Element> reconstructed;
    BoundedCompactReconstructionReport reconstruction_report;
    {
        SILEX_PROFILE_SCOPE(
                diagnostics, DiagnosticsModule::unit_group,
                "unit_group.reduce_mod_units.expand_unit_generators."
                "bounded_crt");
        if (!bounded_compact_reconstruct(
                    reconstruction_report, reconstructed, order, generators,
                    flint::FmpzConstRef(coordinate_bound))) {
            return false;
        }
    }

    const NumberField* field = order.parent();
    if (field == nullptr || reconstructed.size() != generators.size()) {
        return false;
    }
    std::vector<FactoredElement> candidate;
    candidate.reserve(reconstructed.size());
    for (const Element& value : reconstructed) {
        candidate.emplace_back(*field);
        if (!candidate.back().is_defined() ||
            !candidate.back().set_element(value)) {
            return false;
        }
    }
    out.swap(candidate);
    return true;
}

bool reduce_mod_units_cutoff_inverse(
        const flint::ArbMat*& out,
        RelationUnitExtractionState& extraction_state,
        const OrderUnitGroup& group,
        EmbeddingContext& embeddings,
        slong& precision,
        slong max_precision) noexcept {
    out = nullptr;
    const slong rank = group.free_rank();
    if (!group.is_set() || rank <= 0 || precision <= 0 ||
        max_precision < precision || embeddings.parent() == nullptr) {
        return false;
    }

    const DiagnosticsContext* diagnostics = group.diagnostics();
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.reduce_mod_units.cutoff_inverse");

    for (const auto& entry : extraction_state.reduce_mod_units_inverses) {
        if (entry.precision == precision && entry.rank == rank) {
            SILEX_PROFILE_SCOPE(
                    diagnostics, DiagnosticsModule::unit_group,
                    "unit_group.reduce_mod_units.cutoff_inverse_cache_hit");
            profile_reduce_precision(
                    diagnostics, UnitReductionPrecisionEventKind::inverse_hit,
                    precision);
            out = &entry.inverse;
            return true;
        }
    }

    std::vector<FactoredElement> uncached_units;
    std::vector<FactoredElement>* units = &uncached_units;
    if (extraction_state.expand_reduce_mod_units_log_generators) {
        units = &extraction_state.reduce_mod_units_log_generators;
    }
    if (units->empty()) {
        if (!copy_unit_generators(*units, group)) {
            return false;
        }
    }
    if (extraction_state.expand_reduce_mod_units_log_generators &&
        units == &extraction_state.reduce_mod_units_log_generators &&
        !extraction_state
                 .reduce_mod_units_log_generator_expansion_attempted) {
        extraction_state.reduce_mod_units_log_generator_expansion_attempted =
                true;
        bool all_single_factor = true;
        for (const FactoredElement& unit : *units) {
            if (unit.length() != 1) {
                all_single_factor = false;
                break;
            }
        }
        if (!all_single_factor) {
            const Order* order = group.parent();
            if (order == nullptr) {
                return false;
            }
            SILEX_PROFILE_SCOPE(
                    diagnostics, DiagnosticsModule::unit_group,
                    "unit_group.reduce_mod_units.expand_unit_generators");
            std::vector<FactoredElement> expanded_units;
            if (!reconstruct_native_unit_log_generators(
                        expanded_units, *order,
                        std::span<const FactoredElement>(units->data(),
                                                         units->size()),
                        embeddings, diagnostics)) {
                return false;
            }
            units->swap(expanded_units);
            extraction_state.reduce_mod_units_log_generators_expanded = true;
        }
    }
    if (static_cast<slong>(units->size()) != rank) {
        units->clear();
        extraction_state.reduce_mod_units_log_generator_expansion_attempted =
                false;
        extraction_state.reduce_mod_units_log_generators_expanded = false;
        return false;
    }

    slong work_precision = precision;
    for (;;) {
        for (const auto& entry :
             extraction_state.reduce_mod_units_inverses) {
            if (entry.precision == work_precision && entry.rank == rank) {
                SILEX_PROFILE_SCOPE(
                        diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.reduce_mod_units.cutoff_inverse_cache_hit");
                profile_reduce_precision(
                        diagnostics,
                        UnitReductionPrecisionEventKind::inverse_hit,
                        work_precision);
                precision = work_precision;
                out = &entry.inverse;
                return true;
            }
        }

        flint::ArbMat unit_logs(rank, rank);
        {
            profile_reduce_precision(
                    diagnostics,
                    UnitReductionPrecisionEventKind::inverse_work,
                    work_precision);
            SILEX_PROFILE_SCOPE(
                    diagnostics, DiagnosticsModule::unit_group,
                    "unit_group.reduce_mod_units.unit_log_matrix");
            if (!unit_log_cutoff_matrix(
                        unit_logs, *units, embeddings, work_precision,
                        diagnostics, &extraction_state.factored_log_memo)) {
                if (!extraction_state
                             .reduce_mod_units_log_generators_expanded) {
                    return false;
                }

                // Exact expansion can make a low-precision embedding
                // inconclusive through coefficient cancellation.  Preserve
                // the source representation and retry the same log matrix
                // through the original factored generators.
                units->clear();
                extraction_state.reduce_mod_units_log_generators_expanded =
                        false;
                if (!copy_unit_generators(*units, group) ||
                    !unit_log_cutoff_matrix(
                            unit_logs, *units, embeddings, work_precision,
                            diagnostics, &extraction_state.factored_log_memo)) {
                    units->clear();
                    return false;
                }
            }
        }

        flint::ArbMat inverse(rank, rank);
        {
            SILEX_PROFILE_SCOPE(
                    diagnostics, DiagnosticsModule::unit_group,
                    "unit_group.reduce_mod_units.unit_log_inverse");
            if (arb_mat_inv(inverse.raw(), unit_logs.raw(),
                            work_precision) != 0) {
                extraction_state.reduce_mod_units_inverses.emplace_back(
                        work_precision, rank);
                arb_mat_set(
                        extraction_state.reduce_mod_units_inverses.back()
                                .inverse.raw(),
                        inverse.raw());
                precision = work_precision;
                out = &extraction_state.reduce_mod_units_inverses.back()
                               .inverse;
                return true;
            }
        }

        if (work_precision > max_precision / 2) {
            return true;
        }
        work_precision *= 2;
    }
}

bool reduce_relation_units_modulo(std::vector<FactoredElement>& values,
                            const OrderUnitGroup& group,
                            EmbeddingContext& embeddings,
                            slong start_precision,
                            RelationUnitExtractionState* extraction_state)
        noexcept {
    if (values.empty() || group.free_rank() <= 0) {
        return true;
    }
    if (!group.is_set() || embeddings.parent() == nullptr ||
        start_precision <= 0) {
        return false;
    }

    FactoredLogMemo* const memo =
            extraction_state != nullptr ? &extraction_state->factored_log_memo
                                        : nullptr;
    slong precision = start_precision;
    if (!reduce_mod_units_start_precision(
                precision, values, group, embeddings, start_precision,
                memo)) {
        return false;
    }

    const slong max_precision =
            max_slong(precision, kReduceModUnitsMaxPrecision);
    // Termination: approximate coefficients do not have to make progress (a
    // wide coordinate ball rounds to the middle of its integer range, so the
    // values could cycle), so at most kReduceModUnitsApproximateRetries of
    // them are applied at one precision; the last of them, like every pass
    // that neither returns nor applies coefficients, doubles the precision,
    // which stops at max_precision.  So the loop runs at most
    // kReduceModUnitsApproximateRetries passes per precision.
    slong approximate_retries = 0;
    for (; precision <= max_precision;) {
        const flint::ArbMat* unit_log_inverse = nullptr;
        if (extraction_state != nullptr) {
            if (!reduce_mod_units_cutoff_inverse(
                        unit_log_inverse, *extraction_state, group,
                        embeddings, precision, max_precision)) {
                return false;
            }
        }

        flint::FmpzMat coefficients(
                static_cast<slong>(values.size()), group.free_rank());
        bool exact = false;
        bool half_integer_tie = false;
        bool coordinates_ok = false;
        {
            SILEX_PROFILE_SCOPE(
                    group.diagnostics(), DiagnosticsModule::unit_group,
                    "unit_group.reduce_relation_units_modulo.reduction_coordinates");
            coordinates_ok = reduction_coordinates(
                    coefficients, values, group, embeddings, exact,
                    half_integer_tie, precision, unit_log_inverse, memo);
        }
        // Test seam, off in every real run (see ComputeTestSeams): replace
        // the coefficients by fixed approximate ones, so a test can reach
        // the retry bound below.
        // The seam writes entry (0, 0), so it needs a nonempty matrix.
        if (coordinates_ok && flint::fmpz_mat_nrows(coefficients) > 0 &&
            flint::fmpz_mat_ncols(coefficients) > 0 &&
            ComputeTestSeams::
                    reduce_mod_units_fixed_approximate_coefficients()) {
            flint::fmpz_mat_zero(coefficients);
            flint::fmpz_one(flint::fmpz_mat_entry(coefficients, 0, 0));
            exact = false;
        }
        if (coordinates_ok) {
            if (fmpz_matrix_is_zero(coefficients)) {
                return true;
            }
            bool applied = false;
            bool unchanged = false;
            {
                SILEX_PROFILE_SCOPE(
                        group.diagnostics(), DiagnosticsModule::unit_group,
                        "unit_group.reduce_relation_units_modulo.apply_unit_reduction");
                applied = apply_unit_reduction(values, group, coefficients,
                                               &unchanged);
            }
            if (!applied) {
                return false;
            }
            // Values left unchanged would give the same coefficients again
            // at this precision, so the reduction stops with them.
            if (exact || unchanged) {
                return true;
            }
            // Intentional deviation: approximate coefficients are applied
            // and the loop retries at the same precision; the reference
            // discards them and doubles the precision (see
            // reduction_coordinates).  All-zero coefficients return above at
            // the current precision, where the reference would double it.
            if (++approximate_retries < kReduceModUnitsApproximateRetries) {
                continue;
            }
            ComputeTestSeams::count_reduce_mod_units_retry_bound();
            // The retry bound is reached: double the precision, as the
            // reference does after every approximate rounding, or stop at
            // the cap with the values reduced so far (half_integer_tie is
            // false here: reduction_coordinates sets it only on failure).
        }
        // A coordinate that is a narrow ball around a half-integer cannot be
        // rounded at any precision when it is an exact tie.  When every
        // coordinate that defeats the approximate rounding is also a narrow
        // ball, return the values unreduced now instead of doubling the
        // precision to the cap.  This matches the ladder's result at the cap
        // when those balls hold an exact tie and exact zeros; it can differ
        // in a near-tie, or beside a narrow ball around a small nonzero
        // coordinate, that more precision would have settled.  The reference
        // Clgp/Map.jl:reduce_mod_units also stops at the first precision
        // here: its round(ZZMatrix, C) calls Nemo
        // Base.round(::Type{ZZRingElem}, ::ArbFieldElem), which accepts any
        // ball of radius at most 0.1 and rounds its midpoint, where Silex
        // leaves the value unreduced (see
        // docs/reference/algorithms_and_sources.rst).
        if (half_integer_tie) {
            SILEX_PROFILE_EVENT(group.diagnostics(),
                                DiagnosticsModule::unit_group,
                                "unit_group.reduce_mod_units.half_integer_tie");
            break;
        }
        if (precision > max_precision / 2) {
            break;
        }
        precision *= 2;
        approximate_retries = 0;
    }

    return true;
}

bool reduce_relation_units_modulo(FactoredElement& value,
                            const OrderUnitGroup& group,
                            EmbeddingContext& embeddings,
                            slong start_precision,
                            RelationUnitExtractionState* extraction_state =
                                    nullptr) noexcept {
    std::vector<FactoredElement> values;
    const NumberField* field = value.parent();
    if (field == nullptr) {
        return false;
    }
    values.emplace_back(*field);
    if (!values.back().set(value) ||
        !reduce_relation_units_modulo(values, group, embeddings, start_precision,
                                extraction_state)) {
        return false;
    }
    return value.set(values.front());
}

bool conj_log_cutoff_inverse(const flint::ArbMat*& out,
                                   RelationUnitExtractionState& extraction_state,
                                   const OrderUnitGroup& group,
                                   EmbeddingContext& embeddings,
                                   slong& precision) noexcept {
    out = nullptr;
    const slong rank = group.free_rank();
    if (!group.is_set() || rank <= 0 || precision <= 0 ||
        embeddings.parent() == nullptr) {
        return false;
    }

    if (extraction_state.cutoff_inverse.has_value() &&
        extraction_state.cutoff_inverse_precision == precision &&
        extraction_state.cutoff_inverse_rank == rank) {
        out = &*extraction_state.cutoff_inverse;
        return true;
    }

    std::vector<FactoredElement> units;
    if (!copy_unit_generators(units, group)) {
        return false;
    }

    slong work_precision = precision;
    const slong cap = precision_doubling_cap(precision);
    for (;;) {
        slong places = 0;
        if (!compact_places(places, embeddings) || places != rank + 1) {
            return false;
        }

        flint::ArbMat logs(rank, places);
        bool logs_ok = false;
        {
            SILEX_PROFILE_SCOPE(group.diagnostics(), DiagnosticsModule::unit_group,
                                "unit_group.compute_with_relation_class_group.unit_extraction.compact_log_matrix");
            logs_ok = compact_log_matrix(
                    logs, embeddings,
                    FactoredElementSpan(units.data(), units.size()),
                    work_precision, &extraction_state.factored_log_memo);
        }
        if (!logs_ok) {
            return false;
        }

        flint::ArbMat cutoff(rank, rank);
        for (slong i = 0; i < rank; ++i) {
            for (slong j = 0; j < rank; ++j) {
                arb_set(arb_mat_entry(cutoff.raw(), i, j),
                        arb_mat_entry(logs.raw(), i, j));
            }
        }

        flint::ArbMat inverse(rank, rank);
        if (arb_mat_inv(inverse.raw(), cutoff.raw(), work_precision) != 0) {
            extraction_state.cutoff_inverse.emplace(rank, rank);
            arb_mat_set(extraction_state.cutoff_inverse->raw(),
                        inverse.raw());
            extraction_state.cutoff_inverse_precision = work_precision;
            extraction_state.cutoff_inverse_rank = rank;
            precision = work_precision;
            out = &*extraction_state.cutoff_inverse;
            return true;
        }

        if (!precision_doubling_allowed(
                    work_precision, cap, group.diagnostics(),
                    "conjugate log cutoff inverse stopped at the "
                    "precision cap")) {
            return false;
        }
        work_precision *= 2;
    }
}

bool search_dependent_relation(
        bool& recovered,
        FactoredElement& root,
        flint::FmpzMat& relation,
        flint::Fmpz& torsion_exp,
        RelationUnitExtractionState& extraction_state,
        const OrderUnitGroup& group,
        const FactoredElement& candidate,
        EmbeddingContext& embeddings,
        flint::FmpzConstRef denominator_bound,
        slong& precision) noexcept {
    recovered = false;
    if (precision <= 0) {
        return false;
    }

    // reference Unit/UnitGrpCtx.jl `_search_rational_relation` and
    // `_add_dependent_unit!` double the precision until the rational
    // reconstruction yields a relation that checks exactly; the reference
    // loop is unbounded, Silex stops at kRelAddMaxPrecision.
    const slong max_precision = max_slong(precision, kRelAddMaxPrecision);
    slong work_precision = precision;
    for (;;) {
        const flint::ArbMat* inverse = nullptr;
        if (!conj_log_cutoff_inverse(inverse, extraction_state, group,
                                           embeddings, work_precision) ||
            inverse == nullptr) {
            return false;
        }

        if (!dependent_relation_bounded_with_inverse(
                    recovered, root, relation, torsion_exp, group, candidate,
                    embeddings, *inverse, denominator_bound, work_precision,
                    true, false)) {
            return false;
        }
        if (recovered) {
            precision = work_precision;
            return true;
        }

        if (work_precision > max_precision / 2) {
            SILEX_PROFILE_EVENT(
                    group.diagnostics(), DiagnosticsModule::unit_group,
                    "unit_group.dependent_relation_precision_cap");
            return false;
        }
        work_precision *= 2;
    }
}

bool class_unit_index_bound_for_improvement(
        flint::Fmpz& out,
        const OrderUnitGroup& units,
        const ClassGroupContext& class_group,
        AnalyticClassRegulatorCache& analytic_cache,
        const Order& order,
        slong precision,
        bool accept_grh_generation) noexcept;

namespace {

// The fallback denominator bound of add_dependent_unit (see
// DependentUnitIndexFallback).  It is used only when it fits in slong and
// exceeds one, and, when computed here, only when the factor base generates
// the class group unconditionally or under the GRH record of this grh
// request, the case in which hR_cand / hR bounds the unit index.
bool dependent_unit_fallback_bound(flint::Fmpz& out,
                                   const OrderUnitGroup& group,
                                   DependentUnitIndexFallback* fallback) noexcept {
    if (fallback == nullptr) {
        return false;
    }
    if (!fallback->computed && fallback->class_group != nullptr &&
        fallback->analytic_cache != nullptr && fallback->order != nullptr) {
        fallback->computed = true;
        const ClassGroupContext& class_group = *fallback->class_group;
        const bool generation =
                (class_group.factor_base_generation_status() ==
                         ProofState::verified &&
                 class_group.factor_base_generation_checked_status() ==
                         ProofState::verified) ||
                ClassGroupCertificationAccess::
                        grh_factor_base_generation_covered(class_group);
        fallback->usable =
                generation &&
                class_unit_index_bound_for_improvement(
                        fallback->bound, group, class_group,
                        *fallback->analytic_cache, *fallback->order,
                        fallback->precision, true);
        SILEX_PROFILE_EVENT(group.diagnostics(), DiagnosticsModule::unit_group,
                            "unit_group.dependent_unit_grh_index_bound");
    }
    if (!fallback->computed || !fallback->usable ||
        flint::fmpz_cmp_ui(flint::FmpzConstRef(fallback->bound), 1) <= 0 ||
        !flint::fmpz_fits_si(flint::FmpzConstRef(fallback->bound))) {
        return false;
    }
    flint::fmpz_set(flint::FmpzRef(out),
                    flint::FmpzConstRef(fallback->bound));
    return true;
}

}  // namespace

bool add_dependent_unit(bool& changed,
                              OrderUnitGroup& group,
                              const FactoredElement& candidate,
                              EmbeddingContext& embeddings,
                              RelationUnitExtractionState& extraction_state,
                              slong precision) noexcept {
    return add_dependent_unit(changed, group, candidate, embeddings,
                              extraction_state, precision, nullptr);
}

bool add_dependent_unit(bool& changed,
                        OrderUnitGroup& group,
                        const FactoredElement& candidate,
                        EmbeddingContext& embeddings,
                        RelationUnitExtractionState& extraction_state,
                        slong precision,
                        DependentUnitIndexFallback* fallback) noexcept {
    changed = false;
    const Order* order = group.parent();
    const NumberField* field = order == nullptr ? nullptr : order->parent();
    const slong rank = group.free_rank();
    if (!group.is_set() || field == nullptr || rank <= 0 ||
        candidate.parent() == nullptr ||
        !candidate.parent()->has_same_data(*field) ||
        embeddings.parent() == nullptr ||
        !embeddings.parent()->has_same_data(*field) || precision <= 0) {
        return false;
    }

    // reference `_add_dependent_unit!` takes the a priori bound of any
    // size; the Silex search takes a word-size bound, so a bound that does
    // not fit leaves the group unchanged unless a grh request supplied the
    // analytic fallback.
    flint::Fmpz denominator_bound;
    {
        SILEX_PROFILE_SCOPE(group.diagnostics(), DiagnosticsModule::unit_group,
                            "unit_group.add_dependent_unit.index_bound");
        if (!group.regulator_index_bound(flint::FmpzRef(denominator_bound),
                                         precision) ||
            flint::fmpz_cmp_ui(flint::FmpzConstRef(denominator_bound), 1) <=
                    0) {
            return true;
        }
    }
    if (!flint::fmpz_fits_si(flint::FmpzConstRef(denominator_bound))) {
        SILEX_PROFILE_SCOPE(group.diagnostics(), DiagnosticsModule::unit_group,
                            "unit_group.add_dependent_unit.fallback_bound");
        if (!dependent_unit_fallback_bound(denominator_bound, group,
                                           fallback)) {
            return true;
        }
    }

    FactoredElement root(*field);
    flint::FmpzMat relation(1, rank + 1);
    flint::Fmpz torsion_exp;
    bool recovered = false;
    slong relation_precision = extraction_state.rel_add_precision;
    bool search_ok = false;
    {
        SILEX_PROFILE_SCOPE(group.diagnostics(), DiagnosticsModule::unit_group,
                            "unit_group.add_dependent_unit.search_relation");
        search_ok = search_dependent_relation(
                recovered, root, relation, torsion_exp, extraction_state,
                group, candidate, embeddings,
                flint::FmpzConstRef(denominator_bound), relation_precision);
    }
    if (!search_ok) {
        return true;
    }
    if (!recovered) {
        return true;
    }
    extraction_state.rel_add_precision = relation_precision;

    OrderUnitGroup refined(*order);
    refined.set_diagnostics(group.diagnostics());
    bool adjoin_ok = false;
    {
        SILEX_PROFILE_SCOPE(group.diagnostics(), DiagnosticsModule::unit_group,
                            "unit_group.add_dependent_unit.adjoin_relation");
        adjoin_ok = refined.is_defined() &&
                    adjoin_verified_dependent_relation(
                            changed, refined, group, root,
                            flint::FmpzMatConstRef(relation), 0, embeddings,
                            precision, &extraction_state.factored_log_memo);
    }
    if (!adjoin_ok) {
        changed = false;
        return true;
    }
    if (changed) {
        group.swap(refined);
        if (fallback != nullptr && fallback->class_group != nullptr) {
            // The larger group has a smaller index; recompute on demand.
            fallback->computed = false;
        }
        bool stored_units_reduced = false;
        bool reduce_ok = false;
        {
            SILEX_PROFILE_SCOPE(
                    group.diagnostics(), DiagnosticsModule::unit_group,
                    "unit_group.add_dependent_unit.reduce_stored_units");
            reduce_ok = reduce_stored_relation_units(
                    stored_units_reduced, group, embeddings,
                    relation_precision, &extraction_state.factored_log_memo);
        }
        if (!reduce_ok) {
            changed = false;
            return false;
        }
        extraction_state.clear_dependent_unit_cache();
    }
    return true;
}

void validation_stop_after_improvement(
        bool& stop,
        RelationUnitExtractionState& extraction_state,
        const OrderUnitGroup& units,
        const ClassGroupContext& class_group,
        AnalyticClassRegulatorCache& analytic_cache,
        const Order& order,
        slong precision,
        ulong validation_bf_max_cutoff,
        bool accept_grh_generation) noexcept {
    stop = false;
    if (!extraction_state.has_expected_regulator) {
        if (validation_bf_max_cutoff != 0 && order.degree() > 2) {
            extraction_state.has_expected_regulator =
                    class_unit_bf_validation_estimate(
                            extraction_state.validation_index_bound,
                            extraction_state.expected_regulator, units,
                            class_group, analytic_cache, order,
                            validation_bf_max_cutoff, precision,
                            units.diagnostics(), accept_grh_generation);
        } else {
            // reference `_unit_group_find_units` (FindUnits.jl:194-198)
            // takes the expected regulator once, at the first full-rank
            // improvement, as R_first / index_first, and stops once R <
            // 2 * expected, that is once the class/unit index of the
            // current group is one.  A grh request first tries the coarse
            // index-one test alone: when it does not show index one, the
            // estimate stays unset and the same test is retried after the
            // next improvement, so the default hR is not computed here
            // while the coarse value can still recognize index one.  When
            // the coarse test shows index one, the estimate below takes it
            // (index bound one, expected = R) and the stop fires as the
            // reference's does at index one.  That estimate is set here
            // from the test's outcome, so the coarse comparison is not
            // repeated by class_unit_validation_estimate.
            const GrhIndexOneTest coarse =
                    accept_grh_generation
                    ? grh_validation_index_one_test(units, class_group,
                                                    analytic_cache, order,
                                                    precision)
                    : GrhIndexOneTest::unavailable;
            if (coarse == GrhIndexOneTest::not_index_one) {
                return;
            }
            if (coarse == GrhIndexOneTest::index_one) {
                flint::fmpz_one(flint::FmpzRef(
                        extraction_state.validation_index_bound));
                extraction_state.has_expected_regulator =
                        validation_expected_regulator(
                                extraction_state.expected_regulator, units,
                                extraction_state.validation_index_bound,
                                precision);
            } else {
                extraction_state.has_expected_regulator =
                        class_unit_validation_estimate(
                                extraction_state.validation_index_bound,
                                extraction_state.expected_regulator, units,
                                class_group, analytic_cache, order,
                                precision, accept_grh_generation);
            }
        }
    }
    if (extraction_state.has_expected_regulator &&
        expected_regulator_stop(
                units, extraction_state.expected_regulator, precision)) {
        stop = true;
    }
}

bool unknown_candidate_validated(
        bool& validated,
        RelationUnitExtractionState& extraction_state,
        ValidateRefineSummary& summary,
        const OrderUnitGroup& units,
        const ClassGroupContext& class_group,
        const Order& order,
        AnalyticClassRegulatorCache& analytic_cache,
        slong expected_rank,
        slong precision,
        bool accept_grh_generation) noexcept {
    SILEX_PROFILE_SCOPE(units.diagnostics(), DiagnosticsModule::unit_group,
                        "unit_group.unknown_validation");
    validated = false;
    summary.reset();
    if (precision <= 0 || expected_rank < 0 || !units.is_set() ||
        !same_order_parent(units.parent(), &order) ||
        !class_group.has_presentation() ||
        !same_order_parent(class_group.parent(), &order) ||
        units.free_rank() != expected_rank) {
        summary.outcome = ValidateRefineOutcome::local_rank_unavailable;
        return true;
    }

    flint::Fmpz class_order;
    if (!class_group.order(flint::FmpzRef(class_order))) {
        summary.outcome = ValidateRefineOutcome::local_rank_unavailable;
        return true;
    }

    if ((order.degree() == 1 || expected_rank == 0) &&
        flint::fmpz_is_one(flint::FmpzConstRef(class_order))) {
        flint::Arb regulator;
        if (!units.regulator(flint::ArbRef(regulator))) {
            summary.outcome = ValidateRefineOutcome::local_rank_unavailable;
            return true;
        }
        if (flint::arb_contains_si(regulator, 1)) {
            flint::fmpz_one(flint::FmpzRef(summary.last_index_bound));
            flint::fmpz_one(
                    flint::FmpzRef(extraction_state.validation_index_bound));
            flint::arb_abs(extraction_state.expected_regulator, regulator);
            extraction_state.has_expected_regulator = true;
            summary.outcome = ValidateRefineOutcome::proven;
            validated = true;
            return true;
        }
        if (order.degree() == 1) {
            summary.outcome = ValidateRefineOutcome::no_progress;
            return true;
        }
    }

    extraction_state.has_expected_regulator =
            class_unit_validation_estimate(
                    extraction_state.validation_index_bound,
                    extraction_state.expected_regulator, units, class_group,
                    analytic_cache, order, precision, accept_grh_generation);
    if (!extraction_state.has_expected_regulator) {
        summary.outcome = ValidateRefineOutcome::analytic_unavailable;
        return true;
    }

    flint::fmpz_set(flint::FmpzRef(summary.last_index_bound),
                    flint::FmpzConstRef(
                            extraction_state.validation_index_bound));
    if (flint::fmpz_is_one(
                flint::FmpzConstRef(
                        extraction_state.validation_index_bound))) {
        summary.outcome = ValidateRefineOutcome::proven;
        validated = true;
    } else {
        summary.outcome = ValidateRefineOutcome::no_progress;
    }
    return true;
}

bool class_unit_index_bound_for_improvement(
        flint::Fmpz& out,
        const OrderUnitGroup& units,
        const ClassGroupContext& class_group,
        AnalyticClassRegulatorCache& analytic_cache,
        const Order& order,
        slong precision,
        bool accept_grh_generation) noexcept {
    flint::Arb expected_regulator;
    return class_unit_validation_estimate(
            out, expected_regulator, units, class_group, analytic_cache, order,
            precision, accept_grh_generation);
}

bool unit_improvement_ratio(slong& out,
                                  flint::FmpzConstRef starting_index,
                                  const OrderUnitGroup& units,
                                  const ClassGroupContext& class_group,
                                  AnalyticClassRegulatorCache& analytic_cache,
                                  const Order& order,
                                  slong precision,
                                  bool accept_grh_generation) noexcept {
    out = 0;
    flint::Fmpz ending_index;
    if (!class_unit_index_bound_for_improvement(
                ending_index, units, class_group, analytic_cache, order,
                precision, accept_grh_generation) ||
        flint::fmpz_is_zero(flint::FmpzConstRef(ending_index))) {
        return false;
    }

    flint::Fmpz ratio;
    flint::fmpz_fdiv_q(flint::FmpzRef(ratio), starting_index,
                       flint::FmpzConstRef(ending_index));
    if (!flint::fmpz_fits_si(flint::FmpzConstRef(ratio))) {
        return false;
    }
    out = flint::fmpz_get_si(flint::FmpzConstRef(ratio));
    return out >= 0;
}

bool next_prime_slong(slong& next, slong current) noexcept {
    if (current < 2) {
        next = 2;
        return true;
    }

    flint::Fmpz value;
    flint::fmpz_set_si(flint::FmpzRef(value), current);
    flint::fmpz_nextprime(flint::FmpzRef(value),
                          flint::FmpzConstRef(value));
    if (!flint::fmpz_fits_si(flint::FmpzConstRef(value))) {
        return false;
    }
    next = flint::fmpz_get_si(flint::FmpzConstRef(value));
    return next > current;
}

// Saturation appends class relations under the keep policy, which clears the
// stored presentation.  reference _validate_class_unit_group (Clgp.jl:110)
// reads the class number of the current relation module through
// class_group_current_h (Clgp.jl:173-177), saturated relations included, so
// the presentation is rebuilt before the candidate is validated again.
bool rebuild_saturated_presentation(ClassGroupContext& class_group) noexcept {
    return class_group.has_presentation() ||
           class_group.publish_presentation();
}

bool unknown_saturation_at_two(
        bool& validated,
        bool& presentation_rebuilt,
        RelationUnitExtractionState& extraction_state,
        ValidateRefineSummary& summary,
        ClassGroupContext& class_group,
        OrderUnitGroup& units,
        EmbeddingContext& embeddings,
        AnalyticClassRegulatorCache& analytic_cache,
        const Order& order,
        slong expected_rank,
        slong precision,
        const DiagnosticsContext* diagnostics,
        bool accept_grh_generation) noexcept {
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.saturation_at_two");
    validated = false;
    presentation_rebuilt = false;
    if (extraction_state.saturation_at_two_done || precision <= 0 ||
        expected_rank < 0 || !units.is_set() ||
        units.free_rank() != expected_rank ||
        !same_order_parent(units.parent(), &order) ||
        !class_group.has_presentation() ||
        !same_order_parent(class_group.parent(), &order)) {
        return true;
    }

    constexpr double kSaturationAtTwoStable = 3.5;
    for (;;) {
        bool saturated = false;
        SaturationCandidateProcessingResult last_result;
        if (!saturate_class_unit_context(
                    saturated, last_result, class_group, units, embeddings,
                    extraction_state, 2, kSaturationAtTwoStable,
                    precision)) {
            return false;
        }
        if (!saturated) {
            break;
        }
    }

    extraction_state.saturation_at_two_done = true;
    presentation_rebuilt = !class_group.has_presentation();
    if (!rebuild_saturated_presentation(class_group)) {
        return false;
    }
    return unknown_candidate_validated(
            validated, extraction_state, summary, units, class_group, order,
            analytic_cache, expected_rank, precision, accept_grh_generation);
}

// Without the presentation rebuild, a round that appended class relations
// read "presentation unavailable" (index bound 0) and set the candidate
// validated, and a presentation cleared by saturation at 2 made this loop
// return without an attempt.  After a rebuild, an outcome the loop cannot
// resolve itself (no saturation found, index bound not decreasing) keeps that
// earlier result instead of failing the compute; reference Clgp.jl asserts
// there.  In compute_with_class_group's proven path a validated candidate
// then goes through the full proven re-check, which decides; the unknown-mode
// caller in compute_with_relation_class_group_ has no such re-check.
bool small_index_saturation_unresolved_after_rebuild(
        bool& validated,
        bool& attempted,
        bool entered_after_rebuilt_presentation,
        bool presentation_rebuilt) noexcept {
    if (entered_after_rebuilt_presentation) {
        validated = false;
        attempted = false;
        return true;
    }
    if (presentation_rebuilt) {
        validated = true;
        return true;
    }
    return false;
}

bool unknown_small_index_saturation(
        bool& validated,
        bool& attempted,
        RelationUnitExtractionState& extraction_state,
        ValidateRefineSummary& summary,
        ClassGroupContext& class_group,
        OrderUnitGroup& units,
        EmbeddingContext& embeddings,
        AnalyticClassRegulatorCache& analytic_cache,
        const Order& order,
        slong expected_rank,
        slong precision,
        const DiagnosticsContext* diagnostics,
        bool accept_grh_generation,
        bool entered_after_rebuilt_presentation) noexcept {
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.small_index_saturation");
    validated = false;
    attempted = false;
    if (precision <= 0 || expected_rank < 0 || !units.is_set() ||
        units.free_rank() != expected_rank ||
        !same_order_parent(units.parent(), &order) ||
        !class_group.has_presentation() ||
        !same_order_parent(class_group.parent(), &order)) {
        return true;
    }
    if (!flint::fmpz_fits_si(
                flint::FmpzConstRef(summary.last_index_bound))) {
        return true;
    }

    slong index_bound = flint::fmpz_get_si(
            flint::FmpzConstRef(summary.last_index_bound));
    constexpr double kSmallIndexStable = 3.5;
    bool presentation_rebuilt = false;
    while (index_bound > 1 && index_bound < 20) {
        attempted = true;
        bool saturated = false;
        SaturationCandidateProcessingResult last_result;
        for (slong p = 2; !saturated && p < 2 * index_bound;) {
            if (!saturate_class_unit_context(
                        saturated, last_result, class_group, units,
                        embeddings, extraction_state, p,
                        kSmallIndexStable, precision)) {
                return false;
            }
            if (!saturated && !next_prime_slong(p, p)) {
                return false;
            }
        }

        if (!saturated) {
            SILEX_LOG(diagnostics, DiagnosticsModule::unit_group,
                      LogLevel::detail,
                      "small-index saturation source assertion failed");
            return small_index_saturation_unresolved_after_rebuild(
                    validated, attempted, entered_after_rebuilt_presentation,
                    presentation_rebuilt);
        }
        if (!class_group.has_presentation()) {
            presentation_rebuilt = true;
        }
        if (!rebuild_saturated_presentation(class_group)) {
            return false;
        }

        bool revalidated = false;
        if (!unknown_candidate_validated(
                    revalidated, extraction_state, summary, units,
                    class_group, order, analytic_cache, expected_rank,
                    precision, accept_grh_generation)) {
            return false;
        }
        if (revalidated) {
            validated = true;
            return true;
        }
        if (!flint::fmpz_fits_si(
                    flint::FmpzConstRef(summary.last_index_bound))) {
            return small_index_saturation_unresolved_after_rebuild(
                    validated, attempted, entered_after_rebuilt_presentation,
                    presentation_rebuilt);
        }

        const slong next_index_bound = flint::fmpz_get_si(
                flint::FmpzConstRef(summary.last_index_bound));
        if (next_index_bound <= 1) {
            validated = true;
            return true;
        }
        if (next_index_bound >= index_bound) {
            SILEX_LOG(diagnostics, DiagnosticsModule::unit_group,
                      LogLevel::detail,
                      "small-index saturation index did not decrease");
            // Reference Clgp.jl asserts idx != n_idx.
            return small_index_saturation_unresolved_after_rebuild(
                    validated, attempted, entered_after_rebuilt_presentation,
                    presentation_rebuilt);
        }
        index_bound = next_index_bound;
    }

    return true;
}

namespace {

// The Galois image of the accepted unit `unit` on a cyclic cubic field
// (unit_galois_images_internal.hpp), or none.  A failed construction turns
// the images off for this extraction state, which then runs as without
// them.
bool accepted_unit_galois_image(FactoredElement& image,
                                RelationUnitExtractionState& extraction_state,
                                const Order& order,
                                EmbeddingContext& embeddings,
                                const FactoredElement& unit) noexcept {
    bool has_image = false;
    if (!unit_galois_image(has_image, image,
                           extraction_state.unit_galois_images, order,
                           embeddings, unit)) {
        extraction_state.unit_galois_images.prepared = true;
        extraction_state.unit_galois_images.order = order;
        extraction_state.unit_galois_images.available = false;
        return false;
    }
    return has_image;
}

// Adds `image`, the Galois image of a unit that just changed the full-rank
// `units` without stopping the validation, through add_dependent_unit, as
// reference FindUnits.jl:205-213 passes phi(y) to add_unit! after the
// validation of y; when it changes `units`, asks the validation again.
bool add_full_rank_unit_galois_image(
        bool& stop,
        OrderUnitGroup& units,
        const FactoredElement& image,
        const Order& order,
        const ClassGroupContext& class_group,
        EmbeddingContext& embeddings,
        AnalyticClassRegulatorCache& analytic_cache,
        RelationUnitExtractionState& extraction_state,
        slong precision,
        DependentUnitIndexFallback* fallback,
        ulong validation_bf_max_cutoff,
        bool accept_grh_generation) noexcept {
    stop = false;
    bool changed = false;
    {
        SILEX_PROFILE_SCOPE(class_group.diagnostics(), DiagnosticsModule::unit_group,
                            "unit_group.unit_galois_image.add_dependent_unit");
        if (!add_dependent_unit(changed, units, image, embeddings,
                                extraction_state, precision, fallback)) {
            return false;
        }
    }
    if (!changed) {
        return true;
    }
    note_unit_galois_image_added(extraction_state.unit_galois_images);
    SILEX_PROFILE_SCOPE(class_group.diagnostics(), DiagnosticsModule::unit_group,
                        "unit_group.unit_galois_image.validation_stop_after_improvement");
    validation_stop_after_improvement(
            stop, extraction_state, units, class_group, analytic_cache,
            order, precision, validation_bf_max_cutoff,
            accept_grh_generation);
    return true;
}

}  // namespace

namespace {

// The relation-kernel unit candidates of the extra relations no candidate
// batch has read yet (outside state.relations_used), when every one of them
// lies in the row lattice of the basis relations.  The basis relations B
// (relation_basis_extra_indices) are square and nonsingular; when an unread
// extra relation n has an integral solution c of c * B = n, the vector
// (c, -e_n) is an integral relation-kernel vector, so the kernel of the
// rows B plus the unread rows N has the Z-basis [B^-T N | -I] and its
// coordinates on N take every integral value.  Every kernel vector v of all
// relations then splits as v = v_N + (v - v_N) with v_N in that kernel
// (with the N-coordinates of v) and v - v_N a kernel vector of B and the
// rows already read.  The units of the whole relation kernel are therefore
// the product of the units of the read rows' kernel and the units of this
// candidate set, which is the reduced (LLL, as unit_candidate_witnesses
// reduces its kernel) basis of [B^-T N | -I]; each candidate is built as
// ClassGroupRelationAccess::push_relation_witnesses builds one.  Sets
// `complete` and adds N to the read relations only then; any other case
// (no unread relation, an unread relation outside the basis lattice, a
// selection state the next unit_candidate_witnesses call would reset, any
// failure) leaves `complete` false and `out` empty, and the read-row state
// unchanged; the Dixon solve cache in `state` may be refreshed (it is checked
// against the basis before reuse).
bool unread_relation_unit_candidates(
        std::vector<FactoredElement>& out,
        bool& complete,
        RelationUnitCandidateBatchState& state,
        const ClassGroupContext& class_group) noexcept {
    out.clear();
    complete = false;
    const Order* order = class_group.parent();
    const NumberField* field = order == nullptr ? nullptr : order->parent();
    const slong generators = class_group.generator_count();
    const slong relation_count = class_group.relation_count();
    if (field == nullptr || generators <= 0 ||
        class_group.relation_rank() < generators) {
        return true;
    }
    std::vector<slong> basis_indices;
    std::vector<slong> extra_indices;
    if (!relation_basis_extra_indices(basis_indices, extra_indices,
                                      class_group) ||
        static_cast<slong>(basis_indices.size()) != generators ||
        extra_indices.empty()) {
        return true;
    }
    // unit_candidate_sync_relation_state clears the read rows in this
    // case; the full batch loop then reads every row again.
    const slong extra_count = static_cast<slong>(extra_indices.size());
    if (state.extra_relation_count > extra_count ||
        static_cast<slong>(state.relations_used.size()) > extra_count) {
        return true;
    }
    std::vector<slong> unread;
    for (slong index : extra_indices) {
        if (std::find(state.relations_used.begin(),
                      state.relations_used.end(),
                      index) == state.relations_used.end()) {
            unread.push_back(index);
        }
    }
    if (unread.empty()) {
        return true;
    }
    std::optional<flint::FmpzMat> rows = class_group.relations();
    if (!rows.has_value() ||
        flint::fmpz_mat_nrows(flint::FmpzMatConstRef(*rows)) !=
                relation_count ||
        flint::fmpz_mat_ncols(flint::FmpzMatConstRef(*rows)) != generators) {
        return true;
    }
    const slong unread_count = static_cast<slong>(unread.size());
    // basis^T and the unread rows transposed, as unit_candidate_witnesses
    // passes them to solve_unit_candidate_system (the same Dixon cache).
    flint::FmpzMat basis_transpose(generators, generators);
    flint::FmpzMat unread_transpose(generators, unread_count);
    for (slong i = 0; i < generators; ++i) {
        for (slong j = 0; j < generators; ++j) {
            flint::fmpz_set(
                    flint::fmpz_mat_entry(basis_transpose, j, i),
                    flint::fmpz_mat_entry(flint::FmpzMatConstRef(*rows),
                                          basis_indices[i], j));
        }
    }
    for (slong i = 0; i < unread_count; ++i) {
        for (slong j = 0; j < generators; ++j) {
            flint::fmpz_set(
                    flint::fmpz_mat_entry(unread_transpose, j, i),
                    flint::fmpz_mat_entry(flint::FmpzMatConstRef(*rows),
                                          unread[i], j));
        }
    }
    flint::Fmpz denominator;
    flint::FmpzMat solution_transpose(generators, unread_count);
    if (!solve_unit_candidate_system(
                solution_transpose, denominator, state,
                flint::FmpzMatConstRef(basis_transpose),
                flint::FmpzMatConstRef(unread_transpose),
                class_group.diagnostics()) ||
        flint::fmpz_is_zero(flint::FmpzConstRef(denominator))) {
        return true;
    }
    for (slong i = 0; i < generators; ++i) {
        for (slong j = 0; j < unread_count; ++j) {
            if (!flint::fmpz_divisible(
                        flint::fmpz_mat_entry(
                                flint::FmpzMatConstRef(solution_transpose),
                                i, j),
                        flint::FmpzConstRef(denominator))) {
                return true;
            }
        }
    }
    flint::FmpzMat kernel_rows(unread_count, generators + unread_count);
    flint::fmpz_mat_zero(flint::FmpzMatRef(kernel_rows));
    for (slong i = 0; i < unread_count; ++i) {
        for (slong j = 0; j < generators; ++j) {
            flint::fmpz_divexact(
                    flint::fmpz_mat_entry(kernel_rows, i, j),
                    flint::fmpz_mat_entry(
                            flint::FmpzMatConstRef(solution_transpose), j,
                            i),
                    flint::FmpzConstRef(denominator));
        }
        flint::fmpz_set_si(
                flint::fmpz_mat_entry(kernel_rows, i, generators + i), -1);
    }
    if (unread_count > 1) {
        reduce_unit_candidate_kernel(kernel_rows, class_group.diagnostics());
    }

    std::vector<FactoredElement> candidates;
    candidates.reserve(static_cast<std::size_t>(unread_count));
    flint::FmpzMat coefficients(1, relation_count);
    Element generator(*field);
    if (!generator.is_defined()) {
        return true;
    }
    for (slong i = 0; i < unread_count; ++i) {
        flint::fmpz_mat_zero(flint::FmpzMatRef(coefficients));
        for (slong j = 0; j < generators; ++j) {
            flint::fmpz_set(
                    flint::fmpz_mat_entry(coefficients, 0, basis_indices[j]),
                    flint::fmpz_mat_entry(
                            flint::FmpzMatConstRef(kernel_rows), i, j));
        }
        for (slong j = 0; j < unread_count; ++j) {
            flint::fmpz_set(
                    flint::fmpz_mat_entry(coefficients, 0, unread[j]),
                    flint::fmpz_mat_entry(
                            flint::FmpzMatConstRef(kernel_rows), i,
                            generators + j));
        }
        FactoredElement candidate(*field);
        if (!candidate.is_defined() || !candidate.one()) {
            return true;
        }
        for (slong r = 0; r < relation_count; ++r) {
            flint::FmpzConstRef exponent = flint::fmpz_mat_entry(
                    flint::FmpzMatConstRef(coefficients), 0, r);
            if (flint::fmpz_is_zero(exponent)) {
                continue;
            }
            if (!class_group.relation_generator(generator, r) ||
                !multiply_element_power_fmpz(candidate, generator,
                                             exponent)) {
                return true;
            }
        }
        candidate.normalize();
        candidates.push_back(std::move(candidate));
    }

    // The state unit_candidate_sync_relation_state leaves, with the unread
    // rows read.
    state.relations_used.erase(
            std::remove_if(state.relations_used.begin(),
                           state.relations_used.end(),
                           [&extra_indices](slong index) noexcept {
                               return !std::binary_search(
                                       extra_indices.begin(),
                                       extra_indices.end(), index);
                           }),
            state.relations_used.end());
    state.extra_relation_count = extra_count;
    for (slong index : unread) {
        state.relations_used.push_back(index);
    }
    out.swap(candidates);
    complete = true;
    return true;
}

// One candidate batch of improve_full_rank_class_relation_units on the
// full-rank `out`: reduces and sorts `candidates`, then tests and adds each
// in turn, counting the ones that leave the units unchanged in
// `not_larger`, and LLL-reduces the stored units.  Sets `improved` when a
// candidate (or its Galois image) changed the units and `finished` when the
// validation stop fired.
bool improve_full_rank_units_with_batch(
        bool& finished,
        bool& improved,
        slong& not_larger,
        std::vector<FactoredElement>& candidates,
        OrderUnitGroup& out,
        const Order& order,
        const ClassGroupContext& class_group,
        EmbeddingContext& embeddings,
        AnalyticClassRegulatorCache& analytic_cache,
        RelationUnitExtractionState& extraction_state,
        slong precision,
        DependentUnitIndexFallback* grh_fallback,
        ulong validation_bf_max_cutoff,
        bool accept_grh_generation) noexcept {
    finished = false;
    bool candidates_reduced = false;
    {
        SILEX_PROFILE_SCOPE(class_group.diagnostics(), DiagnosticsModule::unit_group,
                            "unit_group.compute_with_relation_class_group.unit_extraction.reduce_relation_units_modulo_batch");
        candidates_reduced = reduce_relation_units_modulo(
                candidates, out, embeddings,
                extraction_state.torsion_precision, &extraction_state);
    }
    if (!candidates_reduced) {
        return false;
    }
    if (!sort_unit_candidates_by_log_height(
                candidates, embeddings,
                &extraction_state.factored_log_memo)) {
        return false;
    }
    if (candidates.empty()) {
        ++not_larger;
    }

    for (FactoredElement& candidate : candidates) {
        // reference `_unit_group_find_units` only verifies these kernel
        // elements are units under `@hassert`; production follows the
        // relation-kernel construction and goes straight to reduction and
        // torsion testing.
        bool candidate_reduced = false;
        {
            SILEX_PROFILE_SCOPE(class_group.diagnostics(), DiagnosticsModule::unit_group,
                                "unit_group.compute_with_relation_class_group.unit_extraction.reduce_relation_units_modulo_single");
            candidate_reduced = reduce_relation_units_modulo(
                    candidate, out, embeddings,
                    extraction_state.torsion_precision,
                    &extraction_state);
        }
        if (!candidate_reduced) {
            return false;
        }

        RelationTorsionStatus torsion_status =
                RelationTorsionStatus::inconclusive;
        if (!unit_candidate_torsion_status(
                    torsion_status, extraction_state, candidate,
                    embeddings)) {
            return false;
        }
        if (torsion_status != RelationTorsionStatus::non_torsion) {
            ++not_larger;
            continue;
        }

        bool changed = false;
        if (!add_dependent_unit(changed, out, candidate,
                                embeddings, extraction_state, precision,
                                grh_fallback)) {
            return false;
        }
        if (changed) {
            improved = true;
            not_larger = 0;
            bool stop = false;
            {
                SILEX_PROFILE_SCOPE(class_group.diagnostics(), DiagnosticsModule::unit_group,
                                    "unit_group.compute_with_relation_class_group.unit_extraction.validation_stop_after_improvement");
                validation_stop_after_improvement(
                        stop, extraction_state, out, class_group,
                        analytic_cache, order, precision,
                        validation_bf_max_cutoff,
                        accept_grh_generation);
            }
            if (stop) {
                finished = true;
                break;
            }
            FactoredElement image;
            if (accepted_unit_galois_image(image, extraction_state,
                                           order, embeddings,
                                           candidate)) {
                if (!add_full_rank_unit_galois_image(
                            stop, out, image, order, class_group,
                            embeddings, analytic_cache,
                            extraction_state, precision, grh_fallback,
                            validation_bf_max_cutoff,
                            accept_grh_generation)) {
                    return false;
                }
                if (stop) {
                    finished = true;
                    break;
                }
            }
        } else {
            ++not_larger;
        }
    }

    bool stored_units_reduced = false;
    if (!reduce_stored_relation_units(
                stored_units_reduced, out, embeddings,
                extraction_state.torsion_precision,
                &extraction_state.factored_log_memo)) {
        return false;
    }
    if (stored_units_reduced) {
        extraction_state.clear_dependent_unit_cache();
    }
    return true;
}

}  // namespace

bool improve_full_rank_class_relation_units(
        bool& improved,
        OrderUnitGroup& out,
        const Order& order,
        const ClassGroupContext& class_group,
        EmbeddingContext& embeddings,
        AnalyticClassRegulatorCache& analytic_cache,
        RelationUnitExtractionState& extraction_state,
        slong precision,
        slong rank,
        slong outer_add,
        ulong validation_bf_max_cutoff,
        bool accept_grh_generation,
        bool unread_relations_first) noexcept {
    improved = false;
    if (!out.is_set() || !same_order_parent(out.parent(), &order) ||
        out.free_rank() != rank || rank <= 0 || outer_add < 0 ||
        outer_add > WORD_MAX - 2) {
        return false;
    }

    const NumberField* field = order.parent();
    if (field == nullptr) {
        return false;
    }

    // Only a grh request replaces an overflowing a priori bound.
    DependentUnitIndexFallback grh_fallback_state;
    grh_fallback_state.class_group = &class_group;
    grh_fallback_state.analytic_cache = &analytic_cache;
    grh_fallback_state.order = &order;
    grh_fallback_state.precision = precision;
    DependentUnitIndexFallback* const grh_fallback =
            accept_grh_generation ? &grh_fallback_state : nullptr;

    RelationUnitCandidateBatchState& batch_state =
            extraction_state.unit_candidate_batch;

    // A Silex departure from the reference, which reruns its whole
    // candidate search here (FindUnits.jl:129-260, called again by
    // Clgp.jl:230-231 after a refill that leaves the class number
    // unchanged, Clgp.jl:295-305): the candidates of the unread relations
    // come first (unread_relation_unit_candidates).  Their kernel units
    // together with those of the relations read before generate the units
    // of the whole relation kernel, so when none of them changes the units,
    // the batches below could only find again a unit of the read rows'
    // kernel, which the earlier extractions searched (not exhausted: a
    // later batch mixing read rows never sampled together before, or
    // sampled against another basis, may find a unit outside the current
    // generators; the early exit can skip it and rests on the grh index
    // check, at worst costing an extra refill round); the extraction ends
    // there.  When one changes the units, the batch loop below runs as
    // before.
    if (unread_relations_first) {
        std::vector<FactoredElement> candidates;
        bool complete = false;
        if (!unread_relation_unit_candidates(candidates, complete,
                                             batch_state, class_group)) {
            return false;
        }
        if (complete) {
            SILEX_PROFILE_EVENT(class_group.diagnostics(), DiagnosticsModule::unit_group,
                                "unit_group.compute_with_relation_class_group.unit_extraction.unread_relations_batch");
            bool finished = false;
            bool batch_improved = false;
            slong batch_not_larger = 0;
            if (!improve_full_rank_units_with_batch(
                        finished, batch_improved, batch_not_larger,
                        candidates, out, order, class_group, embeddings,
                        analytic_cache, extraction_state, precision,
                        grh_fallback, validation_bf_max_cutoff,
                        accept_grh_generation)) {
                return false;
            }
            if (batch_improved) {
                SILEX_PROFILE_EVENT(class_group.diagnostics(), DiagnosticsModule::unit_group,
                                    "unit_group.compute_with_relation_class_group.unit_extraction.unread_relations_batch_improved");
                improved = true;
            }
            if (finished || !batch_improved) {
                return true;
            }
        }
    }

    slong add = outer_add + 2;
    slong new_add = 0;
    slong not_larger = 0;
    for (;;) {
        if (new_add > 0 && add > WORD_MAX - new_add) {
            return false;
        }
        add += new_add;
        new_add = 2;

        std::vector<FactoredElement> candidates;
        if (!unit_candidate_witnesses(candidates, batch_state,
                                            class_group, add)) {
            return false;
        }
        const slong not_larger_bound =
                unit_not_larger_bound(batch_state, rank);
        if (not_larger_bound <= 0) {
            return true;
        }
        bool finished = false;
        if (!improve_full_rank_units_with_batch(
                    finished, improved, not_larger, candidates, out, order,
                    class_group, embeddings, analytic_cache,
                    extraction_state, precision, grh_fallback,
                    validation_bf_max_cutoff, accept_grh_generation)) {
            return false;
        }
        if (finished) {
            return true;
        }

        if (not_larger > not_larger_bound &&
            unit_candidate_has_unused_relations(batch_state)) {
            not_larger = 0;
        }
        if (not_larger >= not_larger_bound &&
            !unit_candidate_has_unused_relations(batch_state)) {
            break;
        }
    }

    return true;
}

bool set_class_relation_units(bool& ready,
                                    slong& improved,
                                    OrderUnitGroup& out,
                                    const Order& order,
                                    const ClassGroupContext& class_group,
                                    EmbeddingContext& embeddings,
                                    AnalyticClassRegulatorCache& analytic_cache,
                                    RelationUnitExtractionState& extraction_state,
                                    slong precision,
                                    slong rank,
                                    slong outer_add,
                                    ulong validation_bf_max_cutoff,
                                    bool accept_grh_generation,
                                    bool unread_relations_first) noexcept {
    ready = false;
    improved = 0;
    const NumberField* field = order.parent();
    if (field == nullptr || rank < 0 || outer_add < 0) {
        return false;
    }
    if (rank == 0) {
        ready = out.compute(order);
        return ready;
    }

    if (out.is_set() && same_order_parent(out.parent(), &order) &&
        out.free_rank() == rank) {
        flint::Fmpz starting_index;
        if (!class_unit_index_bound_for_improvement(
                    starting_index, out, class_group, analytic_cache, order,
                    precision, accept_grh_generation)) {
            return false;
        }

        bool changed = false;
        if (!improve_full_rank_class_relation_units(
                    changed, out, order, class_group, embeddings,
                    analytic_cache, extraction_state, precision, rank,
                    outer_add, validation_bf_max_cutoff,
                    accept_grh_generation, unread_relations_first)) {
            return false;
        }
        (void)changed;
        if (!unit_improvement_ratio(
                    improved, flint::FmpzConstRef(starting_index), out,
                    class_group, analytic_cache, order, precision,
                    accept_grh_generation)) {
            return false;
        }
        ready = true;
        return true;
    }

    // Only a grh request replaces an overflowing a priori bound.
    DependentUnitIndexFallback grh_fallback_state;
    grh_fallback_state.class_group = &class_group;
    grh_fallback_state.analytic_cache = &analytic_cache;
    grh_fallback_state.order = &order;
    grh_fallback_state.precision = precision;
    DependentUnitIndexFallback* const grh_fallback =
            accept_grh_generation ? &grh_fallback_state : nullptr;

    RelationUnitCandidateBatchState& batch_state =
            extraction_state.unit_candidate_batch;
    IncrementalUnitContext partial_units;
    if (!partial_units.define(*field, rank)) {
        return false;
    }
    partial_units.log_memo = &extraction_state.factored_log_memo;

    // Publishes the full-rank partial context as `out` and asks the
    // validation whether to stop.
    auto publish_full_rank = [&](bool& stop) noexcept {
        stop = false;
        OrderUnitGroup full_rank_units(order);
        full_rank_units.set_diagnostics(out.diagnostics());
        bool stored_units_reduced = false;
        if (!full_rank_units.is_defined() ||
            !order_unit_group_set_units_internal(
                    full_rank_units, order,
                    FactoredElementSpan(partial_units.units.data(),
                                        partial_units.units.size()),
                    // reference trusts relation-kernel candidates here
                    // after `add_unit!` has accepted independence; its
                    // `_isunit` check is only an assertion.  Seeded units
                    // were checked to have norm +-1 when they were built.
                    embeddings, precision, true, nullptr, nullptr,
                    &extraction_state.factored_log_memo) ||
            !reduce_stored_relation_units(
                    stored_units_reduced, full_rank_units, embeddings,
                    extraction_state.torsion_precision,
                    &extraction_state.factored_log_memo)) {
            return false;
        }
        if (stored_units_reduced) {
            extraction_state.clear_dependent_unit_cache();
        }
        out.swap(full_rank_units);
        {
            SILEX_PROFILE_SCOPE(class_group.diagnostics(), DiagnosticsModule::unit_group,
                    "unit_group.set_class_relation_units.validation_stop_after_improvement");
            validation_stop_after_improvement(
                    stop, extraction_state, out, class_group,
                    analytic_cache, order, precision,
                    validation_bf_max_cutoff,
                    accept_grh_generation);
        }
        return true;
    };

    // Seeded units (source Buchall_param adds its cyclotomic units before
    // any relation, buch2.c:3873) enter the context first; the
    // relation-kernel candidates below then complete or improve it.
    if (!extraction_state.seed_units.empty()) {
        SILEX_PROFILE_SCOPE(class_group.diagnostics(), DiagnosticsModule::unit_group,
                "unit_group.set_class_relation_units.seed_units");
        for (const FactoredElement& seed : extraction_state.seed_units) {
            if (partial_units.full_rank) {
                break;
            }
            bool added = false;
            if (!partial_units.add_independent_unit(
                        added, seed, embeddings, precision,
                        class_group.diagnostics())) {
                return false;
            }
        }
        if (partial_units.full_rank) {
            SILEX_PROFILE_EVENT(class_group.diagnostics(), DiagnosticsModule::unit_group,
                    "unit_group.set_class_relation_units.seed_units_full_rank");
            bool stop = false;
            if (!publish_full_rank(stop)) {
                return false;
            }
            if (stop) {
                ready = true;
                return true;
            }
        }
    }

    slong add = outer_add;
    slong new_add = 0;
    slong not_larger = 0;
    for (;;) {
        if (new_add > 0 && add > WORD_MAX - new_add) {
            return false;
        }
        add += new_add;
        new_add = 2;

        std::vector<FactoredElement> candidates;
        {
            SILEX_PROFILE_SCOPE(class_group.diagnostics(), DiagnosticsModule::unit_group,
                    "unit_group.set_class_relation_units.unit_candidate_witnesses");
            if (!unit_candidate_witnesses(candidates, batch_state,
                                                class_group, add)) {
                return false;
            }
        }
        const slong not_larger_bound =
                unit_not_larger_bound(batch_state, rank);
        if (not_larger_bound <= 0) {
            return true;
        }
        {
            SILEX_PROFILE_SCOPE(class_group.diagnostics(), DiagnosticsModule::unit_group,
                    "unit_group.set_class_relation_units.sort_unit_candidates_by_log_height");
            if (!sort_unit_candidates_by_log_height(
                        candidates, embeddings,
                        &extraction_state.factored_log_memo)) {
                return false;
            }
        }
        std::vector<char> done(candidates.size(), 0);
        if (candidates.empty()) {
            ++not_larger;
        }

        bool finished = false;
        for (std::size_t i = 0; i < candidates.size(); ++i) {
            FactoredElement& candidate = candidates[i];
            // reference only checks `_isunit(candidate)` through `@hassert`;
            // normal unit search trusts the relation-kernel witnesses.
            {
                SILEX_PROFILE_SCOPE(class_group.diagnostics(), DiagnosticsModule::unit_group,
                        "unit_group.set_class_relation_units.reduce_relation_units_modulo");
                if (out.is_set() && same_order_parent(out.parent(), &order) &&
                    out.free_rank() == rank &&
                    !reduce_relation_units_modulo(
                            candidate, out, embeddings,
                            extraction_state.torsion_precision,
                            &extraction_state)) {
                    return false;
                }
            }

            RelationTorsionStatus torsion_status =
                    RelationTorsionStatus::inconclusive;
            {
                SILEX_PROFILE_SCOPE(class_group.diagnostics(), DiagnosticsModule::unit_group,
                        "unit_group.set_class_relation_units.unit_candidate_torsion_status");
                if (!unit_candidate_torsion_status(
                            torsion_status, extraction_state, candidate,
                            embeddings)) {
                    return false;
                }
            }
            if (torsion_status != RelationTorsionStatus::non_torsion) {
                done[i] = 1;
                ++not_larger;
                continue;
            }

            if (out.is_set() && same_order_parent(out.parent(), &order) &&
                out.free_rank() == rank) {
                bool changed = false;
                {
                    SILEX_PROFILE_SCOPE(class_group.diagnostics(), DiagnosticsModule::unit_group,
                            "unit_group.set_class_relation_units.add_dependent_unit");
                    if (!add_dependent_unit(
                                changed, out, candidate, embeddings,
                                extraction_state, precision,
                                grh_fallback)) {
                        return false;
                    }
                }
                done[i] = 1;
                if (changed) {
                    not_larger = 0;
                    bool stop = false;
                    {
                        SILEX_PROFILE_SCOPE(class_group.diagnostics(), DiagnosticsModule::unit_group,
                                "unit_group.set_class_relation_units.validation_stop_after_improvement");
                        validation_stop_after_improvement(
                                stop, extraction_state, out, class_group,
                                analytic_cache, order, precision,
                                validation_bf_max_cutoff,
                                accept_grh_generation);
                    }
                    if (stop) {
                        finished = true;
                        break;
                    }
                    FactoredElement image;
                    if (accepted_unit_galois_image(image, extraction_state,
                                                   order, embeddings,
                                                   candidate)) {
                        if (!add_full_rank_unit_galois_image(
                                    stop, out, image, order, class_group,
                                    embeddings, analytic_cache,
                                    extraction_state, precision,
                                    grh_fallback, validation_bf_max_cutoff,
                                    accept_grh_generation)) {
                            return false;
                        }
                        if (stop) {
                            finished = true;
                            break;
                        }
                    }
                } else {
                    ++not_larger;
                }
                continue;
            }

            bool added = false;
            bool add_ok = false;
            {
                SILEX_PROFILE_SCOPE(class_group.diagnostics(), DiagnosticsModule::unit_group,
                                    "unit_group.compute_with_relation_class_group.unit_extraction.add_independent_unit");
                add_ok = partial_units.add_independent_unit(
                        added, candidate, embeddings, precision,
                        class_group.diagnostics());
            }
            if (!add_ok) {
                return false;
            }
            if (!added) {
                ++not_larger;
                continue;
            }
            done[i] = 1;
            not_larger = 0;
            // The image of an accepted unit goes to the partial context
            // while it is below full rank, and to add_dependent_unit after
            // the validation otherwise (unit_galois_images_internal.hpp).
            FactoredElement image;
            bool image_pending = accepted_unit_galois_image(
                    image, extraction_state, order, embeddings, candidate);
            if (image_pending && !partial_units.full_rank) {
                bool image_added = false;
                {
                    SILEX_PROFILE_SCOPE(class_group.diagnostics(), DiagnosticsModule::unit_group,
                                        "unit_group.unit_galois_image.add_independent_unit");
                    if (!partial_units.add_independent_unit(
                                image_added, image, embeddings, precision,
                                class_group.diagnostics())) {
                        return false;
                    }
                }
                if (image_added) {
                    note_unit_galois_image_added(
                            extraction_state.unit_galois_images);
                }
                image_pending = false;
            }
            if (partial_units.full_rank) {
                bool stop = false;
                if (!publish_full_rank(stop)) {
                    return false;
                }
                if (stop) {
                    finished = true;
                    break;
                }
                if (image_pending) {
                    if (!add_full_rank_unit_galois_image(
                                stop, out, image, order, class_group,
                                embeddings, analytic_cache,
                                extraction_state, precision, grh_fallback,
                                validation_bf_max_cutoff,
                                accept_grh_generation)) {
                        return false;
                    }
                    if (stop) {
                        finished = true;
                        break;
                    }
                }
            }
        }

        if (out.is_set() && same_order_parent(out.parent(), &order) &&
            out.free_rank() == rank) {
            for (std::size_t i = 0; !finished && i < candidates.size(); ++i) {
                if (done[i] != 0) {
                    continue;
                }

                {
                    SILEX_PROFILE_SCOPE(class_group.diagnostics(), DiagnosticsModule::unit_group,
                            "unit_group.set_class_relation_units.reduce_relation_units_modulo");
                    if (!reduce_relation_units_modulo(
                                candidates[i], out, embeddings,
                                extraction_state.torsion_precision,
                                &extraction_state)) {
                        return false;
                    }
                }

                RelationTorsionStatus torsion_status =
                        RelationTorsionStatus::inconclusive;
                {
                    SILEX_PROFILE_SCOPE(class_group.diagnostics(), DiagnosticsModule::unit_group,
                            "unit_group.set_class_relation_units.unit_candidate_torsion_status");
                    if (!unit_candidate_torsion_status(
                                torsion_status, extraction_state, candidates[i],
                                embeddings)) {
                        return false;
                    }
                }
                if (torsion_status != RelationTorsionStatus::non_torsion) {
                    continue;
                }

                bool changed = false;
                {
                    SILEX_PROFILE_SCOPE(class_group.diagnostics(), DiagnosticsModule::unit_group,
                            "unit_group.set_class_relation_units.add_dependent_unit");
                    if (!add_dependent_unit(
                                changed, out, candidates[i], embeddings,
                                extraction_state, precision,
                                grh_fallback)) {
                        return false;
                    }
                }
                if (changed) {
                    bool stop = false;
                    {
                        SILEX_PROFILE_SCOPE(class_group.diagnostics(), DiagnosticsModule::unit_group,
                                "unit_group.set_class_relation_units.validation_stop_after_improvement");
                        validation_stop_after_improvement(
                                stop, extraction_state, out, class_group,
                                analytic_cache, order, precision,
                                validation_bf_max_cutoff,
                                accept_grh_generation);
                    }
                    if (stop) {
                        finished = true;
                        break;
                    }
                    FactoredElement image;
                    if (accepted_unit_galois_image(image, extraction_state,
                                                   order, embeddings,
                                                   candidates[i])) {
                        if (!add_full_rank_unit_galois_image(
                                    stop, out, image, order, class_group,
                                    embeddings, analytic_cache,
                                    extraction_state, precision,
                                    grh_fallback, validation_bf_max_cutoff,
                                    accept_grh_generation)) {
                            return false;
                        }
                        if (stop) {
                            finished = true;
                            break;
                        }
                    }
                }
            }

            bool stored_units_reduced = false;
            if (!reduce_stored_relation_units(
                        stored_units_reduced, out, embeddings,
                        extraction_state.torsion_precision,
                        &extraction_state.factored_log_memo)) {
                return false;
            }
            if (stored_units_reduced) {
                extraction_state.clear_dependent_unit_cache();
            }
            if (finished) {
                break;
            }
        }

        if (not_larger > not_larger_bound &&
            unit_candidate_has_unused_relations(batch_state)) {
            not_larger = 0;
        }
        // reference `_unit_group_find_units` (FindUnits.jl:129 and 257-259)
        // resets `not_larger` above the bound while relations are unused and
        // leaves its loop once `not_larger` reaches the bound.  In this
        // batch loop, below full rank, Silex leaves only when every
        // relation is used.  At full rank it follows the reference: a batch
        // ending at the bound with relations unused leaves the remaining
        // batches to the next extraction, after the caller's validation of
        // the full-rank units and its relation refill.  The loop in
        // improve_full_rank_class_relation_units still waits until every
        // relation is used, a remaining departure from the reference.
        if (not_larger >= not_larger_bound) {
            if (!unit_candidate_has_unused_relations(batch_state)) {
                break;
            }
            if (out.is_set() && same_order_parent(out.parent(), &order) &&
                out.free_rank() == rank) {
                SILEX_PROFILE_EVENT(class_group.diagnostics(), DiagnosticsModule::unit_group,
                        "unit_group.set_class_relation_units.full_rank_not_larger_exit");
                break;
            }
        }
    }

    ready = out.is_set() && same_order_parent(out.parent(), &order) &&
            out.free_rank() == rank;
    return true;
}

bool relation_unit_rank_short(const ClassGroupContext& class_group,
                              EmbeddingContext& embeddings,
                              const RelationUnitExtractionState&
                                      extraction_state,
                              slong rank,
                              slong add) noexcept {
    // Every inconclusive case below returns false: the extraction then runs
    // as without the precheck.
    const Order* order = class_group.parent();
    const NumberField* field = order == nullptr ? nullptr : order->parent();
    const slong generators = class_group.generator_count();
    const slong relation_count = class_group.relation_count();
    if (field == nullptr || rank <= 0 || generators <= 0 ||
        !extraction_state.seed_units.empty() ||
        class_group.relation_rank() < generators ||
        relation_count <= generators) {
        return false;
    }
    Signature sig;
    if (embeddings.is_set()) {
        sig = embeddings.signature();
    } else if (!signature(sig, *field)) {
        return false;
    }
    const slong places = sig.r1() + sig.r2();
    if (places - 1 != rank) {
        return false;
    }

    std::vector<slong> basis_indices;
    std::vector<slong> extra_indices;
    if (!relation_basis_extra_indices(basis_indices, extra_indices,
                                      class_group) ||
        static_cast<slong>(basis_indices.size()) != generators ||
        extra_indices.empty()) {
        return false;
    }
    const std::size_t m = static_cast<std::size_t>(generators);
    const std::size_t r = static_cast<std::size_t>(rank);
    flint::FmpzMat valuations(relation_count, generators);
    if (!class_group.relations(flint::FmpzMatRef(valuations))) {
        return false;
    }

    // Extra relations in the order the extraction's first batch reads them
    // (unit_candidate_extra_indices on a copy of its selection state), then
    // the others in index order.  The kernel rank below stops at full rank,
    // so on a set that is not short the precheck computes the generator
    // logs of the basis and of the first selected extras only: entries the
    // extraction's candidate sort then finds in the log cache.
    std::vector<slong> extra_order;
    {
        RelationUnitCandidateBatchState preview;
        preview.relations_used =
                extraction_state.unit_candidate_batch.relations_used;
        preview.extra_relation_count =
                extraction_state.unit_candidate_batch.extra_relation_count;
        preview.random_state =
                extraction_state.unit_candidate_batch.random_state;
        if (!unit_candidate_extra_indices(extra_order, preview,
                                          extra_indices, rank, add)) {
            return false;
        }
        std::vector<char> listed(extra_indices.size(), 0);
        for (const slong index : extra_order) {
            const auto it = std::lower_bound(extra_indices.begin(),
                                             extra_indices.end(), index);
            if (it == extra_indices.end() || *it != index) {
                return false;
            }
            listed[static_cast<std::size_t>(it - extra_indices.begin())] = 1;
        }
        for (std::size_t i = 0; i < extra_indices.size(); ++i) {
            if (listed[i] == 0) {
                extra_order.push_back(extra_indices[i]);
            }
        }
    }

    // Row-major doubles: B (m x m) holds the basis valuation rows and LB
    // (m x r) their generators' product-mode log embeddings, last place
    // dropped (a unit's log vector sums to zero, so dropping one place keeps
    // the rank of unit log vectors); `row` and `unit` hold one extra
    // relation's valuations and log vector.
    std::vector<double> b(m * m);
    std::vector<double> lb(m * r);
    std::vector<double> row(m);
    std::vector<double> unit(r);
    flint::ArbVec logs(places);
    const double max_exact = 4503599627370496.0;  // 2^52
    auto load_row = [&](double* values, double* log_values,
                        slong index) noexcept {
        for (slong j = 0; j < generators; ++j) {
            const flint::FmpzConstRef value = flint::fmpz_mat_entry(
                    flint::FmpzMatConstRef(valuations), index, j);
            if (::fmpz_bits(value.raw()) > 52) {
                return false;
            }
            values[j] = ::fmpz_get_d(value.raw());
        }
        const Element* generator = class_group.relation_generator_at(index);
        // The factor-log cache of the extraction (EmbeddingContext's log
        // cache): a hit returns the stored entry of any precision at or
        // above kUnitRankPrecheckLogPrecision, and a miss stores the entry
        // the candidate sort would store first.
        if (generator == nullptr ||
            !logarithmic_embedding(flint::ArbVecRef(logs), embeddings,
                                   *generator, LogEmbeddingMode::product,
                                   kUnitRankPrecheckLogPrecision)) {
            return false;
        }
        for (std::size_t j = 0; j < r; ++j) {
            const arb_struct* entry = logs.data() + j;
            if (arb_is_finite(entry) == 0 ||
                mag_cmp_2exp_si(arb_radref(entry),
                                kUnitRankPrecheckLogRadiusExp) > 0) {
                return false;
            }
            const double value = ::arf_get_d(arb_midref(entry), ARF_RND_NEAR);
            if (!(std::fabs(value) < max_exact)) {
                return false;
            }
            log_values[j] = value;
        }
        return true;
    };
    for (std::size_t i = 0; i < m; ++i) {
        if (!load_row(b.data() + i * m, lb.data() + i * r,
                      basis_indices[i])) {
            return false;
        }
    }

    // X = B^-1 LB by Gaussian elimination with partial pivoting on [B | LB].
    // B is an exact nonsingular integer matrix (rank `generators`); a pivot
    // this small means the double elimination is not reliable.
    std::vector<double> lu = b;
    std::vector<double> x = lb;
    for (std::size_t k = 0; k < m; ++k) {
        std::size_t pivot = k;
        double best = std::fabs(lu[k * m + k]);
        for (std::size_t i = k + 1; i < m; ++i) {
            const double value = std::fabs(lu[i * m + k]);
            if (value > best) {
                best = value;
                pivot = i;
            }
        }
        if (!(best > kUnitRankPrecheckBasisPivotMin)) {
            return false;
        }
        if (pivot != k) {
            std::swap_ranges(lu.begin() + static_cast<std::ptrdiff_t>(k * m),
                             lu.begin() + static_cast<std::ptrdiff_t>(
                                                  k * m + m),
                             lu.begin() +
                                     static_cast<std::ptrdiff_t>(pivot * m));
            std::swap_ranges(x.begin() + static_cast<std::ptrdiff_t>(k * r),
                             x.begin() + static_cast<std::ptrdiff_t>(
                                                 k * r + r),
                             x.begin() +
                                     static_cast<std::ptrdiff_t>(pivot * r));
        }
        const double inverse = 1.0 / lu[k * m + k];
        for (std::size_t i = k + 1; i < m; ++i) {
            const double factor = lu[i * m + k] * inverse;
            if (factor == 0.0) {
                continue;
            }
            for (std::size_t j = k; j < m; ++j) {
                lu[i * m + j] -= factor * lu[k * m + j];
            }
            for (std::size_t j = 0; j < r; ++j) {
                x[i * r + j] -= factor * x[k * r + j];
            }
        }
    }
    for (std::size_t k = m; k-- > 0;) {
        for (std::size_t j = 0; j < r; ++j) {
            double value = x[k * r + j];
            for (std::size_t i = k + 1; i < m; ++i) {
                value -= lu[k * m + i] * x[i * r + j];
            }
            x[k * r + j] = value / lu[k * m + k];
        }
    }

    // For each extra relation, LE - E X is the log vector of its rational
    // kernel unit (the relation divided by the basis combination with the
    // same valuations); these rows span the log space of the units the
    // extraction can reach from these relations.  Their rank, by the
    // reference pivot rule (buch2.c:2959-2969, compute_multiple_of_R_pivot:
    // the largest unused entry of each vector after elimination, accepted
    // when its binary exponent is above -32), is rank([V | L]) - rank(V).
    // The rank does not depend on the order of the rows; only the double
    // rounding does.
    std::vector<char> used(r, 0);
    std::vector<double> pivot_rows;
    std::vector<std::size_t> pivot_columns;
    pivot_rows.reserve(r * r);
    slong found = 0;
    for (std::size_t i = 0; i < extra_order.size() && found < rank; ++i) {
        if (!load_row(row.data(), unit.data(), extra_order[i])) {
            return false;
        }
        for (std::size_t j = 0; j < r; ++j) {
            double value = unit[j];
            for (std::size_t k = 0; k < m; ++k) {
                value -= row[k] * x[k * r + j];
            }
            unit[j] = value;
        }
        for (std::size_t p = 0; p < pivot_columns.size(); ++p) {
            const double* pivot_row = pivot_rows.data() + p * r;
            const std::size_t column = pivot_columns[p];
            const double factor = unit[column] / pivot_row[column];
            for (std::size_t j = 0; j < r; ++j) {
                unit[j] -= factor * pivot_row[j];
            }
            unit[column] = 0.0;
        }
        std::size_t column = r;
        double best = 0.0;
        for (std::size_t j = 0; j < r; ++j) {
            const double value = std::fabs(unit[j]);
            if (used[j] == 0 && value > best) {
                best = value;
                column = j;
            }
        }
        if (column == r || !(best >= kUnitRankPrecheckPivotMin)) {
            continue;
        }
        used[column] = 1;
        pivot_columns.push_back(column);
        pivot_rows.insert(pivot_rows.end(), unit.begin(), unit.end());
        ++found;
    }
    return found < rank;
}

}  // namespace detail

using detail::AnalyticClassRegulatorCache;
using detail::ValidateRefineSummary;
using detail::class_group_order_is_one;
using detail::initial_relation_kernel_target;
using detail::kComputeAnalyticBumpMaxPasses;
using detail::kComputePostFinitePhaseBudget;
using detail::kDefaultComputePrecision;
using detail::kRankOneAdaptiveSurplus;
using detail::max_slong;
using detail::missing_unit_target_bump;
using detail::rank_zero_torsion;
using detail::relation_kernel_independent_unit_count;
using detail::recompute_units_from_class_context;
using detail::set_class_relation_units;
using detail::set_hnf_units;
using detail::try_validate_refine_extra_pass;
using detail::try_validate_refine_loop;
using detail::validation_target_bump;

bool OrderUnitGroup::compute(const Order& order) noexcept {
    SILEX_PROFILE_SCOPE(diagnostics_, DiagnosticsModule::unit_group,
                        "unit_group.compute");
    if (!order.is_defined() || order.parent() == nullptr || !order.has_basis()) {
        return false;
    }

    slong rank = -1;
    if (!unit_rank(rank, *order.parent())) {
        return false;
    }

    if (rank != 0) {
        // `quadratic_fundamental_unit` accepts the explicit quadratic
        // backend and any polynomial-defined field with monic integral
        // x^2+bx+c of positive nonsquare discriminant.
        if (rank != 1 || order.degree() != 2) {
            return false;
        }
        if (!order.is_maximal()) {
            // Reference `unit_group_non_maximal` (PicardGroup.jl:24): the
            // units of the maximal order, then `_unit_group_non_maximal`.
            Order maximal(*order.parent());
            OrderUnitGroup maximal_units;
            maximal_units.set_diagnostics(diagnostics_);
            return maximal.maximal_order(order) && maximal.is_maximal() &&
                   maximal_units.compute(maximal) &&
                   compute_from_maximal_order_units(order, maximal_units);
        }

        Element epsilon(*order.parent());
        FactoredElement generator(*order.parent());
        EmbeddingContext embeddings(*order.parent());
        OrderUnitGroup candidate(order);
        candidate.set_diagnostics(diagnostics_);
        if (!candidate.is_defined() ||
            !quadratic_fundamental_unit(epsilon, *order.parent()) ||
            !generator.set_element(epsilon) ||
            !candidate.set_units(order, FactoredElementSpan(&generator, 1),
                                 embeddings, kDefaultComputePrecision)) {
            return false;
        }
        candidate.certification_ = CertificationMode::proven;
        swap(candidate);
        return true;
    }

    OrderUnitGroup candidate(order);
    candidate.set_diagnostics(diagnostics_);
    if (!candidate.is_defined() ||
        !rank_zero_torsion(flint::FmpzRef(candidate.torsion_order_),
                           candidate.torsion_generator_, order)) {
        return false;
    }

    candidate.clear_free_generators_();
    flint::arb_one(candidate.regulator_);
    candidate.has_regulator_ = true;
    candidate.certification_ = CertificationMode::proven;
    candidate.is_set_ = true;

    swap(candidate);
    return true;
}

bool OrderUnitGroup::compute_with_relation_class_group_(
        ClassGroupContext& class_group,
        const Order& order,
        flint::FmpzConstRef factor_base_bound,
        const ClassGroupComputeOptions& options,
        slong precision,
        slong rank,
        const DiagnosticsContext* active_diagnostics) noexcept {
    SILEX_PROFILE_SCOPE(active_diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.compute_with_relation_class_group");

    const bool transaction =
            detail::uses_class_unit_kernel(
                    class_group.class_unit_transaction_context_);
    if (options.requested_certification == CertificationMode::grh &&
        !transaction) {
        return false;
    }

    detail::ClassGroupRelationOptions local_options =
            detail::class_group_relation_options(order, options);
    local_options.diagnostics = active_diagnostics;
    // reference `class_group_ctx` is tentative in every degree; unconditional
    // proof belongs to the enclosing `_class_unit_group` computation.  Keep
    // the legacy selector's specialized quadratic request, but do not require
    // quadratic-backend metadata at this strict source-route boundary.
    local_options.requested_certification =
            order.degree() == 2 && !transaction
            ? options.requested_certification
            : CertificationMode::unknown;

    ClassGroupContext candidate_class_group;
    candidate_class_group.class_unit_transaction_context_ =
            class_group.class_unit_transaction_context_;
    candidate_class_group.set_diagnostics(active_diagnostics);
    // Called only where the computation fails: names the candidate or
    // relation cap, if one stopped the latest relation-search slice, in the
    // transaction report (relation_search_budget_internal.hpp).
    auto record_relation_search_budget_cap =
            [&candidate_class_group]() noexcept {
        detail::ClassUnitTransactionContext* const run_context =
                candidate_class_group.class_unit_transaction_context_;
        if (run_context != nullptr &&
            candidate_class_group.private_storage_ != nullptr) {
            run_context->audit.relation_search_budget_cap =
                    candidate_class_group.private_storage_
                            ->lll_route_budget_cap;
        }
    };
    bool tentative_ok = false;
    {
        SILEX_PROFILE_SCOPE(
                active_diagnostics, DiagnosticsModule::unit_group,
                "unit_group.compute_with_relation_class_group.tentative_candidate");
        detail::ClassUnitTransactionContext* const run_context =
                candidate_class_group.class_unit_transaction_context_;
        ClassGroupContext::SpecializedRelationBackendStatus form_status =
                ClassGroupContext::SpecializedRelationBackendStatus::
                        unavailable;
        if (run_context != nullptr &&
            run_context->audit.policy.relations ==
                    detail::NativeRelationStrategy::real_quadratic_forms) {
            form_status = candidate_class_group
                                  .compute_tentative_real_quadratic_form_candidate_(
                                          order, factor_base_bound,
                                          local_options);
            // A route that cannot run on this order declines, and today's
            // LLL route runs it from scratch (decision Q-U3 a of
            // docs/specs/real-quadratic-forms.md Section 12.1).
            if (form_status == ClassGroupContext::
                                       SpecializedRelationBackendStatus::
                                               unavailable) {
                SILEX_PROFILE_EVENT(
                        active_diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.real_quadratic_forms_declined");
                run_context->audit.policy.relations =
                        detail::NativeRelationStrategy::lll;
            }
        }
        tentative_ok =
                form_status == ClassGroupContext::
                                       SpecializedRelationBackendStatus::
                                               succeeded ||
                (form_status == ClassGroupContext::
                                        SpecializedRelationBackendStatus::
                                                unavailable &&
                 candidate_class_group.compute_tentative_candidate_(
                         order, factor_base_bound, local_options));
    }
    if (!tentative_ok) {
        record_relation_search_budget_cap();
        return false;
    }
    if (options.requested_certification == CertificationMode::grh &&
        candidate_class_group.factor_base_generation_status() !=
                ProofState::verified &&
        !detail::ClassGroupCertificationAccess::
                grh_factor_base_generation_covered(candidate_class_group)) {
        // A grh request is accepted only by the analytic index-one test or,
        // for an imaginary quadratic field with |D| < 2^34, by the exact
        // class number; both need factor-base generation (the exact route
        // reads the same GRH record, rank_zero_quadratic_class_index_bound):
        // unconditional (the base reaches the proven generation requirement:
        // factor_base_class_group_bound, or Zimmert's twin-class bound
        // where it applies) or, inside this grh request, under
        // GRH (the base contains every prime ideal of norm at most the GRH
        // bound min(BDF, Bach); record_grh_factor_base_generation).  See
        // docs/reference/algorithms_and_sources.rst, "Class groups and
        // order units".  The grh factor base is built once, above, and the
        // continuation below never rebuilds it or runs a generation proof,
        // so missing coverage here is final and the loop could only extend
        // relations until max_relations.  Fail closed now.
        // Unreachable under the current policy: every grh policy builds a
        // norm-bounded base for the LLL route, whose build writes the GRH
        // generation record or fails before this point.  Kept as a guard in
        // case the policy changes.
        SILEX_LOG(active_diagnostics, DiagnosticsModule::unit_group,
                  LogLevel::detail,
                  "grh class/unit request failed closed: the factor base "
                  "covers neither the Minkowski-type nor the GRH "
                  "generation bound");
        return false;
    }
    // The Minkowski-type generation check stays keyed to unconditional
    // generation: GRH coverage never sets the verified status it checks.
    if (options.requested_certification == CertificationMode::proven ||
        (options.requested_certification == CertificationMode::grh &&
         candidate_class_group.factor_base_generation_status() ==
                 ProofState::verified)) {
        flint::Fmpz required_bound;
        if (!candidate_class_group.factor_base_generation_bound(
                    flint::FmpzRef(required_bound)) ||
            !candidate_class_group.check_factor_base_generation_bound(
                    flint::FmpzConstRef(required_bound))) {
            return false;
        }
    }

    OrderUnitGroup candidate_units(order);
    OrderUnitGroup scratch_units(order);
    candidate_units.set_diagnostics(active_diagnostics);
    scratch_units.set_diagnostics(active_diagnostics);
    EmbeddingContext embeddings(*order.parent());
    if (!candidate_units.is_defined() || !scratch_units.is_defined()) {
        return false;
    }
    // The relation search above usually built the order's Minkowski rows,
    // which isolated the roots of the defining polynomial in the order's own
    // embedding context.  Start from a copy of those certified roots instead
    // of isolating them a second time.  The copy keeps that context's place
    // order and precision, so the unit stage's balls can differ from those of
    // a fresh isolation at its own first request (they are tighter when the
    // order context isolated at a higher precision); requests above that
    // precision refine the copy as usual.  The unit stage keeps its own context
    // (and logarithmic-embedding cache) because the order context is also
    // refined by later Minkowski-row builds.  When the order context has no
    // roots, or the copy fails, this context isolates on first use as before.
    if (const EmbeddingContext* order_embeddings =
                detail::OrderAccess::minkowski_embedding_context(order);
        order_embeddings != nullptr && order_embeddings->is_set()) {
        if (detail::EmbeddingContextAccess::seed_roots(embeddings,
                                                       *order_embeddings)) {
            SILEX_PROFILE_EVENT(active_diagnostics,
                                DiagnosticsModule::unit_group,
                                "unit_group.embedding_context_seeded");
        }
    }

    AnalyticClassRegulatorCache analytic_cache;
    detail::RelationUnitExtractionState relation_unit_state;
    slong unit_add = 0;
    slong unit_improved = 0;
    detail::ValidationUnitRefreshOptions refresh_options;
    refresh_options.accept_grh_generation =
            options.requested_certification == CertificationMode::grh;
    // A grh request repeats the validation's bounded class-relation
    // saturation once per loop iteration; while h_cand and the candidate
    // regulator stay put, a pass that found nothing is not run again (see
    // detail::RelationSaturationMemo).
    // The same memo defers that pass behind relation extension until an
    // extension slice fails or appends nothing, or validation accepts
    // (RelationSaturationMemo::defer_until_extension_stalls; reference
    // Clgp.jl:248-258).
    detail::RelationSaturationMemo relation_saturation_memo;
    if (options.requested_certification == CertificationMode::grh) {
        relation_saturation_memo.defer_until_extension_stalls = true;
        refresh_options.relation_saturation_memo = &relation_saturation_memo;
    }
    if (rank > 1 || (transaction && rank > 0)) {
        refresh_options.relation_unit_state = &relation_unit_state;
        refresh_options.unit_add = &unit_add;
        refresh_options.unit_improved = &unit_improved;
        refresh_options.rank = rank;
        refresh_options.validation_bf_max_cutoff =
                detail::validation_bf_max_cutoff_for_options(order, options);
        refresh_options.use_class_relation_units = true;
        refresh_options.require_source_units =
                transaction;
    }
    // A grh request on a field defined by Phi_m seeds the cyclotomic units
    // (source add_cyclotomic_units, buch2.c:3626-3636, called at :3873 before
    // any relation search), each checked exactly to be integral with norm
    // +-1.  They count toward the kernel-unit need below as the source
    // counts them in zc (buch2.c:4060).  A field defined by psi_n, the
    // maximal real subfield of Q(zeta_n), seeds exactly rank independent
    // real cyclotomic units, checked the same way
    // (detail::real_cyclotomic_field_units); the source seeds nothing there
    // (nfcyclotomicunits returns no units when w <= 6, buch2.c:3594), so this
    // is Silex's own.  A failed construction only leaves the seeds out.
    if (options.requested_certification == CertificationMode::grh &&
        rank > 0) {
        std::vector<Element> cyclotomic_units;
        bool constructed = detail::cyclotomic_field_units(cyclotomic_units,
                                                          *order.parent());
        if (constructed && cyclotomic_units.empty() &&
            detail::real_cyclotomic_defining_polynomial_index(
                    *order.parent()) != 0) {
            constructed = detail::real_cyclotomic_field_units(
                    cyclotomic_units, *order.parent(), embeddings);
        }
        if (constructed) {
            for (const Element& unit : cyclotomic_units) {
                FactoredElement seed(*order.parent());
                if (!seed.is_defined() || !seed.set_element(unit)) {
                    relation_unit_state.seed_units.clear();
                    break;
                }
                relation_unit_state.seed_units.push_back(std::move(seed));
            }
        }
    }
    const slong seed_unit_count =
            static_cast<slong>(relation_unit_state.seed_units.size());
    auto kernel_units_suffice = [&]() noexcept {
        const slong kernel_units =
                candidate_class_group.relation_kernel_unit_count();
        return kernel_units >= rank ||
               seed_unit_count >= rank - kernel_units;
    };
    bool do_units = rank == 0 || kernel_units_suffice();
    // Refill state across loop rounds (see the refill below).
    slong relation_refill_target = detail::kRelationRefillInitial;
    flint::Fmpz previous_refill_index_bound;
    bool have_previous_refill_bound = false;
    bool previous_refill_class_unchanged = false;
    slong repeated_refill_rounds = 0;
    // grh refill rounds that ended without a full-rank unit candidate
    // (including rounds that skip unit extraction), and
    // the target of the previous refill
    // (detail::stalled_unit_relation_refill_target).
    slong rank_stalled_refill_rounds = 0;
    slong previous_relation_refill_target = detail::kRelationRefillInitial;
    for (;;) {
        bool candidate_units_ready = false;
        bool certified = false;
        bool rank_complete = false;
        ValidateRefineSummary validate_summary;
        slong revalidate_passes_done = 0;
        bool candidate_units_from_current_class_context = false;
        // The unit_add of this round's grh unit extraction when the
        // unit-rank precheck skipped it, -1 otherwise.
        slong skipped_extraction_unit_add = -1;

        {
            SILEX_PROFILE_SCOPE(
                    active_diagnostics, DiagnosticsModule::unit_group,
                    "unit_group.compute_with_relation_class_group.unit_extraction");
            if (rank == 0) {
                SILEX_PROFILE_EVENT(active_diagnostics,
                                    DiagnosticsModule::unit_group,
                                    "unit_group.rank_zero_units");
                if (!candidate_units.compute(order)) {
                    return false;
                }
                candidate_units_ready = true;
            } else if (order.degree() == 2 && !transaction &&
                       candidate_units.compute(order)) {
                candidate_units_ready = true;
            } else if (options.requested_certification ==
                               CertificationMode::proven &&
                       refresh_options.use_class_relation_units) {
                SILEX_PROFILE_EVENT(active_diagnostics,
                                    DiagnosticsModule::unit_group,
                                    "unit_group.class_relation_units");
                if (!set_class_relation_units(
                            candidate_units_ready, unit_improved,
                            candidate_units, order, candidate_class_group,
                            embeddings, analytic_cache, relation_unit_state,
                            precision, rank, unit_add,
                            refresh_options.validation_bf_max_cutoff,
                            refresh_options.accept_grh_generation)) {
                    return false;
                }
                if (!candidate_units_ready) {
                    SILEX_LOG(active_diagnostics, DiagnosticsModule::unit_group,
                              LogLevel::detail,
                              "class/unit unit extraction did not yet "
                              "produce a full-rank unit group");
                }
                if (unit_add == WORD_MAX) {
                    return false;
                }
                ++unit_add;
            } else if (options.requested_certification ==
                       CertificationMode::proven) {
                SILEX_PROFILE_EVENT(active_diagnostics,
                                    DiagnosticsModule::unit_group,
                                    "unit_group.recompute_units");
                if (!recompute_units_from_class_context(
                            candidate_units, order, candidate_class_group,
                            embeddings, analytic_cache, true,
                            detail::ValidationRecomputeCause::
                                    initial_requested_proven,
                            precision)) {
                    return false;
                }
                candidate_units_ready = true;
            } else if (!do_units) {
                SILEX_LOG(active_diagnostics, DiagnosticsModule::unit_group,
                          LogLevel::detail,
                          "class/unit loop skipped unit extraction");
                if (candidate_units.is_set() &&
                    same_order_parent(candidate_units.parent(), &order) &&
                    candidate_units.free_rank() == rank) {
                    // reference's do_units flag only skips _unit_group_find_units;
                    // an already full-rank unit context is still validated against
                    // the extended class context in the same loop iteration.
                    candidate_units_ready = true;
                }
            } else {
                // grh unit-rank precheck (detail::relation_unit_rank_short,
                // after reference buch2.c compute_multiple_of_R): a relation
                // set whose kernel cannot reach full unit rank goes straight
                // to the relation extension, as the extraction would find
                // the group below full rank.  It runs on degree
                // detail::kUnitRankPrecheckMinDegree and up only, and never
                // replaces an extraction that could improve a full-rank
                // candidate, nor the extraction of a round whose result
                // below full rank would stop the attempt as rank-stalled
                // (detail::grh_small_field_early_rank_stall_due).
                bool skip_extraction = false;
                if (options.requested_certification == CertificationMode::grh &&
                    order.degree() >= detail::kUnitRankPrecheckMinDegree &&
                    !(candidate_units.is_set() &&
                      same_order_parent(candidate_units.parent(), &order) &&
                      candidate_units.free_rank() == rank) &&
                    !detail::grh_small_field_early_rank_stall_due(
                            candidate_class_group
                                    .class_unit_transaction_context_) &&
                    !detail::ComputeTestSeams::unit_rank_precheck_disabled()) {
                    SILEX_PROFILE_SCOPE(
                            active_diagnostics, DiagnosticsModule::unit_group,
                            "unit_group.unit_rank_precheck");
                    skip_extraction =
                            detail::ComputeTestSeams::
                                    take_forced_unit_rank_precheck_short() ||
                            detail::relation_unit_rank_short(
                                    candidate_class_group, embeddings,
                                    relation_unit_state, rank, unit_add);
                }
                if (skip_extraction) {
                    SILEX_PROFILE_EVENT(active_diagnostics,
                                        DiagnosticsModule::unit_group,
                                        "unit_group.unit_rank_precheck_short");
                    detail::ComputeTestSeams::count_unit_rank_precheck_skip();
                    SILEX_LOG(active_diagnostics, DiagnosticsModule::unit_group,
                              LogLevel::detail,
                              "class/unit unit-rank precheck: relations "
                              "below full unit rank; extraction skipped");
                    // What set_class_relation_units leaves on a set below
                    // full rank: no ready candidate and no improvement.
                    candidate_units_ready = false;
                    unit_improved = 0;
                    skipped_extraction_unit_add = unit_add;
                } else {
                    SILEX_PROFILE_EVENT(active_diagnostics,
                                        DiagnosticsModule::unit_group,
                                        "unit_group.class_relation_units");
                    // After a refill that left the class order unchanged
                    // a full-rank extraction reads the new relations first
                    // (improve_full_rank_class_relation_units).
                    if (!set_class_relation_units(
                                candidate_units_ready, unit_improved,
                                candidate_units, order,
                                candidate_class_group, embeddings,
                                analytic_cache, relation_unit_state,
                                precision, rank, unit_add,
                                refresh_options.validation_bf_max_cutoff,
                                refresh_options.accept_grh_generation,
                                options.requested_certification ==
                                                CertificationMode::grh &&
                                        previous_refill_class_unchanged)) {
                        return false;
                    }
                }
                if (!candidate_units_ready) {
                    SILEX_LOG(active_diagnostics, DiagnosticsModule::unit_group,
                              LogLevel::detail,
                              "class/unit unit extraction did not yet "
                              "produce a full-rank unit group");
                    // grh small-field first attempt: stop as rank-stalled
                    // after kGrhSmallFieldEarlyStallExtractions such
                    // extractions when the Galois-image retry can run
                    // (detail::grh_small_field_early_rank_stall).
                    if (detail::grh_small_field_early_rank_stall(
                                candidate_class_group
                                        .class_unit_transaction_context_,
                                order, active_diagnostics)) {
                        return false;
                    }
                }
                if (unit_add == WORD_MAX) {
                    return false;
                }
                ++unit_add;
                // reference _class_unit_group (Clgp.jl) finds units once per
                // outer iteration and _validate_class_unit_group does not
                // rebuild them, so the grh validation loop skips its unit
                // recompute until the class context changes.
                candidate_units_from_current_class_context = true;
            }
        }
        auto validate_candidate = [&]() noexcept {
            SILEX_PROFILE_SCOPE(
                    active_diagnostics, DiagnosticsModule::unit_group,
                    "unit_group.compute_with_relation_class_group.validate_candidate");
            rank_complete = candidate_units.free_rank() == rank;
            if (options.requested_certification == CertificationMode::grh) {
                if (try_validate_refine_loop(
                            candidate_class_group, candidate_units,
                            scratch_units, order, options, embeddings,
                            analytic_cache, validate_summary, precision,
                            candidate_units_from_current_class_context,
                            refresh_options)) {
                    return true;
                }
                return try_validate_refine_extra_pass(
                        revalidate_passes_done, candidate_class_group,
                        candidate_units, scratch_units, order, options,
                        embeddings, analytic_cache, validate_summary,
                        precision, false, refresh_options);
            }
            if (options.requested_certification != CertificationMode::proven) {
                bool validated = false;
                if (!detail::unknown_candidate_validated(
                            validated, relation_unit_state,
                            validate_summary, candidate_units,
                            candidate_class_group, order, analytic_cache,
                            rank, precision,
                            refresh_options.accept_grh_generation)) {
                    return false;
                }
                return validated;
            }
            if (try_validate_refine_loop(
                        candidate_class_group, candidate_units, scratch_units,
                        order, options, embeddings, analytic_cache,
                        validate_summary, precision, false,
                        refresh_options)) {
                return true;
            }
            return try_validate_refine_extra_pass(
                    revalidate_passes_done, candidate_class_group,
                    candidate_units, scratch_units, order, options, embeddings,
                    analytic_cache, validate_summary, precision, false,
                    refresh_options);
        };

        if (candidate_units_ready && validate_candidate()) {
            certified = true;
        }

        // grh small-field attempt only (ClassUnitTransactionContext::
        // grh_small_field_attempt), once its relation search can add nothing
        // more (the two stall exits below): with a full-rank candidate whose
        // last grh validation failed with an index bound idx, 1 < idx < 20,
        // saturate the units at the primes p < 2 idx, in increasing order
        // until one saturates, rebuild the presentation and run the same grh
        // validation again, repeating while the index bound decreases.  This
        // is the small-index loop of reference v0.38.6
        // Clgp.jl:_class_unit_group (lines 267-281; the unknown-mode port is
        // detail::unknown_small_index_saturation).  The reference runs it
        // after every failed validation; run there it made attempts that
        // publish without it up to five times slower, so Silex runs it only
        // where the attempt would otherwise be discarded.  Saturation only
        // proposes units and class relations; the validation that accepts
        // is unchanged.  Where the reference asserts (no prime saturates, or
        // the index bound does not decrease) the loop stops and the attempt
        // fails as before, falling back to the minimum-size base.
        auto small_field_small_index_saturation =
                [&](bool& validated) noexcept {
            validated = false;
            if (!candidate_units_ready || !rank_complete ||
                options.requested_certification != CertificationMode::grh ||
                candidate_class_group.class_unit_transaction_context_ ==
                        nullptr ||
                !candidate_class_group.class_unit_transaction_context_
                         ->grh_small_field_attempt ||
                !candidate_class_group.has_presentation() ||
                !flint::fmpz_fits_si(flint::FmpzConstRef(
                        validate_summary.last_index_bound))) {
                return true;
            }
            SILEX_PROFILE_SCOPE(
                    active_diagnostics, DiagnosticsModule::unit_group,
                    "unit_group.grh_small_field_small_index_saturation");
            constexpr double kSmallIndexStable = 3.5;
            slong index_bound = flint::fmpz_get_si(
                    flint::FmpzConstRef(validate_summary.last_index_bound));
            while (index_bound > 1 && index_bound < 20) {
                bool saturated = false;
                detail::SaturationCandidateProcessingResult last_result;
                for (slong p = 2; !saturated && p < 2 * index_bound;) {
                    if (!detail::saturate_class_unit_context(
                                saturated, last_result,
                                candidate_class_group, candidate_units,
                                embeddings, relation_unit_state, p,
                                kSmallIndexStable, precision)) {
                        return false;
                    }
                    if (!saturated && !detail::next_prime_slong(p, p)) {
                        return false;
                    }
                }
                if (!saturated) {
                    return true;
                }
                if (!detail::rebuild_saturated_presentation(
                            candidate_class_group)) {
                    return false;
                }
                if (validate_candidate()) {
                    validated = true;
                    return true;
                }
                if (!flint::fmpz_fits_si(flint::FmpzConstRef(
                            validate_summary.last_index_bound))) {
                    return true;
                }
                const slong next_index_bound = flint::fmpz_get_si(
                        flint::FmpzConstRef(
                                validate_summary.last_index_bound));
                if (next_index_bound >= index_bound) {
                    return true;
                }
                index_bound = next_index_bound;
            }
            return true;
        };

        // grh small-field attempt only: notes in the run context that the
        // attempt stops at one of the two relation-search stall exits below
        // with a unit group of less than full rank, so the transaction may
        // retry the small-field base with Galois images
        // (compute_class_unit_transaction, the Galois-image retry).
        auto note_small_field_rank_stall = [&]() noexcept {
            detail::ClassUnitTransactionContext* const run =
                    candidate_class_group.class_unit_transaction_context_;
            if (run != nullptr && run->grh_small_field_attempt &&
                !(candidate_units_ready && rank_complete)) {
                run->grh_small_field_rank_stalled = true;
            }
        };

        bool saturation_at_two_rebuilt = false;
        if (!certified && candidate_units_ready && rank_complete &&
            options.requested_certification == CertificationMode::unknown) {
            if (unit_improved == 1 &&
                !relation_unit_state.saturation_at_two_done) {
                bool saturation_at_two_validated = false;
                if (!detail::unknown_saturation_at_two(
                            saturation_at_two_validated,
                            saturation_at_two_rebuilt, relation_unit_state,
                            validate_summary, candidate_class_group,
                            candidate_units, embeddings, analytic_cache,
                            order, rank, precision, active_diagnostics,
                            refresh_options.accept_grh_generation)) {
                    return false;
                }
                if (saturation_at_two_validated) {
                    certified = true;
                }
            }
        }

        if (!certified && candidate_units_ready && rank_complete &&
            options.requested_certification == CertificationMode::unknown) {
            bool saturation_validated = false;
            bool saturation_attempted = false;
            if (!detail::unknown_small_index_saturation(
                        saturation_validated, saturation_attempted,
                        relation_unit_state, validate_summary,
                        candidate_class_group, candidate_units, embeddings,
                        analytic_cache, order, rank, precision,
                        active_diagnostics,
                        refresh_options.accept_grh_generation,
                        saturation_at_two_rebuilt)) {
                return false;
            }
            if (saturation_validated) {
                certified = true;
            } else if (saturation_attempted) {
                return false;
            }
        }

        if (certified) {
            if (!detail::complete_requested_proven_relation_saturation(
                        candidate_class_group, candidate_units, order,
                        options, analytic_cache, precision)) {
                certified = false;
            }
        }

        // Publishes the certified candidate pair into the caller's objects.
        auto publish_certified = [&]() noexcept {
            if (options.requested_certification == CertificationMode::grh) {
                SILEX_PROFILE_SCOPE(
                        active_diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.compute_with_relation_class_group.publish_grh_labels");
                // reference Clgp.jl:_class_unit_group publishes this
                // completed pair after analytic index-one validation and
                // skips only the later unconditional class- and unit-group
                // proof passes.  Silex also requires computed torsion before
                // the grh labels and fails closed otherwise; the caller's
                // objects are not touched.
                if (!detail::ClassGroupCertificationAccess::publish_grh_labels(
                            candidate_class_group, candidate_units,
                            active_diagnostics)) {
                    return false;
                }
            }
            {
                SILEX_PROFILE_SCOPE(
                        active_diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.compute_with_relation_class_group.publish_swap");
                class_group.swap(candidate_class_group);
            }
            class_group.set_diagnostics(active_diagnostics);
            swap(candidate_units);
            set_diagnostics(active_diagnostics);
            SILEX_VERBOSE(active_diagnostics, DiagnosticsModule::unit_group,
                          VerboseLevel::progress,
                          "class/unit computation finished");
            return true;
        };
        if (certified) {
            return publish_certified();
        }

        // A round whose grh unit extraction the unit-rank precheck skipped
        // runs it before a relation-search stall exit, on the relations at
        // that exit (a failed extension may have appended some), and
        // validates and publishes as the round would have; with the round
        // that would take the early rank stall never skipped
        // (detail::grh_small_field_early_rank_stall_due), a deficit the
        // precheck reports wrongly costs the extension only and cannot end
        // the attempt without the extraction.  `published` is set when the
        // candidate was published.
        auto run_skipped_extraction = [&](bool& published) noexcept {
            published = false;
            if (skipped_extraction_unit_add < 0) {
                return true;
            }
            const slong skipped_add = skipped_extraction_unit_add;
            skipped_extraction_unit_add = -1;
            SILEX_PROFILE_EVENT(active_diagnostics,
                                DiagnosticsModule::unit_group,
                                "unit_group.unit_rank_precheck_late_extraction");
            detail::ComputeTestSeams::count_unit_rank_precheck_late_extraction();
            if (!set_class_relation_units(
                        candidate_units_ready, unit_improved, candidate_units,
                        order, candidate_class_group, embeddings,
                        analytic_cache, relation_unit_state, precision, rank,
                        skipped_add, refresh_options.validation_bf_max_cutoff,
                        refresh_options.accept_grh_generation)) {
                return false;
            }
            if (!candidate_units_ready || !validate_candidate() ||
                !detail::complete_requested_proven_relation_saturation(
                        candidate_class_group, candidate_units, order,
                        options, analytic_cache, precision)) {
                return true;
            }
            if (!publish_certified()) {
                return false;
            }
            published = true;
            return true;
        };

        const slong relation_count_before =
                candidate_class_group.relation_count();
        flint::Fmpz class_order_before;
        {
            SILEX_PROFILE_SCOPE(
                    active_diagnostics, DiagnosticsModule::unit_group,
                    "unit_group.compute_with_relation_class_group.class_order_before");
            if (!candidate_class_group.order(
                        flint::FmpzRef(class_order_before))) {
                return false;
            }
        }
        // A grh validation repeats when it ends with the same index bound
        // (> 1) as before the previous refill and that refill left the class
        // order unchanged.  The refill grows from the second consecutive
        // repeat on (detail::next_relation_refill_target); the first refill
        // and every other round use the reference 2.
        const bool refill_repeated =
                options.requested_certification == CertificationMode::grh &&
                have_previous_refill_bound &&
                previous_refill_class_unchanged &&
                flint::fmpz_cmp_ui(
                        flint::FmpzConstRef(validate_summary.last_index_bound),
                        1) > 0 &&
                flint::fmpz_equal(
                        flint::FmpzConstRef(validate_summary.last_index_bound),
                        flint::FmpzConstRef(previous_refill_index_bound));
        if (!refill_repeated) {
            repeated_refill_rounds = 0;
        } else if (repeated_refill_rounds < WORD_MAX) {
            ++repeated_refill_rounds;
        }
        relation_refill_target = detail::next_relation_refill_target(
                relation_refill_target, repeated_refill_rounds);
        // A round that ends without a full-rank unit candidate (including
        // one that skips unit extraction) also grows the refill from the
        // detail::kRelationRefillRankStallStart-th such round on.
        if (options.requested_certification == CertificationMode::grh &&
            rank > 0 && !candidate_units_ready &&
            !detail::ComputeTestSeams::rank_stall_refill_growth_disabled()) {
            if (rank_stalled_refill_rounds < WORD_MAX) {
                ++rank_stalled_refill_rounds;
            }
            relation_refill_target =
                    detail::stalled_unit_relation_refill_target(
                            relation_refill_target,
                            previous_relation_refill_target,
                            rank_stalled_refill_rounds);
        }
        previous_relation_refill_target = relation_refill_target;
        if (relation_refill_target > detail::kRelationRefillInitial) {
            SILEX_PROFILE_EVENT(active_diagnostics,
                                DiagnosticsModule::unit_group,
                                "unit_group.relation_refill_grown");
        }
        detail::ClassGroupRelationOptions extend_options = local_options;
        extend_options.extension_relation_target = relation_refill_target;
        // The torsion-redundant pair skip of the refill phase is limited to
        // grh requests, the mode it was measured in.
        extend_options.refill_pair_torsion_skip =
                options.requested_certification == CertificationMode::grh;
        bool extend_ok = false;
        {
            SILEX_PROFILE_SCOPE(
                    active_diagnostics, DiagnosticsModule::unit_group,
                    "unit_group.compute_with_relation_class_group.extend_relations");
            extend_ok = detail::ComputeTestSeams::
                                take_continuation_appends_nothing()
                    ? true
                    : candidate_class_group.class_unit_transaction_context_ !=
                                      nullptr &&
                              candidate_class_group
                                              .class_unit_transaction_context_
                                              ->audit.policy.relations ==
                                      detail::NativeRelationStrategy::
                                              real_quadratic_forms
                    ? candidate_class_group
                              .extend_real_quadratic_form_relations_(
                                      order, extend_options)
                    : candidate_class_group.extend_tentative_relations_(
                              order, factor_base_bound, extend_options);
        }
        const bool extension_progress = extend_ok &&
                candidate_class_group.relation_count() > relation_count_before;
        bool deferred_saturation_changed = false;
        if (!extension_progress &&
            !detail::run_deferred_class_relation_saturation(
                    deferred_saturation_changed, candidate_class_group,
                    candidate_units, options, relation_saturation_memo)) {
            return false;
        }
        // A bounded pass deferred behind this extension runs now, since
        // the extension failed or appended nothing; when it finds relations
        // the loop goes on as after an extension slice.
        if (!extend_ok && !deferred_saturation_changed) {
            SILEX_LOG(active_diagnostics, DiagnosticsModule::unit_group,
                      LogLevel::detail,
                      "class/unit continuation did not add a relation "
                      "slice");
            bool skipped_published = false;
            if (!run_skipped_extraction(skipped_published)) {
                return false;
            }
            if (skipped_published) {
                return true;
            }
            bool saturation_validated = false;
            if (!small_field_small_index_saturation(saturation_validated)) {
                return false;
            }
            if (saturation_validated) {
                return publish_certified();
            }
            note_small_field_rank_stall();
            record_relation_search_budget_cap();
            return false;
        }
        if (!extension_progress && !deferred_saturation_changed) {
            SILEX_LOG(active_diagnostics, DiagnosticsModule::unit_group,
                      LogLevel::detail,
                      "class/unit continuation made no relation "
                      "progress");
            bool skipped_published = false;
            if (!run_skipped_extraction(skipped_published)) {
                return false;
            }
            if (skipped_published) {
                return true;
            }
            bool saturation_validated = false;
            if (!small_field_small_index_saturation(saturation_validated)) {
                return false;
            }
            if (saturation_validated) {
                return publish_certified();
            }
            note_small_field_rank_stall();
            record_relation_search_budget_cap();
            return false;
        }
        if (extension_progress &&
            relation_saturation_memo.extension_rounds < WORD_MAX) {
            ++relation_saturation_memo.extension_rounds;
        }
        flint::Fmpz class_order_after;
        {
            SILEX_PROFILE_SCOPE(
                    active_diagnostics, DiagnosticsModule::unit_group,
                    "unit_group.compute_with_relation_class_group.class_order_after");
            if (!candidate_class_group.order(
                        flint::FmpzRef(class_order_after))) {
                return false;
            }
        }
        const bool class_order_unchanged =
                flint::fmpz_equal(flint::FmpzConstRef(class_order_before),
                                  flint::FmpzConstRef(class_order_after));
        flint::fmpz_set(flint::FmpzRef(previous_refill_index_bound),
                        flint::FmpzConstRef(validate_summary.last_index_bound));
        have_previous_refill_bound = true;
        previous_refill_class_unchanged = class_order_unchanged;
        if (class_order_unchanged) {
            do_units = kernel_units_suffice();
        } else {
            if (unit_add > WORD_MAX - 2) {
                return false;
            }
            unit_add += 2;
            do_units = false;
        }
    }
}

bool OrderUnitGroup::compute_with_class_group(
        ClassGroupContext& class_group,
        const Order& order,
        flint::FmpzConstRef factor_base_bound,
        const ClassGroupComputeOptions& options,
        slong precision) noexcept {
    if (!detail::valid_paired_certification_request(
                options.requested_certification)) {
        return false;
    }

    if (class_group.class_unit_transaction_context_ == nullptr) {
        detail::ClassUnitTransactionReport audit;
        return detail::compute_class_unit_transaction(
                *this, class_group, order, factor_base_bound, options,
                precision, audit);
    }

    const DiagnosticsContext* active_diagnostics =
            options.diagnostics != nullptr ? options.diagnostics : diagnostics_;
    SILEX_PROFILE_SCOPE(active_diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.compute_with_class_group");
    SILEX_VERBOSE(active_diagnostics, DiagnosticsModule::unit_group,
                  VerboseLevel::progress,
                  "class/unit computation started");
    if (!order.is_defined() || order.parent() == nullptr ||
        !order.has_basis() || !order.is_maximal() || precision <= 0 ||
        (class_group.is_defined() &&
         !same_order_parent(class_group.parent(), &order))) {
        return false;
    }

    slong rank = -1;
    if (!unit_rank(rank, *order.parent())) {
        return false;
    }

    const bool paired_transaction =
            class_group.class_unit_transaction_context_ != nullptr;
    const detail::ClassUnitExecutionPolicy* policy = paired_transaction
            ? &class_group.class_unit_transaction_context_->audit.policy
            : nullptr;
    detail::NativeUnitStrategy expected_native_units =
            detail::NativeUnitStrategy::none;
    detail::NativeContinuationStrategy expected_native_continuation =
            detail::NativeContinuationStrategy::none;
    const bool expected_native_hnf =
            paired_transaction && rank > 0 &&
            policy->units == detail::NativeUnitStrategy::hnf;
    // A grh request on a maximal imaginary quadratic order may take the
    // form backend (relation_completion_table), with the rank-zero native
    // continuation a `proven` request uses on these orders
    // (select_grh_imaginary_quadratic_form_policy).
    const bool grh_imaginary_quadratic_form_route =
            paired_transaction &&
            options.requested_certification == CertificationMode::grh &&
            rank == 0 && order.degree() == 2 &&
            policy->relations ==
                    detail::NativeRelationStrategy::relation_completion_table;
    if (paired_transaction &&
        options.requested_certification == CertificationMode::grh &&
        order.degree() != 1 && !grh_imaginary_quadratic_form_route) {
        expected_native_units = rank == 0
                ? detail::NativeUnitStrategy::rank_zero
                : detail::NativeUnitStrategy::class_relation;
        expected_native_continuation =
                detail::NativeContinuationStrategy::lll;
    } else if (expected_native_hnf) {
        expected_native_units = detail::NativeUnitStrategy::hnf;
        expected_native_continuation =
                detail::NativeContinuationStrategy::regulator_multiple_reconstruction;
    } else if (rank == 0) {
        expected_native_units = detail::NativeUnitStrategy::rank_zero;
        expected_native_continuation =
                detail::NativeContinuationStrategy::native_target_growth;
    } else if (order.degree() == 2 && rank == 1) {
        expected_native_units =
                detail::NativeUnitStrategy::quadratic_rank_one;
        expected_native_continuation =
                detail::NativeContinuationStrategy::native_target_growth;
    } else {
        expected_native_units =
                detail::NativeUnitStrategy::class_relation;
        expected_native_continuation =
                detail::NativeContinuationStrategy::lll;
    }
    if (paired_transaction &&
        (!policy->selected || policy->degree != order.degree() ||
         policy->unit_rank != rank ||
         policy->units != expected_native_units ||
         policy->continuation != expected_native_continuation ||
         policy->validation !=
                 detail::NativeValidationStrategy::shared_exact)) {
        return false;
    }

    if (paired_transaction && order.degree() == 1 &&
        options.requested_certification == CertificationMode::grh) {
        ClassGroupComputeOptions exact_options = options;
        exact_options.requested_certification = CertificationMode::proven;
        if (!compute_with_class_group(
                    class_group, order, factor_base_bound, exact_options,
                    precision) ||
            class_group.certification_ != CertificationMode::proven ||
            certification_ != CertificationMode::proven) {
            return false;
        }

        // The caller requested the weaker conditional contract.  Retain the
        // exact proof receipts produced above, but keep both public coarse
        // labels equal to the requested certification mode.  The grh
        // publication checks the torsion like every other grh publication;
        // on failure the transaction discards both objects.
        return detail::ClassGroupCertificationAccess::publish_grh_labels(
                class_group, *this, active_diagnostics);
    }
    if (policy->relations == detail::NativeRelationStrategy::lll ||
        policy->relations ==
                detail::NativeRelationStrategy::real_quadratic_forms) {
        return compute_with_relation_class_group_(
                class_group, order, factor_base_bound, options, precision,
                rank, active_diagnostics);
    }

    // Called only where the proven computation below gives up: names the
    // cap, if one stopped a relation search of this run or refused it a
    // larger relation-kernel target, in the transaction report
    // (relation_search_budget_internal.hpp).
    auto record_proven_relation_search_budget_cap = [&class_group]() noexcept {
        detail::ClassUnitTransactionContext* const run_context =
                class_group.class_unit_transaction_context_;
        if (run_context != nullptr) {
            run_context->audit.relation_search_budget_cap =
                    run_context->relation_search_budget_cap_reached;
        }
    };
    const slong lower_target = rank;
    const slong rank_one_surplus_target = rank == 1
            ? max_slong(lower_target, rank + kRankOneAdaptiveSurplus)
            : lower_target;
    slong target =
            initial_relation_kernel_target(rank, order.degree(), lower_target);
    bool rank_one_surplus_started =
            rank == 1 && target == rank_one_surplus_target &&
            target > lower_target;
    slong post_finite_refinement_phase_budget = 0;
    slong analytic_bumps_done = 0;
    AnalyticClassRegulatorCache analytic_cache;
    if (paired_transaction) {
        analytic_cache.configure_validation(
                detail::validation_bf_max_cutoff_for_options(order, options));
    }
    // The relation search of this loop may read the cache through the
    // transaction context (ClassUnitTransactionContext::analytic_cache);
    // the guard clears the pointer before the cache goes out of scope.
    struct AnalyticCacheContextGuard {
        detail::ClassUnitTransactionContext* context;
        ~AnalyticCacheContextGuard() {
            if (context != nullptr) {
                context->analytic_cache = nullptr;
                context->analytic_cache_precision = 0;
            }
        }
    } analytic_cache_context_guard{class_group.class_unit_transaction_context_};
    if (analytic_cache_context_guard.context != nullptr) {
        analytic_cache_context_guard.context->analytic_cache = &analytic_cache;
        analytic_cache_context_guard.context->analytic_cache_precision =
                precision;
    }
    bool validation_cache_seeded_from_relation_factor_base_plan = false;
    detail::RelationUnitExtractionState relation_unit_state;
    relation_unit_state.expand_reduce_mod_units_log_generators =
            paired_transaction;
    slong unit_add = 0;
    slong unit_improved = 0;
    const bool native_hnf_unit_candidates =
            rank > 0 &&
            policy->units == detail::NativeUnitStrategy::hnf;
    const bool native_unit_candidates =
            rank > 1 && policy->units ==
                    detail::NativeUnitStrategy::class_relation;
    const bool hnf_unit_candidates =
            native_hnf_unit_candidates;
    detail::ValidationUnitRefreshOptions refresh_options;
    refresh_options.accept_grh_generation =
            options.requested_certification == CertificationMode::grh;
    if (native_unit_candidates) {
        refresh_options.relation_unit_state = &relation_unit_state;
        refresh_options.unit_add = &unit_add;
        refresh_options.unit_improved = &unit_improved;
        refresh_options.rank = rank;
        refresh_options.validation_bf_max_cutoff =
                detail::validation_bf_max_cutoff_for_options(order, options);
        refresh_options.use_class_relation_units = true;
    }
    EmbeddingContext embeddings(*order.parent());

    if (order.degree() == 2 && rank == 1) {
        detail::ClassGroupRelationOptions local_options =
                detail::class_group_relation_options(order, options);
        local_options.diagnostics = active_diagnostics;
        const bool native_relation_completion =
                policy->relations ==
                        detail::NativeRelationStrategy::
                                relation_completion_table;
        // The independently proven quadratic unit is the published unit-rank
        // witness.  Do not require relation-kernel *surplus* here.  The
        // relation_completion-style analytic finish still gathers enough kernel witnesses
        // for its own unit-rank check before it certifies the class lattice.
        local_options.target_relation_kernel_units =
                native_relation_completion ? 0 : rank_one_surplus_target;
        // reference validates class/unit pairs after tentative class-group work;
        // do not require standalone quadratic certification before units exist.
        local_options.requested_certification = CertificationMode::unknown;

        ClassGroupContext candidate_class_group;
        OrderUnitGroup candidate_units(order);
        OrderUnitGroup scratch_units(order);
        candidate_class_group.class_unit_transaction_context_ =
                class_group.class_unit_transaction_context_;
        candidate_class_group.set_diagnostics(active_diagnostics);
        candidate_units.set_diagnostics(active_diagnostics);
        scratch_units.set_diagnostics(active_diagnostics);
        ValidateRefineSummary validate_summary;

        if (!candidate_units.is_defined() || !scratch_units.is_defined()) {
            return false;
        }
        if (candidate_class_group.compute_relation_candidate_(
                    order, factor_base_bound, local_options) &&
            candidate_units.compute(order) &&
            try_validate_refine_loop(
                    candidate_class_group, candidate_units, scratch_units,
                    order, options, embeddings, analytic_cache,
                    validate_summary, precision, false)) {
            class_group.swap(candidate_class_group);
            class_group.set_diagnostics(active_diagnostics);
            swap(candidate_units);
            set_diagnostics(active_diagnostics);
            SILEX_VERBOSE(active_diagnostics, DiagnosticsModule::unit_group,
                          VerboseLevel::progress,
                          "class/unit computation finished");
            return true;
        }
    }

    for (;;) {
        bool compute_ok = false;
        bool certified = false;
        ValidateRefineSummary validate_summary;
        bool rank_complete = false;
        slong independent_unit_count = -1;

        detail::ClassGroupRelationOptions local_options =
                detail::class_group_relation_options(order, options);
        local_options.diagnostics = active_diagnostics;
        local_options.target_relation_kernel_units = target;
        local_options.post_finite_refinement_phase_budget =
                post_finite_refinement_phase_budget;
        // The selected native reference package completes reconstruct_regulator before its
        // reference-HNF unit publisher consumes the relation table.
        const bool native_low_degree_finish =
                order.degree() <= 4 && rank > 0 &&
                policy->relations ==
                        detail::NativeRelationStrategy::
                                relation_completion_prepass;
        const bool native_finish =
                native_hnf_unit_candidates ||
                native_low_degree_finish;
        class_group.class_unit_transaction_context_
                ->defer_relation_saturation_until_units =
                options.requested_certification == CertificationMode::proven &&
                ((options.zeta_bf_max_cutoff != 0 && order.degree() > 2 &&
                  rank == 1) || native_finish);
        // Combined class/unit proof is handled by validation with units.
        local_options.requested_certification = CertificationMode::unknown;

        ClassGroupContext candidate_class_group;
        OrderUnitGroup candidate_units(order);
        candidate_class_group.class_unit_transaction_context_ =
                class_group.class_unit_transaction_context_;
        candidate_class_group.set_diagnostics(active_diagnostics);
        candidate_units.set_diagnostics(active_diagnostics);
        bool candidate_units_from_current_class_context = false;
        bool native_do_units = true;
        if (!candidate_units.is_defined()) {
            return false;
        }
        SILEX_PROFILE_EVENT(active_diagnostics, DiagnosticsModule::unit_group,
                            "unit_group.compute_class_group");
        compute_ok = candidate_class_group.compute_relation_candidate_(
                order, factor_base_bound, local_options);

        while (!native_unit_candidates && compute_ok && rank > 1 &&
               options.requested_certification != CertificationMode::proven) {
            slong current_unit_count = -1;
            slong missing_unit_bump = 0;
            if (!relation_kernel_independent_unit_count(
                        current_unit_count, order, candidate_class_group,
                        embeddings, precision) ||
                !missing_unit_target_bump(
                        missing_unit_bump, rank, current_unit_count, target,
                        options.max_relations)) {
                break;
            }

            target += missing_unit_bump;
            local_options.target_relation_kernel_units = target;
            SILEX_LOG(active_diagnostics, DiagnosticsModule::unit_group,
                      LogLevel::detail,
                      "extending relation-kernel target for missing unit rank");
            compute_ok = candidate_class_group.extend_relation_kernel_units_(
                    order, factor_base_bound, local_options);
        }

        auto try_current_candidate = [&]() noexcept {
            if (!compute_ok) {
                return false;
            }
            certified = false;
            validate_summary = ValidateRefineSummary{};
            rank_complete = false;
            independent_unit_count = -1;
            candidate_units_from_current_class_context = false;
            bool candidate_units_ready = false;
            bool used_candidate_units = false;
            bool used_hnf_candidate_units = false;
            const bool requested_proven =
                    options.requested_certification ==
                    CertificationMode::proven;
            const bool cache_bf_residue_degrees =
                    requested_proven && options.zeta_bf_max_cutoff != 0 &&
                    order.degree() > 2;
            if (cache_bf_residue_degrees &&
                !validation_cache_seeded_from_relation_factor_base_plan) {
                const detail::ZetaBfResidueDegreeCache* const producer_cache =
                        detail::ClassUnitTransactionAccess::
                                relation_factor_base_plan_residue_degrees(
                                        candidate_class_group, order);
                if (producer_cache != nullptr &&
                    analytic_cache.seed_bf_residue_degree_cache(
                            order, *producer_cache, active_diagnostics)) {
                    validation_cache_seeded_from_relation_factor_base_plan =
                            true;
                }
            }
            bool try_proven_unit_refinement =
                    requested_proven && rank > 1;
            auto try_hnf_units = [&]() noexcept {
                SILEX_PROFILE_SCOPE(active_diagnostics,
                                    DiagnosticsModule::unit_group,
                                    "unit_group.hnf_units");
                detail::HnfFinishWorkspace* const finish_workspace =
                        native_hnf_unit_candidates
                        ? detail::class_group_finish_workspace(
                                  candidate_class_group)
                        : nullptr;
                if (finish_workspace == nullptr) {
                    return false;
                }
                slong work_precision = max_slong(precision, 160);
                const slong finish_precision =
                        candidate_class_group.analytic_finish_precision();
                if (finish_precision > 0) {
                    work_precision =
                            max_slong(work_precision, finish_precision);
                }
                auto build_units_with_product =
                        [&](OrderUnitGroup& out,
                            flint::ArbConstRef analytic_hR) noexcept {
                            out.set_diagnostics(active_diagnostics);
                            return out.is_defined() &&
                                   embeddings.refine(work_precision) &&
                                   set_hnf_units(
                                           out, order, candidate_class_group,
                                           embeddings, analytic_hR,
                                           finish_workspace,
                                           work_precision);
                        };

                flint::Arb finish_hR;
                slong finish_product_precision = 0;
                if (candidate_class_group.analytic_finish_product(
                            flint::ArbRef(finish_hR),
                            finish_product_precision) &&
                    finish_product_precision >= work_precision) {
                    OrderUnitGroup route_product_units(order);
                    flint::Arb candidate_hR;
                    if (build_units_with_product(
                                route_product_units,
                                flint::ArbConstRef(finish_hR)) &&
                        route_product_units.class_regulator_product(
                                flint::ArbRef(candidate_hR),
                                candidate_class_group,
                                work_precision) &&
                        detail::
                                class_regulator_index_is_one_from_candidate_product(
                                        flint::ArbConstRef(candidate_hR),
                                        flint::ArbConstRef(finish_hR),
                                        work_precision,
                                        active_diagnostics)) {
                        candidate_units.swap(route_product_units);
                        return true;
                    }
                    SILEX_PROFILE_EVENT(
                            active_diagnostics,
                            DiagnosticsModule::unit_group,
                            "unit_group.hnf_units.route_product_index_gt_one");
                }

                if (!analytic_cache.ensure(
                            order, work_precision, active_diagnostics,
                            candidate_class_group.factor_base(),
                            cache_bf_residue_degrees)) {
                    return false;
                }
                OrderUnitGroup analytic_units(order);
                if (!build_units_with_product(analytic_units,
                                              analytic_cache.value())) {
                    return false;
                }
                candidate_units.swap(analytic_units);
                return true;
            };
            auto try_candidate_units = [&]() noexcept {
                used_candidate_units = true;
                if (!native_do_units) {
                    SILEX_LOG(active_diagnostics,
                              DiagnosticsModule::unit_group,
                              LogLevel::detail,
                              "native class/unit loop skipped "
                              "unit extraction");
                    candidate_units_ready = candidate_units.is_set() &&
                            same_order_parent(candidate_units.parent(),
                                              &order) &&
                            candidate_units.free_rank() == rank;
                    return true;
                }

                SILEX_PROFILE_EVENT(
                        active_diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.class_relation_units");
                if (!set_class_relation_units(
                            candidate_units_ready, unit_improved,
                            candidate_units, order, candidate_class_group,
                            embeddings, analytic_cache, relation_unit_state,
                            precision, rank, unit_add,
                            refresh_options.validation_bf_max_cutoff,
                            refresh_options.accept_grh_generation)) {
                    SILEX_LOG(active_diagnostics,
                              DiagnosticsModule::unit_group,
                              LogLevel::detail,
                              "native unit extraction unavailable");
                    return false;
                }
                if (!candidate_units_ready) {
                    SILEX_LOG(active_diagnostics,
                              DiagnosticsModule::unit_group,
                              LogLevel::detail,
                              "native unit extraction did not "
                              "yet produce a full-rank unit group");
                }
                if (unit_add == WORD_MAX) {
                    return false;
                }
                ++unit_add;
                if (candidate_units_ready) {
                    candidate_units_from_current_class_context = true;
                }
                return true;
            };
            if (rank == 0) {
                SILEX_PROFILE_EVENT(active_diagnostics,
                                    DiagnosticsModule::unit_group,
                                    "unit_group.rank_zero_units");
                if (!candidate_units.compute(order)) {
                    return false;
                }
                candidate_units_ready = true;
            } else if (order.degree() == 2 && candidate_units.compute(order)) {
                candidate_units_ready = true;
                /* Prefer the proven quadratic unit path, matching the C driver. */
            } else if (hnf_unit_candidates && requested_proven) {
                if (try_hnf_units()) {
                    used_hnf_candidate_units = true;
                    candidate_units_ready = true;
                    candidate_units_from_current_class_context = true;
                } else {
                    SILEX_LOG(active_diagnostics,
                              DiagnosticsModule::unit_group,
                              LogLevel::detail,
                              "HNF unit extraction unavailable");
                    return false;
                }
            } else if (native_unit_candidates) {
                if (!try_candidate_units()) {
                    return false;
                }
            } else if (try_proven_unit_refinement) {
                SILEX_PROFILE_EVENT(
                        active_diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.relation_kernel_units");
                candidate_units_ready = candidate_units.set_relation_kernel_units(
                        order, candidate_class_group, embeddings, precision);
            } else if (options.requested_certification ==
                       CertificationMode::proven) {
                SILEX_PROFILE_EVENT(active_diagnostics,
                                    DiagnosticsModule::unit_group,
                                    "unit_group.recompute_units");
                const bool defer_initial_unit_proof =
                        options.zeta_bf_max_cutoff != 0 &&
                        !class_group_order_is_one(candidate_class_group);
                // reference validates the tentative class/unit pair before final
                // proof.  For nontrivial quotients with an analytic/BF
                // validation route available, keep the initial
                // relation-kernel unit extraction unproved; validation-loop
                // refinements still request proof when the candidate survives
                // to that stage.  Class-order-one rows keep the immediate
                // proof so the trivial-quotient route remains non-analytic.
                if (!recompute_units_from_class_context(
                            candidate_units, order, candidate_class_group,
                            embeddings, analytic_cache,
                            !defer_initial_unit_proof,
                            detail::ValidationRecomputeCause::
                                    post_compute_initial_candidate,
                            precision)) {
                    SILEX_LOG(active_diagnostics,
                              DiagnosticsModule::unit_group,
                              LogLevel::detail,
                              "relation-kernel unit refinement unavailable");
                } else {
                    candidate_units_ready = true;
                    candidate_units_from_current_class_context = true;
                }
            } else if (rank > 1 ||
                       !class_group_order_is_one(candidate_class_group)) {
                SILEX_PROFILE_EVENT(
                        active_diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.relation_kernel_units");
                candidate_units_ready = candidate_units.set_relation_kernel_units(
                        order, candidate_class_group, embeddings, precision);
            }
            OrderUnitGroup scratch_units(order);
            scratch_units.set_diagnostics(active_diagnostics);
            slong revalidate_passes_done = 0;
            if (!scratch_units.is_defined()) {
                return false;
            }
            auto ensure_factor_base_generation = [&]() noexcept {
                // A `proven` imaginary quadratic base planned for the
                // structure certificate has no generation bound to check:
                // validation (rank_zero_quadratic_class_index_bound)
                // accepts it only when the certificate passes.
                if (requested_proven && rank == 0 &&
                    detail::ClassGroupCertificationAccess::
                            imaginary_quadratic_structure_certificate_planned(
                                    candidate_class_group)) {
                    return true;
                }
                // A grh request on the imaginary quadratic form route has
                // its base generation recorded under GRH
                // (record_grh_factor_base_generation_by_proof_targets);
                // validation accepts that record in place of the
                // unconditional check, as on the grh LLL route
                // (validation_integer_index_prerequisites).
                if (grh_imaginary_quadratic_form_route &&
                    refresh_options.accept_grh_generation &&
                    detail::ClassGroupCertificationAccess::
                            grh_factor_base_generation_covered(
                                    candidate_class_group)) {
                    return true;
                }
                flint::Fmpz required_bound;
                if (candidate_class_group.factor_base_generation_bound(
                            flint::FmpzRef(required_bound)) &&
                    candidate_class_group.check_factor_base_generation_bound(
                            flint::FmpzConstRef(required_bound))) {
                    return true;
                }
                return false;
            };
            auto validate_candidate = [&]() noexcept {
                if (!ensure_factor_base_generation()) {
                    return false;
                }
                rank_complete = candidate_units.free_rank() == rank;
                if (used_candidate_units && requested_proven) {
                    bool validated = false;
                    if (!detail::unknown_candidate_validated(
                                validated, relation_unit_state,
                                validate_summary, candidate_units,
                                candidate_class_group, order, analytic_cache,
                                rank, precision,
                                refresh_options.accept_grh_generation)) {
                        return false;
                    }
                    return validated;
                }
                if (try_validate_refine_loop(
                            candidate_class_group, candidate_units,
                            scratch_units, order, options, embeddings,
                            analytic_cache, validate_summary, precision,
                            candidate_units_from_current_class_context,
                            refresh_options)) {
                    return true;
                }
                return try_validate_refine_extra_pass(
                        revalidate_passes_done, candidate_class_group,
                        candidate_units, scratch_units, order, options,
                        embeddings, analytic_cache, validate_summary, precision,
                        candidate_units_from_current_class_context,
                        refresh_options);
            };
            auto try_hnf_analytic_certification = [&]() noexcept {
                if (!used_hnf_candidate_units ||
                    !native_hnf_unit_candidates || !requested_proven) {
                    return false;
                }
                SILEX_PROFILE_SCOPE(
                        active_diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.hnf_units.analytic_certify");
                if (!ensure_factor_base_generation() ||
                    !analytic_cache.ensure(
                            order, precision, active_diagnostics,
                            candidate_class_group.factor_base(),
                            order.degree() > 2 &&
                                    options.zeta_bf_max_cutoff != 0)) {
                    return false;
                }
                return detail::ClassGroupCertificationAccess::
                        try_certify_class_unit_with_units(
                                candidate_class_group, candidate_units,
                                analytic_cache.value(), precision,
                                analytic_cache.value_unconditional());
            };

            const bool try_quadratic_rank_one_unit_proof =
                    !requested_proven && order.degree() == 2 && rank == 1 &&
                    class_group_order_is_one(candidate_class_group);
            const bool candidate_validated = candidate_units_ready &&
                    (try_hnf_analytic_certification() ||
                     validate_candidate());

            if (candidate_validated) {
                certified = true;
            } else if (!candidate_units_ready &&
                       !used_candidate_units) {
                if (!recompute_units_from_class_context(
                            candidate_units, order, candidate_class_group,
                            embeddings, analytic_cache,
                            requested_proven ||
                                    try_quadratic_rank_one_unit_proof,
                            detail::ValidationRecomputeCause::
                                    missing_candidate_units,
                            precision, refresh_options)) {
                    SILEX_LOG(active_diagnostics,
                              DiagnosticsModule::unit_group, LogLevel::detail,
                              "relation-kernel unit refinement unavailable");
                } else {
                    candidate_units_from_current_class_context = true;
                    if (validate_candidate()) {
                        certified = true;
                    }
                }
            } else if (!certified && try_proven_unit_refinement &&
                       !native_unit_candidates) {
                if (!recompute_units_from_class_context(
                            candidate_units, order, candidate_class_group,
                            embeddings, analytic_cache, true,
                            detail::ValidationRecomputeCause::
                                    proven_refinement_retry,
                            precision, refresh_options)) {
                    SILEX_LOG(active_diagnostics,
                              DiagnosticsModule::unit_group, LogLevel::detail,
                              "relation-kernel unit proof refinement unavailable");
                } else {
                    candidate_units_from_current_class_context = true;
                    if (validate_candidate()) {
                        certified = true;
                    }
                }
            }
            bool saturation_at_two_rebuilt = false;
            if (!certified && candidate_units_ready && rank_complete &&
                used_candidate_units && requested_proven) {
                if (unit_improved == 1 &&
                    !relation_unit_state.saturation_at_two_done) {
                    bool saturation_at_two_validated = false;
                    if (!detail::unknown_saturation_at_two(
                                saturation_at_two_validated,
                                saturation_at_two_rebuilt, relation_unit_state,
                                validate_summary, candidate_class_group,
                                candidate_units, embeddings, analytic_cache,
                                order, rank, precision, active_diagnostics,
                                refresh_options.accept_grh_generation)) {
                        return false;
                    }
                    if (saturation_at_two_validated) {
                        certified = true;
                    }
                }
            }
            if (!certified && candidate_units_ready && rank_complete &&
                used_candidate_units && requested_proven) {
                bool saturation_validated = false;
                bool saturation_attempted = false;
                if (!detail::unknown_small_index_saturation(
                            saturation_validated, saturation_attempted,
                            relation_unit_state, validate_summary,
                            candidate_class_group, candidate_units, embeddings,
                            analytic_cache, order, rank, precision,
                            active_diagnostics,
                            refresh_options.accept_grh_generation,
                            saturation_at_two_rebuilt)) {
                    return false;
                }
                if (saturation_validated) {
                    certified = true;
                } else if (saturation_attempted) {
                    return false;
                }
            }
            if (certified && used_candidate_units &&
                requested_proven) {
                validate_summary = ValidateRefineSummary{};
                revalidate_passes_done = 0;
                if (!try_validate_refine_loop(
                            candidate_class_group, candidate_units,
                            scratch_units, order, options, embeddings,
                            analytic_cache, validate_summary, precision,
                            false, refresh_options) &&
                    !try_validate_refine_extra_pass(
                            revalidate_passes_done, candidate_class_group,
                            candidate_units, scratch_units, order, options,
                            embeddings, analytic_cache, validate_summary,
                            precision, false, refresh_options)) {
                    certified = false;
                }
            }
            if (certified) {
                if (!detail::complete_requested_proven_relation_saturation(
                            candidate_class_group, candidate_units, order,
                            options, analytic_cache, precision)) {
                    certified = false;
                }
            }

            // The grh imaginary quadratic form route publishes the grh
            // labels after the index-one validation, as the grh LLL route
            // does (compute_with_relation_class_group_, publish_grh_labels),
            // failing closed without computed torsion.
            if (certified && grh_imaginary_quadratic_form_route &&
                !detail::ClassGroupCertificationAccess::publish_grh_labels(
                        candidate_class_group, candidate_units,
                        active_diagnostics)) {
                certified = false;
            }
            if (certified) {
                class_group.swap(candidate_class_group);
                class_group.set_diagnostics(active_diagnostics);
                swap(candidate_units);
                set_diagnostics(active_diagnostics);
                SILEX_VERBOSE(active_diagnostics, DiagnosticsModule::unit_group,
                              VerboseLevel::progress,
                              "class/unit computation finished");
                return true;
            }

            if (!rank_complete && rank > 1) {
                independent_unit_count = candidate_units.is_set()
                        ? candidate_units.free_rank()
                        : -1;
                if (independent_unit_count < 0 &&
                    used_candidate_units) {
                    independent_unit_count = 0;
                } else if (independent_unit_count < 0 &&
                    !relation_kernel_independent_unit_count(
                            independent_unit_count, order,
                            candidate_class_group, embeddings, precision)) {
                    independent_unit_count = -1;
                }
            }
            return false;
        };

        for (;;) {
            if (try_current_candidate()) {
                return true;
            }
            if (detail::ComputeTestSeams::forget_validation_summary()) {
                validate_summary = ValidateRefineSummary{};
            }
            SILEX_PROFILE_EVENT(
                    active_diagnostics, DiagnosticsModule::unit_group,
                    detail::validate_refine_outcome_profile_label(
                            validate_summary.outcome));
            if (compute_ok &&
                validate_summary.outcome !=
                        detail::ValidateRefineOutcome::not_run) {
                detail::ClassUnitTransactionAccess::record_validation_outcome(
                        candidate_class_group,
                        detail::validate_refine_outcome_name(
                                validate_summary.outcome));
            }

#if defined(SILEX_ENABLE_LOGGING) && SILEX_ENABLE_LOGGING
            if (log_enabled(active_diagnostics, DiagnosticsModule::unit_group,
                            LogLevel::detail)) {
                std::string message = "validation summary target=";
                message += std::to_string(static_cast<long long>(target));
                message += " outcome=";
                message += validate_refine_outcome_name(
                        validate_summary.outcome);
                message += " rank_complete=";
                message += rank_complete ? "1" : "0";
                if (flint::fmpz_fits_si(
                            flint::FmpzConstRef(validate_summary
                                                        .last_index_bound))) {
                    message += " last_index_bound=";
                    message += std::to_string(static_cast<long long>(
                            flint::fmpz_get_si(flint::FmpzConstRef(
                                    validate_summary.last_index_bound))));
                }
                SILEX_LOG(active_diagnostics, DiagnosticsModule::unit_group,
                          LogLevel::detail, message.c_str());
            }
#endif

            const bool requested_proven =
                    options.requested_certification ==
                    CertificationMode::proven;
            if (compute_ok && native_unit_candidates &&
                requested_proven && rank_complete &&
                validate_summary.outcome ==
                        detail::ValidateRefineOutcome::no_progress &&
                flint::fmpz_cmp_ui(
                        flint::FmpzConstRef(
                                validate_summary.last_index_bound),
                        1) > 0) {
                SILEX_PROFILE_EVENT(
                        active_diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.candidate_retry.lll_relation_slice");
                SILEX_LOG(active_diagnostics, DiagnosticsModule::unit_group,
                          LogLevel::detail,
                          "extending current class-group candidate with "
                          "LLL relation slice");

                const slong relation_count_before =
                        candidate_class_group.relation_count();
                flint::Fmpz class_order_before;
                const bool have_class_order_before =
                        candidate_class_group.order(
                                flint::FmpzRef(class_order_before));
                bool slice_added_without_retry = false;
                if (policy->continuation !=
                    detail::NativeContinuationStrategy::lll) {
                    return false;
                }
                const bool relation_slice_extended =
                        candidate_class_group
                                .extend_lll_relation_slice_(
                                        order, factor_base_bound,
                                        local_options);
                if (relation_slice_extended &&
                    candidate_class_group.relation_count() >
                            relation_count_before) {
                    bool retry_current_candidate = true;
                    if (have_class_order_before) {
                        flint::Fmpz class_order_after;
                        if (!candidate_class_group.order(
                                    flint::FmpzRef(class_order_after))) {
                            return false;
                        }
                        const bool class_order_unchanged =
                                flint::fmpz_equal(
                                        flint::FmpzConstRef(
                                                class_order_before),
                                        flint::FmpzConstRef(
                                                class_order_after));
                        if (class_order_unchanged) {
                            native_do_units =
                                    candidate_class_group
                                            .relation_kernel_unit_count() >=
                                    rank;
                            retry_current_candidate = false;
                        } else {
                            if (unit_add > WORD_MAX - 2) {
                                return false;
                            }
                            unit_add += 2;
                            native_do_units = false;
                        }
                    } else {
                        native_do_units =
                                candidate_class_group
                                        .relation_kernel_unit_count() >= rank;
                    }
                    if (!retry_current_candidate) {
                        SILEX_LOG(active_diagnostics,
                                  DiagnosticsModule::unit_group,
                                  LogLevel::detail,
                                  "LLL relation slice preserved the "
                                  "class-group order; trying validation "
                                  "target bump");
                        slice_added_without_retry = true;
                    } else {
                        SILEX_PROFILE_EVENT(
                                active_diagnostics,
                                DiagnosticsModule::unit_group,
                                "unit_group.candidate_retry."
                                "extended_current_candidate_with_lll");
                        continue;
                    }
                }
                if (!slice_added_without_retry) {
                    SILEX_LOG(active_diagnostics,
                              DiagnosticsModule::unit_group,
                              LogLevel::detail,
                              "LLL relation slice did not progress");
                }
            }

            // A target increase that the relation cap alone refuses (the
            // same request without the cap is granted) is a cap stop.
            slong missing_unit_bump = 0;
            slong uncapped_bump = 0;
            if (compute_ok &&
                missing_unit_target_bump(
                        missing_unit_bump, rank, independent_unit_count, target,
                        options.max_relations)) {
                SILEX_LOG(active_diagnostics, DiagnosticsModule::unit_group,
                          LogLevel::detail,
                          "raising relation-kernel target for missing unit rank");
            } else if (compute_ok &&
                       missing_unit_target_bump(
                               uncapped_bump, rank, independent_unit_count,
                               target, WORD_MAX)) {
                detail::note_relation_search_budget_cap(
                        class_group.class_unit_transaction_context_,
                        detail::RelationSearchBudgetCap::max_relations);
            }

            slong analytic_bump = 0;
            if (compute_ok &&
                analytic_bumps_done < kComputeAnalyticBumpMaxPasses &&
                validation_target_bump(
                        analytic_bump, validate_summary, rank, target,
                        options.max_relations,
                        options.requested_certification ==
                                CertificationMode::proven,
                        rank_complete)) {
                post_finite_refinement_phase_budget = max_slong(
                        post_finite_refinement_phase_budget,
                        kComputePostFinitePhaseBudget);
                ++analytic_bumps_done;
            } else if (compute_ok &&
                       analytic_bumps_done < kComputeAnalyticBumpMaxPasses &&
                       validation_target_bump(
                               uncapped_bump, validate_summary, rank, target,
                               WORD_MAX,
                               options.requested_certification ==
                                       CertificationMode::proven,
                               rank_complete)) {
                detail::note_relation_search_budget_cap(
                        class_group.class_unit_transaction_context_,
                        detail::RelationSearchBudgetCap::max_relations);
            }

            if (missing_unit_bump > 0) {
                SILEX_PROFILE_EVENT(
                        active_diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.candidate_retry.missing_unit_target_bump");
                target += missing_unit_bump;
                local_options.target_relation_kernel_units = target;
                local_options.post_finite_refinement_phase_budget =
                        post_finite_refinement_phase_budget;

                const slong relation_count_before =
                        candidate_class_group.relation_count();
                SILEX_LOG(active_diagnostics, DiagnosticsModule::unit_group,
                          LogLevel::detail,
                          "extending current class-group candidate after "
                          "validation target bump");
                bool extended_candidate = false;
                if (candidate_class_group.extend_relation_kernel_units_(
                            order, factor_base_bound, local_options) &&
                    candidate_class_group.relation_count() >
                            relation_count_before) {
                    extended_candidate = true;
                }
                if (extended_candidate) {
                    SILEX_PROFILE_EVENT(
                            active_diagnostics, DiagnosticsModule::unit_group,
                            "unit_group.candidate_retry.extended_current_candidate");
                    continue;
                }

                SILEX_PROFILE_EVENT(
                        active_diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.candidate_retry.restart_after_missing_unit_target_bump");
                SILEX_LOG(active_diagnostics, DiagnosticsModule::unit_group,
                          LogLevel::detail,
                          "current class-group candidate extension did not "
                          "make progress; restarting candidate");
            } else if (analytic_bump > 0) {
                SILEX_PROFILE_EVENT(
                        active_diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.candidate_retry.analytic_target_bump");
                SILEX_LOG(active_diagnostics, DiagnosticsModule::unit_group,
                          LogLevel::detail,
                          "raising relation-kernel target after validation");
                target += analytic_bump;
                local_options.target_relation_kernel_units = target;
                local_options.post_finite_refinement_phase_budget =
                        post_finite_refinement_phase_budget;

                const slong relation_count_before =
                        candidate_class_group.relation_count();
                SILEX_LOG(active_diagnostics, DiagnosticsModule::unit_group,
                          LogLevel::detail,
                          "extending current class-group candidate after "
                          "analytic validation target bump");
                bool extended_candidate = false;
                if (candidate_class_group.extend_relation_kernel_units_(
                            order, factor_base_bound, local_options) &&
                    candidate_class_group.relation_count() >
                            relation_count_before) {
                    extended_candidate = true;
                }
                if (extended_candidate) {
                    SILEX_PROFILE_EVENT(
                            active_diagnostics, DiagnosticsModule::unit_group,
                            "unit_group.candidate_retry.extended_current_candidate_after_analytic_bump");
                    continue;
                }

                SILEX_PROFILE_EVENT(
                        active_diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.candidate_retry.restart_after_analytic_bump");
                SILEX_LOG(active_diagnostics, DiagnosticsModule::unit_group,
                          LogLevel::detail,
                          "current class-group candidate extension did not "
                          "make progress; restarting candidate");
            } else if (target == lower_target) {
                if (rank == 1 && !rank_one_surplus_started &&
                    rank_one_surplus_target > lower_target) {
                    SILEX_PROFILE_EVENT(
                            active_diagnostics, DiagnosticsModule::unit_group,
                            "unit_group.candidate_retry.restart_after_rank_one_surplus");
                    SILEX_LOG(active_diagnostics, DiagnosticsModule::unit_group,
                              LogLevel::detail,
                              "raising relation-kernel target");
                    target = rank_one_surplus_target;
                    rank_one_surplus_started = true;
                } else {
                    SILEX_PROFILE_EVENT(
                            active_diagnostics, DiagnosticsModule::unit_group,
                            "unit_group.candidate_retry.exhausted_lower_target");
                    SILEX_LOG(active_diagnostics, DiagnosticsModule::unit_group,
                              LogLevel::detail,
                              "class/unit computation did not certify");
                    record_proven_relation_search_budget_cap();
                    return false;
                }
            } else if (rank == 1 && rank_one_surplus_started &&
                       target == lower_target + 1) {
                SILEX_PROFILE_EVENT(
                        active_diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.candidate_retry.exhausted_rank_one_fallback");
                SILEX_LOG(active_diagnostics, DiagnosticsModule::unit_group,
                          LogLevel::detail,
                          "class/unit target fallback exhausted");
                record_proven_relation_search_budget_cap();
                return false;
            } else {
                SILEX_PROFILE_EVENT(
                        active_diagnostics, DiagnosticsModule::unit_group,
                        "unit_group.candidate_retry.restart_after_target_decrement");
                --target;
            }
            break;
        }
    }
}

}  // namespace silex
