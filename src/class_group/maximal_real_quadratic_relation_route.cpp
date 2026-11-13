#include <silex/class_group.hpp>
#include <silex/signature.hpp>

#include "class_group_internal.hpp"
#include "class_group_certification_internal.hpp"
#include "class_group_storage_internal.hpp"
#include "maximal_real_quadratic_relation_route_internal.hpp"
#include "relation_search_internal.hpp"
#include "../factor_base/factor_base_internal.hpp"
#include "../order/order_internal.hpp"
#include "../order_unit/class_unit_transaction_internal.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
#include <new>
#include <utility>
#include <vector>

// The real quadratic form route of docs/specs/real-quadratic-forms.md
// (Sections 5 and 8, implementation step 2): relation search and class
// group with today's relation-kernel units.  Sources: reference
// buch1.c (2.17.3), real_relations (724-880), Buchquad_i
// (969-1170), subFBquad (475-500), random_form (155-166); [C] H. Cohen,
// GTM 138, Algorithm 5.9.2.

namespace silex {
namespace {

constexpr ulong kRealQuadraticRelationPhase = UWORD(12);
// real_relations: a walk stops after 5000 rho steps (`rho > 5000`).
constexpr slong kRealQuadraticWalkRhoCap = 5000;
// Buchquad_i: RELSUP = 5 relations beyond the factor-base size.
constexpr slong kRealQuadraticRelationSurplus = 5;

bool copy_distanced_form(detail::DistancedIndefiniteForm& out,
                         const detail::DistancedIndefiniteForm& input,
                         const NumberField& field) noexcept {
    flint::fmpz_set(flint::FmpzRef(out.form.a),
                    flint::FmpzConstRef(input.form.a));
    flint::fmpz_set(flint::FmpzRef(out.form.b),
                    flint::FmpzConstRef(input.form.b));
    flint::fmpz_set(flint::FmpzRef(out.form.c),
                    flint::FmpzConstRef(input.form.c));
    flint::arb_set(flint::ArbRef(out.distance),
                   flint::ArbConstRef(input.distance));
    return out.multiplier.define(field) && out.multiplier.set(input.multiplier);
}

void form_to_qfb(flint::Qfb& out,
                 const detail::IndefiniteQuadraticForm& form) noexcept {
    ::fmpz_set(out.raw()->a, form.a.raw());
    ::fmpz_set(out.raw()->b, form.b.raw());
    ::fmpz_set(out.raw()->c, form.c.raw());
}

// |f.a| = |g.a| and f.b = g.b: the same reduced form in the wide sense
// (real_relations compares absequalii(a) and equalii(b)).
bool same_wide_form(const detail::IndefiniteQuadraticForm& f,
                    const detail::IndefiniteQuadraticForm& g) noexcept {
    return ::fmpz_cmpabs(f.a.raw(), g.a.raw()) == 0 &&
           ::fmpz_equal(f.b.raw(), g.b.raw()) != 0;
}

// Adds `multiplier` times the exponent row of the ideal I(form) itself to
// `row`: each factor p^e of |form.a| goes to the column of the prime above
// p that form.b selects, with exponent e.  (add_form_factorization_row
// writes the conjugate P' as P^(-1) on a single column per rational prime,
// as the class-group rows of the imaginary backend and of buch1.c's
// factorquad do; that row differs from the ideal by a power of (p), and the
// multipliers of this route generate the ideal itself.)  Returns false when
// a factor has no column.
bool add_form_ideal_row(
        flint::FmpzMat& row,
        const flint::Qfb& form,
        const detail::QuadraticFormFactorization& factorization,
        const std::vector<detail::QuadraticFormPrime>& primes,
        slong multiplier) noexcept {
    for (const detail::QuadraticFormFactor& factor : factorization.factors) {
        const detail::QuadraticFormPrime& prime =
                primes[static_cast<std::size_t>(factor.form_prime_index)];
        const slong signed_exponent =
                detail::oriented_factor_exponent(form, prime,
                                                 factor.exponent) *
                prime.factor_base_orientation;
        if (signed_exponent == 0) {
            return false;
        }
        const slong column = prime.ramified || signed_exponent > 0
                ? prime.oriented_factor_base_index
                : prime.conjugate_factor_base_index;
        if (column < 0) {
            return false;
        }
        const slong change = multiplier * factor.exponent;
        flint::FmpzRef entry = flint::fmpz_mat_entry(row, 0, column);
        if (change >= 0) {
            flint::fmpz_add_ui(entry, flint::FmpzConstRef(entry.raw()),
                               static_cast<ulong>(change));
        } else {
            flint::fmpz_sub_ui(entry, flint::FmpzConstRef(entry.raw()),
                               static_cast<ulong>(-change));
        }
    }
    return true;
}

// Adds `exponent` times the exponent row of the ideal of the prime form of
// form_primes[index] to `row`.
bool add_prime_form_row(flint::FmpzMat& row,
                        const std::vector<detail::QuadraticFormPrime>& primes,
                        slong index,
                        slong exponent) noexcept {
    detail::QuadraticFormFactorization factorization;
    factorization.factors.push_back({index, 1});
    return add_form_ideal_row(row,
                              primes[static_cast<std::size_t>(index)].form,
                              factorization, primes, exponent);
}

// The reduced form of the `exponent`-th power of the form of
// subfactor_base[index], 1 <= exponent <= 15.  powsubFBquad computes the
// powers 1..15 of each sub-factor-base form in setup, each from the previous
// one; here each power is computed the same way on first use, so the values
// are the same and only the unused powers are skipped.  Returns nullptr on
// failure.
const detail::DistancedIndefiniteForm* subfactor_power(
        detail::RealQuadraticFormRouteState& state,
        std::size_t index,
        slong exponent) noexcept {
    if (exponent < 1 || exponent > detail::kQuadraticRandomExponentMax) {
        return nullptr;
    }
    std::vector<detail::DistancedIndefiniteForm>& powers =
            state.subfactor_powers[index];
    const std::size_t wanted = static_cast<std::size_t>(exponent);
    const detail::DistancedIndefiniteForm& prime_form =
            state.reduced_prime_forms[static_cast<std::size_t>(
                    state.subfactor_base[index])];
    // `powers` was reserved for all 15 powers in setup, so emplace_back
    // never reallocates.
    while (powers.size() < wanted) {
        powers.emplace_back();
        const bool ok =
                powers.size() == 1
                        ? copy_distanced_form(powers[0], prime_form,
                                              state.context.field)
                        : detail::distanced_form_compose(
                                  powers.back(), state.context,
                                  powers[powers.size() - 2], prime_form);
        if (!ok) {
            powers.pop_back();
            return nullptr;
        }
    }
    return &powers[wanted - 1];
}

// Starts a walk at a random product of sub-factor-base powers (random_form,
// exponents random_bits(4), retried while all are zero), composed with the
// target prime in the second phase (real_relations: QFR3_comp with
// FB[current]).
bool start_walk(detail::RealQuadraticFormRouteState& state) noexcept {
    const NumberField& field = state.context.field;
    flint::fmpz_mat_zero(flint::FmpzMatRef(state.walk_target_row));
    bool set = false;
    while (!set) {
        for (std::size_t i = 0; i < state.subfactor_base.size(); ++i) {
            const slong exponent = static_cast<slong>(
                    detail::relation_search::next_relation_random_exponent(
                            state.random_state));
            if (exponent == 0) {
                continue;
            }
            const detail::DistancedIndefiniteForm* power_pointer =
                    subfactor_power(state, i, exponent);
            if (power_pointer == nullptr) {
                return false;
            }
            const detail::DistancedIndefiniteForm& power = *power_pointer;
            if (!set) {
                if (!copy_distanced_form(state.walk, power, field)) {
                    return false;
                }
                set = true;
            } else if (!detail::distanced_form_compose(
                               state.walk, state.context, state.walk,
                               power)) {
                return false;
            }
            if (!add_prime_form_row(state.walk_target_row, state.form_primes,
                                    state.subfactor_base[i], exponent)) {
                return false;
            }
        }
    }
    if (!state.first) {
        if (!detail::distanced_form_compose(
                    state.walk, state.context, state.walk,
                    state.reduced_prime_forms[static_cast<std::size_t>(
                            state.current)])) {
            return false;
        }
        if (!add_prime_form_row(state.walk_target_row, state.form_primes,
                                state.current, 1)) {
            return false;
        }
    }
    flint::fmpz_set(flint::FmpzRef(state.walk_start.a),
                    flint::FmpzConstRef(state.walk.form.a));
    flint::fmpz_set(flint::FmpzRef(state.walk_start.b),
                    flint::FmpzConstRef(state.walk.form.b));
    flint::fmpz_set(flint::FmpzRef(state.walk_start.c),
                    flint::FmpzConstRef(state.walk.form.c));
    state.walk_rho = 0;
    state.walking = true;
    ++state.walks_started;
    return true;
}

void advance_current(detail::RealQuadraticFormRouteState& state) noexcept {
    ++state.current;
    if (state.current >= static_cast<slong>(state.form_primes.size())) {
        state.current = 0;
    }
}

}  // namespace

namespace detail {

bool real_quadratic_form_route_eligible(const Order& order) noexcept {
    if (order.parent() == nullptr || order.degree() != 2 ||
        !order.is_maximal()) {
        return false;
    }
    Signature signature_value;
    flint::Fmpz discriminant;
    return signature(signature_value, *order.parent()) &&
           signature_value.r1() == 2 && signature_value.r2() == 0 &&
           order.discriminant(flint::FmpzRef(discriminant)) &&
           flint::fmpz_sgn(flint::FmpzConstRef(discriminant)) > 0;
}

bool real_quadratic_form_route_setup(RealQuadraticFormRouteState& state,
                                     const Order& order,
                                     const FactorBase& base,
                                     ulong random_seed,
                                     const DiagnosticsContext* diagnostics)
        noexcept {
    flint::Fmpz discriminant;
    if (!real_quadratic_form_route_eligible(order) ||
        !order.discriminant(flint::FmpzRef(discriminant))) {
        return false;
    }
    // Buchquad_i: PRECREG = 2 expi(D) + 128 bits.
    const slong precision =
            2 * static_cast<slong>(::fmpz_bits(discriminant.raw())) + 128;
    if (!real_quadratic_form_context_define(state.context, order,
                                            precision)) {
        return false;
    }
    const NumberField& field = state.context.field;
    state.omega_basis.omega = Element(field);
    if (!state.omega_basis.omega.is_defined() ||
        !state.omega_basis.omega.set(state.context.omega) ||
        !quadratic_omega_basis_set_order_change(state.omega_basis, order) ||
        !identify_quadratic_form_primes(
                state.form_primes, order, state.omega_basis, base,
                flint::FmpzConstRef(state.context.discriminant), diagnostics,
                &state.inert_columns)) {
        return false;
    }
    for (const QuadraticFormPrime& prime : state.form_primes) {
        if (!prime.roots_match_columns) {
            return false;
        }
    }
    state.inert_primes.clear();
    for (slong column : state.inert_columns) {
        const PrimeIdeal* prime = base.prime_at(column);
        flint::Fmpz p;
        if (prime == nullptr || !prime->rational_prime(flint::FmpzRef(p))) {
            return false;
        }
        state.inert_primes.push_back(std::move(p));
    }
    // Buchquad_i: subFBquad(D, lim + 0.5, minSFB) with lim = sqrt(D) for a
    // real field.
    const double reduction_bound =
            std::sqrt(flint::fmpz_get_d(
                    flint::FmpzConstRef(state.context.discriminant))) +
            0.5;
    if (!select_quadratic_subfactor_base(
                state.subfactor_base, state.form_primes,
                flint::FmpzConstRef(state.context.discriminant),
                reduction_bound)) {
        return false;
    }

    state.reduced_prime_forms.clear();
    state.reduced_prime_forms.resize(state.form_primes.size());
    for (std::size_t i = 0; i < state.form_primes.size(); ++i) {
        const flint::Qfb& form = state.form_primes[i].form;
        IndefiniteQuadraticForm indefinite;
        flint::fmpz_set(flint::FmpzRef(indefinite.a),
                        flint::qfb_a(flint::QfbConstRef(form)));
        flint::fmpz_set(flint::FmpzRef(indefinite.b),
                        flint::qfb_b(flint::QfbConstRef(form)));
        flint::fmpz_set(flint::FmpzRef(indefinite.c),
                        flint::qfb_c(flint::QfbConstRef(form)));
        if (!distanced_form_set(state.reduced_prime_forms[i], state.context,
                                indefinite) ||
            !distanced_form_reduce(state.reduced_prime_forms[i],
                                   state.context)) {
            return false;
        }
    }
    // powsubFBquad: the powers 1..15 of each sub-factor-base form, each from
    // the previous one, computed on first use by subfactor_power.
    state.subfactor_powers.clear();
    state.subfactor_powers.resize(state.subfactor_base.size());
    for (std::vector<DistancedIndefiniteForm>& powers :
         state.subfactor_powers) {
        powers.reserve(static_cast<std::size_t>(kQuadraticRandomExponentMax));
    }

    state.factor_base_length = base.length();
    state.walk_target_row = flint::FmpzMat(1, base.length());
    state.first = true;
    state.first_phase_found = 0;
    state.first_phase_limit = 0;
    state.current = 0;
    state.random_state = random_seed;
    state.walking = false;
    state.walk_rho = 0;
    state.walks_started = 0;
    return true;
}

bool real_quadratic_form_rational_relations(
        std::vector<RealQuadraticFormRelation>& out,
        const RealQuadraticFormRouteState& state) noexcept {
    out.clear();
    const NumberField& field = state.context.field;
    auto push = [&](flint::FmpzConstRef p, slong first_column,
                    slong first_exponent, slong second_column) noexcept {
        RealQuadraticFormRelation relation;
        relation.row = flint::FmpzMat(1, state.factor_base_length);
        relation.generator = Element(field);
        if (!relation.generator.is_defined() ||
            !relation.generator.set_fmpz(p)) {
            return false;
        }
        flint::fmpz_set_si(
                flint::fmpz_mat_entry(relation.row, 0, first_column),
                first_exponent);
        if (second_column >= 0) {
            flint::fmpz_one(
                    flint::fmpz_mat_entry(relation.row, 0, second_column));
        }
        out.push_back(std::move(relation));
        return true;
    };
    for (const QuadraticFormPrime& prime : state.form_primes) {
        if (!prime.ramified && prime.conjugate_factor_base_index < 0) {
            continue;
        }
        if (!push(flint::FmpzConstRef(prime.rational_prime),
                  prime.oriented_factor_base_index, prime.ramified ? 2 : 1,
                  prime.ramified ? -1 : prime.conjugate_factor_base_index)) {
            return false;
        }
    }
    for (std::size_t i = 0; i < state.inert_columns.size(); ++i) {
        if (!push(flint::FmpzConstRef(state.inert_primes[i]),
                  state.inert_columns[i], 1, -1)) {
            return false;
        }
    }
    return true;
}

RealQuadraticFormSearchStatus real_quadratic_form_next_relation(
        RealQuadraticFormRelation& out,
        RealQuadraticFormRouteState& state,
        slong max_candidates) noexcept {
    const NumberField& field = state.context.field;
    flint::Fmpz large_prime_limit;
    flint::Qfb qfb_form;
    for (;;) {
        if (!state.walking) {
            if (state.first &&
                state.first_phase_found >= state.first_phase_limit) {
                state.first = false;
            }
            if (state.walks_started >= max_candidates) {
                return RealQuadraticFormSearchStatus::candidate_cap;
            }
            if (!start_walk(state)) {
                return RealQuadraticFormSearchStatus::failed;
            }
        } else {
            // real_relations, label CYCLE: one rho step per test.
            if (state.walk_rho > kRealQuadraticWalkRhoCap) {
                advance_current(state);
                state.walking = false;
                continue;
            }
            if (!distanced_form_rho(state.walk, state.context)) {
                return RealQuadraticFormSearchStatus::failed;
            }
            ++state.walk_rho;
            if (state.first) {
                // The form ending the cycle is still tested; the walk ends
                // after it (endcycle).
                if (same_wide_form(state.walk.form, state.walk_start)) {
                    state.walk_rho = kRealQuadraticWalkRhoCap + 1;
                }
            } else {
                if (::fmpz_cmpabs(state.walk.form.a.raw(),
                                  state.walk.form.c.raw()) == 0) {
                    if (same_wide_form(state.walk.form, state.walk_start)) {
                        state.walking = false;
                        continue;
                    }
                    if (!distanced_form_rho(state.walk, state.context)) {
                        return RealQuadraticFormSearchStatus::failed;
                    }
                    ++state.walk_rho;
                }
                if (same_wide_form(state.walk.form, state.walk_start)) {
                    state.walking = false;
                    continue;
                }
            }
        }

        // factorquad without large primes: |a| must split completely.
        QuadraticFormFactorization factorization;
        form_to_qfb(qfb_form, state.walk.form);
        if (!factor_quadratic_form(factorization, qfb_form,
                                   state.form_primes,
                                   flint::FmpzConstRef(large_prime_limit))) {
            return RealQuadraticFormSearchStatus::failed;
        }
        if (!factorization.smooth_or_partial || factorization.residual != 1) {
            continue;
        }
        // I(walk.form) = mu J: (mu) = I(walk.form) J^(-1) (real_relations:
        // col = fact(form1) - ex, and col[current]-- in the second phase).
        out.row = flint::FmpzMat(1, state.factor_base_length);
        if (!add_form_ideal_row(out.row, qfb_form, factorization,
                                state.form_primes, 1)) {
            return RealQuadraticFormSearchStatus::failed;
        }
        ::fmpz_mat_sub(out.row.raw(), out.row.raw(),
                       state.walk_target_row.raw());
        out.generator = Element(field);
        if (!out.generator.is_defined() ||
            !out.generator.set(state.walk.multiplier)) {
            return RealQuadraticFormSearchStatus::failed;
        }
        if (state.first) {
            ++state.first_phase_found;
            if (state.first_phase_found >= state.first_phase_limit) {
                state.walking = false;
            }
        } else {
            advance_current(state);
            state.walking = false;
        }
        return RealQuadraticFormSearchStatus::found;
    }
}

bool real_quadratic_form_relation_matches(
        Relation& scratch,
        const RealQuadraticFormRelation& relation) noexcept {
    if (!scratch.is_defined() || !scratch.set_generator(relation.generator)) {
        return false;
    }
    const flint::FmpzMatConstRef row = scratch.exponents_ref();
    return ::fmpz_mat_equal(row.raw(), relation.row.raw()) != 0;
}

bool real_quadratic_form_relation_checked(
        Relation& out,
        const FactorBase& base,
        const RealQuadraticFormRelation& relation) noexcept {
    return out.define(base) &&
           real_quadratic_form_relation_matches(out, relation);
}

}  // namespace detail

ClassGroupContext::SpecializedRelationBackendStatus
ClassGroupContext::run_real_quadratic_form_relations_(
        const detail::ClassGroupRelationOptions& options,
        bool initial) noexcept {
    const DiagnosticsContext* active_diagnostics =
            options.diagnostics != nullptr ? options.diagnostics : diagnostics_;
    SILEX_PROFILE_SCOPE(active_diagnostics, DiagnosticsModule::class_group,
                        "class_group.real_quadratic_form_relations");
    if (private_storage_ == nullptr ||
        private_storage_->real_quadratic_form_route == nullptr) {
        return SpecializedRelationBackendStatus::unavailable;
    }
    detail::RealQuadraticFormRouteState& state =
            *private_storage_->real_quadratic_form_route;
    const SpecializedRelationBackendStatus failure =
            initial ? SpecializedRelationBackendStatus::unavailable
                    : SpecializedRelationBackendStatus::failed;

    // One Relation over the factor base, reused for every candidate: each
    // check sets its generator again, and the append copies the generator
    // and the row out of it.
    Relation relation(base_);
    if (!relation.is_defined()) {
        return failure;
    }
    auto append_checked =
            [&](const detail::RealQuadraticFormRelation& candidate,
                bool& appended) noexcept {
        appended = false;
        if (!detail::real_quadratic_form_relation_matches(relation,
                                                          candidate)) {
            SILEX_PROFILE_EVENT(
                    active_diagnostics, DiagnosticsModule::class_group,
                    "class_group.real_quadratic_form_relations."
                    "row_check_rejected");
            return true;
        }
        RelationAppendOutcome outcome = RelationAppendOutcome::none;
        if (!append_relation_with_outcome_(
                    outcome, relation, ClassGroupRelationSource::Search,
                    DependentRelationPolicy::keep)) {
            return false;
        }
        appended = true;
        return true;
    };
    auto note_cap = [&](detail::RelationSearchBudgetCap cap) noexcept {
        private_storage_->lll_route_budget_cap = cap;
        detail::note_relation_search_budget_cap(
                class_unit_transaction_context_, cap);
    };

    slong target = options.extension_relation_target;
    if (initial) {
        std::vector<detail::RealQuadraticFormRelation> rational;
        if (!detail::real_quadratic_form_rational_relations(rational,
                                                             state)) {
            return failure;
        }
        if (static_cast<slong>(rational.size()) > options.max_relations) {
            note_cap(detail::RelationSearchBudgetCap::max_relations);
            return SpecializedRelationBackendStatus::failed;
        }
        for (const detail::RealQuadraticFormRelation& relation : rational) {
            bool appended = false;
            if (!append_checked(relation, appended) || !appended) {
                return failure;
            }
        }
        // Buchquad_i: need = KC + RELSUP relations, the trivial ones
        // included, and a first phase of s = nsubFB + RELSUP relations
        // (real_relations: lim = min(lim, need)).
        target = base_.length() + kRealQuadraticRelationSurplus -
                 static_cast<slong>(rational.size());
        state.first_phase_limit = std::min<slong>(
                static_cast<slong>(state.subfactor_base.size()) +
                        kRealQuadraticRelationSurplus,
                target);
    }

    for (;;) {
        slong found = 0;
        while (found < target) {
            if (relation_count() >= options.max_relations) {
                note_cap(detail::RelationSearchBudgetCap::max_relations);
                return SpecializedRelationBackendStatus::failed;
            }
            detail::RealQuadraticFormRelation candidate;
            const detail::RealQuadraticFormSearchStatus status =
                    detail::real_quadratic_form_next_relation(
                            candidate, state, options.max_candidates);
            if (status == detail::RealQuadraticFormSearchStatus::
                                  candidate_cap) {
                note_cap(detail::RelationSearchBudgetCap::max_candidates);
                return SpecializedRelationBackendStatus::failed;
            }
            bool appended = false;
            if (status != detail::RealQuadraticFormSearchStatus::found ||
                !append_checked(candidate, appended)) {
                return failure;
            }
            if (appended) {
                ++found;
            }
        }
        // Buchquad_i: after the HNF, need = the rank deficit.
        if (relation_rank() >= generator_count()) {
            break;
        }
        target = generator_count() - relation_rank();
    }
    return publish_presentation()
                   ? SpecializedRelationBackendStatus::succeeded
                   : SpecializedRelationBackendStatus::failed;
}

ClassGroupContext::SpecializedRelationBackendStatus
ClassGroupContext::compute_tentative_real_quadratic_form_candidate_(
        const Order& order,
        flint::FmpzConstRef factor_base_bound,
        const detail::ClassGroupRelationOptions& options) noexcept {
    const DiagnosticsContext* active_diagnostics =
            options.diagnostics != nullptr ? options.diagnostics : diagnostics_;
    SILEX_PROFILE_SCOPE(active_diagnostics, DiagnosticsModule::class_group,
                        "class_group.compute_tentative_real_quadratic_form_"
                        "candidate");
    if (private_storage_ != nullptr) {
        private_storage_->lll_route_budget_cap =
                detail::RelationSearchBudgetCap::none;
    }
    const detail::ClassUnitTransactionContext* const run_context =
            class_unit_transaction_context_;
    if (!detail::order_has_parented_basis(order) ||
        !detail::real_quadratic_form_route_eligible(order) ||
        run_context == nullptr || !run_context->audit.policy.selected ||
        run_context->audit.policy.factor_base_bound !=
                detail::NativeFactorBaseBoundStrategy::grh ||
        run_context->audit.policy.factor_base !=
                detail::NativeFactorBaseStrategy::norm_bounded ||
        options.max_candidates <= 0 || options.max_relations <= 0) {
        return SpecializedRelationBackendStatus::unavailable;
    }

    // The factor base and its GRH generation record, as
    // compute_tentative_candidate_ builds them.
    ClassGroupContext candidate(order);
    candidate.set_diagnostics(active_diagnostics);
    if (!candidate.is_defined() ||
        !candidate.build_search_factor_base_(
                factor_base_bound, true,
                detail::grh_norm_bounded_base_for(
                        class_unit_transaction_context_, order,
                        factor_base_bound),
                class_unit_transaction_context_) ||
        !detail::ClassGroupCertificationAccess::
                record_grh_factor_base_generation(
                        candidate,
                        flint::FmpzConstRef(
                                run_context->audit.policy
                                        .grh_generation_bound),
                        run_context->audit.policy.grh_generation_basis) ||
        !candidate.ensure_private_storage_()) {
        return SpecializedRelationBackendStatus::failed;
    }
    candidate.class_unit_transaction_context_ = class_unit_transaction_context_;

    std::unique_ptr<detail::RealQuadraticFormRouteState> state(
            new (std::nothrow) detail::RealQuadraticFormRouteState());
    if (state == nullptr ||
        !detail::real_quadratic_form_route_setup(
                *state, order, candidate.base_,
                detail::relation_search::relation_search_phase_seed(
                        candidate, candidate.base_.length(),
                        kRealQuadraticRelationPhase, 0),
                active_diagnostics)) {
        return SpecializedRelationBackendStatus::unavailable;
    }
    candidate.private_storage_->real_quadratic_form_route = std::move(state);

    detail::ClassGroupRelationOptions local_options = options;
    local_options.diagnostics = active_diagnostics;
    const SpecializedRelationBackendStatus status =
            candidate.run_real_quadratic_form_relations_(local_options, true);
    if (status != SpecializedRelationBackendStatus::succeeded ||
        !candidate.has_presentation()) {
        if (candidate.private_storage_->lll_route_budget_cap !=
                    detail::RelationSearchBudgetCap::none &&
            ensure_private_storage_()) {
            private_storage_->lll_route_budget_cap =
                    candidate.private_storage_->lll_route_budget_cap;
        }
        return status == SpecializedRelationBackendStatus::succeeded
                       ? SpecializedRelationBackendStatus::failed
                       : status;
    }
    candidate.class_unit_transaction_context_ = nullptr;
    swap(candidate);
    set_diagnostics(active_diagnostics);
    return SpecializedRelationBackendStatus::succeeded;
}

bool ClassGroupContext::extend_real_quadratic_form_relations_(
        const Order& order,
        const detail::ClassGroupRelationOptions& options) noexcept {
    const DiagnosticsContext* active_diagnostics =
            options.diagnostics != nullptr ? options.diagnostics : diagnostics_;
    SILEX_PROFILE_SCOPE(active_diagnostics, DiagnosticsModule::class_group,
                        "class_group.extend_real_quadratic_form_relations");
    if (private_storage_ != nullptr) {
        private_storage_->lll_route_budget_cap =
                detail::RelationSearchBudgetCap::none;
    }
    if (!same_order_parent(parent(), &order) || !has_factor_base() ||
        !has_presentation() || private_storage_ == nullptr ||
        private_storage_->real_quadratic_form_route == nullptr ||
        options.extension_relation_target < 2 ||
        options.max_candidates <= 0) {
        return false;
    }
    if (relation_count() >= options.max_relations) {
        private_storage_->lll_route_budget_cap =
                detail::RelationSearchBudgetCap::max_relations;
        return false;
    }
    detail::ClassGroupRelationOptions local_options = options;
    local_options.diagnostics = active_diagnostics;
    return run_real_quadratic_form_relations_(local_options, false) ==
                   SpecializedRelationBackendStatus::succeeded &&
           has_presentation();
}

}  // namespace silex
