#pragma once

// Relation search of the real quadratic form route
// (docs/specs/real-quadratic-forms.md Section 5.2): rational relations and
// random relations found by walking the cycle of reduced indefinite forms
// equivalent to a random product of sub-factor-base prime forms, following
// reference buch1.c (2.17.3), real_relations (lines 724-880) and
// Buchquad_i (lines 969-1170), with the exact multipliers of
// maximal_real_quadratic_relation_backend_internal.hpp as the relation
// generators ([C] Algorithm 5.9.2; [JW] Algorithm 13.3, steps 1-3).
// Large-prime partial relations are not used.

#include <silex/element.hpp>
#include <silex/factor_base.hpp>
#include <silex/flint/fmpz_mat.hpp>
#include <silex/order.hpp>
#include <silex/prime_ideal.hpp>
#include <silex/relation.hpp>

#include "maximal_real_quadratic_relation_backend_internal.hpp"
#include "quadratic_form_prime_internal.hpp"

#include <vector>

namespace silex::detail {

// A relation (generator) = prod_P P^(row[P]) over the factor base, not yet
// checked.
struct RealQuadraticFormRelation {
    flint::FmpzMat row{1, 0};
    Element generator;
};

// The search state, kept between the tentative step and the extension
// slices of one class/unit computation.
struct RealQuadraticFormRouteState {
    RealQuadraticFormContext context;
    QuadraticOmegaBasis omega_basis;
    std::vector<QuadraticFormPrime> form_primes;
    // Columns of the inert primes of the factor base.
    std::vector<slong> inert_columns;
    std::vector<flint::Fmpz> inert_primes;
    // Indices into form_primes.
    std::vector<slong> subfactor_base;
    // subfactor_powers[i][j]: the reduced form of the (j + 1)-th power of the
    // prime form of form_primes[subfactor_base[i]], I(form) = mu P^(j + 1).
    // Each list holds the powers computed so far (on first use); its
    // capacity is reserved for all 15 in setup.
    std::vector<std::vector<DistancedIndefiniteForm>> subfactor_powers;
    // reduced_prime_forms[i]: the reduced form of the prime form of
    // form_primes[i], I(form) = mu P.
    std::vector<DistancedIndefiniteForm> reduced_prime_forms;
    slong factor_base_length = 0;

    // real_relations: `first` is the first phase (no target prime, walk the
    // whole cycle, keep every smooth form) until first_phase_limit
    // relations; `current` the target prime of the second phase.
    bool first = true;
    slong first_phase_found = 0;
    slong first_phase_limit = 0;
    slong current = 0;
    ulong random_state = 0;

    // The walk in progress.
    bool walking = false;
    DistancedIndefiniteForm walk;
    IndefiniteQuadraticForm walk_start;
    slong walk_rho = 0;
    // Exponent row of the ideal J of the walk: I(walk.form) = mu J.
    flint::FmpzMat walk_target_row{1, 0};
    slong walks_started = 0;
};

// Sets `state` for `order` and the factor base `base` (every prime ideal of
// norm at most the factor-base bound).  Returns false when the route cannot
// run on this order: the caller then keeps today's route.
bool real_quadratic_form_route_setup(RealQuadraticFormRouteState& state,
                                     const Order& order,
                                     const FactorBase& base,
                                     ulong random_seed,
                                     const DiagnosticsContext* diagnostics)
        noexcept;

// The rational relations: P P' = (p) for split p, P^2 = (p) for ramified
// p and P = (p) for inert p, with generator p.
bool real_quadratic_form_rational_relations(
        std::vector<RealQuadraticFormRelation>& out,
        const RealQuadraticFormRouteState& state) noexcept;

enum class RealQuadraticFormSearchStatus {
    found,
    candidate_cap,
    failed
};

// The next random relation of real_relations.  `walks_started` counts the
// random forms started against `max_candidates`.
RealQuadraticFormSearchStatus real_quadratic_form_next_relation(
        RealQuadraticFormRelation& out,
        RealQuadraticFormRouteState& state,
        slong max_candidates) noexcept;

// Checks `relation` exactly: Relation::set_generator factors the generator
// over the factor base of `scratch` itself, and the result must equal the
// form-derived row.  `scratch` must already be defined over the factor base
// the row refers to; the driver defines one and reuses it for every
// candidate.  On success `scratch` holds the checked relation.
bool real_quadratic_form_relation_matches(
        Relation& scratch,
        const RealQuadraticFormRelation& relation) noexcept;

// real_quadratic_form_relation_matches after defining `out` over `base`.
bool real_quadratic_form_relation_checked(
        Relation& out,
        const FactorBase& base,
        const RealQuadraticFormRelation& relation) noexcept;

// The route is selected for this order on a grh class/unit request:
// degree 2, maximal, signature (2, 0), positive discriminant.
bool real_quadratic_form_route_eligible(const Order& order) noexcept;

}  // namespace silex::detail
