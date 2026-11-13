// The sub-factor-base powers of the real quadratic form route are computed
// on first use: route setup computes none, and after relation search every
// power held equals the one of the eager chain of powsubFBquad
// (P^1 = P, P^(j + 1) = P^j * P, each reduced), form, multiplier and
// distance alike.
#include "class_group/maximal_real_quadratic_relation_backend_internal.hpp"
#include "class_group/maximal_real_quadratic_relation_route_internal.hpp"

#include <silex/factor_base.hpp>
#include <silex/order.hpp>

#include "test_support.hpp"

#include <flint/arb.h>
#include <flint/fmpz.h>

#include <cstdio>
#include <vector>

namespace {

namespace detail = silex::detail;
namespace sflint = silex::flint;

int failures = 0;

void check(bool condition, const char* message, slong index) noexcept {
    if (!condition) {
        std::fprintf(stderr, "FAIL [%ld]: %s\n", static_cast<long>(index),
                     message);
        ++failures;
    }
}

bool same_distanced_form(const detail::DistancedIndefiniteForm& left,
                         const detail::DistancedIndefiniteForm& right) {
    return ::fmpz_equal(left.form.a.raw(), right.form.a.raw()) != 0 &&
           ::fmpz_equal(left.form.b.raw(), right.form.b.raw()) != 0 &&
           ::fmpz_equal(left.form.c.raw(), right.form.c.raw()) != 0 &&
           left.multiplier.equal(right.multiplier) &&
           ::arb_equal(left.distance.raw(), right.distance.raw()) != 0;
}

bool copy_form(detail::DistancedIndefiniteForm& out,
               const detail::DistancedIndefiniteForm& input,
               const silex::NumberField& field) {
    ::fmpz_set(out.form.a.raw(), input.form.a.raw());
    ::fmpz_set(out.form.b.raw(), input.form.b.raw());
    ::fmpz_set(out.form.c.raw(), input.form.c.raw());
    ::arb_set(out.distance.raw(), input.distance.raw());
    return out.multiplier.define(field) && out.multiplier.set(input.multiplier);
}

// x^2 - radicand with Z[sqrt(radicand)] maximal (radicand = 2, 3 mod 4),
// factor base of norm bound `bound`, `relations` random relations.
void check_lazy_powers(slong radicand, slong bound, slong relations) {
    const silex::NumberField field = silex::test::quadratic_field(radicand);
    const silex::Order start = silex::Order::equation_order(field);
    silex::Order order(field);
    if (!start.is_defined() || !order.maximal_order(start)) {
        check(false, "maximal order", radicand);
        return;
    }
    silex::FactorBase base(order);
    sflint::Fmpz norm_bound;
    ::fmpz_set_si(norm_bound.raw(), bound);
    if (!base.build_prime_ideal_norm_bounded(
                sflint::FmpzConstRef(norm_bound))) {
        check(false, "factor base", radicand);
        return;
    }
    detail::RealQuadraticFormRouteState state;
    if (!detail::real_quadratic_form_route_setup(state, order, base,
                                                 UWORD(0x5eed), nullptr)) {
        check(false, "route setup", radicand);
        return;
    }
    check(!state.subfactor_base.empty() &&
                  state.subfactor_powers.size() ==
                          state.subfactor_base.size(),
          "one power list per sub-factor-base form", radicand);
    for (const auto& powers : state.subfactor_powers) {
        check(powers.empty(), "setup computes no power", radicand);
    }

    // The first phase of real_relations stops after nsubFB + RELSUP
    // relations, as the route's driver sets it.
    state.first_phase_limit =
            static_cast<slong>(state.subfactor_base.size()) + 5;
    for (slong i = 0; i < relations; ++i) {
        detail::RealQuadraticFormRelation relation;
        if (detail::real_quadratic_form_next_relation(relation, state,
                                                      100000) !=
            detail::RealQuadraticFormSearchStatus::found) {
            check(false, "next relation", radicand);
            return;
        }
    }

    bool some_power = false;
    for (std::size_t i = 0; i < state.subfactor_powers.size(); ++i) {
        const auto& powers = state.subfactor_powers[i];
        check(powers.size() <= static_cast<std::size_t>(
                                       detail::kQuadraticRandomExponentMax),
              "at most 15 powers", radicand);
        some_power = some_power || powers.size() > 1;
        const detail::DistancedIndefiniteForm& prime_form =
                state.reduced_prime_forms[static_cast<std::size_t>(
                        state.subfactor_base[i])];
        detail::DistancedIndefiniteForm expected;
        if (!copy_form(expected, prime_form, field)) {
            check(false, "copy prime form", radicand);
            return;
        }
        for (std::size_t j = 0; j < powers.size(); ++j) {
            if (j > 0 && !detail::distanced_form_compose(
                                 expected, state.context, expected,
                                 prime_form)) {
                check(false, "eager power", radicand);
                return;
            }
            check(same_distanced_form(powers[j], expected),
                  "lazy power equals the eager chain",
                  radicand * 100 + static_cast<slong>(i * 16 + j));
        }
    }
    check(some_power, "relation search computed a power beyond the first",
          radicand);
}

}  // namespace

int main() {
    check_lazy_powers(210, 200, 20);
    check_lazy_powers(10007, 200, 40);
    if (failures != 0) {
        std::fprintf(stderr, "%d failure(s)\n", failures);
        return 1;
    }
    return 0;
}
