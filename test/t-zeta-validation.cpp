#include "class_group/class_group_certification_internal.hpp"
#include "order_unit/class_unit_transaction_internal.hpp"
#include "order_unit/compute_internal.hpp"
#include "test_hook_access.hpp"
#include "zeta/zeta_internal.hpp"

#include "test_support.hpp"

#include <silex/class_group.hpp>
#include <silex/diagnostics.hpp>
#include <silex/flint/fmpq.hpp>
#include <silex/flint/fmpq_mat.hpp>
#include <silex/flint/fmpq_poly.hpp>
#include <silex/flint/fmpz_poly.hpp>
#include <silex/flint/nmod_poly.hpp>
#include <silex/order_unit.hpp>
#include <silex/prime_ideal.hpp>
#include <silex/zeta.hpp>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <optional>
#include <thread>
#include <utility>
#include <vector>

#include <flint/arb.h>
#include <flint/arf.h>
#include <flint/flint.h>
#include <flint/fmpz_poly.h>
#include <flint/mag.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_factor.h>
#include <flint/ulong_extras.h>

namespace {
namespace sflint = silex::flint;

struct FieldSetup {
    silex::NumberField field;
    silex::Order maximal_order;
};

FieldSetup setup_from_coefficients(const slong* coefficients,
                                   slong degree) noexcept {
    assert(coefficients != nullptr);
    assert(degree > 0);

    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_zero(polynomial);
    sflint::fmpq_poly_set_coeff_si(polynomial, degree, 1);
    for (slong i = 0; i < degree; ++i) {
        if (coefficients[i] != 0) {
            sflint::fmpq_poly_set_coeff_si(polynomial, i, coefficients[i]);
        }
    }

    FieldSetup setup;
    setup.field = silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(polynomial));
    const silex::Order equation_order =
            silex::test::equation_order(setup.field);
    setup.maximal_order = silex::Order(setup.field);
    assert(setup.maximal_order.maximal_order(equation_order));
    assert(setup.maximal_order.is_maximal());
    return setup;
}

FieldSetup cubic_blocker() noexcept {
    const slong coefficients[] = {-5, -2, 0};
    return setup_from_coefficients(coefficients, 3);
}

FieldSetup quadratic_specialized_control() noexcept {
    const slong coefficients[] = {-5, 0};
    return setup_from_coefficients(coefficients, 2);
}

FieldSetup quartic_blocker() noexcept {
    const slong coefficients[] = {4, 1, 3, -8};
    return setup_from_coefficients(coefficients, 4);
}

void zeta_validation_target(sflint::Arb& out, slong precision) noexcept {
    sflint::Fmpq target;
    sflint::fmpq_set_si(target, 6931, 20000);
    sflint::arb_set_fmpq(out, target, precision);
}

void zeta_validation_tail_target(sflint::Arb& out, slong precision) noexcept {
    sflint::Arb validation_target;
    sflint::Arb numerical_reserve;
    zeta_validation_target(validation_target, precision);
    sflint::arb_one(numerical_reserve);
    sflint::arb_mul_2exp_si(numerical_reserve, numerical_reserve, -20);
    sflint::arb_sub(out, validation_target, numerical_reserve, precision);
}

bool radius_lt(const sflint::Arb& value,
               const sflint::Arb& target) noexcept {
    sflint::Arb radius;
    sflint::arb_get_rad_arb(radius, value);
    return sflint::arb_lt(radius, target);
}

bool call_validation(sflint::Arb& product,
                           sflint::Arb& error_bound,
                           ulong& cutoff,
                           slong& work_precision,
                           const silex::Order& order,
                           ulong max_cutoff,
                           slong precision) noexcept {
    return silex::detail::
            zeta_class_regulator_product_validation_with_diagnostics(
                    sflint::ArbRef(product), sflint::ArbRef(error_bound),
                    cutoff, work_precision, order, max_cutoff, precision,
                    nullptr);
}

bool check_failed_call_preserves_outputs(const silex::Order& order,
                                         ulong max_cutoff) noexcept {
    sflint::Arb product;
    sflint::Arb error_bound;
    sflint::arb_set_si(product, 17);
    sflint::arb_set_si(error_bound, 19);
    ulong cutoff = 23;
    slong work_precision = 29;

    return !call_validation(product, error_bound, cutoff,
                                  work_precision, order, max_cutoff, 128) &&
           ::arb_equal_si(product.raw(), 17) != 0 &&
           ::arb_equal_si(error_bound.raw(), 19) != 0 && cutoff == 23 &&
           work_precision == 29;
}

bool check_producer(const FieldSetup& setup,
                    ulong expected_cutoff,
                    ulong strict_max_cutoff) noexcept {
    const ulong preceding_cutoff = expected_cutoff - 9;
    if (!check_failed_call_preserves_outputs(setup.maximal_order,
                                             preceding_cutoff)) {
        return false;
    }

    sflint::Arb product;
    sflint::Arb error_bound;
    ulong cutoff = 0;
    slong work_precision = 0;
    if (!call_validation(product, error_bound, cutoff, work_precision,
                               setup.maximal_order, expected_cutoff, 128) ||
        cutoff != expected_cutoff || work_precision != 64 ||
        !sflint::arb_is_finite(product) ||
        !sflint::arb_is_positive(product) ||
        !sflint::arb_is_finite(error_bound) ||
        !sflint::arb_is_positive(error_bound)) {
        return false;
    }

    sflint::Arb tail_target;
    zeta_validation_tail_target(tail_target, 128);
    if (!sflint::arb_lt(error_bound, tail_target)) {
        return false;
    }

    sflint::Arb log_product;
    sflint::Arb validation_target;
    sflint::arb_log(log_product, product, 128);
    zeta_validation_target(validation_target, 128);
    if (!sflint::arb_is_finite(log_product) ||
        !radius_lt(log_product, validation_target)) {
        return false;
    }

    auto strict = silex::zeta_class_regulator_product_bf_audit(
            setup.maximal_order, strict_max_cutoff, 128);
    return strict.has_value() &&
           sflint::arb_overlaps(product, strict->value);
}

bool check_cache_separation(const FieldSetup& setup) noexcept {
    constexpr ulong max_cutoff = 20000;
    constexpr slong precision = 128;
    silex::detail::AnalyticClassRegulatorCache cache;
    cache.configure_validation(max_cutoff);
    if (!cache.ensure(setup.maximal_order, precision + 32, nullptr, nullptr,
                      true) ||
        !cache.has_validation(max_cutoff, precision + 32) ||
        cache.has_validation(max_cutoff, precision) ||
        !cache.ensure(setup.maximal_order, precision, nullptr, nullptr, true) ||
        !cache.has_validation(max_cutoff, precision + 32) ||
        cache.has_bf_audit(max_cutoff, precision)) {
        return false;
    }

    sflint::Arb validation_snapshot;
    sflint::arb_set(sflint::ArbRef(validation_snapshot), cache.value());
    if (!cache.ensure_bf_audit(setup.maximal_order, max_cutoff, precision,
                               nullptr) ||
        !cache.has_bf_audit(max_cutoff, precision) ||
        ::arb_equal(validation_snapshot.raw(), cache.value().raw()) == 0) {
        return false;
    }

    auto strict = silex::zeta_class_regulator_product_bf_audit(
            setup.maximal_order, max_cutoff, precision);
    return strict.has_value() && cache.bf_cutoff() == strict->cutoff &&
           cache.bf_work_precision() == strict->work_precision &&
           ::arb_equal(cache.bf_error_bound().raw(),
                       strict->error_bound.raw()) != 0 &&
           sflint::arb_overlaps(cache.bf_value(), strict->value) &&
           sflint::arb_overlaps(cache.value(), validation_snapshot);
}

struct ValidationReuseCounts {
    slong validations = 0;
    slong reused = 0;
};

void count_validation_reuse_events(void* user,
                                   silex::DiagnosticsModule,
                                   silex::ProfileEvent event,
                                   const char*,
                                   const char* label) noexcept {
    ValidationReuseCounts* counts = static_cast<ValidationReuseCounts*>(user);
    if (label == nullptr) {
        return;
    }
    if (event == silex::ProfileEvent::begin_scope &&
        std::strcmp(label,
                    "unit_group.zeta_bf.zeta_validation."
                    "class_regulator_product") == 0) {
        ++counts->validations;
    } else if (event == silex::ProfileEvent::event &&
               std::strcmp(label,
                           "unit_group.analytic_cache."
                           "validation_reused_at_higher_precision") == 0) {
        ++counts->reused;
    }
}

// A valid validation enclosure cached at a higher precision serves a
// request at a lower one without a second validation; a lower-precision
// entry, an entry for another cutoff, or a failed entry does not, and the
// validation runs at the request.
bool check_validation_reuse_at_higher_precision(
        const FieldSetup& setup) noexcept {
    constexpr ulong max_cutoff = 20000;
    constexpr slong precision = 128;
    const silex::Order& order = setup.maximal_order;

    silex::detail::AnalyticClassRegulatorCache cache;
    cache.configure_validation(max_cutoff);
    if (!cache.ensure(order, precision + 32, nullptr, nullptr, true) ||
        !cache.has_validation(max_cutoff, precision + 32)) {
        return false;
    }
    sflint::Arb high;
    sflint::arb_set(sflint::ArbRef(high), cache.value());
    // has_validation() reports the computed slot: still the higher one.
    if (!cache.ensure(order, precision, nullptr, nullptr, true) ||
        !cache.validation_active() ||
        !cache.has_validation(max_cutoff, precision + 32) ||
        cache.has_validation(max_cutoff, precision) ||
        cache.value_unconditional() || cache.value_bf_audit() != nullptr ||
        ::arb_equal(cache.value().raw(), high.raw()) == 0 ||
        !cache.ensure_validation(order, max_cutoff, precision, nullptr) ||
        cache.has_validation(max_cutoff, precision) ||
        ::arb_equal(cache.zeta_validation_value().raw(), high.raw()) == 0) {
        return false;
    }

    // A lower-precision entry does not serve a higher request.
    silex::detail::AnalyticClassRegulatorCache low;
    low.configure_validation(max_cutoff);
    if (!low.ensure(order, precision, nullptr, nullptr, true) ||
        !low.ensure(order, precision + 32, nullptr, nullptr, true) ||
        !low.has_validation(max_cutoff, precision + 32) ||
        low.has_validation(max_cutoff, precision)) {
        return false;
    }

    // An entry for another cutoff does not serve this one.
    silex::detail::AnalyticClassRegulatorCache recut;
    if (!recut.ensure_validation(order, max_cutoff, precision + 32,
                                 nullptr) ||
        !recut.ensure_validation(order, max_cutoff + 1, precision,
                                 nullptr) ||
        !recut.has_validation(max_cutoff + 1, precision) ||
        recut.has_validation(max_cutoff, precision + 32)) {
        return false;
    }

    // A failed entry is not taken at a lower precision: the validation
    // runs again there, as on a fresh cache.  With profiling compiled in,
    // the class_regulator_product validation scopes are counted: the
    // failed 160-bit entry must be followed by a second validation at 128.
    // Without profiling only the outcome is compared with a fresh cache.
    constexpr ulong short_cutoff = 10;
    silex::detail::AnalyticClassRegulatorCache failed;
    silex::detail::AnalyticClassRegulatorCache fresh;
    ValidationReuseCounts counts;
    silex::DiagnosticsContext diagnostics;
    silex::diagnostics_context_init(diagnostics);
    silex::diagnostics_set_profiling(
            diagnostics, true,
            silex::diagnostics_module_bit(
                    silex::DiagnosticsModule::unit_group),
            count_validation_reuse_events, &counts);
    if (failed.ensure_validation(order, short_cutoff, precision + 32,
                                 &diagnostics) ||
        failed.validation_active()) {
        return false;
    }
#if defined(SILEX_ENABLE_PROFILING) && SILEX_ENABLE_PROFILING
    if (counts.validations != 1) {
        return false;
    }
#endif
    const bool again = failed.ensure_validation(order, short_cutoff,
                                                precision, &diagnostics);
#if defined(SILEX_ENABLE_PROFILING) && SILEX_ENABLE_PROFILING
    if (counts.validations != 2 || counts.reused != 0) {
        return false;
    }
#endif
    const bool direct =
            fresh.ensure_validation(order, short_cutoff, precision, nullptr);
    return again == direct &&
           failed.has_validation(short_cutoff, precision) ==
                   fresh.has_validation(short_cutoff, precision);
}

bool configure_native_options(silex::ClassGroupComputeOptions& options,
                              sflint::Fmpz& factor_base_bound,
                              const silex::Order& order) noexcept {
    options = silex::ClassGroupComputeOptions{};
    if (!silex::factor_base_class_group_bound(
                sflint::FmpzRef(factor_base_bound), order)) {
        return false;
    }
    if (sflint::fmpz_cmp_ui(sflint::FmpzConstRef(factor_base_bound), 2) < 0) {
        sflint::fmpz_set_ui(sflint::FmpzRef(factor_base_bound), 2);
    }
    options.max_candidates = 5000;
    options.max_relations = 500;
    options.zeta_bf_max_cutoff = 20000;
    options.requested_certification = silex::CertificationMode::proven;
    return true;
}

bool check_transaction_failure_leaves_outputs_unset(
        const FieldSetup& setup) noexcept {
    silex::ClassGroupComputeOptions options;
    sflint::Fmpz factor_base_bound;
    if (!configure_native_options(options, factor_base_bound,
                                  setup.maximal_order)) {
        return false;
    }
    options.max_candidates = 0;

    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    silex::detail::ClassUnitTransactionReport audit;
    const bool computed = silex::detail::compute_class_unit_transaction(
            units, class_group, setup.maximal_order,
            sflint::FmpzConstRef(factor_base_bound), options, 128, audit);
    // A computation that the candidate cap stops before the honesty
    // checkpoint reports the budget reason and names the cap.
    return !computed &&
           audit.failure_stage == silex::detail::ClassUnitStage::total &&
           audit.failure_reason != nullptr &&
           std::strcmp(audit.failure_reason,
                       "relation_search_budget_exhausted") == 0 &&
           audit.relation_search_budget_cap ==
                   silex::detail::RelationSearchBudgetCap::max_candidates &&
           !audit.factor_base_honesty_failure.recorded &&
           !audit.final_result_published &&
           audit.class_group_certification ==
                   silex::CertificationMode::unknown &&
           audit.unit_group_certification ==
                   silex::CertificationMode::unknown &&
           !class_group.has_factor_base() && !class_group.has_presentation() &&
           !units.is_set();
}



// Residue degrees of the primes of `order` above `p`, sorted, from the
// general prime-decomposition routine.
bool decomposition_residue_degrees(std::vector<slong>& out,
                                   const silex::Order& order,
                                   ulong p) noexcept {
    sflint::Fmpz prime;
    sflint::fmpz_set_ui(sflint::FmpzRef(prime), p);
    silex::PrimeIdealList primes;
    if (!silex::decompose_prime(primes, order,
                                sflint::FmpzConstRef(prime))) {
        return false;
    }
    out.clear();
    for (slong i = 0; i < primes.size(); ++i) {
        const silex::PrimeIdeal* ideal = primes.at(i);
        if (ideal == nullptr || ideal->residue_degree() <= 0) {
            return false;
        }
        out.push_back(ideal->residue_degree());
    }
    std::sort(out.begin(), out.end());
    return !out.empty();
}

void cache_store(silex::detail::ZetaBfResidueDegreeCache& cache,
                 ulong p,
                 const std::vector<slong>& degrees) noexcept {
    const std::size_t offset = cache.residue_degrees.size();
    cache.residue_degrees.insert(cache.residue_degrees.end(),
                                 degrees.begin(), degrees.end());
    cache.entries.push_back(silex::detail::ZetaBfResidueDegreeCacheEntry{
            p, offset, degrees.size()});
}

bool call_bf_audit(sflint::Arb& product,
                   sflint::Arb& error_bound,
                   ulong& cutoff,
                   slong& work_precision,
                   const silex::Order& order,
                   silex::detail::ZetaBfResidueDegreeCache* cache) noexcept {
    return silex::detail::
            zeta_class_regulator_product_bf_audit_with_diagnostics(
                    sflint::ArbRef(product), sflint::ArbRef(error_bound),
                    cutoff, work_precision, order, 20000, 128, nullptr,
                    nullptr, cache);
}

struct ReferenceDecomposition {
    ulong p;
    slong degrees[4];  // sorted residue degrees, zero-terminated
};

// Residue-degree differential test.  The BF term normally gets residue
// degrees from the defining polynomial mod p (with fallbacks for primes
// dividing the index).  Prefilling the residue-degree cache with degrees
// from decompose_prime for every prime below the cutoff replaces that path,
// so the two BF results must agree exactly.  decompose_prime itself is
// anchored to the external reference GP 2.17.4,
// `idealprimedec(nfinit(P), p)[j].f`.
bool check_residue_degree_differential(
        const FieldSetup& setup,
        const ReferenceDecomposition* anchors,
        std::size_t anchor_count,
        ulong perturbed_prime) noexcept {
    const silex::Order& order = setup.maximal_order;
    std::vector<slong> degrees;
    for (std::size_t i = 0; i < anchor_count; ++i) {
        std::vector<slong> expected;
        for (slong degree : anchors[i].degrees) {
            if (degree == 0) {
                break;
            }
            expected.push_back(degree);
        }
        if (!decomposition_residue_degrees(degrees, order, anchors[i].p) ||
            degrees != expected) {
            return false;
        }
    }

    sflint::Arb reference;
    sflint::Arb reference_error;
    ulong reference_cutoff = 0;
    slong reference_precision = 0;
    if (!call_bf_audit(reference, reference_error, reference_cutoff,
                       reference_precision, order, nullptr)) {
        return false;
    }

    silex::detail::ZetaBfResidueDegreeCache cache;
    silex::detail::ZetaBfResidueDegreeCache perturbed;
    bool perturbed_stored = false;
    for (ulong p = 2; p < reference_cutoff; p = n_nextprime(p, 1)) {
        if (!decomposition_residue_degrees(degrees, order, p)) {
            return false;
        }
        cache_store(cache, p, degrees);
        if (p == perturbed_prime) {
            // Move all of the residue degree into one prime ideal.
            slong total = 0;
            for (slong degree : degrees) {
                total += degree;
            }
            if (degrees.size() == 1) {
                return false;
            }
            cache_store(perturbed, p, std::vector<slong>{total});
            perturbed_stored = true;
        } else {
            cache_store(perturbed, p, degrees);
        }
    }
    if (!perturbed_stored) {
        return false;
    }

    sflint::Arb candidate;
    sflint::Arb candidate_error;
    ulong candidate_cutoff = 0;
    slong candidate_precision = 0;
    if (!call_bf_audit(candidate, candidate_error, candidate_cutoff,
                       candidate_precision, order, &cache) ||
        candidate_cutoff != reference_cutoff ||
        candidate_precision != reference_precision ||
        ::arb_equal(candidate.raw(), reference.raw()) == 0 ||
        ::arb_equal(candidate_error.raw(), reference_error.raw()) == 0) {
        return false;
    }

    // Sensitivity check: a cache with one wrong decomposition is consumed
    // and changes the BF value, so the comparison above is not vacuous.
    if (!call_bf_audit(candidate, candidate_error, candidate_cutoff,
                       candidate_precision, order, &perturbed)) {
        return false;
    }
    return ::arb_equal(candidate.raw(), reference.raw()) == 0;
}

bool check_residue_degree_differentials() noexcept {
    // x^3 - x - 1, disc -23.
    const slong cubic_coefficients[] = {-1, -1, 0};
    const ReferenceDecomposition cubic_anchors[] = {
            {2, {3}},       {3, {3}},    {5, {1, 2}},  {7, {1, 2}},
            {11, {1, 2}},   {13, {3}},   {23, {1, 1}}, {503, {1, 2}},
    };
    // x^3 - x^2 - 2x - 8 (Dedekind): 2 divides the index of Z[x] and
    // splits completely, so the defining polynomial mod 2 is unusable.
    const slong dedekind_coefficients[] = {-8, -2, -1};
    const ReferenceDecomposition dedekind_anchors[] = {
            {2, {1, 1, 1}}, {3, {3}},    {5, {1, 2}},  {7, {3}},
            {11, {3}},      {13, {3}},   {23, {3}},    {503, {1, 1}},
    };
    // x^4 - 4x^2 + 2: 2 is totally ramified.
    const slong quartic_coefficients[] = {2, 0, -4, 0};
    const ReferenceDecomposition quartic_anchors[] = {
            {2, {1}},       {3, {4}},    {5, {4}},     {7, {2, 2}},
            {11, {4}},      {13, {4}},   {23, {2, 2}}, {503, {2, 2}},
    };

    return check_residue_degree_differential(
                   setup_from_coefficients(cubic_coefficients, 3),
                   cubic_anchors, 8, 5) &&
           check_residue_degree_differential(
                   setup_from_coefficients(dedekind_coefficients, 3),
                   dedekind_anchors, 8, 2) &&
           check_residue_degree_differential(
                   setup_from_coefficients(quartic_coefficients, 4),
                   quartic_anchors, 8, 7);
}


struct BdfStopCase {
    slong degree;
    slong coefficients[4];
    slong discriminant;
    // Bach's bound ceil(c log^2 |D|), c = 6 in degree two and 12 otherwise
    // (Bach 1990, Theorem 4 and the remark following it), computed
    // independently of Silex.
    slong bach;
    // The full BDF search: its bound, the smallest integer cutoff where
    // the criterion holds (recomputed independently of Silex at 60 digits
    // from the same sum over prime powers below the cutoff), and
    // its number of evaluations: doubling from 2 reaches the first power of
    // two 2^j at least the bound in j evaluations, and the bisection of
    // (2^(j - 1), 2^j] takes j - 1 more.
    slong bdf;
    slong evaluations;
    // Largest doubling cutoff where the criterion fails, 2^(j - 1).
    slong last_failing_doubling;
};

// The BDF search behind the GRH generation bound stops once the criterion
// fails at a cutoff at least Bach's bound.  The criterion's right side does
// not decrease as the cutoff grows, so the full search would return a bound
// above that cutoff, and the published bound min(BDF, Bach) is unchanged.
bool check_bdf_search_stop() noexcept {
    // The criterion fails at the first cutoff, 2, for every field, so the
    // doubling fails at least once before it holds.
    const BdfStopCase cases[] = {
            {3, {200, 1, 0, 0}, -1080004, 2317, 19, 9, 16},
            {2, {4, 1, 0, 0}, -15, 45, 5, 5, 4},
            {3, {1000003, 1, 0, 0}, -27000162000247, 11478, 472, 17, 256},
            {2, {1000003, 1, 0, 0}, -4000011, 1387, 123, 13, 64},
            {4, {10007, 1, 3, 0}, 256422632363321, 13210, 550, 19, 512},
    };
    for (const BdfStopCase& c : cases) {
        const FieldSetup setup = setup_from_coefficients(c.coefficients,
                                                         c.degree);
        sflint::Fmpz discriminant;
        if (!setup.maximal_order.discriminant(
                    sflint::FmpzRef(discriminant)) ||
            !sflint::fmpz_equal_si(discriminant, c.discriminant)) {
            return false;
        }

        // The full search, without a stop bound.
        sflint::Fmpz bdf;
        slong evaluations = 0;
        if (silex::detail::grh_bdf_factor_base_bound_search(
                    sflint::FmpzRef(bdf), setup.maximal_order, nullptr,
                    nullptr, &evaluations) !=
                    silex::detail::BdfSearchOutcome::found ||
            !sflint::fmpz_equal_si(bdf, c.bdf) ||
            evaluations != c.evaluations) {
            return false;
        }

        // The published bound is min(BDF, Bach), as before; Bach is
        // reported only when strictly smaller.
        sflint::Fmpz bound;
        bool bach_selected = c.bach >= c.bdf;
        if (!silex::detail::grh_factor_base_bound_with_diagnostics(
                    sflint::FmpzRef(bound), setup.maximal_order, nullptr,
                    &bach_selected) ||
            !sflint::fmpz_equal_si(bound, FLINT_MIN(c.bdf, c.bach)) ||
            bach_selected != (c.bach < c.bdf)) {
            return false;
        }

        // With Bach's bound as the stop, these fields never fail the
        // criterion at a cutoff that large, so the search runs in full.
        sflint::Fmpz stop;
        sflint::Fmpz stopped_bdf;
        sflint::fmpz_set_si(sflint::FmpzRef(stop), c.bach);
        slong stop_evaluations = 0;
        if (silex::detail::grh_bdf_factor_base_bound_search(
                    sflint::FmpzRef(stopped_bdf), setup.maximal_order, &stop,
                    nullptr, &stop_evaluations) !=
                    silex::detail::BdfSearchOutcome::found ||
            !sflint::fmpz_equal_si(stopped_bdf, c.bdf) ||
            stop_evaluations != c.evaluations) {
            return false;
        }

        // A stop at the BDF bound itself never stops: every cutoff where the
        // criterion fails lies below the bound the search returns.  (The
        // literal rule of BDF 2008, Section 3, which stops once the doubled
        // cutoff passes the stop, would stop at the first power of two past
        // the bound.)
        sflint::fmpz_set_si(sflint::FmpzRef(stop), c.bdf);
        sflint::fmpz_zero(sflint::FmpzRef(stopped_bdf));
        if (silex::detail::grh_bdf_factor_base_bound_search(
                    sflint::FmpzRef(stopped_bdf), setup.maximal_order, &stop,
                    nullptr, &stop_evaluations) !=
                    silex::detail::BdfSearchOutcome::found ||
            !sflint::fmpz_equal_si(stopped_bdf, c.bdf) ||
            stop_evaluations != c.evaluations) {
            return false;
        }

        // A stop at or below a cutoff where the doubling fails ends the
        // search there, after one evaluation per doubling step, and leaves
        // `out` unchanged; the bound the full search returns is above the
        // stop, so min(BDF, stop) is the stop.  This is how the GRH bound now
        // reaches Bach's bound without the full search.  With Bach's actual
        // bound as the stop it happens only for t(K) > 12, or t(K) > 6 in
        // degree 2 where Silex uses 6 log^2 D (BDF 2008, Section 1 after
        // Definition 1.2, Section 3, Theorem 4.3), that is for enormous
        // discriminants, so the stop here is set below Bach's bound.
        slong doublings = 0;
        for (slong t = c.last_failing_doubling; t > 1; t /= 2) {
            ++doublings;
        }
        const slong stops[] = {2, c.last_failing_doubling};
        for (const slong stop_value : stops) {
            sflint::fmpz_set_si(sflint::FmpzRef(stop), stop_value);
            sflint::fmpz_set_si(sflint::FmpzRef(stopped_bdf), 7);
            stop_evaluations = 0;
            if (silex::detail::grh_bdf_factor_base_bound_search(
                        sflint::FmpzRef(stopped_bdf), setup.maximal_order,
                        &stop, nullptr, &stop_evaluations) !=
                        silex::detail::BdfSearchOutcome::stopped ||
                !sflint::fmpz_equal_si(stopped_bdf, 7) ||
                stop_evaluations != (stop_value == 2 ? 1 : doublings) ||
                stop_evaluations >= c.evaluations ||
                stop_value >= c.bdf) {
                return false;
            }
        }

        // A stop between the last failing doubling and the bound is reached
        // in the bisection: it ends at the failing midpoint bdf - 1, after
        // the doublings and the bisection steps up to that midpoint, which is the
        // last evaluation of the full search.  It is
        // absent when no cutoff lies strictly between them.
        const slong bisection_stop = c.bdf - 1;
        if (bisection_stop > c.last_failing_doubling) {
            slong expected = doublings + 1;
            slong low = c.last_failing_doubling;
            slong high = 2 * c.last_failing_doubling;
            for (;;) {
                const slong middle = low + (high - low) / 2;
                ++expected;
                if (middle >= c.bdf) {
                    high = middle;
                } else if (middle >= bisection_stop) {
                    break;
                } else {
                    low = middle;
                }
            }
            sflint::fmpz_set_si(sflint::FmpzRef(stop), bisection_stop);
            sflint::fmpz_set_si(sflint::FmpzRef(stopped_bdf), 7);
            stop_evaluations = 0;
            if (silex::detail::grh_bdf_factor_base_bound_search(
                        sflint::FmpzRef(stopped_bdf), setup.maximal_order,
                        &stop, nullptr, &stop_evaluations) !=
                        silex::detail::BdfSearchOutcome::stopped ||
                !sflint::fmpz_equal_si(stopped_bdf, 7) ||
                stop_evaluations != expected ||
                stop_evaluations > c.evaluations) {
                return false;
            }
        }
    }
    return true;
}

// The grh index-one route sets its cutoff by Belabas-Friedman 2015,
// Theorem 7 (p. 12), with sigma = 1 + 1/sqrt(log D).  Reference values are
// a floating-point gp evaluation of the same formula over the prime ideals
// of norm below X (idealprimedec), to four decimals.
bool theorem7_bound_near(const silex::Order& order,
                         ulong cutoff,
                         double expected) noexcept {
    sflint::Arb bound;
    if (!silex::detail::TestHookAccess::zeta_bf_theorem7_error_bound(
                sflint::ArbRef(bound), order, cutoff, 128) ||
        !sflint::arb_is_finite(bound)) {
        return false;
    }
    sflint::Arb window;
    sflint::arb_set_d(window, expected);
    ::mag_set_d(arb_radref(window.raw()), 1e-4);
    return sflint::arb_contains(window, bound);
}

// Counts the class-group log note that the BDF generation bound could not
// be computed or decided.
void count_bdf_failure_logs(void* user,
                            silex::DiagnosticsModule,
                            silex::LogLevel,
                            const char*,
                            const char* message,
                            const char*) noexcept {
    if (message != nullptr &&
        std::strcmp(message,
                    "BDF generation bound could not be computed or "
                    "decided; using Bach's bound") == 0) {
        ++*static_cast<slong*>(user);
    }
}

// The GRH generation bound records only that Bach's bound was used, both
// when it is below the BDF bound (the search stops) and when the BDF
// criterion cannot be computed or decided (including an undecided
// comparison at a cutoff at least Bach's bound); only the latter emits a
// class-group log note (when logging is compiled in).  4x^3 + x + 100
// defines the field of x^3 + x + 200, and the residue-degree route of the
// BDF criterion needs a monic integral defining polynomial, so for that
// presentation the bound is Bach's alone, 2317, while x^3 + x + 200 has the
// BDF bound 19.
bool check_bdf_failure_note() noexcept {
    slong notes = 0;
    silex::DiagnosticsContext diagnostics;
    silex::diagnostics_context_init(diagnostics);
    silex::diagnostics_set_logging(
            diagnostics, silex::LogLevel::detail,
            silex::diagnostics_module_bit(
                    silex::DiagnosticsModule::class_group),
            count_bdf_failure_logs, &notes);
#if defined(SILEX_ENABLE_LOGGING) && SILEX_ENABLE_LOGGING
    const slong expected_notes = 1;
#else
    const slong expected_notes = 0;
#endif

    const slong monic_coefficients[] = {200, 1, 0};
    const FieldSetup monic = setup_from_coefficients(monic_coefficients, 3);
    sflint::Fmpz bound;
    bool bach_selected = true;
    if (!silex::detail::grh_factor_base_bound_with_diagnostics(
                sflint::FmpzRef(bound), monic.maximal_order, &diagnostics,
                &bach_selected) ||
        !sflint::fmpz_equal_si(bound, 19) || bach_selected || notes != 0) {
        return false;
    }

    // A stop bound below the BDF bound 19 in place of Bach's: the search
    // stops at the failing doubling 8 or at the failing bisection midpoint
    // 18 (`stopped`, see check_bdf_search_stop), so the stop bound is the
    // bound and is reported as Bach's, without the note.
    using silex::detail::TestHookAccess;
    for (const slong stop_value : {8, 18}) {
        sflint::Fmpz stop;
        sflint::fmpz_set_si(sflint::FmpzRef(stop), stop_value);
        sflint::Fmpz unchanged;
        sflint::fmpz_set_si(sflint::FmpzRef(unchanged), 7);
        bach_selected = false;
        if (silex::detail::grh_bdf_factor_base_bound_search(
                    sflint::FmpzRef(unchanged), monic.maximal_order, &stop,
                    nullptr) != silex::detail::BdfSearchOutcome::stopped ||
            !sflint::fmpz_equal_si(unchanged, 7) ||
            !TestHookAccess::zeta_grh_factor_base_bound_with_stop(
                    sflint::FmpzRef(bound), monic.maximal_order, stop,
                    &diagnostics, &bach_selected) ||
            !sflint::fmpz_equal_si(bound, stop_value) || !bach_selected ||
            notes != 0) {
            return false;
        }
    }

    // An undecided comparison (forced by the test fault) in the bisection.
    // The full search evaluates 2, 4, 8, 16 (failing), 32, then the
    // midpoints 24, 20 (holding), 18 (failing) and 19 (holding).  At a
    // cutoff at least the stop bound 18, at 18 itself or at 20, it ends the
    // search as `failed` after 8 or 7 evaluations, with `out` unchanged;
    // the bound is the stop bound and is reported as Bach's, as when the
    // search went on to return 19 or 21 above the stop, but now with the
    // note.  Below the stop bound 20, at 18, the search goes on and finds
    // 19 below the stop, which is the bound, without the note; without a
    // stop it returns 19 or 21 (a valid bound above the smallest one).
    struct UndecidedCase {
        slong stop;  // 0: no stop bound.
        ulong undecided_cutoff;
        silex::detail::BdfSearchOutcome outcome;
        slong found;
        slong evaluations;
        slong bound;
        bool note;
    };
    using silex::detail::BdfSearchOutcome;
    const UndecidedCase undecided_cases[] = {
            {18, 18, BdfSearchOutcome::failed, 7, 8, 18, true},
            {18, 20, BdfSearchOutcome::failed, 7, 7, 18, true},
            {20, 18, BdfSearchOutcome::found, 19, 9, 19, false},
            {0, 18, BdfSearchOutcome::found, 19, 9, 0, false},
            {0, 20, BdfSearchOutcome::found, 21, 9, 0, false},
    };
    for (const UndecidedCase& c : undecided_cases) {
        sflint::Fmpz stop;
        sflint::fmpz_set_si(sflint::FmpzRef(stop), c.stop);
        sflint::Fmpz searched;
        sflint::fmpz_set_si(sflint::FmpzRef(searched), 7);
        slong evaluations = 0;
        if (TestHookAccess::zeta_bdf_search_with_undecided_cutoff(
                    sflint::FmpzRef(searched), monic.maximal_order,
                    c.stop != 0 ? &stop : nullptr, c.undecided_cutoff,
                    &evaluations) != c.outcome ||
            !sflint::fmpz_equal_si(searched, c.found) ||
            evaluations != c.evaluations) {
            return false;
        }
        if (c.stop == 0) {
            continue;
        }
        const slong notes_before = notes;
        bach_selected = !c.note;
        if (!TestHookAccess::zeta_grh_factor_base_bound_with_stop(
                    sflint::FmpzRef(bound), monic.maximal_order, stop,
                    &diagnostics, &bach_selected, c.undecided_cutoff) ||
            !sflint::fmpz_equal_si(bound, c.bound) ||
            bach_selected != (c.bound == c.stop) ||
            notes - notes_before != (c.note ? expected_notes : 0)) {
            return false;
        }
    }
    notes = 0;

    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_zero(polynomial);
    sflint::fmpq_poly_set_coeff_si(polynomial, 3, 4);
    sflint::fmpq_poly_set_coeff_si(polynomial, 1, 1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 0, 100);
    const silex::NumberField field = silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(polynomial));
    // Z[2 beta] = Z[alpha], with basis 1, 2 beta, 4 beta^2.
    sflint::FmpqMat alpha_basis(3, 3);
    fmpq_set_si(fmpq_mat_entry(alpha_basis.raw(), 0, 0), 1, 1);
    fmpq_set_si(fmpq_mat_entry(alpha_basis.raw(), 1, 1), 2, 1);
    fmpq_set_si(fmpq_mat_entry(alpha_basis.raw(), 2, 2), 4, 1);
    const silex::Order alpha_order = silex::Order::from_basis(
            field, sflint::FmpqMatConstRef(alpha_basis));
    silex::Order maximal(field);
    if (!alpha_order.is_defined() || !maximal.maximal_order(alpha_order)) {
        return false;
    }
    bach_selected = false;
    return silex::detail::grh_factor_base_bound_with_diagnostics(
                   sflint::FmpzRef(bound), maximal, &diagnostics,
                   &bach_selected) &&
           sflint::fmpz_equal_si(bound, 2317) && bach_selected &&
           notes == expected_notes;
}

bool check_theorem7_bound_reference() noexcept {
    const slong simplest_cubic[] = {-1, -9, -6};
    const slong octic[] = {-1, -1, 0, 0, 0, 0, 0, 0};
    const FieldSetup cubic = setup_from_coefficients(simplest_cubic, 3);
    const FieldSetup x8 = setup_from_coefficients(octic, 8);
    sflint::Arb unused;
    return theorem7_bound_near(cubic.maximal_order, 279, 0.3293) &&
           theorem7_bound_near(cubic.maximal_order, 603, 0.1737) &&
           theorem7_bound_near(x8.maximal_order, 279, 0.4289) &&
           theorem7_bound_near(x8.maximal_order, 603, 0.2206) &&
           // Theorem 7 needs X > 9; the BF term needs a multiple of 9.
           !silex::detail::TestHookAccess::zeta_bf_theorem7_error_bound(
                   sflint::ArbRef(unused), cubic.maximal_order, 9, 128) &&
           !silex::detail::TestHookAccess::zeta_bf_theorem7_error_bound(
                   sflint::ArbRef(unused), cubic.maximal_order, 280, 128);
}

// The grh Theorem 7 cutoff scan screens steps in double precision and skips
// the Arb evaluation of those certainly above the target.  The screened scan
// must agree with the scan that evaluates every step in Arb: the same
// success, cutoff, bound and prime sum.  Targets are the index-one tail
// targets 1/q - 2^-20, a target below every bound up to the cap (both scans
// fail), a zero target (no screen), and targets at and around the bound the
// scan computes at a selected cutoff, down to relative distances near the
// screen's 2^-30 margin, so the first cutoff below the target is a step
// boundary decided by a few bits.
bool theorem7_screen_agrees(const silex::Order& order,
                            const sflint::Arb& target,
                            ulong max_cutoff,
                            ulong& screened_steps) noexcept {
    ulong cutoff[2] = {0, 0};
    sflint::Arb bound[2];
    sflint::Arb prime_sum[2];
    ulong steps[2] = {0, 0};
    bool ok[2] = {false, false};
    for (int screen = 0; screen < 2; ++screen) {
        ok[screen] = silex::detail::TestHookAccess::
                zeta_bf_select_theorem7_cutoff(
                        cutoff[screen], sflint::ArbRef(bound[screen]),
                        sflint::ArbRef(prime_sum[screen]), steps[screen],
                        order, target, max_cutoff, screen != 0);
    }
    screened_steps += steps[1];
    if (steps[0] != 0 || ok[0] != ok[1]) {
        return false;
    }
    return !ok[0] ||
           (cutoff[0] == cutoff[1] &&
            ::arb_equal(bound[0].raw(), bound[1].raw()) != 0 &&
            ::arb_equal(prime_sum[0].raw(), prime_sum[1].raw()) != 0);
}

// The scan's own bound at the cutoff it selects for `target`, or false.
bool theorem7_scan_bound(sflint::Arb& bound,
                         ulong& cutoff,
                         const silex::Order& order,
                         const sflint::Arb& target) noexcept {
    sflint::Arb prime_sum;
    ulong steps = 0;
    return silex::detail::TestHookAccess::zeta_bf_select_theorem7_cutoff(
            cutoff, sflint::ArbRef(bound), sflint::ArbRef(prime_sum), steps,
            order, target, 20000, false);
}

bool check_theorem7_screen(const FieldSetup& setup) noexcept {
    const silex::Order& order = setup.maximal_order;
    ulong screened = 0;
    sflint::Arb target;
    for (ulong q : {4UL, 8UL, 64UL, 1024UL}) {
        sflint::arb_one(target);
        sflint::arb_div_ui(target, target, q, 64);
        sflint::Arb reserve;
        sflint::arb_one(reserve);
        sflint::arb_mul_2exp_si(reserve, reserve, -20);
        sflint::arb_sub(target, target, reserve, 64);
        if (!theorem7_screen_agrees(order, target, 20000, screened)) {
            return false;
        }
    }
    // The coarse target skips most steps.
    if (screened == 0) {
        return false;
    }
    // Below every bound up to the cap, and a zero target.
    sflint::arb_one(target);
    sflint::arb_mul_2exp_si(target, target, -40);
    if (!theorem7_screen_agrees(order, target, 20000, screened)) {
        return false;
    }
    sflint::arb_zero(target);
    if (!theorem7_screen_agrees(order, target, 2000, screened)) {
        return false;
    }

    // Around the scan's bound at the cutoff one step below the coarse one.
    sflint::Arb bound;
    ulong cutoff = 0;
    sflint::arb_set_d(target, 0.25);
    if (!theorem7_scan_bound(bound, cutoff, order, target) || cutoff < 81) {
        return false;
    }
    sflint::Arb earlier;
    if (!silex::detail::TestHookAccess::zeta_bf_theorem7_error_bound(
                sflint::ArbRef(earlier), order, cutoff - 9, 64)) {
        return false;
    }
    sflint::Arf upper;
    sflint::arb_get_ubound_arf(upper, earlier, 64);
    ::arb_set_arf(target.raw(), upper.raw());
    sflint::Arb scale;
    sflint::arb_set_d(scale, 1.0 + std::ldexp(1.0, -30));
    sflint::arb_mul(target, target, scale, 64);
    ::arb_get_mid_arb(target.raw(), target.raw());
    ulong selected = 0;
    if (!theorem7_scan_bound(bound, selected, order, target)) {
        return false;
    }
    sflint::arb_get_ubound_arf(upper, bound, 64);
    sflint::Arb edge;
    ::arb_set_arf(edge.raw(), upper.raw());
    // edge (1 + sign 2^-k): the step is decided by the last bits for large
    // k, lies at the screen's 2^-30 margin for k near 30, and near the gap
    // between the screen's lower bound and the bound (its beta term drops
    // a relative 1/(3 r^2)) for small k.
    const slong exponents[] = {60, 40, 32, 31, 30, 29, 28, 24, 20, 16,
                               14,  12, 10,  8,  6,  4};
    sflint::Arb offset;
    for (int sign = -1; sign <= 1; ++sign) {
        for (slong exponent : exponents) {
            sflint::arb_mul_2exp_si(offset, edge, -exponent);
            if (sign < 0) {
                sflint::arb_sub(target, edge, offset, 128);
            } else if (sign > 0) {
                sflint::arb_add(target, edge, offset, 128);
            } else {
                sflint::arb_set(target, edge);
            }
            ::arb_get_mid_arb(target.raw(), target.raw());
            if (!theorem7_screen_agrees(order, target, 20000, screened)) {
                return false;
            }
        }
    }
    // The ball itself as the target, and its midpoint.
    if (!theorem7_screen_agrees(order, bound, 20000, screened)) {
        return false;
    }
    ::arb_get_mid_arb(target.raw(), bound.raw());
    return theorem7_screen_agrees(order, target, 20000, screened);
}

// The index-one value: the least multiple of 9 whose Theorem 7 bound is
// below 1/4 - 2^-20 (gp: 387 for the cubic, 522 for x^8 - x - 1, 531 for
// the multiquadratic octic; 81 for x^2 - 5), a log radius below 1/4, and an
// enclosure
// that meets the default route's hR.  A quadratic order with the
// unconditional L(1, chi) route has one too, as grh requests take it in
// every degree above one; its default hR is the L(1, chi) value, an
// independent check.  Degree one has none.
//
// Independent oracle for 81 (gp 2.17.4, realprecision 60): with
// nf = nfinit(x^2 - 5), n = 2, r = 2, D = 5, sigma = 1 + 1/sqrt(log D),
// s2 = 2 sigma - 1, delta0 the part of delta (Belabas-Friedman 2015,
// Theorem 7, p. 12; also at src/zeta/zeta.cpp:2926-2937) that does not
// depend on X,
//   delta0 = log D + (C/2 + 1 - log(4 pi)/2)/s2 + 2/(sigma - 1) + 2/sigma
//            - n (log 2 pi - psi(sigma))
//            - r (psi((sigma + 1)/2) - psi(sigma/2))/2,
// with C Euler's constant, psi the digamma function, and r the number of
// real places, S(X) = sum over idealprimedec prime ideals of norm N < X
// of log N / (N^sigma - 1), d = delta0 - 2 S(X), t = log(X/9),
// beta = (1/2 + 1/t)(X/9) log((X/9 + 1)/(X/9 - 1))/2, and
//   b(X) = 2.324 s2 / (sqrt(X) log(3X))
//          * (d (1 + 3.88/t) + 4.26 (n - 1) beta / (s2 sqrt(X))),
// the least X = 18, 27, ... with d > 0 and b(X) < 1/4 - 2^-20 is
// X = 81, b(81) = 0.22147147143...; the same script gives 387
// (b = 0.249044782...) and 522 (b = 0.249374529...) for the cubic and
// x^8 - x - 1, matching the values above.  Because the search is the least
// multiple of 9, X = 72 fails with b(72) = 0.25265, the minimality that the
// preceding-bound check below tests in Silex.  Silex scans from 72 (its
// minimum cutoff 70 rounded up to a multiple of 9); the oracle's wider range
// also rules out X = 18, ..., 63 (b = 2.13, 0.98, 0.61, 0.45, 0.36, 0.29).
bool check_index_one_product(const FieldSetup& setup,
                             ulong expected_cutoff) noexcept {
    sflint::Arb product;
    silex::detail::ZetaBfRouteAudit audit;
    if (!silex::detail::zeta_class_regulator_product_index_one_with_diagnostics(
                sflint::ArbRef(product), audit, setup.maximal_order, 128,
                nullptr) ||
        audit.cutoff != expected_cutoff || audit.max_cutoff != 20000 ||
        audit.requested_precision != 128 || audit.work_precision < 64 ||
        !sflint::arb_is_finite(audit.error_bound) ||
        !sflint::arb_is_positive(audit.error_bound)) {
        return false;
    }

    sflint::Arb quarter;
    sflint::Arb log_product;
    sflint::arb_set_d(quarter, 0.25);
    sflint::arb_log(log_product, product, 128);
    if (!sflint::arb_lt(audit.error_bound, quarter) ||
        !sflint::arb_is_finite(log_product) ||
        !radius_lt(log_product, quarter)) {
        return false;
    }
    sflint::Arb preceding_bound;
    sflint::Arb tail_target;
    sflint::arb_set_d(tail_target, 0.25 - 1.0 / 1048576.0);
    if (!silex::detail::TestHookAccess::zeta_bf_theorem7_error_bound(
                sflint::ArbRef(preceding_bound), setup.maximal_order,
                expected_cutoff - 9, 64) ||
        sflint::arb_lt(preceding_bound, tail_target)) {
        return false;
    }

    sflint::Arb default_product;
    return silex::zeta_class_regulator_product(
                   sflint::ArbRef(default_product), setup.maximal_order,
                   128) &&
           sflint::arb_overlaps(product, default_product);
}

bool check_index_one_products() noexcept {
    const slong simplest_cubic[] = {-1, -9, -6};
    const slong octic[] = {-1, -1, 0, 0, 0, 0, 0, 0};
    const slong multiquadratic[] = {1, 0, -3, 0, 8, 0, -3, 0};
    const slong linear[] = {0};
    const FieldSetup quadratic = quadratic_specialized_control();
    if (!silex::detail::zeta_unconditional_route_available(
                quadratic.maximal_order)) {
        return false;
    }
    const FieldSetup rationals = setup_from_coefficients(linear, 1);
    sflint::Arb product;
    sflint::arb_set_ui(product, 7);
    silex::detail::ZetaBfRouteAudit audit;
    audit.cutoff = 5;
    return check_index_one_product(
                   setup_from_coefficients(simplest_cubic, 3), 387) &&
           check_index_one_product(setup_from_coefficients(octic, 8), 522) &&
           check_index_one_product(
                   setup_from_coefficients(multiquadratic, 8), 531) &&
           check_index_one_product(quadratic, 81) &&
           !silex::detail::
                   zeta_class_regulator_product_index_one_with_diagnostics(
                           sflint::ArbRef(product), audit,
                           rationals.maximal_order, 128, nullptr) &&
           audit.cutoff == 5 && ::arb_equal_si(product.raw(), 7) != 0;
}

// The analytic cache serves the index-one value until the next ensure(),
// which returns the default value; the index-one value is not offered once
// the default value is cached, nor when the validation enclosure is
// enabled.
bool check_index_one_cache(const FieldSetup& setup,
                           ulong index_one_cutoff) noexcept {
    silex::detail::AnalyticClassRegulatorCache cache;
    if (!cache.ensure_index_one(setup.maximal_order, 128) ||
        cache.value_unconditional()) {
        return false;
    }
    const silex::detail::ZetaBfRouteAudit* audit = cache.value_bf_audit();
    if (audit == nullptr || audit->cutoff != index_one_cutoff) {
        return false;
    }
    sflint::Arb index_one_value;
    sflint::arb_set(sflint::ArbRef(index_one_value), cache.value());

    if (!cache.ensure(setup.maximal_order, 128)) {
        return false;
    }
    audit = cache.value_bf_audit();
    if (audit == nullptr || audit->cutoff == index_one_cutoff ||
        ::arb_equal(cache.value().raw(), index_one_value.raw()) != 0 ||
        cache.ensure_index_one(setup.maximal_order, 128) ||
        cache.value_bf_audit() != audit) {
        return false;
    }

    silex::detail::AnalyticClassRegulatorCache validation_cache;
    validation_cache.configure_validation(20000);
    return !validation_cache.ensure_index_one(setup.maximal_order, 128);
}

// A grh transaction accepted by the index-one test records the audit of
// the index-one value, not of the default route.  This holds for x^2 - d
// as well, although that presentation also has the unconditional L(1, chi)
// route.
bool check_grh_transaction_records_index_one_audit(
        const FieldSetup& setup) noexcept {
    silex::ClassGroupComputeOptions options;
    sflint::Fmpz factor_base_bound;
    if (!configure_native_options(options, factor_base_bound,
                                  setup.maximal_order)) {
        return false;
    }
    options.requested_certification = silex::CertificationMode::grh;

    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    silex::detail::ClassUnitTransactionReport report;
    if (!silex::detail::compute_class_unit_transaction(
                units, class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128,
                report)) {
        return false;
    }
    const std::optional<silex::ClassGroupZetaBfProofRecord> record =
            class_group.zeta_bf_proof_record();

    sflint::Arb product;
    silex::detail::ZetaBfRouteAudit audit;
    return record.has_value() &&
           silex::detail::
                   zeta_class_regulator_product_index_one_with_diagnostics(
                           sflint::ArbRef(product), audit,
                           setup.maximal_order, 128, nullptr) &&
           record->cutoff == audit.cutoff &&
           record->max_cutoff == audit.max_cutoff &&
           record->requested_precision == audit.requested_precision &&
           record->work_precision == audit.work_precision &&
           ::arb_equal(record->error_bound.raw(), audit.error_bound.raw()) !=
                   0;
}

// Counts the begin events of two profiling scopes of the grh index bound,
// the refined value and the default hR, and the events of a bound that the
// coarse value decides on its own: its enclosure holds a single integer
// (`coarse`), or its least integer is at least 2 and the refined scan is
// skipped (`coarse_above_one`).
struct IndexBoundScopeCounts {
    slong refined = 0;
    slong fallback = 0;
    slong coarse = 0;
    slong coarse_above_one = 0;
};

void count_index_bound_scopes(void* user,
                              silex::DiagnosticsModule,
                              silex::ProfileEvent event,
                              const char*,
                              const char* label) noexcept {
    IndexBoundScopeCounts* counts = static_cast<IndexBoundScopeCounts*>(user);
    if (event == silex::ProfileEvent::event && label != nullptr &&
        std::strcmp(label,
                    "unit_group.validation_analytic_index_bound."
                    "coarse_product_single_integer") == 0) {
        ++counts->coarse;
        return;
    }
    if (event == silex::ProfileEvent::event && label != nullptr &&
        std::strcmp(label,
                    "unit_group.validation_analytic_index_bound."
                    "coarse_product_above_one") == 0) {
        ++counts->coarse_above_one;
        return;
    }
    if (event != silex::ProfileEvent::begin_scope || label == nullptr) {
        return;
    }
    if (std::strcmp(label,
                    "unit_group.validation_analytic_index_bound."
                    "ensure_refined_product") == 0) {
        ++counts->refined;
    } else if (std::strcmp(label,
                           "unit_group.validation_analytic_index_bound."
                           "ensure_product") == 0) {
        ++counts->fallback;
    }
}

// Runs a grh transaction on `setup` with the native options, counting the
// refined and default index-bound scopes and the coarse decisions when
// profiling is compiled in.
bool run_grh_transaction_counting_index_bound_scopes(
        silex::ClassGroupContext& class_group,
        IndexBoundScopeCounts& counts,
        const FieldSetup& setup) noexcept {
    silex::ClassGroupComputeOptions options;
    sflint::Fmpz factor_base_bound;
    if (!configure_native_options(options, factor_base_bound,
                                  setup.maximal_order)) {
        return false;
    }
    options.requested_certification = silex::CertificationMode::grh;
    silex::DiagnosticsContext diagnostics;
    silex::diagnostics_context_init(diagnostics);
    silex::diagnostics_set_profiling(
            diagnostics, true,
            silex::diagnostics_module_bit(
                    silex::DiagnosticsModule::unit_group),
            count_index_bound_scopes, &counts);
    options.diagnostics = &diagnostics;
    silex::OrderUnitGroup units;
    silex::detail::ClassUnitTransactionReport report;
    return silex::detail::compute_class_unit_transaction(
            units, class_group, setup.maximal_order,
            sflint::FmpzConstRef(factor_base_bound), options, 128, report);
}

// A grh transaction whose first test shows a candidate index bound above
// one from the coarse value (cutoff `coarse_cutoff`).  On x^3 + x + 7000
// (coarse cutoff 1836; its grh base is the minimum-size base, since the
// GRH bound 57 already gives more than 20 prime ideals) the coarse index
// enclosure already holds a single integer, so the coarse value decides
// that bound (`above_one_skip` false); on x^4 - 7 (coarse cutoff 531) it holds more than one, the least
// of them at least 2, so the index is not one and the coarse bound is kept
// without the refined scan (`above_one_skip` true).  Either way neither the
// refined value nor the default hR is computed, and the final test on the
// accepted pair shows index one from the coarse value, so the transaction
// records the coarse audit.  Before the progressive refined step the
// default value was cached by the first test and its audit (the default
// cutoff) was recorded instead.
bool check_grh_transaction_records_coarse_audit_after_index_bound(
        const FieldSetup& setup,
        ulong coarse_cutoff,
        bool above_one_skip) noexcept {
    silex::detail::AnalyticClassRegulatorCache cache;
    if (!cache.ensure_index_one(setup.maximal_order, 128)) {
        return false;
    }
    const silex::detail::ZetaBfRouteAudit* audit = cache.value_bf_audit();
    if (audit == nullptr || audit->cutoff != coarse_cutoff ||
        !cache.ensure(setup.maximal_order, 128)) {
        return false;
    }
    audit = cache.value_bf_audit();
    if (audit == nullptr || audit->cutoff == coarse_cutoff) {
        return false;
    }

    silex::ClassGroupContext class_group;
    IndexBoundScopeCounts counts;
    // x^4 - 7 now publishes on the small-field base (bound 25) without a
    // first index test; the coarse audit is the minimum-size route's, so
    // that route is selected here.
    silex::detail::TestHookAccess::set_grh_small_field_disabled(
            above_one_skip);
    const bool ran = run_grh_transaction_counting_index_bound_scopes(
            class_group, counts, setup);
    silex::detail::TestHookAccess::set_grh_small_field_disabled(false);
    if (!ran) {
        return false;
    }
#if defined(SILEX_ENABLE_PROFILING) && SILEX_ENABLE_PROFILING
    if (counts.refined != 0 || counts.fallback != 0 ||
        (counts.coarse_above_one != 0) != above_one_skip ||
        (counts.coarse != 0) == above_one_skip) {
        return false;
    }
#else
    static_cast<void>(above_one_skip);
#endif
    const std::optional<silex::ClassGroupZetaBfProofRecord> record =
            class_group.zeta_bf_proof_record();
    return record.has_value() && record->cutoff == coarse_cutoff;
}

// The default hR of a degree-two grh request (ensure() with
// accept_grh_residue) is a Belabas-Friedman value at the validation cutoff:
// the least cutoff whose Theorem 1 error bound is below the Clgp.jl
// validation target 0.6931/2 - 2^-20 (bf_select_validation_cutoff), not the
// cutoff of the precision target (2^-4 at precision 128), which on these
// fields is never reached and so runs to the default maximum.  Only the
// cutoff and the error bound of its audit differ from the value without the
// flag (the same fields take the Belabas-Friedman fallback there, as
// neither is written x^2 - d); the maximum cutoff and both precisions are
// the same.  A grh value is not served to a call without the flag, which
// recomputes the precision-target value.  In degree three the flag changes
// nothing.
bool check_grh_quadratic_default_value_validation_target(
        const FieldSetup& setup,
        ulong expected_default_cutoff,
        ulong expected_grh_cutoff) noexcept {
    const silex::Order& order = setup.maximal_order;
    silex::detail::AnalyticClassRegulatorCache cache;
    silex::detail::AnalyticClassRegulatorCache grh_cache;
    if (!grh_cache.ensure(order, 128, nullptr, nullptr, false, true) ||
        grh_cache.value_unconditional() ||
        grh_cache.value_bf_audit() == nullptr) {
        return false;
    }
    const silex::detail::ZetaBfRouteAudit& grh_audit =
            *grh_cache.value_bf_audit();
    // The grh value in `cache` is not served to the call without the flag.
    if (!cache.ensure(order, 128, nullptr, nullptr, false, true) ||
        !cache.ensure(order, 128) || cache.value_bf_audit() == nullptr) {
        return false;
    }
    const silex::detail::ZetaBfRouteAudit& plain_audit =
            *cache.value_bf_audit();

    sflint::Arb target;
    zeta_validation_tail_target(target, 128);
    return plain_audit.cutoff == expected_default_cutoff &&
           grh_audit.cutoff == expected_grh_cutoff &&
           grh_audit.cutoff < plain_audit.cutoff &&
           grh_audit.cutoff % 9 == 0 &&
           grh_audit.max_cutoff == plain_audit.max_cutoff &&
           grh_audit.requested_precision ==
                   plain_audit.requested_precision &&
           grh_audit.work_precision == plain_audit.work_precision &&
           sflint::arb_lt(grh_audit.error_bound, target) &&
           sflint::arb_lt(plain_audit.error_bound, grh_audit.error_bound);
}

bool check_grh_cubic_default_value_unchanged(
        const FieldSetup& setup) noexcept {
    silex::detail::AnalyticClassRegulatorCache grh_cache;
    silex::detail::AnalyticClassRegulatorCache plain_cache;
    if (!grh_cache.ensure(setup.maximal_order, 128, nullptr, nullptr, false,
                          true) ||
        !plain_cache.ensure(setup.maximal_order, 128) ||
        grh_cache.value_bf_audit() == nullptr ||
        plain_cache.value_bf_audit() == nullptr) {
        return false;
    }
    const silex::detail::ZetaBfRouteAudit& grh_audit =
            *grh_cache.value_bf_audit();
    const silex::detail::ZetaBfRouteAudit& plain_audit =
            *plain_cache.value_bf_audit();
    return grh_audit.cutoff == plain_audit.cutoff &&
           grh_audit.work_precision == plain_audit.work_precision &&
           ::arb_equal(grh_audit.error_bound.raw(),
                       plain_audit.error_bound.raw()) != 0;
}

bool error_bound_below_quarter(const sflint::Arb& error_bound) noexcept {
    sflint::Arb quarter;
    sflint::arb_set_d(quarter, 0.25);
    return sflint::arb_lt(error_bound, quarter);
}

// The real quadratic field of x^2 - x - 2500000001 (D = 10000000005) has
// a coarse cutoff of 3168, but the coarse value does not show index one at
// the first test.  The refined value is tried there and does not decide: no
// cutoff up to the default maximum reaches log radius 1/14, which a coarse
// bound of 7 or more asks for.  The default hR then decides the bounds.  In
// degree two the grh default hR is the cached coarse value itself (its log
// radius, below 1/4, meets the validation target), so no second value is
// computed: it stays cached, ensure_index_one() declines afterwards, and the
// transaction records the coarse audit (cutoff, error bound and work
// precision of the Theorem 7 value).  The first test shows index above one
// only on the relation set the initial search keeps without its
// torsion-redundant pair test; with that test the cleaner set is index one
// at the first test, so the test is turned off here
// (`disable_initial_pair_test`) to reach the default-hR route.
// x^2 - x - 250000000002 (D = 1000000000009, coarse cutoff 3465, refined
// value unreachable from log radius 1/14) reaches it with the test on.
//
// The cache takes the coarse value only for a grh call at the coarse
// value's precision: a call without the flag, a call at another precision,
// and a call after decline_index_one_reuse() compute the default route's
// value (the precision-target cutoff `expected_default_cutoff` without the
// flag, the validation cutoff `expected_validation_cutoff` with it, see
// check_grh_quadratic_default_value_validation_target).
bool check_grh_transaction_records_reused_coarse_audit(
        const FieldSetup& setup,
        ulong coarse_cutoff,
        ulong refined_denominator,
        ulong expected_default_cutoff,
        ulong expected_validation_cutoff,
        slong expected_coarse_work_precision,
        bool disable_initial_pair_test) noexcept {
    const silex::Order& order = setup.maximal_order;
    silex::detail::AnalyticClassRegulatorCache cache;
    // The coarse audit's work precision is pinned directly, and its error
    // bound must lie below 1/4 (the release-note numbers: 64 and 0.24959
    // for D = 1000000000009).
    if (!cache.ensure_index_one(order, 128) ||
        cache.value_bf_audit() == nullptr ||
        cache.value_bf_audit()->cutoff != coarse_cutoff ||
        cache.value_bf_audit()->work_precision !=
                expected_coarse_work_precision ||
        !error_bound_below_quarter(cache.value_bf_audit()->error_bound) ||
        cache.value_reuses_index_one()) {
        return false;
    }
    sflint::Arb coarse_value;
    sflint::arb_set(coarse_value, cache.value());
    sflint::Arb coarse_error_bound;
    sflint::arb_set(coarse_error_bound, cache.value_bf_audit()->error_bound);
    const ulong coarse_max_cutoff = cache.value_bf_audit()->max_cutoff;
    const slong coarse_work_precision = cache.value_bf_audit()->work_precision;
    if (cache.ensure_index_one_refined(order, 128, refined_denominator) ||
        !cache.ensure(order, 128, nullptr, nullptr, false, true) ||
        !cache.value_reuses_index_one() || cache.value_unconditional()) {
        return false;
    }
    const silex::detail::ZetaBfRouteAudit* audit = cache.value_bf_audit();
    if (audit == nullptr || audit->cutoff != coarse_cutoff ||
        audit->max_cutoff != coarse_max_cutoff ||
        audit->requested_precision != 128 ||
        audit->work_precision != coarse_work_precision ||
        ::arb_equal(audit->error_bound.raw(), coarse_error_bound.raw()) ==
                0 ||
        ::arb_equal(cache.value().raw(), coarse_value.raw()) == 0) {
        return false;
    }
    // The cached coarse value serves the next grh call, and
    // ensure_index_one() then declines.
    if (!cache.ensure(order, 128, nullptr, nullptr, false, true) ||
        !cache.value_reuses_index_one() ||
        cache.ensure_index_one(order, 128)) {
        return false;
    }
    // Not served to a call without the flag.
    if (!cache.ensure(order, 128) || cache.value_reuses_index_one() ||
        cache.value_bf_audit() == nullptr ||
        cache.value_bf_audit()->cutoff != expected_default_cutoff) {
        return false;
    }
    // Not taken at another precision.
    silex::detail::AnalyticClassRegulatorCache other_precision;
    if (!other_precision.ensure_index_one(order, 128) ||
        !other_precision.ensure(order, 256, nullptr, nullptr, false, true) ||
        other_precision.value_reuses_index_one() ||
        other_precision.value_bf_audit() == nullptr ||
        other_precision.value_bf_audit()->cutoff ==
                coarse_cutoff) {
        return false;
    }
    // Declined: the default route's value replaces the coarse one, and the
    // coarse value is not taken again for the order.
    silex::detail::AnalyticClassRegulatorCache declined;
    if (!declined.ensure_index_one(order, 128) ||
        !declined.ensure(order, 128, nullptr, nullptr, false, true) ||
        !declined.value_reuses_index_one()) {
        return false;
    }
    declined.decline_index_one_reuse();
    if (!declined.ensure(order, 128, nullptr, nullptr, false, true) ||
        declined.value_reuses_index_one() ||
        declined.value_bf_audit() == nullptr ||
        declined.value_bf_audit()->cutoff != expected_validation_cutoff ||
        declined.ensure_index_one(order, 128) ||
        !declined.ensure(order, 128, nullptr, nullptr, false, true) ||
        declined.value_reuses_index_one()) {
        return false;
    }

    silex::ClassGroupContext class_group;
    IndexBoundScopeCounts counts;
    // The relation sets described above are the LLL route's, so the real
    // quadratic form route is switched off for this run.
    silex::detail::TestHookAccess::set_real_quadratic_form_route_disabled(
            true);
    silex::detail::TestHookAccess::set_initial_pair_relation_test_disabled(
            disable_initial_pair_test);
    const bool ran = run_grh_transaction_counting_index_bound_scopes(
            class_group, counts, setup);
    silex::detail::TestHookAccess::set_initial_pair_relation_test_disabled(
            false);
    silex::detail::TestHookAccess::set_real_quadratic_form_route_disabled(
            false);
    if (!ran) {
        return false;
    }
#if defined(SILEX_ENABLE_PROFILING) && SILEX_ENABLE_PROFILING
    if (counts.refined == 0 || counts.fallback == 0) {
        return false;
    }
#endif
    const std::optional<silex::ClassGroupZetaBfProofRecord> record =
            class_group.zeta_bf_proof_record();
    return record.has_value() && record->cutoff == coarse_cutoff &&
           record->max_cutoff == coarse_max_cutoff &&
           record->requested_precision == 128 &&
           record->work_precision == coarse_work_precision &&
           ::arb_equal(record->error_bound.raw(),
                       coarse_error_bound.raw()) != 0;
}

// Counts the begin events of the proven zeta certify step of class/unit
// validation and of the zeta class-regulator product, and the events of the
// analytic cache taking the value offered by that certify step
// (AnalyticClassRegulatorCache::offer_default_value).
struct CertifyProductCounts {
    slong certify_steps = 0;
    slong products = 0;
    slong offered_taken = 0;
};

void count_certify_product_events(void* user,
                                  silex::DiagnosticsModule,
                                  silex::ProfileEvent event,
                                  const char*,
                                  const char* label) noexcept {
    CertifyProductCounts* counts = static_cast<CertifyProductCounts*>(user);
    if (label == nullptr) {
        return;
    }
    if (event == silex::ProfileEvent::begin_scope &&
        std::strcmp(label, "unit_group.validation_zeta_certify") == 0) {
        ++counts->certify_steps;
    } else if (event == silex::ProfileEvent::begin_scope &&
               std::strcmp(label,
                           "unit_group.zeta_bf.class_regulator_product") ==
                       0) {
        ++counts->products;
    } else if (event == silex::ProfileEvent::event &&
               std::strcmp(label,
                           "unit_group.analytic_class_regulator_cache."
                           "offered_certify_value_taken") == 0) {
        ++counts->offered_taken;
    }
}

bool same_bf_audit(const silex::detail::ZetaBfRouteAudit& a,
                   const silex::detail::ZetaBfRouteAudit& b) noexcept {
    return a.cutoff == b.cutoff && a.max_cutoff == b.max_cutoff &&
           a.requested_precision == b.requested_precision &&
           a.work_precision == b.work_precision &&
           ::arb_equal(a.error_bound.raw(), b.error_bound.raw()) != 0;
}

// The hR that the proven certify step evaluates on a real quadratic field
// is offered to the analytic cache, which takes it instead of evaluating it
// again only where it would compute exactly that value.
//
// Cache level, with a marker value that no evaluation returns: ensure()
// takes the offer at its precision without accept_grh_residue and without
// the residue-degree cache, with its route flag and audit, once; it
// evaluates instead at another precision, with either flag, for an order
// with other data, and in degree three (`cubic`), where nothing is kept.
//
// Transaction level: a proven transaction on `setup` (x^2 - x - 2500000001,
// D = 10000000005) certifies at try_certify_with_units, the first validation
// site, so under profiling it reaches neither the certify step nor the
// product, and nothing is offered.  Before commit b85ada41 ("perf: bounded
// first saturation scan on quadratic orders in try_certify_with_units") the
// first site's saturation scan stopped at auxiliary prime 31, where no prime
// gives a discrete-logarithm column on a real quadratic, so this pair went on
// to the certify step and then the analytic index bound, and the test
// asserted one product evaluation, taken by the cache, instead of two.  The
// scan now runs to 2048 on quadratic orders and decides here; the offer is
// reached only when that scan fails, and is covered at the cache level above.
// The certify step's value, route flag and audit, evaluated directly, are
// identical to what ensure() computes with the class group's factor base,
// the call the refine loop makes.
bool check_proven_certify_value_shared(const FieldSetup& setup,
                                       const FieldSetup& other_quadratic,
                                       const FieldSetup& cubic) noexcept {
    const silex::Order& order = setup.maximal_order;
    sflint::Arb marker;
    sflint::arb_set_si(marker, 42);
    silex::detail::ZetaBfRouteAudit marker_audit;
    marker_audit.cutoff = 7;
    marker_audit.max_cutoff = 11;
    marker_audit.requested_precision = 128;
    marker_audit.work_precision = 192;
    sflint::arb_set_si(marker_audit.error_bound, 3);
    const auto is_marker = [&](const silex::detail::
                                       AnalyticClassRegulatorCache& cache) {
        return ::arb_equal(cache.value().raw(), marker.raw()) != 0;
    };

    silex::detail::AnalyticClassRegulatorCache taken;
    taken.offer_default_value(order, sflint::ArbConstRef(marker), false,
                              marker_audit, 128);
    if (!taken.ensure(order, 128, nullptr, nullptr, false, false) ||
        !is_marker(taken) || taken.value_unconditional() ||
        taken.value_bf_audit() == nullptr ||
        !same_bf_audit(*taken.value_bf_audit(), marker_audit) ||
        taken.value_reuses_index_one()) {
        return false;
    }
    // An unconditional offer is taken with its flag and no audit.
    silex::detail::AnalyticClassRegulatorCache unconditional;
    unconditional.offer_default_value(order, sflint::ArbConstRef(marker),
                                      true, marker_audit, 128);
    if (!unconditional.ensure(order, 128) || !is_marker(unconditional) ||
        !unconditional.value_unconditional() ||
        unconditional.value_bf_audit() != nullptr) {
        return false;
    }
    // Taken once: after a higher-precision evaluation is cached, the offer
    // stays unused, and a call at its precision is served by the cache.
    silex::detail::AnalyticClassRegulatorCache once;
    once.offer_default_value(order, sflint::ArbConstRef(marker), false,
                             marker_audit, 128);
    if (!once.ensure(order, 256) || is_marker(once) ||
        !once.ensure(order, 128) || is_marker(once)) {
        return false;
    }
    silex::detail::AnalyticClassRegulatorCache grh;
    grh.offer_default_value(order, sflint::ArbConstRef(marker), false,
                            marker_audit, 128);
    silex::detail::AnalyticClassRegulatorCache residue_cache;
    residue_cache.offer_default_value(order, sflint::ArbConstRef(marker),
                                      false, marker_audit, 128);
    silex::detail::AnalyticClassRegulatorCache other_order;
    other_order.offer_default_value(order, sflint::ArbConstRef(marker), false,
                                    marker_audit, 128);
    silex::detail::AnalyticClassRegulatorCache cubic_cache;
    cubic_cache.offer_default_value(cubic.maximal_order,
                                    sflint::ArbConstRef(marker), false,
                                    marker_audit, 128);
    if (!grh.ensure(order, 128, nullptr, nullptr, false, true) ||
        is_marker(grh) ||
        !residue_cache.ensure(order, 128, nullptr, nullptr, true, false) ||
        is_marker(residue_cache) ||
        !other_order.ensure(other_quadratic.maximal_order, 128) ||
        is_marker(other_order) ||
        !cubic_cache.ensure(cubic.maximal_order, 128) ||
        is_marker(cubic_cache)) {
        return false;
    }

    silex::ClassGroupComputeOptions options;
    sflint::Fmpz factor_base_bound;
    if (!configure_native_options(options, factor_base_bound, order)) {
        return false;
    }
    CertifyProductCounts counts;
    silex::DiagnosticsContext diagnostics;
    silex::diagnostics_context_init(diagnostics);
    silex::diagnostics_set_profiling(
            diagnostics, true,
            silex::diagnostics_module_bit(
                    silex::DiagnosticsModule::unit_group),
            count_certify_product_events, &counts);
    options.diagnostics = &diagnostics;
    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    silex::detail::ClassUnitTransactionReport report;
    if (!silex::detail::compute_class_unit_transaction(
                units, class_group, order,
                sflint::FmpzConstRef(factor_base_bound), options, 128,
                report) ||
        report.class_group_certification !=
                silex::CertificationMode::proven ||
        report.unit_group_certification != silex::CertificationMode::proven) {
        return false;
    }
#if defined(SILEX_ENABLE_PROFILING) && SILEX_ENABLE_PROFILING
    // The first validation site certifies the pair (see the comment above
    // and commit b85ada41), so the zeta certify step never runs.
    if (counts.certify_steps != 0 || counts.products != 0 ||
        counts.offered_taken != 0) {
        return false;
    }
    // Positive control: a cubic order, which the first-site shortcut does not
    // cover, reaches the same counted label through the same transaction.
    {
        const silex::Order& cubic_order = cubic.maximal_order;
        silex::ClassGroupComputeOptions cubic_options;
        sflint::Fmpz cubic_bound;
        CertifyProductCounts cubic_counts;
        silex::DiagnosticsContext cubic_diagnostics;
        silex::diagnostics_context_init(cubic_diagnostics);
        silex::diagnostics_set_profiling(
                cubic_diagnostics, true,
                silex::diagnostics_module_bit(
                        silex::DiagnosticsModule::unit_group),
                count_certify_product_events, &cubic_counts);
        silex::ClassGroupContext cubic_class_group;
        silex::OrderUnitGroup cubic_units;
        silex::detail::ClassUnitTransactionReport cubic_report;
        if (!configure_native_options(cubic_options, cubic_bound,
                                      cubic_order)) {
            return false;
        }
        cubic_options.diagnostics = &cubic_diagnostics;
        if (!silex::detail::compute_class_unit_transaction(
                    cubic_units, cubic_class_group, cubic_order,
                    sflint::FmpzConstRef(cubic_bound), cubic_options, 128,
                    cubic_report) ||
            cubic_counts.certify_steps == 0) {
            return false;
        }
    }
#endif

    silex::detail::ZetaCertifyProduct product;
    static_cast<void>(silex::detail::ClassGroupCertificationAccess::
                              try_certify_class_unit_with_zeta(
                                      class_group, units, 128, &product));
    silex::detail::AnalyticClassRegulatorCache reference;
    // The factor-base argument and the audit copy matter only on the
    // Belabas-Friedman route, so the test field must take it.
    return product.evaluated && !product.unconditional &&
           reference.ensure(order, 128, nullptr, class_group.factor_base(),
                            false, false) &&
           ::arb_equal(reference.value().raw(), product.value.raw()) != 0 &&
           reference.value_unconditional() == product.unconditional &&
           (product.unconditional
                    ? reference.value_bf_audit() == nullptr
                    : reference.value_bf_audit() != nullptr &&
                              same_bf_audit(*reference.value_bf_audit(),
                                            product.bf_audit));
}

// On the proven hnf route of a small cubic, the requests at the transaction
// precision (the hnf analytic certification and the zeta certify step of
// the refine loop) take the validation enclosure the hnf unit build cached
// at its higher work precision: one validation, not two.
bool check_proven_hnf_certify_reuses_validation(
        const FieldSetup& setup) noexcept {
    const silex::Order& order = setup.maximal_order;
    silex::ClassGroupComputeOptions options;
    sflint::Fmpz factor_base_bound;
    if (!configure_native_options(options, factor_base_bound, order)) {
        return false;
    }
    ValidationReuseCounts counts;
    silex::DiagnosticsContext diagnostics;
    silex::diagnostics_context_init(diagnostics);
    silex::diagnostics_set_profiling(
            diagnostics, true,
            silex::diagnostics_module_bit(
                    silex::DiagnosticsModule::unit_group),
            count_validation_reuse_events, &counts);
    options.diagnostics = &diagnostics;
    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    silex::detail::ClassUnitTransactionReport report;
    if (!silex::detail::compute_class_unit_transaction(
                units, class_group, order,
                sflint::FmpzConstRef(factor_base_bound), options, 128,
                report) ||
        report.class_group_certification !=
                silex::CertificationMode::proven ||
        report.unit_group_certification != silex::CertificationMode::proven) {
        return false;
    }
#if defined(SILEX_ENABLE_PROFILING) && SILEX_ENABLE_PROFILING
    if (counts.validations != 1 || counts.reused < 1) {
        return false;
    }
#endif
    return true;
}

// In degree three the grh default hR is never the coarse value: ensure()
// computes the default route's value after ensure_index_one().
bool check_grh_cubic_default_value_not_coarse(
        const FieldSetup& setup) noexcept {
    silex::detail::AnalyticClassRegulatorCache cache;
    if (!cache.ensure_index_one(setup.maximal_order, 128) ||
        cache.value_bf_audit() == nullptr) {
        return false;
    }
    const ulong coarse_cutoff = cache.value_bf_audit()->cutoff;
    return cache.ensure(setup.maximal_order, 128, nullptr, nullptr, false,
                        true) &&
           !cache.value_reuses_index_one() &&
           cache.value_bf_audit() != nullptr &&
           cache.value_bf_audit()->cutoff != coarse_cutoff;
}

// The skip of the refined index-one value is never taken where that value
// exists.  On each (field, q) pair the coarse audit (q = 4) records its
// denominator and the Theorem 7 prime-ideal sum at its cutoff, the skip
// test zeta_bf_index_one_target_unreachable gives `expect_unreachable`,
// and the refined value of the index-one route, computed in full, exists
// exactly when the test does not prove it unreachable (the pairs are
// chosen so that it does exist then).  The test also declines a q not
// above the coarse denominator, and an audit without Theorem 7 data.
bool check_index_one_target_unreachable(const FieldSetup& setup,
                                        ulong log_radius_denominator,
                                        bool expect_unreachable) noexcept {
    sflint::Arb product;
    silex::detail::ZetaBfRouteAudit coarse_audit;
    if (!silex::detail::zeta_class_regulator_product_index_one_with_diagnostics(
                sflint::ArbRef(product), coarse_audit, setup.maximal_order,
                128, nullptr) ||
        coarse_audit.theorem7_log_radius_denominator != 4 ||
        !sflint::arb_is_finite(coarse_audit.theorem7_prime_sum) ||
        !sflint::arb_is_positive(coarse_audit.theorem7_prime_sum)) {
        return false;
    }
    const bool unreachable =
            silex::detail::zeta_bf_index_one_target_unreachable(
                    setup.maximal_order, coarse_audit,
                    log_radius_denominator);
    silex::detail::ZetaBfRouteAudit refined_audit;
    const bool refined =
            silex::detail::
                    zeta_class_regulator_product_index_one_with_diagnostics(
                            sflint::ArbRef(product), refined_audit,
                            setup.maximal_order, 128, nullptr, nullptr,
                            nullptr, log_radius_denominator);
    if (unreachable != expect_unreachable || refined == unreachable ||
        (refined && refined_audit.theorem7_log_radius_denominator !=
                            log_radius_denominator)) {
        return false;
    }
    if (silex::detail::zeta_bf_index_one_target_unreachable(
                setup.maximal_order, coarse_audit, 4)) {
        return false;
    }
    coarse_audit.theorem7_log_radius_denominator = 0;
    return !silex::detail::zeta_bf_index_one_target_unreachable(
            setup.maximal_order, coarse_audit, log_radius_denominator);
}

// Counts the events that report a proven-unreachable refined target.
void count_target_unreachable_events(void* user,
                                     silex::DiagnosticsModule,
                                     silex::ProfileEvent event,
                                     const char*,
                                     const char* label) noexcept {
    if (event == silex::ProfileEvent::event && label != nullptr &&
        std::strcmp(label,
                    "unit_group.zeta_bf.index_one.target_unreachable."
                    "proven") == 0) {
        ++*static_cast<slong*>(user);
    }
}

// x^2 - x - 2500000001 (coarse cutoff 3168): no cutoff up to the default
// maximum reaches log radius 1/16 (checked by the full scan in
// check_index_one_target_unreachable), and the cache records that failure
// without the scan; the slot then serves the next call.
bool check_index_one_refined_cache_skip(const FieldSetup& setup) noexcept {
    slong proven = 0;
    silex::DiagnosticsContext diagnostics;
    silex::diagnostics_context_init(diagnostics);
    silex::diagnostics_set_profiling(
            diagnostics, true,
            silex::diagnostics_module_bit(
                    silex::DiagnosticsModule::unit_group),
            count_target_unreachable_events, &proven);
    silex::detail::AnalyticClassRegulatorCache cache;
    if (!cache.ensure_index_one(setup.maximal_order, 128, &diagnostics) ||
        cache.ensure_index_one_refined(setup.maximal_order, 128, 16,
                                       &diagnostics) ||
        cache.ensure_index_one_refined(setup.maximal_order, 128, 16,
                                       &diagnostics)) {
        return false;
    }
#if defined(SILEX_ENABLE_PROFILING) && SILEX_ENABLE_PROFILING
    if (proven != 1) {
        return false;
    }
#endif
    // The coarse value is still cached and served.
    return cache.ensure_index_one(setup.maximal_order, 128, &diagnostics) &&
           cache.value_bf_audit() != nullptr &&
           cache.value_bf_audit()->cutoff == 3168;
}

// index_one_refined_needs_scan reports exactly the calls of
// ensure_index_one_refined that would scan, and leaves value() as it is.
// On x^2 - x - 2500000001 (coarse cutoff 3168) the coarse audit proves the
// target 1/16 unreachable: no scan is needed, the failure is recorded once
// (one proof event), and ensure_index_one_refined then serves it.  On
// x^4 - 7 (coarse cutoff 531) the target 1/12 is reachable
// (check_index_one_target_unreachable), so a scan is needed until the slot
// holds the refined value, which then serves 1/12 and any wider target.
bool check_index_one_refined_needs_scan(
        const FieldSetup& unreachable_setup,
        const FieldSetup& reachable_setup) noexcept {
    slong proven = 0;
    silex::DiagnosticsContext diagnostics;
    silex::diagnostics_context_init(diagnostics);
    silex::diagnostics_set_profiling(
            diagnostics, true,
            silex::diagnostics_module_bit(
                    silex::DiagnosticsModule::unit_group),
            count_target_unreachable_events, &proven);
    {
        const silex::Order& order = unreachable_setup.maximal_order;
        silex::detail::AnalyticClassRegulatorCache cache;
        if (!cache.ensure_index_one(order, 128, &diagnostics) ||
            cache.index_one_refined_needs_scan(order, 128, 16,
                                               &diagnostics) ||
            cache.value_bf_audit() == nullptr ||
            cache.value_bf_audit()->cutoff != 3168 ||
            cache.ensure_index_one_refined(order, 128, 16, &diagnostics) ||
            cache.index_one_refined_needs_scan(order, 128, 16,
                                               &diagnostics)) {
            return false;
        }
#if defined(SILEX_ENABLE_PROFILING) && SILEX_ENABLE_PROFILING
        if (proven != 1) {
            return false;
        }
#endif
    }
    const silex::Order& order = reachable_setup.maximal_order;
    silex::detail::AnalyticClassRegulatorCache cache;
    return cache.ensure_index_one(order, 128) &&
           cache.index_one_refined_needs_scan(order, 128, 12) &&
           cache.value_bf_audit() != nullptr &&
           cache.value_bf_audit()->cutoff == 531 &&
           cache.index_one_refined_needs_scan(order, 128, 12) &&
           cache.ensure_index_one_refined(order, 128, 12) &&
           !cache.index_one_refined_needs_scan(order, 128, 12) &&
           !cache.index_one_refined_needs_scan(order, 128, 8) &&
           // A denominator of at most 4 never scans, nor does any call
           // once the default value is cached.
           !cache.index_one_refined_needs_scan(order, 128, 4) &&
           cache.ensure(order, 128) &&
           !cache.index_one_refined_needs_scan(order, 128, 24);
}

// The grh default-route product (Belabas-Friedman residue at the default
// maximum cutoff), with its audit.
bool call_grh_default_product(
        sflint::Arb& product,
        silex::detail::ZetaBfRouteAudit& audit,
        const silex::Order& order,
        silex::detail::ZetaBfResidueDegreeCache* cache) noexcept {
    bool unconditional = true;
    return silex::detail::zeta_class_regulator_product_with_diagnostics(
                   sflint::ArbRef(product), order, 128, nullptr, nullptr,
                   cache, &unconditional, &audit, true) &&
           !unconditional;
}

bool same_grh_default_product(
        const sflint::Arb& product,
        const silex::detail::ZetaBfRouteAudit& audit,
        const sflint::Arb& reference,
        const silex::detail::ZetaBfRouteAudit& reference_audit) noexcept {
    return audit.cutoff == reference_audit.cutoff &&
           audit.work_precision == reference_audit.work_precision &&
           ::arb_equal(product.raw(), reference.raw()) != 0 &&
           ::arb_equal(audit.error_bound.raw(),
                       reference_audit.error_bound.raw()) != 0;
}

// The word kernel's prime limit for a defining polynomial of `degree`:
// 2^30 up to degree 8 and 2^29 for degrees 9 to 20, where the lazy
// reductions of the kernel stay below 2^64
// (src/residue_field/word_frobenius_internal.hpp,
// word_frobenius_prime_limit); 0 above degree 20, which the word
// kernel does not cover.
ulong word_linear_factor_prime_limit(slong degree) noexcept {
    if (degree > 20) {
        return 0;
    }
    return degree <= 8 ? UWORD(1) << 30 : UWORD(1) << 29;
}

// Deterministic xorshift64 stream for the word kernel inputs.
ulong next_word(ulong& state) noexcept {
    state ^= state << 13;
    state ^= state >> 7;
    state ^= state << 17;
    return state;
}

// A word kernel input below `bound` (positive): uniform, or within 64 of
// the top, or zero, so that both large residues, where the lazy sums come
// closest to 2^64, and sparse inputs occur.
ulong word_kernel_entry(ulong& state, ulong bound) noexcept {
    const ulong r = next_word(state);
    switch (r & 3) {
    case 0:
        return 0;
    case 1: {
        const ulong offset = (r >> 2) % 64;
        return offset < bound ? bound - 1 - offset : 0;
    }
    default:
        return (r >> 2) % bound;
    }
}

bool word_square_matches(const std::vector<ulong>& power) noexcept {
    std::vector<ulong> symmetric;
    std::vector<ulong> full;
    if (!silex::detail::TestHookAccess::zeta_bf_word_square(symmetric, full,
                                                            power)) {
        return false;
    }
    // The schoolbook square, independent of both kernel paths.
    std::vector<ulong> reference(2 * power.size() - 1, 0);
    for (std::size_t i = 0; i < power.size(); ++i) {
        for (std::size_t j = 0; j < power.size(); ++j) {
            reference[i + j] += power[i] * power[j];
        }
    }
    return symmetric == full && symmetric == reference;
}

bool word_frobenius_matches(const std::vector<ulong>& f, ulong p) noexcept {
    std::vector<ulong> symmetric;
    std::vector<ulong> full;
    slong symmetric_count = -1;
    slong full_count = -1;
    return silex::detail::TestHookAccess::zeta_bf_word_frobenius(
                   symmetric, full, symmetric_count, full_count, f, p) &&
           symmetric.size() + 1 == f.size() && symmetric == full &&
           symmetric_count == full_count && symmetric_count >= 0 &&
           symmetric_count < static_cast<slong>(f.size());
}

// The word kernel's symmetric squaring gives exactly the integers of the
// full i, j square, and the whole kernel (x^p mod f and the root count)
// agrees with the full-square path, at every degree the dispatcher
// instantiates (2 to 20), on random inputs, inputs at the largest residue
// the prime limit allows, and primes from 2 to just below the limit.
bool check_word_kernel_squarings() noexcept {
    ulong state = UWORD(0x9e3779b97f4a7c15);
    for (slong degree = 2; degree <= 20; ++degree) {
        const std::size_t size = static_cast<std::size_t>(degree);
        const ulong limit = word_linear_factor_prime_limit(degree);
        const ulong top = limit - 2;
        // Entries above limit - 2 are outside the kernel's overflow bound.
        std::vector<ulong> power(size, top);
        std::vector<ulong> rejected(size, 0);
        rejected[size - 1] = top + 1;
        std::vector<ulong> symmetric;
        std::vector<ulong> full;
        if (!word_square_matches(power) ||
            !word_square_matches(std::vector<ulong>(size, 0)) ||
            silex::detail::TestHookAccess::zeta_bf_word_square(
                    symmetric, full, rejected)) {
            return false;
        }
        for (int trial = 0; trial < 300; ++trial) {
            for (ulong& entry : power) {
                entry = word_kernel_entry(state, top + 1);
            }
            if (!word_square_matches(power)) {
                return false;
            }
        }

        // The largest primes below the limit, the smallest primes and
        // random primes in between.
        std::vector<ulong> primes = {2, 3, 5, 7};
        for (ulong p = n_nextprime(limit - 400, 1); p < limit;
             p = n_nextprime(p, 1)) {
            primes.push_back(p);
        }
        for (int i = 0; i < 6; ++i) {
            const ulong p = n_nextprime(next_word(state) % (limit - 400), 1);
            primes.push_back(p);
        }
        std::vector<ulong> f(size + 1, 0);
        f[size] = 1;
        for (const ulong p : primes) {
            for (int trial = 0; trial < 8; ++trial) {
                for (std::size_t i = 0; i < size; ++i) {
                    f[i] = word_kernel_entry(state, p);
                }
                if (!word_frobenius_matches(f, p)) {
                    return false;
                }
            }
        }
    }
    return true;
}

// Exact equality of two balls: the same midpoint and the same radius.
bool same_ball(const sflint::Arb& a, const sflint::Arb& b) noexcept {
    return ::arf_equal(arb_midref(a.raw()), arb_midref(b.raw())) != 0 &&
           ::mag_equal(arb_radref(a.raw()), arb_radref(b.raw())) != 0;
}

// One Theorem 7 digamma query: an index into the test sigmas and a
// precision.
struct Theorem7DigammaQuery {
    std::size_t sigma_index;
    slong precision;
};

// The Theorem 7 digamma values of `sigma` as bf_theorem7_init computed them
// inline before the memo, written to out[0..2]: Psi(sigma), Psi(sigma/2)
// and Psi((sigma + 1)/2).
void theorem7_digammas_direct(sflint::Arb* out,
                              const sflint::Arb& sigma,
                              slong precision) noexcept {
    ::arb_digamma(out[0].raw(), sigma.raw(), precision);
    sflint::Arb half_sigma;
    ::arb_mul_2exp_si(half_sigma.raw(), sigma.raw(), -1);
    ::arb_digamma(out[1].raw(), half_sigma.raw(), precision);
    sflint::Arb temp;
    ::arb_set_d(temp.raw(), 0.5);
    ::arb_add(temp.raw(), temp.raw(), half_sigma.raw(), precision);
    ::arb_digamma(temp.raw(), temp.raw(), precision);
    ::arb_set(out[2].raw(), temp.raw());
}

// The memoized Theorem 7 digamma values equal direct evaluation.  The
// sigmas are 1 + 1/sqrt(log D) rounded to their midpoints, as
// bf_theorem7_init computes them, for six discriminants, plus the first of
// them widened to a nonzero radius (the same midpoint, so the radius must
// be part of the key).  On a fresh thread, so the per-thread memo starts
// empty, the seven sigmas are queried at precision 64 twice (the second
// pass reads the memo), then at precision 128 twice (14 keys, more than
// the memo holds, so entries are replaced round-robin; the precision must
// be part of the key), then at precision 64 again (partly replaced, partly
// read).  Every ball must equal the direct evaluation on this thread.
bool check_bf_theorem7_digamma_memo() noexcept {
    const ulong discriminants[] = {23, 49, 229, 1957, 35019, 1000003};
    std::vector<sflint::Arb> sigmas(std::size(discriminants) + 1);
    for (std::size_t i = 0; i < std::size(discriminants); ++i) {
        sflint::Arb temp;
        ::arb_log_ui(temp.raw(), discriminants[i], 64);
        ::arb_sqrt(temp.raw(), temp.raw(), 64);
        ::arb_inv(temp.raw(), temp.raw(), 64);
        ::arb_add_ui(temp.raw(), temp.raw(), 1, 64);
        ::arb_get_mid_arb(sigmas[i].raw(), temp.raw());
    }
    ::arb_set(sigmas.back().raw(), sigmas.front().raw());
    ::mag_set_ui_2exp_si(arb_radref(sigmas.back().raw()), 1, -20);

    std::vector<Theorem7DigammaQuery> queries;
    const slong precisions[] = {64, 64, 128, 128, 64};
    for (slong precision : precisions) {
        for (std::size_t i = 0; i < sigmas.size(); ++i) {
            queries.push_back({i, precision});
        }
    }

    std::vector<sflint::Arb> memoized(3 * queries.size());
    std::thread worker([&memoized, &queries, &sigmas]() {
        for (std::size_t q = 0; q < queries.size(); ++q) {
            const silex::detail::ZetaBfTheorem7Digammas& values =
                    silex::detail::zeta_bf_theorem7_digammas(
                            sigmas[queries[q].sigma_index],
                            queries[q].precision);
            ::arb_set(memoized[3 * q].raw(), values.digamma_sigma.raw());
            ::arb_set(memoized[3 * q + 1].raw(),
                      values.digamma_half_sigma.raw());
            ::arb_set(memoized[3 * q + 2].raw(),
                      values.digamma_half_sigma_plus_half.raw());
        }
        // FLINT's caches are per thread and are freed only by
        // flint_cleanup in the thread that filled them.
        flint_cleanup();
    });
    worker.join();

    for (std::size_t q = 0; q < queries.size(); ++q) {
        sflint::Arb direct[3];
        theorem7_digammas_direct(direct, sigmas[queries[q].sigma_index],
                                 queries[q].precision);
        for (std::size_t k = 0; k < 3; ++k) {
            if (!::arb_is_finite(direct[k].raw()) ||
                !same_ball(memoized[3 * q + k], direct[k])) {
                return false;
            }
        }
    }
    return true;
}

// The word-size residue degrees of a quartic against FLINT's
// distinct-degree path, both as the defining-polynomial route returns them
// (the same degrees in the same order), modulo every prime below 3000 not
// dividing disc(f) and primes on both sides of the word kernel's prime
// limit, where the word path must decline.  The quartics are x^4 - x - 1
// (Galois group S4, so every type 1111, 112, 13, 22 and 4 occurs), x^4 + 1,
// x^4 - 10x^2 + 1 (V4: 1111 and 22), Phi_5 (C4: 1111, 22 and 4), x^4 - 7
// and x^4 + 2x^3 - 3x + 5, with sparse and dense low coefficients.  Every
// root count r = 0, 1, 2, 4, and both outcomes of r = 0 (22 and 4), must
// occur.
bool check_quartic_residue_degrees() noexcept {
    const slong quartics[][4] = {
            {-1, -1, 0, 0}, {1, 0, 0, 0}, {1, 0, -10, 0},
            {1, 1, 1, 1},   {-7, 0, 0, 0}, {5, -3, 0, 2},
    };
    const std::vector<slong> types[] = {
            {1, 1, 1, 1}, {1, 1, 2}, {3, 1}, {2, 2}, {4},
    };
    std::size_t hits[5] = {};
    const ulong limit = word_linear_factor_prime_limit(4);
    std::vector<ulong> primes;
    for (ulong p = 2; p < 3000; p = n_nextprime(p, 1)) {
        primes.push_back(p);
    }
    for (ulong p = n_nextprime(limit - 200, 1); p < limit + 200;
         p = n_nextprime(p, 1)) {
        primes.push_back(p);
    }
    std::vector<slong> word;
    std::vector<slong> flint_degrees;
    std::vector<ulong> f(5, 0);
    {
        // Not squarefree: (x-1)^2 (x-2) (x-3) = x^4 + 3x^2 + 4x + 6 mod 7
        // has three distinct roots, a root count no squarefree quartic
        // has, so the word path must decline (leave `word` empty).
        const std::vector<ulong> repeated = {6, 4, 3, 0, 1};
        if (!silex::detail::TestHookAccess::
                    zeta_bf_quartic_residue_degrees(word, flint_degrees,
                                                    repeated, 7) ||
            !word.empty()) {
            return false;
        }
    }
    for (const auto& quartic : quartics) {
        sflint::FmpzPoly poly;
        for (slong i = 0; i < 4; ++i) {
            fmpz_poly_set_coeff_si(poly.raw(), i, quartic[i]);
        }
        fmpz_poly_set_coeff_si(poly.raw(), 4, 1);
        sflint::Fmpz discriminant;
        fmpz_poly_discriminant(discriminant.raw(), poly.raw());
        if (fmpz_is_zero(discriminant.raw())) {
            return false;
        }
        for (const ulong p : primes) {
            if (fmpz_fdiv_ui(discriminant.raw(), p) == 0) {
                continue;
            }
            for (slong i = 0; i <= 4; ++i) {
                sflint::Fmpz coefficient;
                fmpz_poly_get_coeff_fmpz(coefficient.raw(), poly.raw(), i);
                f[static_cast<std::size_t>(i)] =
                        fmpz_fdiv_ui(coefficient.raw(), p);
            }
            if (!silex::detail::TestHookAccess::
                        zeta_bf_quartic_residue_degrees(word, flint_degrees,
                                                        f, p) ||
                flint_degrees.empty()) {
                return false;
            }
            if (p >= limit) {
                if (!word.empty()) {
                    return false;
                }
                continue;
            }
            if (word != flint_degrees) {
                return false;
            }
            bool known = false;
            for (std::size_t t = 0; t < 5; ++t) {
                if (word == types[t]) {
                    ++hits[t];
                    known = true;
                }
            }
            if (!known) {
                return false;
            }
        }
    }
    for (const std::size_t hit : hits) {
        if (hit == 0) {
            return false;
        }
    }
    return true;
}

// Appends to `out` every partition of `n` into parts of at most
// `largest`, each in nonincreasing order after the parts in `prefix`.
void append_partitions(std::vector<std::vector<slong>>& out,
                       std::vector<slong>& prefix,
                       slong n,
                       slong largest) {
    if (n == 0) {
        out.push_back(prefix);
        return;
    }
    for (slong part = std::min(n, largest); part >= 1; --part) {
        prefix.push_back(part);
        append_partitions(out, prefix, n - part, part);
        prefix.pop_back();
    }
}

// The coefficients (low to high) of the monic `poly`, or empty if its
// degree is not `degree`.
std::vector<ulong> nmod_poly_coefficients(const sflint::NmodPoly& poly,
                                          slong degree) {
    std::vector<ulong> f;
    if (nmod_poly_degree(poly.raw()) != degree) {
        return f;
    }
    for (slong i = 0; i <= degree; ++i) {
        f.push_back(nmod_poly_get_coeff_ui(poly.raw(), i));
    }
    return f;
}

// Whether the word-size residue degrees of the monic `f` (reduced modulo
// p, degree 5 to 8) equal FLINT's distinct-degree ones, values and order;
// below the word kernel's prime limit both must be present and equal,
// with the same multiset as `expected` when it is not empty, and at or
// above it the word path must decline.
bool word_residue_degrees_match(const std::vector<ulong>& f,
                                ulong p,
                                const std::vector<slong>& expected) {
    std::vector<slong> word;
    std::vector<slong> flint_degrees;
    const slong degree = static_cast<slong>(f.size()) - 1;
    if (!silex::detail::TestHookAccess::zeta_bf_word_residue_degrees(
                word, flint_degrees, f, p) ||
        flint_degrees.empty()) {
        return false;
    }
    if (p >= word_linear_factor_prime_limit(degree)) {
        return word.empty();
    }
    if (word != flint_degrees) {
        return false;
    }
    if (!expected.empty()) {
        std::vector<slong> sorted = word;
        std::vector<slong> sorted_expected = expected;
        std::sort(sorted.begin(), sorted.end());
        std::sort(sorted_expected.begin(), sorted_expected.end());
        return sorted == sorted_expected;
    }
    return true;
}

// The word-size residue degrees of degrees 5 to 8 against FLINT's
// distinct-degree path, both as the defining-polynomial route returns them
// (the same degrees in the same order).  First, for every splitting type
// (partition of the degree; 7, 11, 15 and 22 of them) and several primes
// from 11 to just below the word kernel's prime limit 2^30, a product of
// distinct random monic irreducibles of those degrees, so every type
// occurs; just above the limit the word path must decline.  Then
// x^n - x - 1 (Galois group S_n) and pure, sparse and dense integer
// polynomials of each degree modulo every prime below 3000 not dividing
// the discriminant and primes on both sides of the limit.  Last,
// repeated-root inputs whose root count leaves less than the next degree
// to place, which no squarefree polynomial has, must decline.
bool check_word_residue_degrees() noexcept {
    const ulong limit = word_linear_factor_prime_limit(8);
    const ulong typed_primes[] = {11,
                                  13,
                                  101,
                                  7919,
                                  1000003,
                                  n_nextprime(limit - 1000, 1),
                                  n_nextprime(limit, 1)};
    ulong state = 0x9e3779b97f4a7c15ULL;
    for (slong degree = 5; degree <= 8; ++degree) {
        std::vector<std::vector<slong>> types;
        std::vector<slong> prefix;
        append_partitions(types, prefix, degree, degree);
        for (const ulong p : typed_primes) {
            for (const std::vector<slong>& type : types) {
                sflint::NmodPoly product(p);
                nmod_poly_one(product.raw());
                std::vector<sflint::NmodPoly> factors;
                for (const slong part : type) {
                    sflint::NmodPoly factor(p);
                    for (;;) {
                        nmod_poly_zero(factor.raw());
                        for (slong i = 0; i < part; ++i) {
                            nmod_poly_set_coeff_ui(factor.raw(), i,
                                                   next_word(state) % p);
                        }
                        nmod_poly_set_coeff_ui(factor.raw(), part, 1);
                        if (nmod_poly_is_irreducible(factor.raw()) == 0) {
                            continue;
                        }
                        bool repeated = false;
                        for (const sflint::NmodPoly& chosen : factors) {
                            repeated = repeated ||
                                       nmod_poly_equal(chosen.raw(),
                                                       factor.raw()) != 0;
                        }
                        if (!repeated) {
                            break;
                        }
                    }
                    nmod_poly_mul(product.raw(), product.raw(), factor.raw());
                    factors.push_back(std::move(factor));
                }
                const std::vector<ulong> f =
                        nmod_poly_coefficients(product, degree);
                if (f.empty() || !word_residue_degrees_match(f, p, type)) {
                    return false;
                }
            }
        }
    }

    const slong polynomials[][9] = {
            {-1, -1, 0, 0, 0, 1},          {-2, 0, 0, 0, 0, 1},
            {3, -5, 2, 0, -7, 1},          {-1, -1, 0, 0, 0, 0, 1},
            {1, 0, 0, 1, 0, 0, 1},         {-3, 2, -1, 4, 0, -2, 1},
            {-1, -1, 0, 0, 0, 0, 0, 1},    {-3, 0, 0, 0, 0, 0, 0, 1},
            {2, -1, 3, 0, 0, 5, -4, 1},    {-1, -1, 0, 0, 0, 0, 0, 0, 1},
            {-2, 0, 0, 0, 0, 0, 0, 0, 1},  {1, 0, 0, 0, 1, 0, 0, 0, 1},
            {5, -3, 1, 7, -2, 0, 6, -1, 1},
    };
    std::vector<ulong> primes;
    for (ulong p = 2; p < 3000; p = n_nextprime(p, 1)) {
        primes.push_back(p);
    }
    for (ulong p = n_nextprime(limit - 200, 1); p < limit + 200;
         p = n_nextprime(p, 1)) {
        primes.push_back(p);
    }
    for (const auto& coefficients : polynomials) {
        sflint::FmpzPoly poly;
        for (slong i = 0; i < 9; ++i) {
            fmpz_poly_set_coeff_si(poly.raw(), i, coefficients[i]);
        }
        const slong degree = fmpz_poly_degree(poly.raw());
        if (degree < 5 ||
            coefficients[static_cast<std::size_t>(degree)] != 1) {
            return false;
        }
        sflint::Fmpz discriminant;
        fmpz_poly_discriminant(discriminant.raw(), poly.raw());
        if (fmpz_is_zero(discriminant.raw())) {
            return false;
        }
        for (const ulong p : primes) {
            if (fmpz_fdiv_ui(discriminant.raw(), p) == 0) {
                continue;
            }
            std::vector<ulong> f(static_cast<std::size_t>(degree) + 1);
            for (slong i = 0; i <= degree; ++i) {
                f[static_cast<std::size_t>(i)] = fmpz_fdiv_ui(
                        fmpz_poly_get_coeff_ptr(poly.raw(), i), p);
            }
            if (!word_residue_degrees_match(f, p, {})) {
                return false;
            }
        }
    }

    // (x - 1)^2 (x - 2) (x - 3) (x - 4) mod 7 has four distinct roots and
    // (x - 1)^2 (x - 2) ... (x - 7) mod 11 seven: the one degree left over
    // is below 2, the next degree to place, so the word path must decline
    // (leave `word` empty) and FLINT decides.
    const ulong repeated_cases[][2] = {{5, 7}, {8, 11}};
    for (const auto& repeated_case : repeated_cases) {
        const slong degree = static_cast<slong>(repeated_case[0]);
        const ulong p = repeated_case[1];
        sflint::NmodPoly product(p);
        nmod_poly_one(product.raw());
        sflint::NmodPoly linear(p);
        nmod_poly_set_coeff_ui(linear.raw(), 1, 1);
        for (ulong root = 1; root < static_cast<ulong>(degree); ++root) {
            nmod_poly_set_coeff_ui(linear.raw(), 0, p - root);
            nmod_poly_mul(product.raw(), product.raw(), linear.raw());
            if (root == 1) {
                nmod_poly_mul(product.raw(), product.raw(), linear.raw());
            }
        }
        const std::vector<ulong> f = nmod_poly_coefficients(product, degree);
        std::vector<slong> word;
        std::vector<slong> flint_degrees;
        if (f.empty() ||
            !silex::detail::TestHookAccess::zeta_bf_word_residue_degrees(
                    word, flint_degrees, f, p) ||
            !word.empty()) {
            return false;
        }
    }
    return true;
}

// The number of distinct roots of lead x^2 + b x + c in F_p, by evaluation
// at every element of F_p (p small).
slong quadratic_root_count_by_evaluation(ulong c,
                                         ulong b,
                                         ulong lead,
                                         ulong p) noexcept {
    slong count = 0;
    for (ulong x = 0; x < p; ++x) {
        if ((lead * x % p * x + b * x + c) % p == 0) {
            ++count;
        }
    }
    return count;
}

// The closed-form count of a quadratic's roots modulo p, which the BF prime
// loop uses for a quadratic defining polynomial, against the nmod path's
// deg gcd(f, x^p - x) and, for small p, against evaluation at every
// element of F_p.  Every monic quadratic modulo every prime below 200
// (p = 2 and the zero discriminants included); quadratics that are not
// monic modulo p and unreduced coefficients, which the closed form leaves
// to the nmod path; and split, double-root and random quadratics modulo
// primes near 2^30 (the word kernel's limit), 2^62 and 2^64.
bool check_quadratic_linear_factor_counts() noexcept {
    slong closed = -1;
    slong nmod = -1;
    const auto counts = [&](ulong c, ulong b, ulong lead, ulong p) {
        return silex::detail::TestHookAccess::
                zeta_bf_quadratic_linear_factor_count(closed, nmod, c, b,
                                                      lead, p);
    };
    if (counts(0, 0, 1, 1) || closed != -1 || nmod != -1) {
        return false;
    }
    slong zero_discriminants = 0;
    for (ulong p = 2; p < 200; p = n_nextprime(p, 1)) {
        for (ulong b = 0; b < p; ++b) {
            for (ulong c = 0; c < p; ++c) {
                const slong roots =
                        quadratic_root_count_by_evaluation(c, b, 1, p);
                if (!counts(c, b, 1, p) || closed != roots ||
                    nmod != roots) {
                    return false;
                }
                // 4c = b^2: a double root.
                if (p > 2 && (4 * c) % p == (b * b) % p) {
                    ++zero_discriminants;
                    if (closed != 1) {
                        return false;
                    }
                }
            }
        }
        // Not monic modulo p (leading coefficient 0, 2 or p - 1 when that
        // is not 1, or p + 2): the closed form declines, the nmod path
        // still counts.
        const ulong leads[] = {0, 2 % p, p - 1, p + 2};
        for (const ulong lead : leads) {
            if (lead % p == 1) {
                continue;
            }
            for (ulong c = 0; c < p; c += 1 + p / 8) {
                const ulong b = (3 * c + 1) % p;
                if (!counts(c, b, lead, p) || closed != -1 ||
                    (lead % p != 0 &&
                     nmod != quadratic_root_count_by_evaluation(
                                     c, b, lead % p, p))) {
                    return false;
                }
            }
        }
        // Unreduced coefficients.
        if (!counts(p, 0, 1, p) || closed != -1 || !counts(0, p, 1, p) ||
            closed != -1) {
            return false;
        }
    }
    // Every odd prime p below 200 has p double-root quadratics.
    if (zero_discriminants != 4227 - 2) {
        return false;
    }

    ulong state = UWORD(0x2545f4914f6cdd1d);
    const ulong starts[] = {(UWORD(1) << 30) - 400, UWORD(1) << 30,
                            (UWORD(1) << 62) - 400, ~UWORD(0) - 600};
    for (const ulong start : starts) {
        // 2^64 - 59, the largest prime below 2^64, has no next prime.
        constexpr ulong largest_prime = ~UWORD(0) - 58;
        for (ulong p = n_nextprime(start, 1); p - start < 600;
             p = n_nextprime(p, 1)) {
            const ulong r = next_word(state) % p;
            const ulong s = next_word(state) % p;
            // (x - r)(x - s) = x^2 - (r + s) x + r s, and (x - r)^2.
            const ulong split_b = n_negmod(n_addmod(r, s, p), p);
            const ulong split_c = n_mulmod2(r, s, p);
            const ulong double_b = n_negmod(n_addmod(r, r, p), p);
            const ulong double_c = n_mulmod2(r, r, p);
            if (!counts(split_c, split_b, 1, p) || closed != nmod ||
                closed != (r == s ? 1 : 2) ||
                !counts(double_c, double_b, 1, p) || closed != 1 ||
                nmod != 1) {
                return false;
            }
            for (int trial = 0; trial < 4; ++trial) {
                if (!counts(next_word(state) % p, next_word(state) % p, 1,
                            p) ||
                    closed != nmod || closed < 0) {
                    return false;
                }
            }
            if (p == largest_prime) {
                break;
            }
        }
    }
    return true;
}

// The batched linear factor counts of the BF prime loop agree with the
// per-prime nmod path on every prime of [first, end), cover every prime
// that path covers below the word kernel's prime limit for the degree, cover
// none at or above it, and skip the primes the per-prime path skips (index
// divisors, discriminant divisors, a non-monic defining polynomial).  The
// per-prime path, which takes the closed form at degree 2 and the word
// kernel from degree 3 within its range, agrees with the nmod path alone on
// every prime, including the primes where neither applies.  `covered`
// counts the batched primes.
bool check_linear_factor_batch_range(const silex::Order& order,
                                     ulong first,
                                     ulong end,
                                     slong& covered) noexcept {
    std::vector<ulong> primes;
    std::vector<slong> batch_counts;
    std::vector<slong> per_prime_counts;
    std::vector<slong> nmod_counts;
    if (!silex::detail::TestHookAccess::zeta_bf_linear_factor_counts(
                primes, batch_counts, per_prime_counts, nmod_counts, order,
                first, end) ||
        primes.empty() || primes.size() != batch_counts.size() ||
        primes.size() != per_prime_counts.size() ||
        primes.size() != nmod_counts.size()) {
        return false;
    }
    const ulong limit = word_linear_factor_prime_limit(order.degree());
    for (std::size_t i = 0; i < primes.size(); ++i) {
        const slong batch = batch_counts[i];
        const slong nmod = nmod_counts[i];
        if (per_prime_counts[i] != nmod) {
            return false;
        }
        if (batch >= 0) {
            if (batch != nmod || primes[i] >= limit) {
                return false;
            }
            ++covered;
            continue;
        }
        if (nmod >= 0 && primes[i] < limit) {
            return false;
        }
    }
    return true;
}

bool check_linear_factor_batch(const FieldSetup& setup,
                               bool expect_coverage) noexcept {
    // Small primes, and primes on both sides of the word kernel's prime
    // limit for the degree, where residues are largest and the lazy sums
    // come closest to 2^64.  Above degree 8 the limit is 2^29, and the
    // primes just below 2^30, where the degree 8 limit applies, must be
    // left to the per-prime path.  Above degree 20 no prime is batched; the
    // 2^29 range checks that.
    const slong degree = setup.maximal_order.degree();
    const ulong word_limit = word_linear_factor_prime_limit(degree);
    const ulong limit = word_limit == 0 ? UWORD(1) << 29 : word_limit;
    slong small = 0;
    slong large = 0;
    slong above = 0;
    if (!check_linear_factor_batch_range(setup.maximal_order, 2, 20000,
                                         small) ||
        !check_linear_factor_batch_range(setup.maximal_order, limit - 3000,
                                         limit + 3000, large)) {
        return false;
    }
    if (degree > 8 &&
        (!check_linear_factor_batch_range(setup.maximal_order,
                                          (UWORD(1) << 30) - 3000,
                                          UWORD(1) << 30, above) ||
         above != 0)) {
        return false;
    }
    return expect_coverage ? small > 2000 && large > 100
                           : small == 0 && large == 0;
}

bool check_linear_factor_batches() noexcept {
    // x^4 - 7 and x^4 - 2x^3 + 23x^2 - 22x + 16 (Q(sqrt(-5), sqrt(-23))).
    const slong pure_x4[] = {-7, 0, 0, 0};
    const slong multiquadratic[] = {16, -22, 23, -2};
    const slong quadratic[] = {5, 0};
    // x^2 - x - 2500000001 (D = 10000000005): odd middle coefficient.
    const slong quadratic_odd[] = {-2500000001, -1};
    // x^3 - x - 1 (D = -23): a cubic with no index divisor.
    const slong cubic[] = {-1, -1, 0};
    // x^3 + x^2 + 2x + 3: every lower coefficient nonzero, so the dense fold.
    const slong cubic_dense[] = {3, 2, 1};
    const slong quintic[] = {-1, -1, 0, 0, 0};
    // The seventh cyclotomic polynomial.
    const slong sextic[] = {1, 1, 1, 1, 1, 1};
    // x^7 - 2, x^8 + 1 and x^9 - 2: on both sides of the degree where the
    // word kernel's prime limit drops from 2^30 to 2^29.
    const slong septic[] = {-2, 0, 0, 0, 0, 0, 0};
    const slong octic[] = {1, 0, 0, 0, 0, 0, 0, 0};
    const slong nonic[] = {-2, 0, 0, 0, 0, 0, 0, 0, 0};
    // The 11th, 17th and 19th cyclotomic polynomials (degrees 10, 16 and
    // 18) and the 13th (degree 12).
    const slong cyclotomic_11[] = {1, 1, 1, 1, 1, 1, 1, 1, 1, 1};
    const slong cyclotomic_17[] = {1, 1, 1, 1, 1, 1, 1, 1,
                                   1, 1, 1, 1, 1, 1, 1, 1};
    const slong cyclotomic_19[] = {1, 1, 1, 1, 1, 1, 1, 1, 1,
                                   1, 1, 1, 1, 1, 1, 1, 1, 1};
    const slong cyclotomic_13[] = {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1};
    // Degrees 17 to 20, the top of the word kernel's range: x^17 - 2,
    // x^19 - x - 1, the 27th cyclotomic polynomial x^18 + x^9 + 1 and the
    // 25th, x^20 + x^15 + x^10 + x^5 + 1 (degree 20, the kernel's
    // largest).  x^21 - 2 (degree 21, one above it) is left to the
    // per-prime path.
    const slong degree_17[] = {-2, 0, 0, 0, 0, 0, 0, 0, 0,
                               0,  0, 0, 0, 0, 0, 0, 0};
    const slong cyclotomic_27[] = {1, 0, 0, 0, 0, 0, 0, 0, 0,
                                   1, 0, 0, 0, 0, 0, 0, 0, 0};
    const slong degree_19[] = {-1, -1, 0, 0, 0, 0, 0, 0, 0, 0,
                               0,  0,  0, 0, 0, 0, 0, 0, 0};
    const slong cyclotomic_25[] = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0,
                                   1, 0, 0, 0, 0, 1, 0, 0, 0, 0};
    const slong degree_21[] = {-2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
                               0,  0, 0, 0, 0, 0, 0, 0, 0, 0};
    // x^3 - x^2 - 2x - 8 (Dedekind): 2 divides the index of Z[x].
    const slong dedekind[] = {-8, -2, -1};
    const FieldSetup dedekind_setup = setup_from_coefficients(dedekind, 3);

    std::vector<ulong> primes;
    std::vector<slong> batch_counts;
    std::vector<slong> per_prime_counts;
    std::vector<slong> nmod_counts;
    if (!silex::detail::TestHookAccess::zeta_bf_linear_factor_counts(
                primes, batch_counts, per_prime_counts, nmod_counts,
                dedekind_setup.maximal_order, 2, 3) ||
        primes.size() != 1 || batch_counts[0] != -1 ||
        per_prime_counts[0] != -1 || nmod_counts[0] != -1) {
        return false;
    }

    // 2x^2 - 3: not monic, so no defining-polynomial route.
    sflint::FmpqPoly non_monic;
    sflint::fmpq_poly_zero(non_monic);
    sflint::fmpq_poly_set_coeff_si(non_monic, 2, 2);
    sflint::fmpq_poly_set_coeff_si(non_monic, 0, -3);
    FieldSetup non_monic_setup;
    non_monic_setup.field = silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(non_monic));
    // Z[2 beta], beta a root, with basis 1, 2 beta.
    sflint::FmpqMat alpha_basis(2, 2);
    fmpq_set_si(fmpq_mat_entry(alpha_basis.raw(), 0, 0), 1, 1);
    fmpq_set_si(fmpq_mat_entry(alpha_basis.raw(), 1, 1), 2, 1);
    const silex::Order alpha_order = silex::Order::from_basis(
            non_monic_setup.field, sflint::FmpqMatConstRef(alpha_basis));
    non_monic_setup.maximal_order = silex::Order(non_monic_setup.field);
    if (!alpha_order.is_defined() ||
        !non_monic_setup.maximal_order.maximal_order(alpha_order)) {
        return false;
    }

    return check_linear_factor_batch(setup_from_coefficients(pure_x4, 4),
                                     true) &&
           check_linear_factor_batch(
                   setup_from_coefficients(multiquadratic, 4), true) &&
           check_linear_factor_batch(setup_from_coefficients(quadratic, 2),
                                     true) &&
           check_linear_factor_batch(
                   setup_from_coefficients(quadratic_odd, 2), true) &&
           check_linear_factor_batch(setup_from_coefficients(cubic, 3),
                                     true) &&
           check_linear_factor_batch(setup_from_coefficients(cubic_dense, 3),
                                     true) &&
           check_linear_factor_batch(setup_from_coefficients(quintic, 5),
                                     true) &&
           check_linear_factor_batch(setup_from_coefficients(sextic, 6),
                                     true) &&
           check_linear_factor_batch(setup_from_coefficients(septic, 7),
                                     true) &&
           check_linear_factor_batch(setup_from_coefficients(octic, 8),
                                     true) &&
           check_linear_factor_batch(setup_from_coefficients(nonic, 9),
                                     true) &&
           check_linear_factor_batch(
                   setup_from_coefficients(cyclotomic_11, 10), true) &&
           check_linear_factor_batch(
                   setup_from_coefficients(cyclotomic_17, 16), true) &&
           check_linear_factor_batch(
                   setup_from_coefficients(cyclotomic_13, 12), true) &&
           check_linear_factor_batch(
                   setup_from_coefficients(degree_17, 17), true) &&
           check_linear_factor_batch(
                   setup_from_coefficients(cyclotomic_19, 18), true) &&
           check_linear_factor_batch(
                   setup_from_coefficients(cyclotomic_27, 18), true) &&
           check_linear_factor_batch(
                   setup_from_coefficients(degree_19, 19), true) &&
           check_linear_factor_batch(
                   setup_from_coefficients(cyclotomic_25, 20), true) &&
           check_linear_factor_batch(
                   setup_from_coefficients(degree_21, 21), false) &&
           check_linear_factor_batch(dedekind_setup, true) &&
           check_linear_factor_batch(non_monic_setup, false);
}

// The cyclotomic closed forms of the BF linear factor counts: for the field
// defined by f, on the primes of [first, end), the count the prime loop uses
// equals the nmod path's count without the closed forms (both -1 on the
// primes the defining-polynomial route skips) and the word kernel's batched
// count wherever that applies.  When `n` is nonzero, f is Phi_n, the context
// detects index n, and every counted prime p not dividing n has count phi(n)
// when p = 1 mod n and 0 otherwise (Lidl and Niederreiter, Finite Fields,
// Theorem 2.47(ii)).  When `real_n` is nonzero, f is psi_n for n = real_n,
// the minimal polynomial of 2 cos(2 pi / n), the context detects that real
// index, and every counted prime p not dividing n has count phi(n) / 2 when
// p = +-1 mod n and 0 otherwise.  In both cases a prime dividing the index
// is skipped unless it is 2 with index 2 mod 4.  `split` and `compared`
// count the primes with count the degree and those where the word kernel
// applied; `plus_one` and `minus_one` the split primes p not dividing
// real_n with p = 1 and p = -1 mod real_n.
bool check_cyclotomic_linear_factor_range(const silex::Order& order,
                                          ulong n,
                                          ulong real_n,
                                          ulong first,
                                          ulong end,
                                          slong& split,
                                          slong& compared,
                                          slong& plus_one,
                                          slong& minus_one) noexcept {
    ulong index = 0;
    ulong real_index = 0;
    std::size_t batch_size = 0;
    std::vector<ulong> primes;
    std::vector<slong> counts;
    std::vector<slong> word_counts;
    std::vector<slong> nmod_counts;
    if (!silex::detail::TestHookAccess::
                zeta_bf_cyclotomic_linear_factor_counts(
                        index, real_index, batch_size, primes, counts,
                        word_counts, nmod_counts, order, first, end) ||
        index != n || real_index != real_n || primes.empty() ||
        ((n != 0 || real_n != 0) && batch_size != 0)) {
        return false;
    }
    const slong degree = order.degree();
    const ulong closed_form_index = n != 0 ? n : real_n;
    for (std::size_t i = 0; i < primes.size(); ++i) {
        const ulong p = primes[i];
        const slong count = counts[i];
        if (count != nmod_counts[i] ||
            (word_counts[i] >= 0 && word_counts[i] != count)) {
            return false;
        }
        if (word_counts[i] >= 0) {
            ++compared;
        }
        if (count == degree) {
            ++split;
        }
        if (closed_form_index == 0) {
            continue;
        }
        if (closed_form_index % p == 0) {
            if (count >= 0 &&
                !(p == 2 && closed_form_index % 4 == 2)) {
                return false;
            }
            continue;
        }
        const ulong residue = p % closed_form_index;
        const bool splits =
                n != 0 ? residue == 1 % n
                       : residue == 1 || residue == real_n - 1;
        if (count != (splits ? degree : 0)) {
            return false;
        }
        if (real_n != 0 && splits) {
            ++(residue == 1 ? plus_one : minus_one);
        }
    }
    return true;
}

bool check_cyclotomic_linear_factor_field(const FieldSetup& setup,
                                          ulong n,
                                          ulong real_n) noexcept {
    // Small primes, where every p dividing the index occurs, and primes just
    // above 2^30, the word kernel's largest prime limit, where only the nmod
    // path and the closed form apply.
    slong split = 0;
    slong compared = 0;
    slong large_split = 0;
    slong large_compared = 0;
    slong plus_one = 0;
    slong minus_one = 0;
    if (!check_cyclotomic_linear_factor_range(setup.maximal_order, n, real_n,
                                              2, 3000, split, compared,
                                              plus_one, minus_one) ||
        !check_cyclotomic_linear_factor_range(
                setup.maximal_order, n, real_n, UWORD(1) << 30,
                (UWORD(1) << 30) + 6000, large_split, large_compared,
                plus_one, minus_one) ||
        split == 0 || large_split == 0 || large_compared != 0 ||
        (real_n != 0 && (plus_one == 0 || minus_one == 0))) {
        return false;
    }
    return setup.maximal_order.degree() > 20 || compared > 300;
}

bool check_cyclotomic_linear_factor_counts() noexcept {
    // phi(n) >= sqrt(n / 2), so every n with phi(n) <= 40 is at most 3200;
    // there are 81 of them, the largest 150.  The 76 with phi(n) >= 4 also
    // give psi_n of degree phi(n) / 2 from 2 to 20.
    slong checked = 0;
    slong real_checked = 0;
    for (ulong n = 1; n <= 2 * 40 * 40; ++n) {
        const ulong phi = n_euler_phi(n);
        if (phi > 40) {
            continue;
        }
        sflint::FmpzPoly cyclotomic;
        fmpz_poly_cyclotomic(cyclotomic.raw(), n);
        std::vector<slong> coefficients;
        for (ulong i = 0; i < phi; ++i) {
            coefficients.push_back(fmpz_poly_get_coeff_si(
                    cyclotomic.raw(), static_cast<slong>(i)));
        }
        if (!check_cyclotomic_linear_factor_field(
                    setup_from_coefficients(coefficients.data(),
                                            static_cast<slong>(phi)),
                    n, 0)) {
            return false;
        }
        ++checked;
        if (phi < 4) {
            continue;
        }
        sflint::FmpzPoly real_cyclotomic;
        fmpz_poly_cos_minpoly(real_cyclotomic.raw(), n);
        const slong real_degree = fmpz_poly_degree(real_cyclotomic.raw());
        std::vector<slong> real_coefficients;
        for (slong i = 0; i < real_degree; ++i) {
            real_coefficients.push_back(
                    fmpz_poly_get_coeff_si(real_cyclotomic.raw(), i));
        }
        if (!check_cyclotomic_linear_factor_field(
                    setup_from_coefficients(real_coefficients.data(),
                                            real_degree),
                    0, n)) {
            return false;
        }
        ++real_checked;
    }

    // The cyclotomic_real_37_deg18 corpus row's coefficients, which are
    // psi_37, and controls that are not exactly cyclotomic: x^4 - 7, the
    // translate Phi_5(x + 1) = x^4 + 5x^3 + 10x^2 + 10x + 5 of the same
    // field as Phi_5, and the translate psi_13(x + 1) of the same field as
    // psi_13.
    const slong real_37[] = {-1,    9,     45,  -120, -330, 462,
                             924,   -792,  -1287, 715, 1001, -364,
                             -455,  105,   120, -16,  -17,  1};
    const slong pure_x4[] = {-7, 0, 0, 0};
    const slong translate[] = {5, 10, 10, 5};
    sflint::FmpzPoly real_13;
    sflint::FmpzPoly real_13_translate;
    sflint::FmpzPoly x_plus_one;
    fmpz_poly_cos_minpoly(real_13.raw(), 13);
    fmpz_poly_set_coeff_si(x_plus_one.raw(), 0, 1);
    fmpz_poly_set_coeff_si(x_plus_one.raw(), 1, 1);
    fmpz_poly_compose(real_13_translate.raw(), real_13.raw(),
                      x_plus_one.raw());
    std::vector<slong> real_13_coefficients;
    for (slong i = 0; i < 6; ++i) {
        real_13_coefficients.push_back(
                fmpz_poly_get_coeff_si(real_13_translate.raw(), i));
    }
    slong split = 0;
    slong compared = 0;
    slong plus_one = 0;
    slong minus_one = 0;
    return checked == 81 && real_checked == 76 &&
           check_cyclotomic_linear_factor_field(
                   setup_from_coefficients(real_37, 18), 0, 37) &&
           check_cyclotomic_linear_factor_range(
                   setup_from_coefficients(pure_x4, 4).maximal_order, 0, 0,
                   2, 3000, split, compared, plus_one, minus_one) &&
           check_cyclotomic_linear_factor_range(
                   setup_from_coefficients(translate, 4).maximal_order, 0, 0,
                   2, 3000, split, compared, plus_one, minus_one) &&
           check_cyclotomic_linear_factor_range(
                   setup_from_coefficients(real_13_coefficients.data(), 6)
                           .maximal_order,
                   0, 0, 2, 3000, split, compared, plus_one, minus_one) &&
           compared > 900;
}

// The cyclotomic closed forms of the residue degrees: for the field
// defined by f, on the primes of [2, end), the degrees of the
// defining-polynomial route equal the nmod distinct-degree path's without
// the closed forms (both empty where the route skips p).  When `n` is
// nonzero, f is Phi_n, the context detects index n, and every prime p not
// dividing n gets phi(n)/f degrees f, f the least f >= 1 with
// p^f = 1 mod n (Lidl and Niederreiter, Finite Fields, Theorem 2.47(ii)).
// When `real_n` is nonzero, f is psi_n for n = real_n, the context detects
// that real index, and every prime p not dividing n gets d/f degrees f,
// d = phi(n)/2 and f the least f >= 1 with p^f = +-1 mod n.  `partial`
// counts the primes not dividing the index with 1 < f < degree, and
// `inert` those with f = degree.
bool check_cyclotomic_residue_degree_field(const silex::Order& order,
                                           ulong n,
                                           ulong real_n,
                                           ulong end,
                                           slong& partial,
                                           slong& inert) noexcept {
    ulong index = 0;
    ulong real_index = 0;
    std::vector<ulong> primes;
    std::vector<std::vector<slong>> degrees;
    std::vector<std::vector<slong>> nmod_degrees;
    if (!silex::detail::TestHookAccess::zeta_bf_cyclotomic_residue_degrees(
                index, real_index, primes, degrees, nmod_degrees, order, 2,
                end) ||
        index != n || real_index != real_n || primes.empty()) {
        return false;
    }
    const slong degree = order.degree();
    const ulong closed_form_index = n != 0 ? n : real_n;
    for (std::size_t i = 0; i < primes.size(); ++i) {
        const ulong p = primes[i];
        if (degrees[i] != nmod_degrees[i]) {
            return false;
        }
        if (closed_form_index == 0 || closed_form_index % p == 0) {
            continue;
        }
        slong f = 1;
        for (; f <= degree; ++f) {
            const ulong power = n_powmod2(p % closed_form_index,
                                          static_cast<ulong>(f),
                                          closed_form_index);
            if (power == 1 % closed_form_index ||
                (real_n != 0 && power == real_n - 1)) {
                break;
            }
        }
        if (f > degree || degree % f != 0 ||
            degrees[i] != std::vector<slong>(
                                  static_cast<std::size_t>(degree / f), f)) {
            return false;
        }
        if (f == degree && degree > 1) {
            ++inert;
        } else if (f > 1) {
            ++partial;
        }
    }
    return true;
}

bool check_cyclotomic_residue_degrees() noexcept {
    // Every n with phi(n) <= 40, as in check_cyclotomic_linear_factor_counts,
    // for Phi_n and, when phi(n) >= 4, psi_n.
    slong checked = 0;
    slong real_checked = 0;
    slong partial = 0;
    slong inert = 0;
    slong real_partial = 0;
    slong real_inert = 0;
    constexpr ulong kEnd = 1000;
    for (ulong n = 1; n <= 2 * 40 * 40; ++n) {
        const ulong phi = n_euler_phi(n);
        if (phi > 40) {
            continue;
        }
        sflint::FmpzPoly cyclotomic;
        fmpz_poly_cyclotomic(cyclotomic.raw(), n);
        std::vector<slong> coefficients;
        for (ulong i = 0; i < phi; ++i) {
            coefficients.push_back(fmpz_poly_get_coeff_si(
                    cyclotomic.raw(), static_cast<slong>(i)));
        }
        if (!check_cyclotomic_residue_degree_field(
                    setup_from_coefficients(coefficients.data(),
                                            static_cast<slong>(phi))
                            .maximal_order,
                    n, 0, kEnd, partial, inert)) {
            return false;
        }
        ++checked;
        if (phi < 4) {
            continue;
        }
        sflint::FmpzPoly real_cyclotomic;
        fmpz_poly_cos_minpoly(real_cyclotomic.raw(), n);
        const slong real_degree = fmpz_poly_degree(real_cyclotomic.raw());
        std::vector<slong> real_coefficients;
        for (slong i = 0; i < real_degree; ++i) {
            real_coefficients.push_back(
                    fmpz_poly_get_coeff_si(real_cyclotomic.raw(), i));
        }
        if (!check_cyclotomic_residue_degree_field(
                    setup_from_coefficients(real_coefficients.data(),
                                            real_degree)
                            .maximal_order,
                    0, n, kEnd, real_partial, real_inert)) {
            return false;
        }
        ++real_checked;
    }

    // The cyclotomic_real_64_deg16 corpus row's coefficients, which are
    // psi_64, and the control x^4 - 7, which is not exactly cyclotomic.
    const slong real_64[] = {2,    0, -64, 0, 336, 0, -672, 0,
                             660,  0, -352, 0, 104, 0, -16, 0};
    const slong pure_x4[] = {-7, 0, 0, 0};
    slong unused = 0;
    return checked == 81 && real_checked == 76 && partial > 1000 &&
           inert > 1000 && real_partial > 1000 && real_inert > 1000 &&
           check_cyclotomic_residue_degree_field(
                   setup_from_coefficients(real_64, 16).maximal_order, 0, 64,
                   kEnd, unused, unused) &&
           check_cyclotomic_residue_degree_field(
                   setup_from_coefficients(pure_x4, 4).maximal_order, 0, 0,
                   kEnd, unused, unused);
}

// The cubic residue degrees of the defining-polynomial route, with the
// non-square discriminant shortcut and the word-size root count, equal
// those of FLINT's root-count path without either on every prime of
// [first, end).  The shortcut answers exactly at the odd primes p with
// (disc(O) / p) = -1, with {1, 2}; at the primes the route covers, the
// root-count path gives {1, 2} exactly there (Stickelberger's theorem).
// `shortcut` counts the primes the shortcut answers within the route, and
// `below` the other primes the route covers that are below 2^30, the word
// kernel's prime limit: the primes where the word-size root count may
// answer (it does not where the polynomial is psi_n, which the closed
// form answers).  The counter is by prime size only; the test does not
// observe which path answered, so the degree comparison with FLINT is the
// check, and `below`/`above` only show the window sampled both sides.
bool check_cubic_residue_degree_field(const silex::Order& order,
                                      ulong first,
                                      ulong end,
                                      slong& shortcut,
                                      slong& below) noexcept {
    std::vector<ulong> primes;
    std::vector<std::vector<slong>> degrees;
    std::vector<std::vector<slong>> reference;
    std::vector<std::vector<slong>> shortcut_degrees;
    sflint::Fmpz discriminant;
    if (order.degree() != 3 ||
        !order.discriminant(sflint::FmpzRef(discriminant)) ||
        !silex::detail::TestHookAccess::zeta_bf_cubic_residue_degrees(
                primes, degrees, reference, shortcut_degrees, order, first,
                end) ||
        primes.empty() || degrees.size() != primes.size() ||
        reference.size() != primes.size() ||
        shortcut_degrees.size() != primes.size()) {
        return false;
    }
    const std::vector<slong> one_two = {1, 2};
    slong covered = 0;
    for (std::size_t i = 0; i < primes.size(); ++i) {
        const ulong p = primes[i];
        if (degrees[i] != reference[i]) {
            return false;
        }
        const ulong residue = fmpz_fdiv_ui(discriminant.raw(), p);
        const bool nonsquare = p != 2 && residue != 0 &&
                               n_jacobi_unsigned(residue, p) == -1;
        if (nonsquare != !shortcut_degrees[i].empty() ||
            (nonsquare && shortcut_degrees[i] != one_two)) {
            return false;
        }
        if (reference[i].empty()) {
            continue;
        }
        ++covered;
        if (p != 2 && nonsquare != (reference[i] == one_two)) {
            return false;
        }
        if (nonsquare) {
            ++shortcut;
        } else if (p < (UWORD(1) << 30)) {
            ++below;
        }
    }
    return covered > 0;
}

bool check_cubic_residue_degrees() noexcept {
    // S_3 cubics: x^3 - x - 1 (D = -23), x^3 - x^2 + 2x - 1,
    // x^3 - 2, x^3 - 7, x^3 - 10 (3 divides the index of Z[x]),
    // x^3 - 4x^2 - 8x - 1 (D = 2213), x^3 - 11x^2 - 5x + 16 and
    // x^3 + x + 200, and the Dedekind cubic x^3 - x^2 - 2x - 8 (2
    // divides the index).  Cyclic cubics, whose discriminant is a square:
    // the simplest cubics x^3 - a x^2 - (a + 3) x - 1 for a = 1 and 12,
    // and x^3 - 3x + 1 (psi_9, taken by the real-cyclotomic closed form).
    const slong s3[][3] = {{-1, -1, 0},  {-1, 2, -1}, {-2, 0, 0},
                           {-7, 0, 0},   {-10, 0, 0}, {-1, -8, -4},
                           {16, -5, -11}, {200, 1, 0}, {-8, -2, -1}};
    const slong cyclic[][3] = {{-1, -4, -1}, {-1, -15, -12}, {1, -3, 0}};
    // The S_3 cubics' primes with (disc(O) / p) = +1 and the cyclic
    // cubics' primes may take the word-size root count below 2^30 and
    // take FLINT's above it (psi_9 takes the closed form throughout).  The
    // counts only show that primes on both sides of 2^30 were compared
    // with FLINT; the window around 2^30 crosses that limit.
    constexpr ulong kEnd = 20000;
    constexpr ulong kLimit = UWORD(1) << 30;
    constexpr ulong kWindow = 4000;
    for (const auto& coefficients : s3) {
        slong shortcut = 0;
        slong below = 0;
        if (!check_cubic_residue_degree_field(
                    setup_from_coefficients(coefficients, 3).maximal_order,
                    2, kEnd, shortcut, below) ||
            shortcut < 500 || below < 500) {
            return false;
        }
    }
    for (const auto& coefficients : cyclic) {
        slong shortcut = 0;
        slong below = 0;
        if (!check_cubic_residue_degree_field(
                    setup_from_coefficients(coefficients, 3).maximal_order,
                    2, kEnd, shortcut, below) ||
            shortcut != 0 || below < 1000) {
            return false;
        }
    }
    const slong window_fields[][3] = {{-1, -15, -12}, {-1, -1, 0}};
    for (const auto& coefficients : window_fields) {
        slong shortcut = 0;
        slong below = 0;
        slong above = 0;
        const FieldSetup setup = setup_from_coefficients(coefficients, 3);
        const silex::Order& order = setup.maximal_order;
        if (!check_cubic_residue_degree_field(order, kLimit - kWindow,
                                              kLimit, shortcut, below) ||
            below == 0 ||
            !check_cubic_residue_degree_field(order, kLimit,
                                              kLimit + kWindow, shortcut,
                                              above) ||
            above != 0) {
            return false;
        }
    }

    // 2x^3 - 3: not monic, so no defining-polynomial route.  Its maximal
    // order contains Z[2 beta], beta a root, with basis 1, 2 beta,
    // 4 beta^2 (2 beta is a root of x^3 - 12).
    sflint::FmpqPoly non_monic;
    sflint::fmpq_poly_zero(non_monic);
    sflint::fmpq_poly_set_coeff_si(non_monic, 3, 2);
    sflint::fmpq_poly_set_coeff_si(non_monic, 0, -3);
    FieldSetup non_monic_setup;
    non_monic_setup.field = silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(non_monic));
    sflint::FmpqMat alpha_basis(3, 3);
    fmpq_set_si(fmpq_mat_entry(alpha_basis.raw(), 0, 0), 1, 1);
    fmpq_set_si(fmpq_mat_entry(alpha_basis.raw(), 1, 1), 2, 1);
    fmpq_set_si(fmpq_mat_entry(alpha_basis.raw(), 2, 2), 4, 1);
    const silex::Order alpha_order = silex::Order::from_basis(
            non_monic_setup.field, sflint::FmpqMatConstRef(alpha_basis));
    non_monic_setup.maximal_order = silex::Order(non_monic_setup.field);
    std::vector<ulong> primes;
    std::vector<std::vector<slong>> degrees;
    std::vector<std::vector<slong>> reference;
    std::vector<std::vector<slong>> shortcut_degrees;
    return alpha_order.is_defined() &&
           non_monic_setup.maximal_order.maximal_order(alpha_order) &&
           !silex::detail::TestHookAccess::zeta_bf_cubic_residue_degrees(
                   primes, degrees, reference, shortcut_degrees,
                   non_monic_setup.maximal_order, 2, 100) &&
           primes.empty();
}

// The linear-factor counts stored in the residue-degree cache are the
// number of degree-one primes above p (checked against decompose_prime),
// a later Belabas-Friedman evaluation consumes them (a wrong count changes
// the value) and gets the uncached value from them, and a grh ensure() after
// ensure_index_one() on the shared cache gives the value and audit of a
// fresh cache.
bool check_linear_factor_count_cache(const FieldSetup& setup) noexcept {
    const silex::Order& order = setup.maximal_order;
    sflint::Arb reference;
    silex::detail::ZetaBfRouteAudit reference_audit;
    if (!call_grh_default_product(reference, reference_audit, order,
                                  nullptr)) {
        return false;
    }

    silex::detail::ZetaBfResidueDegreeCache cache;
    for (int pass = 0; pass < 2; ++pass) {
        sflint::Arb candidate;
        silex::detail::ZetaBfRouteAudit candidate_audit;
        if (!call_grh_default_product(candidate, candidate_audit, order,
                                      &cache) ||
            !same_grh_default_product(candidate, candidate_audit, reference,
                                      reference_audit) ||
            cache.linear_factor_counts.size() < 2) {
            return false;
        }
    }

    std::vector<slong> degrees;
    const std::size_t count_size = cache.linear_factor_counts.size();
    const std::size_t checked[] = {0, 1, count_size / 2, count_size - 1};
    for (std::size_t index : checked) {
        const silex::detail::ZetaBfLinearFactorCountEntry& entry =
                cache.linear_factor_counts[index];
        if (!decomposition_residue_degrees(degrees, order, entry.p) ||
            entry.count != static_cast<slong>(std::count(
                                   degrees.begin(), degrees.end(), 1))) {
            return false;
        }
    }

    silex::detail::ZetaBfResidueDegreeCache perturbed = cache;
    silex::detail::ZetaBfLinearFactorCountEntry& last =
            perturbed.linear_factor_counts.back();
    last.count = last.count == 0 ? 1 : last.count - 1;
    sflint::Arb perturbed_value;
    silex::detail::ZetaBfRouteAudit perturbed_audit;
    if (!call_grh_default_product(perturbed_value, perturbed_audit, order,
                                  &perturbed) ||
        ::arb_equal(perturbed_value.raw(), reference.raw()) != 0) {
        return false;
    }

    silex::detail::AnalyticClassRegulatorCache shared;
    if (!shared.ensure_index_one(order, 128) ||
        !shared.ensure(order, 128, nullptr, nullptr, false, true)) {
        return false;
    }
    const silex::detail::ZetaBfRouteAudit* shared_audit =
            shared.value_bf_audit();
    sflint::Arb shared_value;
    sflint::arb_set(sflint::ArbRef(shared_value), shared.value());
    if (shared_audit == nullptr ||
        !same_grh_default_product(shared_value, *shared_audit, reference,
                                  reference_audit)) {
        return false;
    }

    // Every count of the cache from the grh run above, changed.  Seeding it
    // into an AnalyticClassRegulatorCache is observable only through the
    // value that a later grh ensure() computes from it.
    silex::detail::ZetaBfResidueDegreeCache wrong = cache;
    for (silex::detail::ZetaBfLinearFactorCountEntry& entry :
         wrong.linear_factor_counts) {
        entry.count = entry.count == 0 ? 1 : entry.count - 1;
    }

    // A grh ensure() reads the shared cache (a cache hit): seeded wrong
    // counts change its value, so ensure() does not pass nullptr.
    silex::detail::AnalyticClassRegulatorCache seeded;
    if (wrong.entries.empty() ||
        !seeded.seed_bf_residue_degree_cache(order, wrong, nullptr) ||
        !seeded.ensure(order, 128, nullptr, nullptr, false, true) ||
        ::arb_equal(seeded.value().raw(), reference.raw()) != 0) {
        return false;
    }

    // The seed check rejects counts out of order, below 0 or above the
    // degree, and a rejected seed leaves the cache as it was.
    silex::detail::ZetaBfResidueDegreeCache unsorted = cache;
    std::swap(unsorted.linear_factor_counts[0],
              unsorted.linear_factor_counts[1]);
    silex::detail::ZetaBfResidueDegreeCache negative = cache;
    negative.linear_factor_counts[0].count = -1;
    silex::detail::ZetaBfResidueDegreeCache too_large = cache;
    too_large.linear_factor_counts[0].count = order.degree() + 1;
    silex::detail::AnalyticClassRegulatorCache rejecting;
    if (rejecting.seed_bf_residue_degree_cache(order, unsorted, nullptr) ||
        rejecting.seed_bf_residue_degree_cache(order, negative, nullptr) ||
        rejecting.seed_bf_residue_degree_cache(order, too_large, nullptr) ||
        !rejecting.ensure(order, 128, nullptr, nullptr, false, true) ||
        ::arb_equal(rejecting.value().raw(), reference.raw()) == 0) {
        return false;
    }

    // Switching to a different order clears the counts: the wrong counts of
    // `order` must not reach the value of another order.
    const FieldSetup other = cubic_blocker();
    sflint::Arb other_reference;
    silex::detail::ZetaBfRouteAudit other_audit;
    silex::detail::AnalyticClassRegulatorCache switched;
    return call_grh_default_product(other_reference, other_audit,
                                    other.maximal_order, nullptr) &&
           switched.seed_bf_residue_degree_cache(order, wrong, nullptr) &&
           switched.ensure(other.maximal_order, 128, nullptr, nullptr, false,
                           true) &&
           ::arb_equal(switched.value().raw(), other_reference.raw()) != 0;
}
}  // namespace

int main() {
    const FieldSetup quadratic = quadratic_specialized_control();
    const FieldSetup cubic = cubic_blocker();
    const FieldSetup quartic = quartic_blocker();
    const slong simplest_cubic_a6[] = {-1, -9, -6};
    const slong simplest_cubic_a1[] = {-1, -4, -1};
    const slong d12_coefficients[] = {1, 0, -2, 0, 2, 1, 1, 1, 2, -1, 0, -1};
    const slong phi19_coefficients[] = {1, 1, 1, 1, 1, 1, 1, 1, 1,
                                        1, 1, 1, 1, 1, 1, 1, 1, 1};
    const slong x2_minus_210[] = {-210, 0};
    const slong x3_plus_x_plus_200[] = {200, 1, 0};
    const slong x3_plus_x_plus_7000[] = {7000, 1, 0};
    const slong x2_minus_x_minus_2500000001[] = {-2500000001, -1};
    const slong x2_minus_x_minus_250000000002[] = {-250000000002, -1};
    const slong x2_minus_x_plus_25000000000080[] = {25000000000080, -1};
    const slong x4_minus_7[] = {-7, 0, 0, 0};

    return !check_failed_call_preserves_outputs(quadratic.maximal_order,
                                                20000) ||
                   !check_producer(cubic, 1008, 20000) ||
                   !check_producer(quartic, 1971, 30000) ||
                   !check_cache_separation(cubic) ||
                   !check_validation_reuse_at_higher_precision(cubic) ||
                   !check_proven_hnf_certify_reuses_validation(
                           setup_from_coefficients(simplest_cubic_a1, 3)) ||
                   !check_transaction_failure_leaves_outputs_unset(cubic) ||
                   !check_transaction_failure_leaves_outputs_unset(quartic) ||
                   !check_residue_degree_differentials() ||
                   !check_bdf_search_stop() ||
                   !check_bdf_failure_note() ||
                   !check_theorem7_bound_reference() ||
                   !check_theorem7_screen(
                           setup_from_coefficients(simplest_cubic_a6, 3)) ||
                   !check_theorem7_screen(
                           setup_from_coefficients(x2_minus_210, 2)) ||
                   !check_theorem7_screen(
                           setup_from_coefficients(x4_minus_7, 4)) ||
                   !check_theorem7_screen(
                           setup_from_coefficients(d12_coefficients, 12)) ||
                   !check_theorem7_screen(
                           setup_from_coefficients(phi19_coefficients, 18)) ||
                   !check_index_one_products() ||
                   !check_index_one_cache(
                           setup_from_coefficients(simplest_cubic_a6, 3),
                           387) ||
                   !check_grh_transaction_records_index_one_audit(
                           setup_from_coefficients(simplest_cubic_a6, 3)) ||
                   !check_grh_transaction_records_index_one_audit(
                           setup_from_coefficients(x2_minus_210, 2)) ||
                   !check_grh_transaction_records_coarse_audit_after_index_bound(
                           setup_from_coefficients(x3_plus_x_plus_7000, 3),
                           1836, false) ||
                   !check_grh_transaction_records_coarse_audit_after_index_bound(
                           setup_from_coefficients(x4_minus_7, 4), 531,
                           true) ||
                   !check_grh_quadratic_default_value_validation_target(
                           setup_from_coefficients(x2_minus_x_minus_2500000001,
                                                   2),
                           20007, 3177) ||
                   !check_grh_quadratic_default_value_validation_target(
                           setup_from_coefficients(
                                   x2_minus_x_minus_250000000002, 2),
                           20007, 3852) ||
                   !check_grh_cubic_default_value_unchanged(
                           setup_from_coefficients(simplest_cubic_a6, 3)) ||
                   !check_grh_cubic_default_value_not_coarse(
                           setup_from_coefficients(simplest_cubic_a6, 3)) ||
                   !check_proven_certify_value_shared(
                           setup_from_coefficients(x2_minus_x_minus_2500000001,
                                                   2),
                           setup_from_coefficients(x2_minus_210, 2),
                           setup_from_coefficients(simplest_cubic_a6, 3)) ||
                   !check_grh_transaction_records_reused_coarse_audit(
                           setup_from_coefficients(x2_minus_x_minus_2500000001,
                                                   2),
                           3168, 14, 20007, 3177, 64, true) ||
                   !check_grh_transaction_records_reused_coarse_audit(
                           setup_from_coefficients(
                                   x2_minus_x_minus_250000000002, 2),
                           3465, 14, 20007, 3852, 64, false) ||
                   !check_index_one_target_unreachable(
                           setup_from_coefficients(x4_minus_7, 4), 12,
                           false) ||
                   !check_index_one_target_unreachable(
                           setup_from_coefficients(x3_plus_x_plus_200, 3), 8,
                           false) ||
                   !check_index_one_target_unreachable(
                           setup_from_coefficients(
                                   x2_minus_x_plus_25000000000080, 2),
                           8, false) ||
                   !check_index_one_target_unreachable(
                           setup_from_coefficients(x2_minus_x_minus_2500000001,
                                                   2),
                           16, true) ||
                   !check_index_one_target_unreachable(
                           setup_from_coefficients(
                                   x2_minus_x_minus_250000000002, 2),
                           26, true) ||
                   !check_index_one_refined_cache_skip(
                           setup_from_coefficients(x2_minus_x_minus_2500000001,
                                                   2)) ||
                   !check_index_one_refined_needs_scan(
                           setup_from_coefficients(x2_minus_x_minus_2500000001,
                                                   2),
                           setup_from_coefficients(x4_minus_7, 4)) ||
                   !check_linear_factor_count_cache(
                           setup_from_coefficients(d12_coefficients, 12)) ||
                   !check_linear_factor_count_cache(
                           setup_from_coefficients(phi19_coefficients, 18)) ||
                   !check_quadratic_linear_factor_counts() ||
                   !check_linear_factor_batches() ||
                   !check_cyclotomic_linear_factor_counts() ||
                   !check_cyclotomic_residue_degrees() ||
                   !check_cubic_residue_degrees() ||
                   !check_word_kernel_squarings() ||
                   !check_quartic_residue_degrees() ||
                   !check_word_residue_degrees() ||
                   !check_bf_theorem7_digamma_memo()
            ? 1
            : 0;
}
