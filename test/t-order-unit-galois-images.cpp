// Galois images of accepted units on cyclic cubic fields (T-1476): the
// preparation of the automorphism, and grh/proven differentials of the unit
// search with the images on and off.  The certified outputs must coincide;
// the images-added counter shows the feature ran (or was off).  Also pins
// the proven outputs of a = 1 and a = 12 on the proven HNF unit route.

#include <silex/flint/arb.hpp>
#include <silex/flint/fmpq_mat.hpp>
#include <silex/flint/fmpq_poly.hpp>
#include <silex/flint/fmpz.hpp>
#include <silex/flint/fmpz_poly.hpp>
#include <silex/class_group.hpp>
#include <silex/diagnostics.hpp>
#include <silex/factor_base.hpp>
#include <silex/factored_element.hpp>
#include <silex/flint/fmpz_vec.hpp>
#include <silex/order.hpp>
#include <silex/order_unit.hpp>

#include "class_group/class_group_internal.hpp"
#include "order_unit/class_unit_transaction_internal.hpp"
#include "order_unit/compute_internal.hpp"
#include "order_unit/order_unit_internal.hpp"
#include "order_unit/unit_galois_images_internal.hpp"
#include "test_hook_access.hpp"
#include "test_support.hpp"

#include <flint/fmpq_mat.h>
#include <flint/fmpq_poly.h>

#include <cassert>
#include <cstdio>
#include <cstring>
#include <vector>

namespace {
namespace sflint = silex::flint;
using silex::detail::TestHookAccess;

struct ImagesSwitch {
    ImagesSwitch(bool disabled, bool perturb) noexcept {
        TestHookAccess::set_unit_galois_images(disabled, perturb);
        TestHookAccess::reset_unit_galois_images_added();
    }
    ~ImagesSwitch() {
        TestHookAccess::set_unit_galois_images(false, false);
    }
};

silex::Order maximal_order_of(const std::vector<slong>& coefficients,
                              silex::NumberField& field) {
    sflint::FmpzPoly polynomial;
    slong degree = 0;
    for (const slong c : coefficients) {
        sflint::fmpz_poly_set_coeff_si(polynomial, degree++, c);
    }
    field = silex::test::field_by_polynomial(
            sflint::FmpzPolyConstRef(polynomial));
    silex::Order equation = silex::test::equation_order(field);
    silex::Order order(field);
    assert(order.maximal_order(equation));
    return order;
}

struct Run {
    bool ok = false;
    slong free_rank = -1;
    sflint::Fmpz class_order;
    std::vector<slong> invariants;
    silex::CertificationMode class_group_certification =
            silex::CertificationMode::unknown;
    silex::ProofState relation_saturation_status =
            silex::ProofState::not_checked;
    silex::ProofState analytic_status = silex::ProofState::not_checked;
    sflint::Arb regulator;
    bool has_regulator = false;
    slong added = 0;
};

Run run_transaction(const std::vector<slong>& coefficients,
                    silex::CertificationMode mode, bool images_disabled,
                    bool perturb = false) {
    ImagesSwitch images(images_disabled, perturb);
    silex::NumberField field;
    silex::Order order = maximal_order_of(coefficients, field);
    silex::ClassGroupComputeOptions options;
    options.max_candidates = 5000;
    options.max_relations = 500;
    options.requested_certification = mode;
    sflint::Fmpz bound;
    assert(silex::factor_base_class_group_bound(sflint::FmpzRef(bound),
                                                order));
    if (sflint::fmpz_cmp_ui(sflint::FmpzConstRef(bound), 2) < 0) {
        sflint::fmpz_set_ui(sflint::FmpzRef(bound), 2);
    }
    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    silex::detail::ClassUnitTransactionReport audit;
    Run run;
    run.ok = silex::detail::compute_class_unit_transaction(
            units, class_group, order, sflint::FmpzConstRef(bound), options,
            128, audit);
    run.added = TestHookAccess::unit_galois_images_added();
    if (!run.ok) {
        return run;
    }
    run.free_rank = units.free_rank();
    const auto regulator = units.regulator();
    if (regulator.has_value()) {
        run.has_regulator = true;
        sflint::arb_set(run.regulator, *regulator);
    }
    assert(class_group.order(sflint::FmpzRef(run.class_order)));
    sflint::FmpzVec invariants(class_group.invariant_count());
    assert(class_group.invariants(sflint::FmpzVecRef(invariants)));
    for (slong i = 0; i < class_group.invariant_count(); ++i) {
        run.invariants.push_back(::fmpz_get_si(invariants.data() + i));
    }
    run.class_group_certification = class_group.certification_status();
    run.relation_saturation_status = class_group.relation_saturation_status();
    run.analytic_status = class_group.analytic_class_regulator_status();
    return run;
}

// x^3 - a x^2 - (a + 3) x - 1, constant term first.
std::vector<slong> simplest_cubic(slong a) {
    return {-1, -(a + 3), -a, 1};
}

void expect_same(const Run& on, const Run& off, double regulator,
                 slong class_order) {
    assert(on.ok && off.ok);
    assert(on.free_rank == 2 && off.free_rank == 2);
    assert(::fmpz_cmp_si(on.class_order.raw(), class_order) == 0);
    assert(sflint::fmpz_equal(sflint::FmpzConstRef(on.class_order),
                              sflint::FmpzConstRef(off.class_order)) != 0);
    assert(on.invariants == off.invariants);
    assert(on.class_group_certification == off.class_group_certification);
    assert(on.relation_saturation_status == off.relation_saturation_status);
    assert(on.analytic_status == off.analytic_status);
    assert(on.has_regulator && off.has_regulator);
    sflint::Arb expected;
    sflint::arb_set_d(expected, regulator);
    ::arb_add_error_2exp_si(expected.raw(), -30);
    assert(::arb_overlaps(expected.raw(), on.regulator.raw()) != 0);
    assert(::arb_overlaps(expected.raw(), off.regulator.raw()) != 0);
}

// prepare: sigma exists on a cyclic cubic and has order 3.
int test_prepare_cyclic_cubic() {
    for (const slong a : {1, 2, 12}) {
        ImagesSwitch images(false, false);
        silex::NumberField field;
        silex::Order order = maximal_order_of(simplest_cubic(a), field);
        silex::EmbeddingContext embeddings(field);
        silex::detail::UnitGaloisImageState state;
        assert(silex::detail::prepare_unit_galois_images(state, order,
                                                         embeddings));
        assert(state.available);
        silex::Element theta(field);
        sflint::FmpqPoly x;
        sflint::fmpq_poly_set_coeff_si(x, 1, 1);
        assert(theta.set_fmpq_poly(sflint::FmpqPolyConstRef(x)));
        silex::Element s1(field);
        silex::Element s2(field);
        silex::Element s3(field);
        assert(state.sigma.apply(s1, theta));
        assert(!s1.equal(theta));
        assert(state.sigma.apply(s2, s1));
        assert(!s2.equal(theta));
        assert(state.sigma.apply(s3, s2));
        assert(s3.equal(theta));
    }
    return 0;
}

int test_prepare_unavailable() {
    {
        // Non-Galois cubic x^3 - 4x + 1 (discriminant 229, not a square).
        ImagesSwitch images(false, false);
        silex::NumberField field;
        silex::Order order = maximal_order_of({1, -4, 0, 1}, field);
        silex::EmbeddingContext embeddings(field);
        silex::detail::UnitGaloisImageState state;
        assert(silex::detail::prepare_unit_galois_images(state, order,
                                                         embeddings));
        assert(!state.available);
    }
    {
        // Quartic Q(zeta_15)^+.
        ImagesSwitch images(false, false);
        silex::NumberField field;
        silex::Order order = maximal_order_of({1, 4, -4, -1, 1}, field);
        silex::EmbeddingContext embeddings(field);
        silex::detail::UnitGaloisImageState state;
        assert(silex::detail::prepare_unit_galois_images(state, order,
                                                         embeddings));
        assert(!state.available);
    }
    {
        // Perturbed root sum: the exact check rejects the map.
        ImagesSwitch images(false, true);
        silex::NumberField field;
        silex::Order order = maximal_order_of(simplest_cubic(1), field);
        silex::EmbeddingContext embeddings(field);
        silex::detail::UnitGaloisImageState state;
        assert(silex::detail::prepare_unit_galois_images(state, order,
                                                         embeddings));
        assert(!state.available);
    }
    {
        // Z[2 theta] = Z + 2 theta Z + 4 theta^2 Z in the simplest cubic
        // a = 1: sigma(theta) = -theta^2 + theta + 3, so sigma(2 theta) has
        // theta^2 coefficient -2 and is not in the order; the image matrix
        // is not integral and the map is rejected.
        ImagesSwitch images(false, false);
        silex::NumberField field;
        silex::Order maximal = maximal_order_of(simplest_cubic(1), field);
        sflint::FmpqMat basis(3, 3);
        for (slong i = 0; i < 3; ++i) {
            fmpq_set_si(fmpq_mat_entry(basis.raw(), i, i),
                        static_cast<slong>(1) << i, 1);
        }
        silex::Order scaled = silex::Order::from_basis(
                field, sflint::FmpqMatConstRef(basis));
        assert(scaled.is_defined());
        silex::EmbeddingContext embeddings(field);
        silex::detail::UnitGaloisImageState state;
        assert(silex::detail::prepare_unit_galois_images(state, scaled,
                                                         embeddings));
        assert(!state.available);
        // The same field and roots give the map on the maximal order.
        silex::detail::UnitGaloisImageState maximal_state;
        assert(silex::detail::prepare_unit_galois_images(maximal_state,
                                                         maximal, embeddings));
        assert(maximal_state.available);
    }
    return 0;
}

struct Row {
    slong a;
    double regulator;
};

int test_grh_differentials() {
    const Row rows[] = {{1, 1.36504986759438},
                        {2, 1.95215669650731},
                        {4, 3.12623019091499},
                        {8, 5.16758187250621},
                        {12, 0.525454682122572}};
    for (const Row& row : rows) {
        const Run on = run_transaction(simplest_cubic(row.a),
                                       silex::CertificationMode::grh, false);
        const Run off = run_transaction(simplest_cubic(row.a),
                                        silex::CertificationMode::grh, true);
        expect_same(on, off, row.regulator, 1);
        assert(on.added > 0);
        assert(off.added == 0);
    }
    return 0;
}

int test_non_galois_control() {
    const std::vector<slong> cubic = {1, -4, 0, 1};
    const Run on = run_transaction(cubic, silex::CertificationMode::grh,
                                   false);
    const Run off = run_transaction(cubic, silex::CertificationMode::grh,
                                    true);
    expect_same(on, off, 2.35545459084456, 1);
    assert(on.added == 0 && off.added == 0);
    return 0;
}

// grh with the perturbed root sum: the exact check rejects the map, so the
// search runs without images and its outputs equal the images-off run.
int test_perturbed_fallback() {
    const Run perturbed = run_transaction(
            simplest_cubic(1), silex::CertificationMode::grh, false, true);
    const Run off = run_transaction(simplest_cubic(1),
                                    silex::CertificationMode::grh, true);
    expect_same(perturbed, off, 1.36504986759438, 1);
    assert(perturbed.added == 0 && off.added == 0);
    return 0;
}

// Proven mode: asserts only that the outputs equal the images-off run.  The
// images-added counter of the images-on run is printed, not asserted.
int test_proven_differentials() {
    const Row rows[] = {{1, 1.36504986759438}, {12, 0.525454682122572}};
    for (const Row& row : rows) {
        const Run on = run_transaction(
                simplest_cubic(row.a), silex::CertificationMode::proven,
                false);
        const Run off = run_transaction(
                simplest_cubic(row.a), silex::CertificationMode::proven,
                true);
        expect_same(on, off, row.regulator, 1);
        assert(off.added == 0);
        std::printf("proven a%ld images added: %ld\n", (long)row.a,
                    (long)on.added);
    }
    return 0;
}


void count_hnf_units_scope(void* user, silex::DiagnosticsModule,
                           silex::ProfileEvent event, const char*,
                           const char* label) noexcept {
    if (event == silex::ProfileEvent::begin_scope && label != nullptr &&
        std::strcmp(label, "unit_group.hnf_units") == 0) {
        ++*static_cast<slong*>(user);
    }
}

struct ProvenPin {
    slong a;
    const char* regulator;
    const char* generators[2];
};

// Proven a = 1 and a = 12 build their units on the proven HNF unit route
// (unit_group.hnf_units), from the zeta product.  The published pair is
// pinned exactly: proven class group and units, trivial class group,
// torsion order 2, the regulator and both free generators (power-basis
// coefficients, FLINT fmpq_poly string form).
int test_proven_hnf_units_pinned() {
    const ProvenPin pins[] = {
            {1, "1.36504986759438259563508380480 +/- 1e-28",
             {"3  2 2 -1", "3  -3 -1 1"}},
            {12, "0.525454682122572388338826045448 +/- 1e-28",
             {"3  -13/9 -25/9 2/9", "3  5/9 14/9 -1/9"}}};
    for (const ProvenPin& pin : pins) {
        silex::NumberField field;
        silex::Order order = maximal_order_of(simplest_cubic(pin.a), field);
        silex::DiagnosticsContext diagnostics;
        silex::diagnostics_context_init(diagnostics);
        slong hnf_scopes = 0;
        silex::diagnostics_set_profiling(
                diagnostics, true,
                silex::diagnostics_module_bit(
                        silex::DiagnosticsModule::unit_group),
                count_hnf_units_scope, &hnf_scopes);
        silex::ClassGroupComputeOptions options;
        options.max_candidates = 5000;
        options.max_relations = 500;
        options.requested_certification = silex::CertificationMode::proven;
        options.diagnostics = &diagnostics;
        sflint::Fmpz bound;
        assert(silex::factor_base_class_group_bound(sflint::FmpzRef(bound),
                                                    order));
        silex::ClassGroupContext class_group;
        silex::OrderUnitGroup units;
        silex::detail::ClassUnitTransactionReport audit;
        assert(silex::detail::compute_class_unit_transaction(
                units, class_group, order, sflint::FmpzConstRef(bound),
                options, 128, audit));
        assert(audit.final_result_published);
        assert(class_group.certification_status() ==
               silex::CertificationMode::proven);
        assert(units.certification_status() ==
               silex::CertificationMode::proven);
        sflint::Fmpz class_order;
        assert(class_group.order(sflint::FmpzRef(class_order)));
        assert(::fmpz_is_one(class_order.raw()));
        assert(class_group.invariant_count() == 0);
        const auto torsion = units.torsion_order();
        assert(torsion.has_value() && ::fmpz_equal_si(torsion->raw(), 2));
        assert(units.free_rank() == 2);
        const auto regulator = units.regulator();
        sflint::Arb expected;
        assert(regulator.has_value() &&
               ::arb_set_str(expected.raw(), pin.regulator, 128) == 0 &&
               ::arb_overlaps(expected.raw(), regulator->raw()) != 0 &&
               ::arb_rel_accuracy_bits(regulator->raw()) >= 100);
        for (slong i = 0; i < 2; ++i) {
            silex::FactoredElement compact(field);
            silex::Element generator(field);
            sflint::FmpqPoly actual;
            sflint::FmpqPoly pinned;
            assert(units.free_generator(compact, i) &&
                   compact.evaluate(generator) &&
                   generator.get_fmpq_poly(sflint::FmpqPolyRef(actual)) &&
                   ::fmpq_poly_set_str(pinned.raw(),
                                       pin.generators[i]) == 0 &&
                   ::fmpq_poly_equal(actual.raw(), pinned.raw()) != 0);
        }
#if defined(SILEX_ENABLE_PROFILING) && SILEX_ENABLE_PROFILING
        assert(hnf_scopes == 1);
#else
        assert(hnf_scopes == 0);
#endif
    }
    return 0;
}

}  // namespace

int main() {
    assert(test_prepare_cyclic_cubic() == 0);
    assert(test_prepare_unavailable() == 0);
    assert(test_grh_differentials() == 0);
    assert(test_non_galois_control() == 0);
    assert(test_perturbed_fallback() == 0);
    assert(test_proven_differentials() == 0);
    assert(test_proven_hnf_units_pinned() == 0);
    return 0;
}
