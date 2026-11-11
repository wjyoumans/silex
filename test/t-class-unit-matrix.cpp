#include <silex/class_group.hpp>
#include <silex/factor_base.hpp>
#include <silex/flint/fmpq_poly.hpp>
#include <silex/order_unit.hpp>
#include <silex/diagnostics.hpp>
#include <silex/prime_ideal.hpp>
#include <silex/sunit.hpp>
#include <silex/unit.hpp>
#include <silex/zeta.hpp>

#include "class_group/class_group_certification_internal.hpp"
#include "class_group/class_group_storage_internal.hpp"
#include "class_group/cyclotomic_galois_images_internal.hpp"
#include "class_group/relation_completion_scheduler_internal.hpp"
#include "order_unit/class_unit_transaction_internal.hpp"
#include "test_hook_access.hpp"
#include "test_support.hpp"

#include <cassert>
#include <cstddef>
#include <cstdlib>
#include <cstring>
#include <initializer_list>
#include <iostream>
#include <optional>
#include <utility>
#include <vector>

namespace {
namespace sflint = silex::flint;

void diagnostic_log_callback(void*,
                             silex::DiagnosticsModule module,
                             silex::LogLevel level,
                             const char*,
                             const char* message,
                             const char* detail) noexcept {
    std::cerr << "["
              << silex::diagnostics_module_name(module) << ":"
              << silex::log_level_name(level) << "] " << message;
    if (detail != nullptr) {
        std::cerr << ": " << detail;
    }
    std::cerr << "\n";
}

#if defined(SILEX_ENABLE_PROFILING) && SILEX_ENABLE_PROFILING
void content_removed_callback(void* user, silex::DiagnosticsModule,
                              silex::ProfileEvent event, const char*,
                              const char* label) noexcept {
    if (event == silex::ProfileEvent::event && label != nullptr &&
        std::strcmp(label, "class_group.candidate_content_removed") == 0) {
        ++*static_cast<long*>(user);
    }
}
#endif

void count_verbose_callback(void* user,
                            silex::DiagnosticsModule,
                            silex::VerboseLevel,
                            const char*,
                            const char*,
                            const char*) noexcept {
    if (user != nullptr) {
        ++*static_cast<std::size_t*>(user);
    }
}

struct OptionalFmpzSnapshot {
    bool available = false;
    sflint::Fmpz value;
};

struct OptionalArbSnapshot {
    bool available = false;
    sflint::Arb value;
};

struct FactoredElementSnapshot {
    bool defined = false;
    silex::NumberField parent;
    std::vector<silex::Element> factors;
    std::vector<slong> exponents;
};

struct PairPublicSnapshot {
    bool class_defined = false;
    bool class_parent_available = false;
    silex::Order class_parent;
    const silex::DiagnosticsContext* class_diagnostics = nullptr;
    slong analytic_finish_precision = 0;
    slong analytic_product_precision = 0;
    OptionalArbSnapshot analytic_product;

    bool factor_base_available = false;
    silex::FactorBase factor_base;
    bool factor_base_blocks_complete = false;
    std::vector<bool> factor_base_principal_available;
    std::vector<bool> factor_base_principal;
    slong generator_count = 0;

    slong relation_count = 0;
    slong relation_rank = 0;
    slong skipped_dependent_relation_count = 0;
    bool relations_available = false;
    sflint::FmpzMat relations{0, 0};
    std::vector<silex::ClassGroupRelationSource> relation_sources;
    std::vector<bool> relation_generator_available;
    std::vector<silex::Element> relation_generators;

    bool has_presentation = false;
    slong presentation_relation_count = 0;
    slong presentation_generator_count = 0;
    slong invariant_count = 0;
    slong relation_kernel_count = 0;
    sflint::FmpzMat presentation_relations{0, 0};
    std::vector<sflint::Fmpz> invariants;
    OptionalFmpzSnapshot class_order;
    sflint::FmpzMat invariant_generator_matrix{0, 0};
    std::vector<silex::FractionalIdeal> invariant_generators;

    silex::CertificationMode class_certification =
            silex::CertificationMode::unknown;
    silex::ProofState factor_base_generation_status =
            silex::ProofState::not_checked;
    silex::ProofState factor_base_generation_checked_status =
            silex::ProofState::not_checked;
    OptionalFmpzSnapshot factor_base_build_bound;
    OptionalFmpzSnapshot factor_base_generation_bound;
    OptionalFmpzSnapshot factor_base_generation_checked_bound;
    std::vector<silex::ClassGroupFactorBaseGenerationRecord>
            factor_base_generation_records;
    silex::ProofState relation_saturation_status =
            silex::ProofState::not_checked;
    std::vector<silex::ClassGroupRelationSaturationRecord>
            relation_saturation_records;
    silex::ProofState analytic_class_regulator_status =
            silex::ProofState::not_checked;
    silex::ProofState zeta_bf_status = silex::ProofState::not_checked;
    bool zeta_bf_record_available = false;
    ulong zeta_bf_cutoff = 0;
    ulong zeta_bf_max_cutoff = 0;
    slong zeta_bf_requested_precision = 0;
    slong zeta_bf_work_precision = 0;
    sflint::Arb zeta_bf_error_bound;
    silex::ProofState unit_proof_status = silex::ProofState::not_checked;
    silex::ProofState regulator_proof_status =
            silex::ProofState::not_checked;

    bool units_defined = false;
    bool units_parent_available = false;
    silex::Order units_parent;
    const silex::DiagnosticsContext* units_diagnostics = nullptr;
    bool units_set = false;
    slong free_rank = -1;
    silex::CertificationMode units_certification =
            silex::CertificationMode::unknown;
    OptionalFmpzSnapshot torsion_order;
    bool torsion_generator_available = false;
    silex::OrderElement torsion_generator;
    std::vector<FactoredElementSnapshot> free_generators;
    OptionalArbSnapshot regulator;
    std::vector<silex::OrderUnitProofRecord> unit_proof_records;
};

bool capture_factored_element(FactoredElementSnapshot& out,
                              const silex::FactoredElement& value) noexcept {
    out.defined = value.is_defined();
    if (!out.defined) {
        return true;
    }
    if (value.parent() == nullptr) {
        return false;
    }

    out.parent = *value.parent();
    out.factors.reserve(static_cast<std::size_t>(value.length()));
    out.exponents.reserve(static_cast<std::size_t>(value.length()));
    for (slong i = 0; i < value.length(); ++i) {
        const silex::Element* factor = value.factor(i);
        slong exponent = 0;
        if (factor == nullptr || factor->parent() == nullptr ||
            !value.exponent(exponent, i)) {
            return false;
        }
        silex::Element copy(*factor->parent());
        if (!copy.is_defined() || !copy.set(*factor)) {
            return false;
        }
        out.factors.emplace_back(std::move(copy));
        out.exponents.push_back(exponent);
    }
    return true;
}

bool capture_optional_bound(
        OptionalFmpzSnapshot& out,
        bool (silex::ClassGroupContext::*accessor)(sflint::FmpzRef)
                const noexcept,
        const silex::ClassGroupContext& class_group) noexcept {
    out.available = (class_group.*accessor)(sflint::FmpzRef(out.value));
    return true;
}

bool capture_pair_public_snapshot(
        PairPublicSnapshot& out,
        const silex::ClassGroupContext& class_group,
        const silex::OrderUnitGroup& units) noexcept {
    out.class_defined = class_group.is_defined();
    out.class_parent_available = class_group.parent() != nullptr;
    if (out.class_parent_available) {
        out.class_parent = *class_group.parent();
    }
    out.class_diagnostics = class_group.diagnostics();
    out.analytic_finish_precision =
            class_group.analytic_finish_precision();
    out.analytic_product.available =
            class_group.analytic_finish_product(
                    sflint::ArbRef(out.analytic_product.value),
                    out.analytic_product_precision);

    out.factor_base_available = class_group.has_factor_base();
    const silex::FactorBase* factor_base = class_group.factor_base();
    if (out.factor_base_available) {
        if (factor_base == nullptr || !out.factor_base.set(*factor_base)) {
            return false;
        }
        out.factor_base_blocks_complete =
                factor_base->rational_prime_blocks_are_complete();
    } else if (factor_base != nullptr) {
        return false;
    }

    out.generator_count = class_group.generator_count();
    out.factor_base_principal_available.reserve(
            static_cast<std::size_t>(out.generator_count));
    out.factor_base_principal.reserve(
            static_cast<std::size_t>(out.generator_count));
    for (slong i = 0; i < out.generator_count; ++i) {
        bool principal = false;
        const bool available =
                class_group.factor_base_prime_is_principal(principal, i);
        out.factor_base_principal_available.push_back(available);
        out.factor_base_principal.push_back(principal);
    }

    out.relation_count = class_group.relation_count();
    out.relation_rank = class_group.relation_rank();
    out.skipped_dependent_relation_count =
            class_group.skipped_dependent_relation_count();
    out.relations =
            sflint::FmpzMat(out.relation_count, out.generator_count);
    out.relations_available =
            class_group.relations(sflint::FmpzMatRef(out.relations));
    out.relation_sources.reserve(
            static_cast<std::size_t>(out.relation_count));
    out.relation_generator_available.reserve(
            static_cast<std::size_t>(out.relation_count));
    out.relation_generators.reserve(
            static_cast<std::size_t>(out.relation_count));
    for (slong i = 0; i < out.relation_count; ++i) {
        silex::ClassGroupRelationSource source =
                silex::ClassGroupRelationSource::Unknown;
        if (!class_group.relation_source(source, i)) {
            return false;
        }
        out.relation_sources.push_back(source);

        const silex::Element* generator =
                class_group.relation_generator_at(i);
        const bool available = generator != nullptr &&
                generator->parent() != nullptr;
        out.relation_generator_available.push_back(available);
        if (!available) {
            out.relation_generators.emplace_back();
            continue;
        }
        silex::Element copy(*generator->parent());
        if (!copy.is_defined() || !copy.set(*generator)) {
            return false;
        }
        out.relation_generators.emplace_back(std::move(copy));
    }

    out.has_presentation = class_group.has_presentation();
    silex::FiniteAbelianGroup presentation;
    const bool presentation_available =
            class_group.presentation(presentation);
    if (presentation_available != out.has_presentation) {
        return false;
    }
    if (presentation_available) {
        out.presentation_relation_count = presentation.relation_count();
        out.presentation_generator_count = presentation.generator_count();
        out.invariant_count = presentation.invariant_count();
        out.relation_kernel_count = presentation.relation_kernel_count();

        out.presentation_relations = sflint::FmpzMat(
                out.presentation_relation_count,
                out.presentation_generator_count);
        out.invariant_generator_matrix = sflint::FmpzMat(
                out.invariant_count, out.presentation_generator_count);
        if (!presentation.relations(
                    sflint::FmpzMatRef(out.presentation_relations)) ||
            !presentation.invariant_generator_matrix(
                    sflint::FmpzMatRef(out.invariant_generator_matrix))) {
            return false;
        }

        out.invariants.reserve(static_cast<std::size_t>(out.invariant_count));
        out.invariant_generators.reserve(
                static_cast<std::size_t>(out.invariant_count));
        for (slong i = 0; i < out.invariant_count; ++i) {
            sflint::Fmpz invariant;
            if (!presentation.invariant(sflint::FmpzRef(invariant), i) ||
                class_group.parent() == nullptr ||
                class_group.parent()->parent() == nullptr) {
                return false;
            }
            out.invariants.emplace_back(std::move(invariant));

            silex::FractionalIdeal generator(*class_group.parent());
            if (!generator.is_defined() ||
                !class_group.invariant_generator(generator, i)) {
                return false;
            }
            out.invariant_generators.emplace_back(std::move(generator));
        }
        out.class_order.available =
                presentation.order(sflint::FmpzRef(out.class_order.value));
        if (!out.class_order.available) {
            return false;
        }
    }

    out.class_certification = class_group.certification_status();
    out.factor_base_generation_status =
            class_group.factor_base_generation_status();
    out.factor_base_generation_checked_status =
            class_group.factor_base_generation_checked_status();
    capture_optional_bound(
            out.factor_base_build_bound,
            &silex::ClassGroupContext::factor_base_build_bound,
            class_group);
    capture_optional_bound(
            out.factor_base_generation_bound,
            &silex::ClassGroupContext::factor_base_generation_bound,
            class_group);
    capture_optional_bound(
            out.factor_base_generation_checked_bound,
            &silex::ClassGroupContext::factor_base_generation_checked_bound,
            class_group);

    const slong factor_base_record_count =
            class_group.factor_base_generation_record_count();
    if (factor_base_record_count < 0) {
        return false;
    }
    out.factor_base_generation_records.reserve(
            static_cast<std::size_t>(factor_base_record_count));
    for (slong i = 0; i < factor_base_record_count; ++i) {
        auto record = class_group.factor_base_generation_record(i);
        if (!record.has_value()) {
            return false;
        }
        out.factor_base_generation_records.emplace_back(
                std::move(*record));
    }

    out.relation_saturation_status =
            class_group.relation_saturation_status();
    const slong saturation_record_count =
            class_group.relation_saturation_record_count();
    if (saturation_record_count < 0) {
        return false;
    }
    out.relation_saturation_records.reserve(
            static_cast<std::size_t>(saturation_record_count));
    for (slong i = 0; i < saturation_record_count; ++i) {
        auto record = class_group.relation_saturation_record(i);
        if (!record.has_value()) {
            return false;
        }
        out.relation_saturation_records.emplace_back(std::move(*record));
    }

    out.analytic_class_regulator_status =
            class_group.analytic_class_regulator_status();
    out.zeta_bf_status = class_group.zeta_bf_proof_status();
    out.zeta_bf_record_available = class_group.zeta_bf_proof_record(
            out.zeta_bf_cutoff, out.zeta_bf_max_cutoff,
            out.zeta_bf_requested_precision, out.zeta_bf_work_precision,
            sflint::ArbRef(out.zeta_bf_error_bound));
    out.unit_proof_status = class_group.unit_proof_status();
    out.regulator_proof_status = class_group.regulator_proof_status();

    out.units_defined = units.is_defined();
    out.units_parent_available = units.parent() != nullptr;
    if (out.units_parent_available) {
        out.units_parent = *units.parent();
    }
    out.units_diagnostics = units.diagnostics();
    out.units_set = units.is_set();
    out.free_rank = units.free_rank();
    out.units_certification = units.certification_status();
    out.torsion_order.available =
            units.torsion_order(sflint::FmpzRef(out.torsion_order.value));
    out.regulator.available =
            units.regulator(sflint::ArbRef(out.regulator.value));

    if (out.units_parent_available) {
        silex::OrderElement torsion(*units.parent());
        out.torsion_generator_available = units.torsion_generator(torsion);
        if (out.torsion_generator_available) {
            out.torsion_generator = std::move(torsion);
        }
    }

    if (out.free_rank >= 0) {
        if (units.parent() == nullptr || units.parent()->parent() == nullptr) {
            return false;
        }
        out.free_generators.reserve(
                static_cast<std::size_t>(out.free_rank));
        for (slong i = 0; i < out.free_rank; ++i) {
            silex::FactoredElement generator(*units.parent()->parent());
            FactoredElementSnapshot snapshot;
            if (!generator.is_defined() ||
                !units.free_generator(generator, i) ||
                !capture_factored_element(snapshot, generator)) {
                return false;
            }
            out.free_generators.emplace_back(std::move(snapshot));
        }
    }

    const slong unit_record_count = units.unit_proof_record_count();
    if (unit_record_count < 0) {
        return false;
    }
    out.unit_proof_records.reserve(
            static_cast<std::size_t>(unit_record_count));
    for (slong i = 0; i < unit_record_count; ++i) {
        auto record = units.unit_proof_record(i);
        if (!record.has_value()) {
            return false;
        }
        out.unit_proof_records.emplace_back(std::move(*record));
    }
    return true;
}

bool same_fmpz(const sflint::Fmpz& left,
               const sflint::Fmpz& right) noexcept {
    return sflint::fmpz_equal(sflint::FmpzConstRef(left),
                              sflint::FmpzConstRef(right));
}

bool same_optional_fmpz(const OptionalFmpzSnapshot& left,
                        const OptionalFmpzSnapshot& right) noexcept {
    return left.available == right.available &&
           (!left.available || same_fmpz(left.value, right.value));
}

bool same_arb(const sflint::Arb& left,
              const sflint::Arb& right) noexcept {
    return ::arb_equal(left.raw(), right.raw()) != 0;
}

bool same_optional_arb(const OptionalArbSnapshot& left,
                       const OptionalArbSnapshot& right) noexcept {
    return left.available == right.available &&
           (!left.available || same_arb(left.value, right.value));
}

bool same_matrix(const sflint::FmpzMat& left,
                 const sflint::FmpzMat& right) noexcept {
    return sflint::fmpz_mat_equal(sflint::FmpzMatConstRef(left),
                                  sflint::FmpzMatConstRef(right));
}

bool same_elements(const std::vector<bool>& left_available,
                   const std::vector<silex::Element>& left,
                   const std::vector<bool>& right_available,
                   const std::vector<silex::Element>& right) noexcept {
    if (left_available != right_available || left.size() != right.size() ||
        left_available.size() != left.size()) {
        return false;
    }
    for (std::size_t i = 0; i < left.size(); ++i) {
        if (left_available[i] && !left[i].equal(right[i])) {
            return false;
        }
    }
    return true;
}

bool same_factored_element(const FactoredElementSnapshot& left,
                           const FactoredElementSnapshot& right) noexcept {
    if (left.defined != right.defined ||
        left.factors.size() != right.factors.size() ||
        left.exponents != right.exponents) {
        return false;
    }
    if (!left.defined) {
        return true;
    }
    if (!left.parent.has_same_data(right.parent)) {
        return false;
    }
    for (std::size_t i = 0; i < left.factors.size(); ++i) {
        if (!left.factors[i].equal(right.factors[i])) {
            return false;
        }
    }
    return true;
}

bool same_fmpz_vector(const std::vector<sflint::Fmpz>& left,
                      const std::vector<sflint::Fmpz>& right) noexcept {
    if (left.size() != right.size()) {
        return false;
    }
    for (std::size_t i = 0; i < left.size(); ++i) {
        if (!same_fmpz(left[i], right[i])) {
            return false;
        }
    }
    return true;
}

bool same_invariant_generators(
        const std::vector<silex::FractionalIdeal>& left,
        const std::vector<silex::FractionalIdeal>& right) noexcept {
    if (left.size() != right.size()) {
        return false;
    }
    for (std::size_t i = 0; i < left.size(); ++i) {
        if (!left[i].equal(right[i])) {
            return false;
        }
    }
    return true;
}

bool same_factor_base_generation_records(
        const std::vector<silex::ClassGroupFactorBaseGenerationRecord>& left,
        const std::vector<silex::ClassGroupFactorBaseGenerationRecord>& right)
        noexcept {
    if (left.size() != right.size()) {
        return false;
    }
    for (std::size_t i = 0; i < left.size(); ++i) {
        if (!same_fmpz(left[i].p, right[i].p) ||
            left[i].status != right[i].status) {
            return false;
        }
    }
    return true;
}

bool same_saturation_records(
        const std::vector<silex::ClassGroupRelationSaturationRecord>& left,
        const std::vector<silex::ClassGroupRelationSaturationRecord>& right)
        noexcept {
    if (left.size() != right.size()) {
        return false;
    }
    for (std::size_t i = 0; i < left.size(); ++i) {
        if (!same_fmpz(left[i].ell, right[i].ell) ||
            left[i].status != right[i].status) {
            return false;
        }
    }
    return true;
}

bool same_unit_proof_records(
        const std::vector<silex::OrderUnitProofRecord>& left,
        const std::vector<silex::OrderUnitProofRecord>& right) noexcept {
    if (left.size() != right.size()) {
        return false;
    }
    for (std::size_t i = 0; i < left.size(); ++i) {
        if (!same_fmpz(left[i].ell, right[i].ell) ||
            left[i].status != right[i].status ||
            !same_fmpz(left[i].aux_prime_bound,
                       right[i].aux_prime_bound) ||
            left[i].local_primes != right[i].local_primes ||
            left[i].changed != right[i].changed) {
            return false;
        }
    }
    return true;
}

bool same_pair_public_snapshot(const PairPublicSnapshot& left,
                               const PairPublicSnapshot& right) noexcept {
    if (left.class_defined != right.class_defined ||
        left.class_parent_available != right.class_parent_available ||
        (left.class_parent_available &&
         !left.class_parent.has_same_data(right.class_parent)) ||
        left.class_diagnostics != right.class_diagnostics ||
        left.analytic_finish_precision != right.analytic_finish_precision ||
        left.analytic_product_precision != right.analytic_product_precision ||
        !same_optional_arb(left.analytic_product,
                           right.analytic_product) ||
        left.factor_base_available != right.factor_base_available ||
        (left.factor_base_available &&
         !left.factor_base.equal(right.factor_base)) ||
        left.factor_base_blocks_complete !=
                right.factor_base_blocks_complete ||
        left.factor_base_principal_available !=
                right.factor_base_principal_available ||
        left.factor_base_principal != right.factor_base_principal ||
        left.generator_count != right.generator_count ||
        left.relation_count != right.relation_count ||
        left.relation_rank != right.relation_rank ||
        left.skipped_dependent_relation_count !=
                right.skipped_dependent_relation_count ||
        left.relations_available != right.relations_available ||
        (left.relations_available &&
         !same_matrix(left.relations, right.relations)) ||
        left.relation_sources != right.relation_sources ||
        !same_elements(left.relation_generator_available,
                       left.relation_generators,
                       right.relation_generator_available,
                       right.relation_generators) ||
        left.has_presentation != right.has_presentation ||
        left.presentation_relation_count !=
                right.presentation_relation_count ||
        left.presentation_generator_count !=
                right.presentation_generator_count ||
        left.invariant_count != right.invariant_count ||
        left.relation_kernel_count != right.relation_kernel_count ||
        !same_matrix(left.presentation_relations,
                     right.presentation_relations) ||
        !same_fmpz_vector(left.invariants, right.invariants) ||
        !same_optional_fmpz(left.class_order, right.class_order) ||
        !same_matrix(left.invariant_generator_matrix,
                     right.invariant_generator_matrix) ||
        !same_invariant_generators(left.invariant_generators,
                                   right.invariant_generators) ||
        left.class_certification != right.class_certification ||
        left.factor_base_generation_status !=
                right.factor_base_generation_status ||
        left.factor_base_generation_checked_status !=
                right.factor_base_generation_checked_status ||
        !same_optional_fmpz(left.factor_base_build_bound,
                            right.factor_base_build_bound) ||
        !same_optional_fmpz(left.factor_base_generation_bound,
                            right.factor_base_generation_bound) ||
        !same_optional_fmpz(left.factor_base_generation_checked_bound,
                            right.factor_base_generation_checked_bound) ||
        !same_factor_base_generation_records(
                left.factor_base_generation_records,
                right.factor_base_generation_records) ||
        left.relation_saturation_status !=
                right.relation_saturation_status ||
        !same_saturation_records(left.relation_saturation_records,
                                 right.relation_saturation_records) ||
        left.analytic_class_regulator_status !=
                right.analytic_class_regulator_status ||
        left.zeta_bf_status != right.zeta_bf_status ||
        left.zeta_bf_record_available != right.zeta_bf_record_available ||
        (left.zeta_bf_record_available &&
         (left.zeta_bf_cutoff != right.zeta_bf_cutoff ||
          left.zeta_bf_max_cutoff != right.zeta_bf_max_cutoff ||
          left.zeta_bf_requested_precision !=
                  right.zeta_bf_requested_precision ||
          left.zeta_bf_work_precision != right.zeta_bf_work_precision ||
          !same_arb(left.zeta_bf_error_bound,
                    right.zeta_bf_error_bound))) ||
        left.unit_proof_status != right.unit_proof_status ||
        left.regulator_proof_status != right.regulator_proof_status ||
        left.units_defined != right.units_defined ||
        left.units_parent_available != right.units_parent_available ||
        (left.units_parent_available &&
         !left.units_parent.has_same_data(right.units_parent)) ||
        left.units_diagnostics != right.units_diagnostics ||
        left.units_set != right.units_set ||
        left.free_rank != right.free_rank ||
        left.units_certification != right.units_certification ||
        !same_optional_fmpz(left.torsion_order, right.torsion_order) ||
        left.torsion_generator_available !=
                right.torsion_generator_available ||
        (left.torsion_generator_available &&
         !left.torsion_generator.equal(right.torsion_generator)) ||
        left.free_generators.size() != right.free_generators.size() ||
        !same_optional_arb(left.regulator, right.regulator) ||
        !same_unit_proof_records(left.unit_proof_records,
                                 right.unit_proof_records)) {
        return false;
    }
    for (std::size_t i = 0; i < left.free_generators.size(); ++i) {
        if (!same_factored_element(left.free_generators[i],
                                   right.free_generators[i])) {
            return false;
        }
    }
    return true;
}

bool snapshot_is_wholly_unset(const PairPublicSnapshot& snapshot) noexcept {
    return !snapshot.class_defined && !snapshot.class_parent_available &&
           snapshot.class_diagnostics == nullptr &&
           snapshot.analytic_finish_precision == 0 &&
           !snapshot.analytic_product.available &&
           snapshot.analytic_product_precision == 0 &&
           !snapshot.factor_base_available &&
           !snapshot.factor_base_blocks_complete &&
           snapshot.factor_base_principal_available.empty() &&
           snapshot.factor_base_principal.empty() &&
           snapshot.generator_count == 0 && snapshot.relation_count == 0 &&
           snapshot.relation_rank == 0 &&
           snapshot.skipped_dependent_relation_count == 0 &&
           !snapshot.relations_available && snapshot.relation_sources.empty() &&
           snapshot.relation_generator_available.empty() &&
           snapshot.relation_generators.empty() &&
           !snapshot.has_presentation &&
           snapshot.presentation_relation_count == 0 &&
           snapshot.presentation_generator_count == 0 &&
           snapshot.invariant_count == 0 &&
           snapshot.relation_kernel_count == 0 &&
           snapshot.invariants.empty() && !snapshot.class_order.available &&
           snapshot.invariant_generators.empty() &&
           snapshot.class_certification ==
                   silex::CertificationMode::unknown &&
           snapshot.factor_base_generation_status ==
                   silex::ProofState::not_checked &&
           snapshot.factor_base_generation_checked_status ==
                   silex::ProofState::not_checked &&
           !snapshot.factor_base_build_bound.available &&
           !snapshot.factor_base_generation_bound.available &&
           !snapshot.factor_base_generation_checked_bound.available &&
           snapshot.factor_base_generation_records.empty() &&
           snapshot.relation_saturation_status ==
                   silex::ProofState::not_checked &&
           snapshot.relation_saturation_records.empty() &&
           snapshot.analytic_class_regulator_status ==
                   silex::ProofState::not_checked &&
           snapshot.zeta_bf_status == silex::ProofState::not_checked &&
           !snapshot.zeta_bf_record_available &&
           snapshot.unit_proof_status == silex::ProofState::not_checked &&
           snapshot.regulator_proof_status ==
                   silex::ProofState::not_checked &&
           !snapshot.units_defined && !snapshot.units_parent_available &&
           snapshot.units_diagnostics == nullptr && !snapshot.units_set &&
           snapshot.free_rank == -1 &&
           snapshot.units_certification ==
                   silex::CertificationMode::unknown &&
           !snapshot.torsion_order.available &&
           !snapshot.torsion_generator_available &&
           snapshot.free_generators.empty() && !snapshot.regulator.available &&
           snapshot.unit_proof_records.empty();
}

struct FieldSetup {
    silex::NumberField field;
    silex::Order equation_order;
    silex::Order maximal_order;
};

bool set_monic_polynomial(sflint::FmpqPoly& out,
                          const slong* coefficients,
                          slong degree) noexcept {
    if (coefficients == nullptr || degree < 1) {
        return false;
    }

    sflint::fmpq_poly_zero(out);
    sflint::fmpq_poly_set_coeff_si(out, degree, 1);
    for (slong i = 0; i < degree; ++i) {
        if (coefficients[i] != 0) {
            sflint::fmpq_poly_set_coeff_si(out, i, coefficients[i]);
        }
    }
    return true;
}

FieldSetup setup_from_coefficients(const slong* coefficients,
                                   slong degree) noexcept {
    sflint::FmpqPoly polynomial;
    assert(set_monic_polynomial(polynomial, coefficients, degree));

    FieldSetup setup;
    setup.field = silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(polynomial));
    setup.equation_order = silex::test::equation_order(setup.field);
    setup.maximal_order = silex::Order(setup.field);
    assert(setup.maximal_order.maximal_order(setup.equation_order));
    assert(setup.maximal_order.is_maximal());
    return setup;
}

bool configure_matrix_options(silex::ClassGroupComputeOptions& options,
                              sflint::Fmpz& factor_base_bound,
                              const silex::Order& order,
                              silex::CertificationMode requested)
        noexcept {
    options = silex::ClassGroupComputeOptions{};
    if (!silex::factor_base_class_group_bound(
                sflint::FmpzRef(factor_base_bound), order)) {
        return false;
    }
    if (sflint::fmpz_cmp_ui(sflint::FmpzConstRef(factor_base_bound), 2) < 0) {
        sflint::fmpz_set_ui(sflint::FmpzRef(factor_base_bound), 2);
    }

    if (order.degree() >= 3) {
        options.max_candidates = 5000;
        options.max_relations = order.degree() >= 5 ? 1000 : 500;
    }
    options.requested_certification = requested;
    options.zeta_bf_max_cutoff = 20000;
    return true;
}

bool configure_candidate_options(
        silex::ClassGroupCandidateOptions& options,
        sflint::Fmpz& factor_base_bound,
        const silex::Order& order) noexcept {
    options = silex::ClassGroupCandidateOptions{};
    // The candidate fixtures below were built on a factor base of the
    // former generation-bound size; keep it so that each one exercises the
    // same candidate (including the incomplete candidates of the boundary
    // rows).
    if (!silex::test::former_generation_bound(factor_base_bound, order)) {
        return false;
    }
    if (sflint::fmpz_cmp_ui(sflint::FmpzConstRef(factor_base_bound), 2) < 0) {
        sflint::fmpz_set_ui(sflint::FmpzRef(factor_base_bound), 2);
    }
    if (order.degree() >= 3) {
        options.max_candidates = 5000;
        options.max_relations = order.degree() >= 5 ? 1000 : 500;
    }
    return true;
}

bool check_class_group_candidate(const char* name,
                                 const FieldSetup& setup,
                                 slong expected_candidate_order,
                                 slong min_relations) noexcept {
    sflint::Fmpz factor_base_bound;
    silex::ClassGroupCandidateOptions options;
    if (!configure_candidate_options(
                options, factor_base_bound, setup.maximal_order)) {
        std::cerr << name << ": options unavailable\n";
        return false;
    }

    silex::ClassGroupContext context;
    if (!context.compute_candidate(setup.maximal_order,
                                   sflint::FmpzConstRef(factor_base_bound),
                                   options)) {
        std::cerr << name << ": class group computation failed\n";
        return false;
    }
    if (!context.has_presentation()) {
        std::cerr << name << ": missing presentation\n";
        return false;
    }
    if (context.relation_count() < min_relations) {
        std::cerr << name << ": too few relations\n";
        return false;
    }

    sflint::Fmpz class_order;
    if (!context.order(sflint::FmpzRef(class_order)) ||
        !sflint::fmpz_equal_si(sflint::FmpzConstRef(class_order),
                               expected_candidate_order)) {
        std::cerr << name << ": unexpected class order "
                  << sflint::fmpz_get_si(
                             sflint::FmpzConstRef(class_order))
                  << " (expected " << expected_candidate_order << ")\n";
        return false;
    }
    return true;
}

bool order_element_has_exact_order(const silex::OrderElement& generator,
                                   slong expected_order) noexcept {
    const silex::Order* const order = generator.parent();
    if (order == nullptr || order->parent() == nullptr ||
        expected_order <= 0) {
        return false;
    }

    silex::Element value(*order->parent());
    silex::Element power(*order->parent());
    if (!value.is_defined() || !power.is_defined() ||
        !generator.get_element(value)) {
        return false;
    }
    for (slong exponent = 1; exponent <= expected_order; ++exponent) {
        sflint::Fmpz exponent_value;
        sflint::fmpz_set_si(sflint::FmpzRef(exponent_value), exponent);
        if (!power.pow_fmpz(
                    value, sflint::FmpzConstRef(exponent_value)) ||
            (exponent < expected_order && power.equal_si(1))) {
            return false;
        }
    }
    return power.equal_si(1);
}

bool check_class_ideal_witnesses(
        const silex::ClassGroupContext& group,
        const FieldSetup& setup) noexcept {
    const slong count = group.invariant_count();
    sflint::FmpzMat coordinates(1, count);
    for (slong i = 0; i < count; ++i) {
        sflint::Fmpz invariant;
        silex::FractionalIdeal generator(setup.maximal_order);
        silex::FractionalIdeal power(setup.maximal_order);
        silex::FractionalIdeal principal(setup.maximal_order);
        silex::FactoredElement witness(setup.field);
        silex::Element expanded(setup.field);
        if (!group.invariant(sflint::FmpzRef(invariant), i) ||
            !group.invariant_generator(generator, i) ||
            !silex::same_order_parent(generator.parent(),
                                       &setup.maximal_order) ||
            !group.invariant_generator_power_witness(witness, i) ||
            witness.parent() == nullptr ||
            !witness.parent()->has_same_data(setup.field) ||
            !witness.evaluate(expanded) ||
            !principal.set_principal(expanded) ||
            !power.pow_fmpz(generator, sflint::FmpzConstRef(invariant)) ||
            !principal.equal(power) ||
            !group.ideal_class_coordinates(
                    sflint::FmpzMatRef(coordinates), generator)) {
            return false;
        }
        for (slong j = 0; j < count; ++j) {
            if (!sflint::fmpz_equal_si(
                        sflint::fmpz_mat_entry(coordinates, 0, j),
                        i == j ? 1 : 0)) {
                return false;
            }
        }
    }
    return true;
}

bool check_free_unit_witnesses(const silex::OrderUnitGroup& units,
                               const FieldSetup& setup) noexcept {
    silex::FractionalIdeal one(setup.maximal_order);
    if (!one.one()) {
        return false;
    }
    for (slong i = 0; i < units.free_rank(); ++i) {
        silex::FactoredElement generator(setup.field);
        silex::Element expanded(setup.field);
        silex::FractionalIdeal principal(setup.maximal_order);
        if (!units.free_generator(generator, i) ||
            generator.parent() == nullptr ||
            !generator.parent()->has_same_data(setup.field) ||
            !generator.evaluate(expanded) ||
            !principal.set_principal(expanded) ||
            !principal.equal(one)) {
            return false;
        }
    }
    return true;
}

// An exact route (degree one, or the exact imaginary-quadratic class
// number) stores exactly one verified relation-saturation record for each
// distinct prime dividing the class order, and none when it is one.
bool exact_saturation_records_cover_order(
        const silex::ClassGroupContext& class_group,
        slong class_order) noexcept {
    if (class_order <= 0) {
        return false;
    }
    slong remaining = class_order;
    slong prime_count = 0;
    for (slong p = 2; p <= remaining; ++p) {
        if (remaining % p != 0) {
            continue;
        }
        ++prime_count;
        while (remaining % p == 0) {
            remaining /= p;
        }
    }
    if (class_group.relation_saturation_record_count() != prime_count) {
        return false;
    }
    for (slong i = 0; i < prime_count; ++i) {
        auto record = class_group.relation_saturation_record(i);
        if (!record.has_value() ||
            record->status != silex::ProofState::verified ||
            !sflint::fmpz_fits_si(sflint::FmpzConstRef(record->ell))) {
            return false;
        }
        const slong ell =
                sflint::fmpz_get_si(sflint::FmpzConstRef(record->ell));
        if (ell < 2 || class_order % ell != 0) {
            return false;
        }
        for (slong j = 0; j < i; ++j) {
            auto other = class_group.relation_saturation_record(j);
            if (!other.has_value() ||
                sflint::fmpz_equal(sflint::FmpzConstRef(other->ell),
                                   sflint::FmpzConstRef(record->ell))) {
                return false;
            }
        }
    }
    return true;
}

bool check_class_unit_pair(const char* name,
                           const FieldSetup& setup,
                           silex::CertificationMode requested,
                           slong expected_class_order,
                           slong expected_unit_rank,
                           const slong* expected_invariants = nullptr,
                           slong expected_invariant_count = -1,
                           slong expected_torsion_order = 2,
                           bool expect_exact_proof_metadata = false,
                           bool expect_honesty_checkpoint = false,
                           bool expect_saturation_first_metadata = false)
        noexcept {
    sflint::Fmpz factor_base_bound;
    silex::ClassGroupComputeOptions options;
    if (!configure_matrix_options(options, factor_base_bound,
                                  setup.maximal_order, requested)) {
        std::cerr << name << ": options unavailable\n";
        return false;
    }

    silex::DiagnosticsContext diagnostics;
    if (std::getenv("SILEX_TEST_CLASS_UNIT_LOG") != nullptr) {
        silex::diagnostics_context_init(diagnostics);
        const auto modules =
                silex::diagnostics_module_bit(
                        silex::DiagnosticsModule::class_group) |
                silex::diagnostics_module_bit(
                        silex::DiagnosticsModule::unit_group);
        silex::diagnostics_set_logging(
                diagnostics, silex::LogLevel::detail, modules,
                diagnostic_log_callback, nullptr);
        options.diagnostics = &diagnostics;
    }

    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    if (!units.compute_with_class_group(
                class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128)) {
        std::cerr << name << ": class/unit computation failed\n";
        std::cerr << name << ": partial class presentation="
                  << (class_group.has_presentation() ? 1 : 0)
                  << " relations=" << class_group.relation_count()
                  << " kernel_units="
                  << class_group.relation_kernel_unit_count()
                  << " unit_set=" << (units.is_set() ? 1 : 0)
                  << " unit_rank=" << units.free_rank() << "\n";
        return false;
    }
    if (!class_group.has_presentation()) {
        std::cerr << name << ": missing class presentation\n";
        return false;
    }
    if (!units.is_set()) {
        std::cerr << name << ": unit group unset\n";
        return false;
    }
    if (class_group.parent() == nullptr ||
        !class_group.parent()->has_same_data(setup.maximal_order) ||
        units.parent() == nullptr ||
        !units.parent()->has_same_data(setup.maximal_order)) {
        std::cerr << name << ": result parent mismatch\n";
        return false;
    }
    if (units.free_rank() != expected_unit_rank) {
        std::cerr << name << ": unexpected unit rank\n";
        return false;
    }
    if (!check_class_ideal_witnesses(class_group, setup) ||
        !check_free_unit_witnesses(units, setup)) {
        std::cerr << name << ": invalid exact ideal/unit witness\n";
        return false;
    }

    sflint::Fmpz class_order;
    if (!class_group.order(sflint::FmpzRef(class_order)) ||
        !sflint::fmpz_equal_si(sflint::FmpzConstRef(class_order),
                               expected_class_order) ||
        (expected_class_order == 1 && class_group.invariant_count() != 0)) {
        std::cerr << name << ": unexpected class order\n";
        return false;
    }
    if (expected_invariant_count >= 0) {
        if (class_group.invariant_count() != expected_invariant_count) {
            std::cerr << name << ": unexpected invariant count\n";
            return false;
        }
        for (slong i = 0; i < expected_invariant_count; ++i) {
            sflint::Fmpz invariant;
            if (expected_invariants == nullptr ||
                !class_group.invariant(sflint::FmpzRef(invariant), i) ||
                !sflint::fmpz_equal_si(
                        sflint::FmpzConstRef(invariant),
                        expected_invariants[i])) {
                std::cerr << name << ": unexpected invariant\n";
                return false;
            }
        }
    }

    if (class_group.certification_status() != requested ||
        units.certification_status() != requested) {
        std::cerr << name << ": wrong certification labels\n";
        return false;
    }
    if (requested == silex::CertificationMode::proven &&
        (class_group.factor_base_generation_status() !=
                 silex::ProofState::verified ||
         class_group.relation_saturation_status() !=
                 silex::ProofState::verified ||
         class_group.unit_proof_status() != silex::ProofState::verified ||
         class_group.regulator_proof_status() !=
                 silex::ProofState::verified)) {
        std::cerr << name << ": missing proven component receipt\n";
        return false;
    }
    // A real quadratic x^2 - d tries the saturation proof before the
    // L(1, chi) index-one test, so when it decides no analytic or BF check
    // runs and one verified ell-local record is kept per prime ell | h_cand
    // (here ell = 2 for h = 4).
    if (expect_saturation_first_metadata) {
        const std::optional<silex::ClassGroupRelationSaturationRecord>
                record = class_group.relation_saturation_record(0);
        if (class_group.analytic_class_regulator_status() !=
                    silex::ProofState::not_checked ||
            class_group.analytic_class_regulator_certification() !=
                    silex::CertificationMode::unknown ||
            class_group.zeta_bf_proof_status() !=
                    silex::ProofState::not_checked ||
            class_group.relation_saturation_record_count() != 1 ||
            !record.has_value() ||
            record->status != silex::ProofState::verified ||
            !sflint::fmpz_equal_si(sflint::FmpzConstRef(record->ell), 2)) {
            std::cerr << name << ": unexpected saturation-first metadata\n";
            return false;
        }
    }
    if (expect_honesty_checkpoint) {
        sflint::Fmpz build_bound;
        sflint::Fmpz generation_bound;
        sflint::Fmpz checked_bound;
        if (class_group.factor_base_generation_status() !=
                    silex::ProofState::verified ||
            class_group.factor_base_generation_checked_status() !=
                    silex::ProofState::verified ||
            !class_group.factor_base_build_bound(
                    sflint::FmpzRef(build_bound)) ||
            !class_group.factor_base_generation_bound(
                    sflint::FmpzRef(generation_bound)) ||
            !class_group.factor_base_generation_checked_bound(
                    sflint::FmpzRef(checked_bound)) ||
            sflint::fmpz_cmp(sflint::FmpzConstRef(build_bound),
                             sflint::FmpzConstRef(generation_bound)) >= 0 ||
            sflint::fmpz_cmp(sflint::FmpzConstRef(checked_bound),
                             sflint::FmpzConstRef(generation_bound)) < 0) {
            std::cerr << name << ": missing compact factor-base honesty "
                      << "receipt\n";
            return false;
        }
    }
    if (expected_torsion_order > 0) {
        sflint::Fmpz torsion_order;
        silex::OrderElement torsion_generator(setup.maximal_order);
        sflint::Arb regulator;
        if (!units.torsion_order(sflint::FmpzRef(torsion_order)) ||
            !sflint::fmpz_equal_si(
                    sflint::FmpzConstRef(torsion_order),
                    expected_torsion_order) ||
            !units.torsion_generator(torsion_generator) ||
            !silex::same_order_parent(torsion_generator.parent(),
                                       &setup.maximal_order) ||
            !order_element_has_exact_order(
                    torsion_generator, expected_torsion_order) ||
            !units.regulator(sflint::ArbRef(regulator)) ||
            !sflint::arb_is_finite(regulator) ||
            !sflint::arb_is_positive(regulator) ||
            (expected_unit_rank == 0 && !sflint::arb_is_one(regulator))) {
            std::cerr << name << ": unexpected torsion subgroup\n";
            return false;
        }
    }
    if (expect_exact_proof_metadata) {
        if (class_group.factor_base_generation_status() !=
                    silex::ProofState::verified ||
            class_group.relation_saturation_status() !=
                    silex::ProofState::verified ||
            class_group.analytic_class_regulator_status() !=
                    silex::ProofState::not_checked ||
            class_group.zeta_bf_proof_status() !=
                    silex::ProofState::not_checked ||
            class_group.unit_proof_status() != silex::ProofState::verified ||
            class_group.regulator_proof_status() !=
                    silex::ProofState::verified ||
            class_group.relation_source_count(
                    silex::ClassGroupRelationSource::Saturation) != 0 ||
            !exact_saturation_records_cover_order(class_group,
                                                  expected_class_order)) {
            std::cerr << name << ": unexpected exact proof metadata\n";
            return false;
        }
    }
    return true;
}

bool check_exact_edge_failure_atomicity(
        const char* name,
        const FieldSetup& setup,
        silex::CertificationMode requested) noexcept {
    sflint::Fmpz factor_base_bound;
    silex::ClassGroupComputeOptions productive_options;
    if (!configure_matrix_options(
                productive_options, factor_base_bound, setup.maximal_order,
                requested)) {
        std::cerr << name << ": options unavailable\n";
        return false;
    }

    silex::ClassGroupContext populated_class_group;
    silex::OrderUnitGroup populated_units;
    if (!populated_units.compute_with_class_group(
                populated_class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), productive_options,
                128)) {
        std::cerr << name << ": productive pair unavailable\n";
        return false;
    }
    PairPublicSnapshot populated_snapshot;
    if (!capture_pair_public_snapshot(
                populated_snapshot, populated_class_group,
                populated_units)) {
        std::cerr << name << ": productive snapshot unavailable\n";
        return false;
    }

    auto check_failure = [&](const char* suffix,
                             silex::ClassGroupComputeOptions options,
                             slong precision) noexcept {
        silex::ClassGroupContext fresh_class_group;
        silex::OrderUnitGroup fresh_units;
        PairPublicSnapshot fresh_before;
        PairPublicSnapshot fresh_after;
        if (!capture_pair_public_snapshot(
                    fresh_before, fresh_class_group, fresh_units) ||
            fresh_units.compute_with_class_group(
                    fresh_class_group, setup.maximal_order,
                    sflint::FmpzConstRef(factor_base_bound), options,
                    precision) ||
            !capture_pair_public_snapshot(
                    fresh_after, fresh_class_group, fresh_units) ||
            !snapshot_is_wholly_unset(fresh_after) ||
            !same_pair_public_snapshot(fresh_before, fresh_after)) {
            std::cerr << name << ": " << suffix
                      << " fresh atomicity mismatch\n";
            return false;
        }

        PairPublicSnapshot before;
        PairPublicSnapshot after;
        if (!capture_pair_public_snapshot(
                    before, populated_class_group, populated_units) ||
            !same_pair_public_snapshot(populated_snapshot, before) ||
            populated_units.compute_with_class_group(
                    populated_class_group, setup.maximal_order,
                    sflint::FmpzConstRef(factor_base_bound), options,
                    precision) ||
            !capture_pair_public_snapshot(
                    after, populated_class_group, populated_units) ||
            !same_pair_public_snapshot(before, after)) {
            std::cerr << name << ": " << suffix
                      << " populated atomicity mismatch\n";
            return false;
        }
        return true;
    };

    silex::ClassGroupComputeOptions exhausted_options = productive_options;
    exhausted_options.max_candidates = 0;
    exhausted_options.max_relations = 0;
    return check_failure("zero-resource", exhausted_options, 128) &&
           check_failure("invalid-precision", productive_options, 0);
}

bool check_candidate_boundary_and_proven_pair(
        const char* name,
        const FieldSetup& setup,
        slong expected_candidate_order,
        slong expected_class_order,
        slong expected_unit_rank,
        const slong* expected_invariants = nullptr,
        slong expected_invariant_count = -1,
        bool expect_honesty_checkpoint = true) noexcept {
    if (!check_class_group_candidate(
                name, setup, expected_candidate_order, 1)) {
        return false;
    }

    return check_class_unit_pair(
            name, setup, silex::CertificationMode::proven,
            expected_class_order, expected_unit_rank, expected_invariants,
            expected_invariant_count, 2, false, expect_honesty_checkpoint);
}

bool check_zero_resource_failure_atomicity(
        const char* name,
        const FieldSetup& setup,
        silex::CertificationMode requested) noexcept {
    sflint::Fmpz factor_base_bound;
    silex::ClassGroupComputeOptions options;
    if (!configure_matrix_options(
                options, factor_base_bound, setup.maximal_order, requested)) {
        std::cerr << name << ": options unavailable\n";
        return false;
    }
    options.max_candidates = 0;
    options.max_relations = 0;

    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    PairPublicSnapshot before;
    PairPublicSnapshot after;
    if (!capture_pair_public_snapshot(before, class_group, units) ||
        units.compute_with_class_group(
                class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128) ||
        !capture_pair_public_snapshot(after, class_group, units) ||
        !snapshot_is_wholly_unset(after) ||
        !same_pair_public_snapshot(before, after)) {
        std::cerr << name << ": zero-resource atomicity mismatch\n";
        return false;
    }
    return true;
}

int test_public_paired_certification_request_validation() {
    const slong cubic_disc81[] = {1, -3, 0};
    FieldSetup setup = setup_from_coefficients(cubic_disc81, 3);

    sflint::Fmpz factor_base_bound;
    silex::ClassGroupComputeOptions productive_options;
    if (!configure_matrix_options(
                productive_options, factor_base_bound, setup.maximal_order,
                silex::CertificationMode::proven)) {
        std::cerr << "paired certification validation: options unavailable\n";
        return 1;
    }

    std::size_t verbose_callback_count = 0;
    silex::DiagnosticsContext diagnostics;
    silex::diagnostics_context_init(diagnostics);
    silex::diagnostics_set_verbose(
            diagnostics, silex::VerboseLevel::trace,
            silex::diagnostics_all_modules, count_verbose_callback,
            &verbose_callback_count);
    productive_options.diagnostics = &diagnostics;

    silex::ClassGroupContext populated_class_group;
    silex::OrderUnitGroup populated_units;
    if (!populated_units.compute_with_class_group(
                populated_class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), productive_options,
                128) ||
        populated_class_group.certification_status() !=
                silex::CertificationMode::proven ||
        populated_units.certification_status() !=
                silex::CertificationMode::proven) {
        std::cerr << "paired certification validation: productive proven "
                     "pair unavailable\n";
        return 1;
    }

    PairPublicSnapshot productive_snapshot;
    if (!capture_pair_public_snapshot(
                productive_snapshot, populated_class_group,
                populated_units)) {
        std::cerr << "paired certification validation: productive snapshot "
                     "unavailable\n";
        return 1;
    }

    auto check_failed_mode = [&](const char* name,
                                 silex::CertificationMode requested,
                                 bool exhaust_resources,
                                 bool expect_verbose_activity) noexcept {
        silex::ClassGroupComputeOptions options = productive_options;
        options.requested_certification = requested;
        if (exhaust_resources) {
            options.max_candidates = 0;
            options.max_relations = 0;
        }

        silex::ClassGroupContext fresh_class_group;
        silex::OrderUnitGroup fresh_units;
        PairPublicSnapshot fresh_before;
        if (!capture_pair_public_snapshot(
                    fresh_before, fresh_class_group, fresh_units) ||
            !snapshot_is_wholly_unset(fresh_before)) {
            std::cerr << name << ": fresh pre-state is not wholly unset\n";
            return false;
        }

        verbose_callback_count = 0;
        const bool fresh_result = fresh_units.compute_with_class_group(
                fresh_class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128);
        const std::size_t fresh_callback_count = verbose_callback_count;
        PairPublicSnapshot fresh_after;
        if (fresh_result ||
            !capture_pair_public_snapshot(
                    fresh_after, fresh_class_group, fresh_units) ||
            !snapshot_is_wholly_unset(fresh_after) ||
            !same_pair_public_snapshot(fresh_before, fresh_after) ||
            (expect_verbose_activity
                     ? fresh_callback_count == 0
                     : fresh_callback_count != 0)) {
            std::cerr << name << ": fresh failure contract mismatch\n";
            return false;
        }

        PairPublicSnapshot populated_before;
        if (!capture_pair_public_snapshot(
                    populated_before, populated_class_group,
                    populated_units) ||
            !same_pair_public_snapshot(
                    productive_snapshot, populated_before)) {
            std::cerr << name << ": populated pre-state drifted\n";
            return false;
        }

        verbose_callback_count = 0;
        const bool populated_result =
                populated_units.compute_with_class_group(
                        populated_class_group, setup.maximal_order,
                        sflint::FmpzConstRef(factor_base_bound), options,
                        128);
        const std::size_t populated_callback_count = verbose_callback_count;
        PairPublicSnapshot populated_after;
        if (populated_result ||
            !capture_pair_public_snapshot(
                    populated_after, populated_class_group,
                    populated_units) ||
            !same_pair_public_snapshot(
                    populated_before, populated_after) ||
            (expect_verbose_activity
                     ? populated_callback_count == 0
                     : populated_callback_count != 0)) {
            std::cerr << name << ": populated failure contract mismatch\n";
            return false;
        }
        return true;
    };

    if (!check_failed_mode(
                "paired proven resource exhaustion",
                silex::CertificationMode::proven, true, true) ||
        !check_failed_mode(
                "paired heuristic request rejection",
                silex::CertificationMode::heuristic, false, false) ||
        !check_failed_mode(
                "paired GRH resource exhaustion",
                silex::CertificationMode::grh, true, true)) {
        return 1;
    }

    const slong imaginary_quadratic_47[] = {47, 0};
    FieldSetup grh_setup =
            setup_from_coefficients(imaginary_quadratic_47, 2);
    sflint::Fmpz grh_requested_bound;
    silex::ClassGroupComputeOptions grh_options;
    if (!configure_matrix_options(
                grh_options, grh_requested_bound, grh_setup.maximal_order,
                silex::CertificationMode::grh)) {
        std::cerr << "paired GRH computation: options unavailable\n";
        return 1;
    }
    // The imaginary quadratic form route is the default for grh requests; the
    // norm-bounded base below is the generic (LLL) route's, so the test keeps
    // that coverage through the route override, and then checks that the
    // default route publishes the form base (not the norm-bounded one).
    {
        silex::ClassGroupContext default_class_group;
        silex::OrderUnitGroup default_units;
        if (!default_units.compute_with_class_group(
                    default_class_group, grh_setup.maximal_order,
                    sflint::FmpzConstRef(grh_requested_bound), grh_options,
                    128) ||
            default_class_group.factor_base() == nullptr) {
            std::cerr << "paired GRH default route: computation failed\n";
            return 1;
        }
        sflint::Fmpz default_bound;
        silex::FactorBase norm_bounded(grh_setup.maximal_order);
        if (!default_class_group.factor_base_build_bound(
                    sflint::FmpzRef(default_bound)) ||
            !norm_bounded.build_prime_ideal_norm_bounded(
                    sflint::FmpzConstRef(default_bound)) ||
            norm_bounded.length() <= default_class_group.factor_base()
                                             ->length()) {
            std::cerr << "paired GRH default route: expected the form base, "
                         "smaller than the norm-bounded base\n";
            return 1;
        }
    }
    silex::detail::TestHookAccess::set_imaginary_quadratic_form_route(true, false);
    silex::ClassGroupContext grh_class_group;
    silex::OrderUnitGroup grh_units;
    const bool grh_generic_ok = grh_units.compute_with_class_group(
            grh_class_group, grh_setup.maximal_order,
            sflint::FmpzConstRef(grh_requested_bound), grh_options, 128);
    silex::detail::TestHookAccess::set_imaginary_quadratic_form_route(false, false);
    if (!grh_generic_ok) {
        std::cerr << "paired GRH computation: computation failed\n";
        return 1;
    }
    if (grh_class_group.certification_status() !=
                silex::CertificationMode::grh ||
        grh_units.certification_status() != silex::CertificationMode::grh) {
        std::cerr << "paired GRH computation: wrong certification labels\n";
        return 1;
    }

    sflint::Fmpz grh_class_order;
    sflint::Fmpz grh_factor_base_bound;
    const silex::FactorBase* const grh_factor_base =
            grh_class_group.factor_base();
    if (!grh_class_group.order(sflint::FmpzRef(grh_class_order)) ||
        sflint::fmpz_cmp_ui(
                sflint::FmpzConstRef(grh_class_order), 5) != 0 ||
        grh_units.free_rank() != 0 || grh_factor_base == nullptr ||
        !grh_class_group.factor_base_build_bound(
                sflint::FmpzRef(grh_factor_base_bound))) {
        std::cerr << "paired GRH computation: unexpected result data\n";
        return 1;
    }

    silex::FactorBase expected_grh_factor_base(grh_setup.maximal_order);
    if (!expected_grh_factor_base.build_prime_ideal_norm_bounded(
                sflint::FmpzConstRef(grh_factor_base_bound)) ||
        expected_grh_factor_base.length() != grh_factor_base->length()) {
        std::cerr << "paired GRH computation: factor base shape mismatch\n";
        return 1;
    }
    silex::PrimeIdeal prime(grh_setup.maximal_order);
    for (slong i = 0; i < grh_factor_base->length(); ++i) {
        if (!grh_factor_base->prime(prime, i) ||
            !expected_grh_factor_base.contains(prime)) {
            std::cerr << "paired GRH computation: factor base membership "
                         "mismatch\n";
            return 1;
        }
    }

    auto check_grh_pair = [&](const char* name,
                              const slong* coefficients,
                              slong degree,
                              ulong expected_class_order,
                              slong expected_unit_rank) noexcept {
        FieldSetup local_setup =
                setup_from_coefficients(coefficients, degree);
        sflint::Fmpz local_bound;
        silex::ClassGroupComputeOptions local_options;
        if (!configure_matrix_options(
                    local_options, local_bound, local_setup.maximal_order,
                    silex::CertificationMode::grh)) {
            std::cerr << name << ": options unavailable\n";
            return false;
        }

        silex::ClassGroupContext local_class_group;
        silex::OrderUnitGroup local_units;
        sflint::Fmpz local_class_order;
        if (!local_units.compute_with_class_group(
                    local_class_group, local_setup.maximal_order,
                    sflint::FmpzConstRef(local_bound), local_options, 128) ||
            local_class_group.certification_status() !=
                    silex::CertificationMode::grh ||
            local_units.certification_status() !=
                    silex::CertificationMode::grh ||
            !local_class_group.order(
                    sflint::FmpzRef(local_class_order)) ||
            sflint::fmpz_cmp_ui(
                    sflint::FmpzConstRef(local_class_order),
                    expected_class_order) != 0 ||
            local_units.free_rank() != expected_unit_rank) {
            std::cerr << name << ": result mismatch\n";
            return false;
        }
        return true;
    };

    const slong real_quadratic_5[] = {-5, 0};
    const slong cubic_disc_minus_23[] = {-1, -1, 0};
    if (!check_grh_pair(
                "paired GRH real quadratic", real_quadratic_5, 2, 1, 1) ||
        !check_grh_pair(
                "paired GRH cubic", cubic_disc_minus_23, 3, 1, 1)) {
        return 1;
    }
    return 0;
}

int test_public_paired_cross_order_failure_preserves_existing_outputs() {
    const slong real_quadratic_5[] = {-5, 0};
    FieldSetup populated_setup =
            setup_from_coefficients(real_quadratic_5, 2);

    sflint::Fmpz populated_factor_base_bound;
    silex::ClassGroupComputeOptions populated_options;
    if (!configure_matrix_options(
                populated_options, populated_factor_base_bound,
                populated_setup.maximal_order,
                silex::CertificationMode::proven)) {
        std::cerr << "paired cross-order atomicity: populated options "
                     "unavailable\n";
        return 1;
    }

    silex::ClassGroupContext populated_class_group;
    silex::OrderUnitGroup populated_units;
    if (!populated_units.compute_with_class_group(
                populated_class_group, populated_setup.maximal_order,
                sflint::FmpzConstRef(populated_factor_base_bound),
                populated_options, 128) ||
        populated_class_group.certification_status() !=
                silex::CertificationMode::proven ||
        populated_units.certification_status() !=
                silex::CertificationMode::proven) {
        std::cerr << "paired cross-order atomicity: populated proven pair "
                     "unavailable\n";
        return 1;
    }

    const slong populated_free_rank = populated_units.free_rank();
    const slong populated_relation_kernel_count =
            populated_class_group.relation_kernel_unit_count();
    if (populated_free_rank <= 0 ||
        populated_relation_kernel_count < populated_free_rank) {
        std::cerr << "paired cross-order atomicity: relation-kernel "
                     "witnesses unavailable\n";
        return 1;
    }

    auto capture_relation_kernel_units =
            [&](std::vector<FactoredElementSnapshot>& out) noexcept {
        const slong count =
                populated_class_group.relation_kernel_unit_count();
        if (count < 0) {
            return false;
        }
        out.clear();
        out.reserve(static_cast<std::size_t>(count));
        for (slong i = 0; i < count; ++i) {
            silex::FactoredElement witness(populated_setup.field);
            FactoredElementSnapshot snapshot;
            if (!populated_class_group.relation_kernel_unit(witness, i) ||
                !capture_factored_element(snapshot, witness)) {
                return false;
            }
            out.emplace_back(std::move(snapshot));
        }
        return true;
    };

    std::vector<FactoredElementSnapshot> relation_kernel_units_before;
    if (!capture_relation_kernel_units(relation_kernel_units_before)) {
        std::cerr << "paired cross-order atomicity: witness baseline "
                     "unavailable\n";
        return 1;
    }

    PairPublicSnapshot populated_before;
    if (!capture_pair_public_snapshot(
                populated_before, populated_class_group, populated_units)) {
        std::cerr << "paired cross-order atomicity: populated snapshot "
                     "unavailable\n";
        return 1;
    }

    const slong cubic_disc81[] = {1, -3, 0};
    FieldSetup attempted_setup = setup_from_coefficients(cubic_disc81, 3);
    const silex::Order* class_parent = populated_class_group.parent();
    const silex::Order* units_parent = populated_units.parent();
    if (class_parent == nullptr || units_parent == nullptr ||
        !class_parent->has_same_data(populated_setup.maximal_order) ||
        !units_parent->has_same_data(populated_setup.maximal_order) ||
        class_parent->has_same_data(attempted_setup.maximal_order) ||
        units_parent->has_same_data(attempted_setup.maximal_order)) {
        std::cerr << "paired cross-order atomicity: order identities "
                     "not distinct\n";
        return 1;
    }

    sflint::Fmpz attempted_factor_base_bound;
    silex::ClassGroupComputeOptions attempted_options;
    if (!configure_matrix_options(
                attempted_options, attempted_factor_base_bound,
                attempted_setup.maximal_order,
                silex::CertificationMode::proven)) {
        std::cerr << "paired cross-order atomicity: attempted options "
                     "unavailable\n";
        return 1;
    }
    attempted_options.max_candidates = 0;
    attempted_options.max_relations = 0;

    std::size_t verbose_callback_count = 0;
    silex::DiagnosticsContext diagnostics;
    silex::diagnostics_context_init(diagnostics);
    silex::diagnostics_set_verbose(
            diagnostics, silex::VerboseLevel::trace,
            silex::diagnostics_all_modules, count_verbose_callback,
            &verbose_callback_count);
    attempted_options.diagnostics = &diagnostics;

    verbose_callback_count = 0;
    const bool attempted_result = populated_units.compute_with_class_group(
            populated_class_group, attempted_setup.maximal_order,
            sflint::FmpzConstRef(attempted_factor_base_bound),
            attempted_options, 128);
    const std::size_t attempted_callback_count = verbose_callback_count;
    if (attempted_result || attempted_callback_count == 0) {
        std::cerr << "paired cross-order atomicity: attempted call did not "
                     "fail after observable work\n";
        return 1;
    }

    PairPublicSnapshot populated_after;
    if (!capture_pair_public_snapshot(
                populated_after, populated_class_group, populated_units)) {
        std::cerr << "paired cross-order atomicity: post-failure snapshot "
                     "unavailable\n";
        return 1;
    }

    std::vector<FactoredElementSnapshot> relation_kernel_units_after;
    if (!capture_relation_kernel_units(relation_kernel_units_after) ||
        !same_pair_public_snapshot(populated_before, populated_after) ||
        relation_kernel_units_before.size() !=
                relation_kernel_units_after.size()) {
        std::cerr << "paired cross-order atomicity: populated state "
                     "changed\n";
        return 1;
    }
    for (std::size_t i = 0; i < relation_kernel_units_before.size(); ++i) {
        if (!same_factored_element(relation_kernel_units_before[i],
                                   relation_kernel_units_after[i])) {
            std::cerr << "paired cross-order atomicity: relation-kernel "
                         "witness changed\n";
            return 1;
        }
    }
    return 0;
}

int test_stable_class_group_rows() {
    const slong quartic[] = {2, 0, -1, -1};
    const slong sextic[] = {-1, -1, 0, 0, 0, 0};

    FieldSetup quartic_setup = setup_from_coefficients(quartic, 4);
    if (!check_class_group_candidate("quartic class group", quartic_setup, 1,
                                     9)) {
        return 1;
    }

    FieldSetup sextic_setup = setup_from_coefficients(sextic, 6);
    if (!check_class_group_candidate("sextic class group", sextic_setup, 1,
                                     10)) {
        return 1;
    }
    return 0;
}

// The proven finish's relation-subset check (apply_analytic_finish_check)
// takes the regulator of the units of a subset of the relations, a multiple
// k R of the full regulator R.  On x^2 - x - 2500000001 (discriminant
// 10000000005) the subset of 12 extra relations has k = 1, the subset check
// finishes the relation search, and the published class group, regulator
// and units are those of the full check alone.
int test_analytic_finish_subset_matches_full_check() {
    namespace detail = silex::detail;
    using Hooks = detail::TestHookAccess;
    const slong coefficients[] = {-2500000001, -1};
    FieldSetup setup = setup_from_coefficients(coefficients, 2);
    sflint::Fmpz factor_base_bound;
    silex::ClassGroupComputeOptions options;
    if (!configure_matrix_options(options, factor_base_bound,
                                  setup.maximal_order,
                                  silex::CertificationMode::proven)) {
        std::cerr << "finish subset: options unavailable\n";
        return 1;
    }

    PairPublicSnapshot snapshots[2];
    slong finished[2] = {0, 0};
    for (int subset = 0; subset < 2; ++subset) {
        Hooks::set_analytic_finish_subset_disabled(subset == 0);
        Hooks::analytic_finish_subset_counts_reset();
        silex::ClassGroupContext class_group;
        silex::OrderUnitGroup units;
        detail::ClassUnitTransactionReport audit;
        const bool published = detail::compute_class_unit_transaction(
                units, class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128, audit);
        finished[subset] = Hooks::analytic_finish_subset_count(true);
        const slong fallback = Hooks::analytic_finish_subset_count(false);
        Hooks::set_analytic_finish_subset_disabled(false);
        if (!published || !audit.final_result_published ||
            class_group.certification_status() !=
                    silex::CertificationMode::proven ||
            units.certification_status() !=
                    silex::CertificationMode::proven ||
            !capture_pair_public_snapshot(snapshots[subset], class_group,
                                          units)) {
            std::cerr << "finish subset: proven transaction failed\n";
            return 1;
        }
        if (subset == 0 && (finished[0] != 0 || fallback != 0)) {
            std::cerr << "finish subset: disabled subset check ran\n";
            return 1;
        }
    }
    if (finished[1] != 1) {
        std::cerr << "finish subset: subset check did not finish\n";
        return 1;
    }
    if (!same_pair_public_snapshot(snapshots[0], snapshots[1])) {
        std::cerr << "finish subset: outputs differ from the full check\n";
        return 1;
    }
    return 0;
}

// A subset with one extra relation spans units of index k > 1 in the
// relation units here: its quotient is k times the full one, a defect,
// so the check falls back to the full kernel, which finishes.
int test_analytic_finish_subset_index_falls_back() {
    namespace detail = silex::detail;
    namespace rs = silex::detail::relation_search;
    using Hooks = detail::TestHookAccess;
    const slong coefficients[] = {-2500000001, -1};
    FieldSetup setup = setup_from_coefficients(coefficients, 2);
    sflint::Fmpz factor_base_bound;
    silex::ClassGroupComputeOptions options;
    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    detail::ClassUnitTransactionReport audit;
    if (!configure_matrix_options(options, factor_base_bound,
                                  setup.maximal_order,
                                  silex::CertificationMode::proven) ||
        !detail::compute_class_unit_transaction(
                units, class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128,
                audit)) {
        std::cerr << "finish subset fallback: proven transaction failed\n";
        return 1;
    }

    rs::RelationSearchControlState route_state;
    const slong precision = route_state.analytic_finish_precision;
    sflint::Arb full_quotient;
    sflint::Arb small_quotient;
    const int full = Hooks::analytic_finish_subset_check(
            full_quotient, class_group, route_state, setup.maximal_order,
            precision, 12);
    const int small = Hooks::analytic_finish_subset_check(
            small_quotient, class_group, route_state, setup.maximal_order,
            precision, 1);
    // k = 4: the one-extra-row subset quotient is four times the full one.
    sflint::Arb ratio;
    sflint::Arb four;
    ::arb_div(ratio.raw(), small_quotient.raw(), full_quotient.raw(),
              precision);
    ::arb_set_si(four.raw(), 4);
    if (full != 1 || small != 2 || ::arb_overlaps(ratio.raw(), four.raw()) == 0) {
        std::cerr << "finish subset fallback: unexpected subset quotients\n";
        return 1;
    }

    Hooks::analytic_finish_subset_counts_reset();
    rs::RelationSearchControlState check_state;
    bool goal_reached = true;
    const detail::ClassGroupRelationOptions relation_options;
    if (Hooks::analytic_finish_check_with_subset(
                class_group, check_state, goal_reached, setup.maximal_order,
                relation_options,
                detail::class_group_finish_workspace(class_group), 1) !=
                rs::AnalyticFinishDecision::finished ||
        Hooks::analytic_finish_subset_count(true) != 0 ||
        Hooks::analytic_finish_subset_count(false) != 1) {
        std::cerr << "finish subset fallback: no full-check fallback\n";
        return 1;
    }
    return 0;
}

// grh computations never run the relation-subset check: neither a grh
// transaction nor a finish check with grh relation options outside a
// proven transaction records a subset check, while the same check with
// proven relation options does.
int test_analytic_finish_subset_grh_gated_off() {
    namespace detail = silex::detail;
    namespace rs = silex::detail::relation_search;
    using Hooks = detail::TestHookAccess;
    const slong coefficients[] = {-2500000001, -1};
    FieldSetup setup = setup_from_coefficients(coefficients, 2);
    sflint::Fmpz factor_base_bound;
    silex::ClassGroupComputeOptions options;
    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    detail::ClassUnitTransactionReport audit;
    Hooks::analytic_finish_subset_counts_reset();
    if (!configure_matrix_options(options, factor_base_bound,
                                  setup.maximal_order,
                                  silex::CertificationMode::grh) ||
        !detail::compute_class_unit_transaction(
                units, class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128,
                audit) ||
        class_group.certification_status() != silex::CertificationMode::grh) {
        std::cerr << "finish subset grh: grh transaction failed\n";
        return 1;
    }
    if (Hooks::analytic_finish_subset_count(true) != 0 ||
        Hooks::analytic_finish_subset_count(false) != 0) {
        std::cerr << "finish subset grh: grh transaction ran the subset\n";
        return 1;
    }

    const silex::CertificationMode modes[] = {silex::CertificationMode::grh,
                                              silex::CertificationMode::proven};
    for (const silex::CertificationMode mode : modes) {
        Hooks::analytic_finish_subset_counts_reset();
        rs::RelationSearchControlState check_state;
        bool goal_reached = true;
        detail::ClassGroupRelationOptions relation_options;
        relation_options.requested_certification = mode;
        if (rs::apply_analytic_finish_check(
                    class_group, check_state, goal_reached,
                    setup.maximal_order, relation_options, false, false,
                    detail::class_group_finish_workspace(class_group),
                    nullptr) != rs::AnalyticFinishDecision::finished) {
            std::cerr << "finish subset grh: finish check did not finish\n";
            return 1;
        }
        const slong subset_checks = Hooks::analytic_finish_subset_count(true) +
                                    Hooks::analytic_finish_subset_count(false);
        if (subset_checks !=
            (mode == silex::CertificationMode::proven ? 1 : 0)) {
            std::cerr << "finish subset grh: subset gate does not follow "
                         "the requested certification\n";
            return 1;
        }
    }
    return 0;
}

// After a full check reports a relation defect, the next check of the
// relation search skips the subset check (analytic_finish_subset_allowed).
// The relations of the proven computation that raise the rank, plus two,
// give a full-check defect; once the other relations are appended, the
// next check runs the full check alone, which finishes.
int test_analytic_finish_subset_skipped_after_defect() {
    namespace detail = silex::detail;
    namespace rs = silex::detail::relation_search;
    using Hooks = detail::TestHookAccess;
    const slong coefficients[] = {-2500000001, -1};
    FieldSetup setup = setup_from_coefficients(coefficients, 2);
    sflint::Fmpz factor_base_bound;
    silex::ClassGroupComputeOptions options;
    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    detail::ClassUnitTransactionReport audit;
    if (!configure_matrix_options(options, factor_base_bound,
                                  setup.maximal_order,
                                  silex::CertificationMode::proven) ||
        !detail::compute_class_unit_transaction(
                units, class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128,
                audit) ||
        class_group.factor_base() == nullptr) {
        std::cerr << "finish subset defect: proven transaction failed\n";
        return 1;
    }

    // The relations that raise the rank, in order, then two more.
    const slong relation_count = class_group.relation_count();
    const slong generator_count = class_group.generator_count();
    sflint::FmpzMat rows(relation_count, generator_count);
    if (!class_group.relations(sflint::FmpzMatRef(rows))) {
        std::cerr << "finish subset defect: relations unavailable\n";
        return 1;
    }
    std::vector<char> first(static_cast<std::size_t>(relation_count), 0);
    std::vector<slong> chosen;
    for (slong i = 0; i < relation_count &&
                      static_cast<slong>(chosen.size()) <
                              class_group.relation_rank();
         ++i) {
        sflint::FmpzMat trial(static_cast<slong>(chosen.size()) + 1,
                              generator_count);
        for (slong r = 0; r <= static_cast<slong>(chosen.size()); ++r) {
            const slong source =
                    r < static_cast<slong>(chosen.size()) ? chosen[r] : i;
            for (slong j = 0; j < generator_count; ++j) {
                ::fmpz_set(fmpz_mat_entry(trial.raw(), r, j),
                           fmpz_mat_entry(rows.raw(), source, j));
            }
        }
        if (::fmpz_mat_rank(trial.raw()) ==
            static_cast<slong>(chosen.size()) + 1) {
            chosen.push_back(i);
            first[static_cast<std::size_t>(i)] = 1;
        }
    }
    slong extra = 2;
    for (slong i = 0; i < relation_count && extra > 0; ++i) {
        if (first[static_cast<std::size_t>(i)] == 0) {
            first[static_cast<std::size_t>(i)] = 1;
            --extra;
        }
    }

    silex::ClassGroupContext partial(setup.maximal_order);
    silex::Element generator(setup.field);
    // The relation search's keep policy: a stored relation is appended
    // even when its row repeats an earlier one.
    const auto append = [&](char stage) {
        for (slong i = 0; i < relation_count; ++i) {
            if (first[static_cast<std::size_t>(i)] != stage) {
                continue;
            }
            silex::Relation relation(*partial.factor_base());
            bool skipped = true;
            if (!class_group.relation_generator(generator, i) ||
                !relation.set_generator(generator) ||
                !detail::ClassGroupRelationSearchAccess::
                        append_search_relation(skipped, partial, relation) ||
                skipped) {
                return false;
            }
        }
        return partial.publish_presentation();
    };
    if (!partial.set_factor_base(*class_group.factor_base()) || !append(1) ||
        partial.relation_rank() != class_group.relation_rank() ||
        partial.relation_count() != class_group.relation_rank() + 2) {
        std::cerr << "finish subset defect: partial context unavailable\n";
        return 1;
    }

    Hooks::analytic_finish_subset_counts_reset();
    rs::RelationSearchControlState check_state;
    bool goal_reached = true;
    const detail::ClassGroupRelationOptions relation_options;
    // Too few relations for the subset: it is unavailable (one fallback),
    // and the full check reports a defect.
    if (Hooks::analytic_finish_check_with_subset(
                partial, check_state, goal_reached, setup.maximal_order,
                relation_options, detail::class_group_finish_workspace(partial),
                12) !=
                rs::AnalyticFinishDecision::analytic_needs_more_relations ||
        check_state.analytic_finish_subset_allowed ||
        Hooks::analytic_finish_subset_count(true) != 0 ||
        Hooks::analytic_finish_subset_count(false) != 1) {
        std::cerr << "finish subset defect: no full-check defect\n";
        return 1;
    }

    goal_reached = true;
    if (!append(0) || partial.relation_count() != relation_count ||
        Hooks::analytic_finish_check_with_subset(
                partial, check_state, goal_reached, setup.maximal_order,
                relation_options, detail::class_group_finish_workspace(partial),
                12) != rs::AnalyticFinishDecision::finished ||
        Hooks::analytic_finish_subset_count(true) != 0 ||
        Hooks::analytic_finish_subset_count(false) != 1 ||
        !check_state.analytic_finish_subset_allowed) {
        std::cerr << "finish subset defect: subset ran after a defect\n";
        return 1;
    }
    return 0;
}

bool degree_one_ideal_has_coordinates(const silex::ClassGroupContext& class_group,
                                      const silex::Order& order,
                                      slong generator) noexcept {
    sflint::FmpzMat hnf(1, 1);
    sflint::fmpz_set_si(
            sflint::fmpz_mat_entry(sflint::FmpzMatRef(hnf), 0, 0), generator);
    silex::Ideal ideal(order);
    silex::FractionalIdeal fractional(order);
    sflint::FmpzMat coordinates(1, 0);
    return ideal.set_hnf(sflint::FmpzMatConstRef(hnf)) &&
           fractional.set_integral(ideal) &&
           class_group.ideal_class_coordinates(
                   sflint::FmpzMatRef(coordinates), fractional);
}

// The S-units of Q for S the primes over `primes`: nonunit rank |S| and
// S-class number 1, as on the exact route.
bool degree_one_sunits_hold(const silex::ClassGroupContext& class_group,
                            const silex::OrderUnitGroup& units,
                            const silex::Order& order,
                            std::initializer_list<slong> primes,
                            silex::CertificationMode requested) noexcept {
    std::vector<silex::PrimeIdeal> selected;
    for (slong prime : primes) {
        sflint::Fmpz p;
        sflint::fmpz_set_si(sflint::FmpzRef(p), prime);
        silex::PrimeIdealList decomposition;
        if (!silex::decompose_prime(decomposition, order,
                                    sflint::FmpzConstRef(p)) ||
            decomposition.size() != 1 || decomposition.at(0) == nullptr) {
            return false;
        }
        selected.emplace_back(order);
        if (!selected.back().set(*decomposition.at(0))) {
            return false;
        }
    }
    silex::SUnitComputeOptions options;
    options.regulator_precision = 128;
    options.requested_certification = requested;
    silex::SUnitComputeResult result;
    silex::SClassGroup s_class_group;
    silex::SUnitGroup s_units;
    sflint::Fmpz s_class_order;
    return silex::compute_sunit_groups(
                   result, s_class_group, s_units, class_group, units,
                   silex::PrimeIdealSpan(selected.data(), selected.size()),
                   options) &&
           s_class_group.order(sflint::FmpzRef(s_class_order)) &&
           sflint::fmpz_equal_si(sflint::FmpzConstRef(s_class_order), 1) &&
           s_units.nonunit_rank() == static_cast<slong>(primes.size()) &&
           s_units.certification_status() == requested;
}

bool check_degree_one_shortcut_record(
        const char* name, const FieldSetup& setup,
        silex::CertificationMode requested, slong bound,
        std::initializer_list<slong> base_primes) noexcept {
    silex::ClassGroupComputeOptions options;
    sflint::Fmpz factor_base_bound;
    if (!configure_matrix_options(options, factor_base_bound,
                                  setup.maximal_order, requested)) {
        return false;
    }
    silex::DiagnosticsContext diagnostics;
    silex::diagnostics_context_init(diagnostics);
    options.diagnostics = &diagnostics;
    sflint::fmpz_set_si(sflint::FmpzRef(factor_base_bound), bound);
    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    if (!units.compute_with_class_group(
                class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128)) {
        std::cerr << name << ": computation failed\n";
        return false;
    }
    sflint::Fmpz build_bound;
    sflint::Fmpz generation_bound;
    sflint::Fmpz order;
    sflint::Arb regulator;
    sflint::Fmpz torsion;
    silex::OrderElement torsion_generator(setup.maximal_order);
    // Pin the shortcut's record: the prime base up to the bound with one
    // supplied principal relation (p) = p per prime and no search.
    const bool got_order = class_group.order(sflint::FmpzRef(order));
    const bool got_reg = units.regulator(sflint::ArbRef(regulator));
    const bool got_tors = units.torsion_order(sflint::FmpzRef(torsion));
    const bool got_gen = units.torsion_generator(torsion_generator);
    const bool got_bb = class_group.factor_base_build_bound(
            sflint::FmpzRef(build_bound));
    const bool got_gb = class_group.factor_base_generation_bound(
            sflint::FmpzRef(generation_bound));
    const slong prime_count = static_cast<slong>(base_primes.size());
    const silex::FactorBase* base = class_group.factor_base();
    bool base_matches = base != nullptr && base->length() == prime_count;
    slong index = 0;
    for (slong prime : base_primes) {
        sflint::Fmpz norm;
        silex::Element generator(setup.field);
        base_matches = base_matches && base->prime_at(index) != nullptr &&
                base->prime_at(index)->norm(sflint::FmpzRef(norm)) &&
                sflint::fmpz_equal_si(sflint::FmpzConstRef(norm), prime) &&
                class_group.relation_generator(generator, index) &&
                generator.equal_si(prime);
        ++index;
    }
    if (!(got_order && got_reg && got_tors && got_gen && got_bb && got_gb) ||
        !base_matches ||
        class_group.certification_status() != requested ||
        units.certification_status() != requested ||
        class_group.diagnostics() != &diagnostics ||
        units.diagnostics() != &diagnostics ||
        !sflint::fmpz_equal_si(sflint::FmpzConstRef(order), 1) ||
        class_group.invariant_count() != 0 ||
        units.free_rank() != 0 ||
        !sflint::arb_is_one(regulator) ||
        !sflint::fmpz_equal_si(sflint::FmpzConstRef(torsion), 2) ||
        !order_element_has_exact_order(torsion_generator, 2) ||
        class_group.generator_count() != prime_count ||
        class_group.relation_count() != prime_count ||
        class_group.relation_rank() != prime_count ||
        class_group.skipped_dependent_relation_count() != 0 ||
        class_group.relation_source_count(
                silex::ClassGroupRelationSource::Supplied) != prime_count ||
        class_group.relation_source_count(
                silex::ClassGroupRelationSource::Search) != 0 ||
        class_group.factor_base_generation_record_count() != 0 ||
        !sflint::fmpz_equal_si(sflint::FmpzConstRef(build_bound), bound) ||
        !sflint::fmpz_equal_si(sflint::FmpzConstRef(generation_bound), 1)) {
        std::cerr << name << ": unexpected degree-one record\n";
        return false;
    }
    // The base serves ideal class coordinates and S-units as on the exact
    // route: every product of base primes has coordinates (the empty row),
    // a prime above the bound has none.
    const slong largest = *(base_primes.end() - 1);
    if (!degree_one_ideal_has_coordinates(class_group, setup.maximal_order,
                                          1) ||
        !degree_one_ideal_has_coordinates(class_group, setup.maximal_order,
                                          2) ||
        !degree_one_ideal_has_coordinates(class_group, setup.maximal_order,
                                          largest) ||
        degree_one_ideal_has_coordinates(class_group, setup.maximal_order,
                                         31) ||
        !degree_one_sunits_hold(class_group, units, setup.maximal_order, {2},
                                requested) ||
        (prime_count >= 2 &&
         (!degree_one_ideal_has_coordinates(class_group,
                                            setup.maximal_order, 6) ||
          !degree_one_sunits_hold(class_group, units, setup.maximal_order,
                                  {2, 3}, requested)))) {
        std::cerr << name << ": degree-one base consumer failed\n";
        return false;
    }
    return true;
}

// The shortcut's published base on Q equals the base FactorBase::build
// makes: same primes (PrimeIdeal::equal), ideal HNFs, norms, ramification
// and residue degrees, and the same FactorBase::equal.
bool check_degree_one_shortcut_base_matches_build(
        const FieldSetup& setup, slong bound) noexcept {
    silex::ClassGroupComputeOptions options;
    sflint::Fmpz factor_base_bound;
    if (!configure_matrix_options(options, factor_base_bound,
                                  setup.maximal_order,
                                  silex::CertificationMode::grh)) {
        return false;
    }
    sflint::fmpz_set_si(sflint::FmpzRef(factor_base_bound), bound);
    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    silex::FactorBase built;
    if (!units.compute_with_class_group(
                class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128) ||
        !built.define(setup.maximal_order) ||
        !built.build(sflint::FmpzConstRef(factor_base_bound))) {
        std::cerr << "degree-one base comparison: setup failed\n";
        return false;
    }
    const silex::FactorBase* base = class_group.factor_base();
    if (base == nullptr || base->length() != built.length() ||
        !base->equal(built) || !built.equal(*base) ||
        base->rational_prime_block_count() !=
                built.rational_prime_block_count() ||
        base->rational_prime_blocks_are_complete() !=
                built.rational_prime_blocks_are_complete()) {
        std::cerr << "degree-one base differs from FactorBase::build at bound "
                  << bound << "\n";
        return false;
    }
    for (slong i = 0; i < built.length(); ++i) {
        const silex::PrimeIdeal* a = base->prime_at(i);
        const silex::PrimeIdeal* b = built.prime_at(i);
        silex::Ideal ideal_a(setup.maximal_order);
        silex::Ideal ideal_b(setup.maximal_order);
        sflint::FmpzMat hnf_a(1, 1);
        sflint::FmpzMat hnf_b(1, 1);
        sflint::Fmpz prime_a;
        sflint::Fmpz prime_b;
        sflint::Fmpz norm_a;
        sflint::Fmpz norm_b;
        if (a == nullptr || b == nullptr || !a->equal(*b) ||
            !a->get_ideal(ideal_a) || !b->get_ideal(ideal_b) ||
            !ideal_a.equal(ideal_b) ||
            !ideal_a.get_hnf(sflint::FmpzMatRef(hnf_a)) ||
            !ideal_b.get_hnf(sflint::FmpzMatRef(hnf_b)) ||
            !sflint::fmpz_mat_equal(sflint::FmpzMatConstRef(hnf_a),
                                    sflint::FmpzMatConstRef(hnf_b)) ||
            !a->rational_prime(sflint::FmpzRef(prime_a)) ||
            !b->rational_prime(sflint::FmpzRef(prime_b)) ||
            !sflint::fmpz_equal(sflint::FmpzConstRef(prime_a),
                                sflint::FmpzConstRef(prime_b)) ||
            !a->norm(sflint::FmpzRef(norm_a)) ||
            !b->norm(sflint::FmpzRef(norm_b)) ||
            !sflint::fmpz_equal(sflint::FmpzConstRef(norm_a),
                                sflint::FmpzConstRef(norm_b)) ||
            a->ramification_index() != b->ramification_index() ||
            a->residue_degree() != b->residue_degree() ||
            a->degree() != b->degree()) {
            std::cerr << "degree-one base prime " << i
                      << " differs from FactorBase::build at bound " << bound
                      << "\n";
            return false;
        }
        // Both ideals carry the principal generator p, with the same
        // coordinate row [p].
        const silex::OrderElement* generator_a =
                ideal_a.known_principal_generator();
        const silex::OrderElement* generator_b =
                ideal_b.known_principal_generator();
        const slong p = sflint::fmpz_get_si(sflint::FmpzConstRef(prime_a));
        sflint::FmpzMat coordinates_a(1, 1);
        sflint::FmpzMat coordinates_b(1, 1);
        if (generator_a == nullptr || generator_b == nullptr ||
            !generator_a->equal(*generator_b) || !generator_a->equal_si(p) ||
            !generator_b->equal_si(p) ||
            !generator_a->get_coordinates(
                    sflint::FmpzMatRef(coordinates_a)) ||
            !generator_b->get_coordinates(
                    sflint::FmpzMatRef(coordinates_b)) ||
            !sflint::fmpz_mat_equal(sflint::FmpzMatConstRef(coordinates_a),
                                    sflint::FmpzMatConstRef(coordinates_b))) {
            std::cerr << "degree-one base prime " << i
                      << " principal generator differs from p at bound "
                      << bound << "\n";
            return false;
        }
    }
    return true;
}

// The relation and row modules, presentation and coverage of a context
// agree with those of `other`.
bool degree_one_contexts_agree(silex::ClassGroupContext& context,
                               silex::ClassGroupContext& other,
                               const silex::Order& order,
                               slong largest) noexcept {
    const std::optional<sflint::FmpzMat> rows = context.relations();
    const std::optional<sflint::FmpzMat> other_rows = other.relations();
    const std::optional<sflint::Fmpz> class_order = context.order();
    const std::optional<sflint::Fmpz> other_order = other.order();
    if (!rows.has_value() || !other_rows.has_value() ||
        !class_order.has_value() || !other_order.has_value() ||
        !sflint::fmpz_mat_equal(sflint::FmpzMatConstRef(*rows),
                                sflint::FmpzMatConstRef(*other_rows)) ||
        !sflint::fmpz_equal(sflint::FmpzConstRef(*class_order),
                            sflint::FmpzConstRef(*other_order)) ||
        context.generator_count() != other.generator_count() ||
        context.relation_count() != other.relation_count() ||
        context.relation_rank() != other.relation_rank() ||
        context.skipped_dependent_relation_count() !=
                other.skipped_dependent_relation_count() ||
        context.invariant_count() != other.invariant_count() ||
        context.has_presentation() != other.has_presentation()) {
        return false;
    }
    for (slong i = 0; i < context.generator_count(); ++i) {
        bool covered = false;
        bool other_covered = false;
        if (!context.factor_base_prime_is_hnf_covered(covered, i) ||
            !other.factor_base_prime_is_hnf_covered(other_covered, i) ||
            covered != other_covered) {
            return false;
        }
    }
    return degree_one_ideal_has_coordinates(context, order, largest) ==
                   degree_one_ideal_has_coordinates(other, order, largest) &&
           degree_one_ideal_has_coordinates(context, order, 31) ==
                   degree_one_ideal_has_coordinates(other, order, 31);
}

bool degree_one_append_integer(silex::ClassGroupContext& context,
                               const silex::NumberField& field,
                               slong value) noexcept {
    const silex::FactorBase* base = context.factor_base();
    if (base == nullptr) {
        return false;
    }
    silex::Relation relation(*base);
    silex::Element generator(field);
    return generator.set_si(value) && relation.set_generator(generator) &&
           context.append_relation(relation);
}

// Later operations on the shortcut's class group read its row and
// relation modules: HNF coverage of each base prime, further appended
// relations (each reduced against the row module and skipped as dependent
// under the native policy) and a republished presentation.  Each answers as on the context the exact route builds
// (build_factor_base, then append_relation of (p) = p for each base prime
// and publish_presentation), so module state the shortcut leaves
// unrefreshed cannot change a result.
bool check_degree_one_shortcut_later_operations(
        const FieldSetup& setup, silex::CertificationMode requested,
        slong bound, std::initializer_list<slong> later) noexcept {
    silex::ClassGroupComputeOptions options;
    sflint::Fmpz factor_base_bound;
    if (!configure_matrix_options(options, factor_base_bound,
                                  setup.maximal_order, requested)) {
        return false;
    }
    sflint::fmpz_set_si(sflint::FmpzRef(factor_base_bound), bound);
    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    silex::ClassGroupContext reference(setup.maximal_order);
    if (!units.compute_with_class_group(
                class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128) ||
        !reference.build_factor_base(
                sflint::FmpzConstRef(factor_base_bound)) ||
        reference.factor_base() == nullptr) {
        std::cerr << "degree-one later operations: setup failed\n";
        return false;
    }
    const silex::FactorBase& base = *reference.factor_base();
    for (slong i = 0; i < base.length(); ++i) {
        sflint::Fmpz p;
        if (base.prime_at(i) == nullptr ||
            !base.prime_at(i)->rational_prime(sflint::FmpzRef(p)) ||
            !degree_one_append_integer(
                    reference, setup.field,
                    sflint::fmpz_get_si(sflint::FmpzConstRef(p)))) {
            std::cerr << "degree-one later operations: reference failed\n";
            return false;
        }
    }
    const slong largest = bound == 2 ? 2 : 29;
    if (!reference.publish_presentation() ||
        !degree_one_contexts_agree(class_group, reference,
                                   setup.maximal_order, largest)) {
        std::cerr << "degree-one shortcut context differs from the exact "
                     "route at bound "
                  << bound << "\n";
        return false;
    }
    for (slong value : later) {
        const bool appended =
                degree_one_append_integer(class_group, setup.field, value);
        if (appended != degree_one_append_integer(reference, setup.field,
                                                  value) ||
            !degree_one_contexts_agree(class_group, reference,
                                       setup.maximal_order, largest)) {
            std::cerr << "degree-one shortcut append of " << value
                      << " differs from the exact route at bound " << bound
                      << "\n";
            return false;
        }
    }
    if (!class_group.publish_presentation() ||
        !reference.publish_presentation() ||
        !degree_one_contexts_agree(class_group, reference,
                                   setup.maximal_order, largest) ||
        class_group.skipped_dependent_relation_count() !=
                static_cast<slong>(later.size())) {
        std::cerr << "degree-one shortcut republication differs from the "
                     "exact route at bound "
                  << bound << "\n";
        return false;
    }
    return true;
}

int test_degree_one_shortcut_records() {
    const slong degree_one[] = {0};
    FieldSetup setup = setup_from_coefficients(degree_one, 1);
    const silex::CertificationMode modes[] = {
            silex::CertificationMode::grh, silex::CertificationMode::proven};
    if (!check_degree_one_shortcut_base_matches_build(setup, 2) ||
        !check_degree_one_shortcut_base_matches_build(setup, 30)) {
        return 1;
    }
    for (silex::CertificationMode mode : modes) {
        if (!check_degree_one_shortcut_later_operations(setup, mode, 2,
                                                        {4, -2, 8}) ||
            !check_degree_one_shortcut_later_operations(
                    setup, mode, 30, {6, -58, 4, 2310, 841})) {
            return 1;
        }
        if (!check_degree_one_shortcut_record(
                    "degree-one shortcut record", setup, mode, 2, {2}) ||
            !check_degree_one_shortcut_record(
                    "degree-one shortcut record", setup, mode, 30,
                    {2, 3, 5, 7, 11, 13, 17, 19, 23, 29})) {
            return 1;
        }
        // A budget-limited request keeps today's route and fails as today.
        silex::ClassGroupComputeOptions options;
        sflint::Fmpz bound;
        if (!configure_matrix_options(options, bound, setup.maximal_order,
                                      mode)) {
            return 1;
        }
        options.max_candidates = 1;
        silex::ClassGroupContext class_group;
        silex::OrderUnitGroup units;
        if (units.compute_with_class_group(
                    class_group, setup.maximal_order,
                    sflint::FmpzConstRef(bound), options, 128)) {
            std::cerr << "degree-one budget-limited request must fail\n";
            return 1;
        }
        // A defining polynomial that is not monic integral fails as on
        // today's route, whose factor-base build refuses it.
        const slong non_monic[][2] = {{1, 2}, {-7, 3}, {0, 2}};
        for (const auto& coefficients : non_monic) {
            sflint::FmpqPoly polynomial;
            sflint::fmpq_poly_set_coeff_si(polynomial, 0, coefficients[0]);
            sflint::fmpq_poly_set_coeff_si(polynomial, 1, coefficients[1]);
            silex::NumberField field = silex::test::field_by_polynomial(
                    sflint::FmpqPolyConstRef(polynomial));
            const silex::Order equation_order =
                    silex::test::equation_order(field);
            silex::Order maximal_order(field);
            if (!maximal_order.maximal_order(equation_order)) {
                return 1;
            }
            for (slong factor_base_bound : {2, 30}) {
                silex::ClassGroupComputeOptions request;
                request.requested_certification = mode;
                sflint::Fmpz request_bound;
                sflint::fmpz_set_si(sflint::FmpzRef(request_bound),
                                    factor_base_bound);
                silex::ClassGroupContext non_monic_class_group;
                silex::OrderUnitGroup non_monic_units;
                if (non_monic_units.compute_with_class_group(
                            non_monic_class_group, maximal_order,
                            sflint::FmpzConstRef(request_bound), request,
                            128) ||
                    non_monic_class_group.is_defined() ||
                    non_monic_units.is_defined()) {
                    std::cerr << "degree-one non-monic request must fail\n";
                    return 1;
                }
            }
        }
    }
    return 0;
}

int test_release_target_proven_transactions() {
    const slong degree_one[] = {0};
    const slong real_quadratic_5[] = {-5, 0};
    const slong real_quadratic_210[] = {-210, 0};
    const slong imaginary_quadratic_14[] = {14, 0};
    const slong imaginary_quadratic_47[] = {47, 0};
    const slong real_quadratic_210_invariants[] = {2, 2};
    const slong imaginary_quadratic_14_invariants[] = {4};
    const slong imaginary_quadratic_47_invariants[] = {5};

    FieldSetup degree_one_setup =
            setup_from_coefficients(degree_one, 1);
    if (!check_class_unit_pair(
                "degree-one release-target proven transaction",
                degree_one_setup, silex::CertificationMode::proven, 1, 0,
                nullptr, 0, 2, true)) {
        return 1;
    }

    FieldSetup real_quadratic_5_setup =
            setup_from_coefficients(real_quadratic_5, 2);
    if (!check_class_unit_pair(
                "real quadratic 5 release-target proven transaction",
                real_quadratic_5_setup, silex::CertificationMode::proven, 1,
                1, nullptr, 0)) {
        return 1;
    }

    FieldSetup real_quadratic_210_setup =
            setup_from_coefficients(real_quadratic_210, 2);
    if (!check_class_unit_pair(
                "real quadratic 210 release-target proven transaction",
                real_quadratic_210_setup,
                silex::CertificationMode::proven, 4, 1,
                real_quadratic_210_invariants, 2, 2, false, false, true)) {
        return 1;
    }

    FieldSetup imaginary_quadratic_47_setup =
            setup_from_coefficients(imaginary_quadratic_47, 2);
    if (!check_class_unit_pair(
                "imaginary quadratic 47 release-target proven transaction",
                imaginary_quadratic_47_setup,
                silex::CertificationMode::proven, 5, 0,
                imaginary_quadratic_47_invariants, 1, 2, true)) {
        return 1;
    }

    FieldSetup imaginary_quadratic_14_setup =
            setup_from_coefficients(imaginary_quadratic_14, 2);
    if (!check_class_unit_pair(
                "imaginary quadratic 14 release-target proven transaction",
                imaginary_quadratic_14_setup,
                silex::CertificationMode::proven, 4, 0,
                imaginary_quadratic_14_invariants, 1, 2, true)) {
        return 1;
    }

    return 0;
}

int test_exact_edge_transactions() {
    const slong degree_one[] = {0};
    const slong canonical_discriminant_minus_three[] = {3, 0};
    const slong shifted_discriminant_minus_three[] = {1, -1};
    const slong discriminant_minus_four[] = {1, 0};

    FieldSetup degree_one_setup =
            setup_from_coefficients(degree_one, 1);
    if (!check_class_unit_pair(
                "degree-one exact GRH transaction", degree_one_setup,
                silex::CertificationMode::grh, 1, 0, nullptr, 0, 2, true) ||
        !check_exact_edge_failure_atomicity(
                "degree-one exact GRH transaction", degree_one_setup,
                silex::CertificationMode::grh)) {
        return 1;
    }

    FieldSetup canonical_minus_three_setup = setup_from_coefficients(
            canonical_discriminant_minus_three, 2);
    if (!check_class_unit_pair(
                "canonical discriminant -3 proven transaction",
                canonical_minus_three_setup,
                silex::CertificationMode::proven, 1, 0, nullptr, 0, 6,
                true) ||
        !check_class_unit_pair(
                "canonical discriminant -3 GRH preservation",
                canonical_minus_three_setup,
                silex::CertificationMode::grh, 1, 0, nullptr, 0, 6,
                false) ||
        !check_exact_edge_failure_atomicity(
                "canonical discriminant -3 proven transaction",
                canonical_minus_three_setup,
                silex::CertificationMode::proven)) {
        return 1;
    }

    FieldSetup shifted_minus_three_setup = setup_from_coefficients(
            shifted_discriminant_minus_three, 2);
    if (!check_class_unit_pair(
                "shifted discriminant -3 proven preservation",
                shifted_minus_three_setup,
                silex::CertificationMode::proven, 1, 0, nullptr, 0, 6,
                true)) {
        return 1;
    }

    FieldSetup minus_four_setup = setup_from_coefficients(
            discriminant_minus_four, 2);
    return check_class_unit_pair(
                   "discriminant -4 proven preservation", minus_four_setup,
                   silex::CertificationMode::proven, 1, 0, nullptr, 0, 4,
                   true)
            ? 0
            : 1;
}

int test_higher_degree_completion_boundaries() {
    // These fields exercise completion paths that previously failed closed
    // despite having valid, certifiable class/unit results.
    const slong cubic[] = {-1, 2, -1};
    const slong cubic_nontrivial[] = {-5, -2, 0};
    const slong cubic_seeded_h4[] = {2, -1, 4};
    const slong cubic_disc81[] = {1, -3, 0};
    const slong cubic_disc2213[] = {-1, -8, -4};
    const slong quartic[] = {2, 0, -1, -1};
    const slong quartic_disc70640[] = {-3, 2, 1, 4};
    const slong quartic_disc223479[] = {3, -3, -3, -4};
    const slong quartic_disc35019[] = {-5, 3, -2, 0};
    const slong quartic_disc1412343[] = {4, 1, 3, -8};
    const slong quartic_disc6067408[] = {7, 2, -3, -8};
    const slong quartic_x4_minus_x_minus_1[] = {-1, -1, 0, 0};
    const slong quartic_x4_plus_1[] = {1, 0, 0, 0};
    const slong quintic[] = {-1, -1, 0, 0, 0};
    const slong quintic_disc11119[] = {1, -3, 1, 1, -2};
    const slong quintic_disc401370255[] = {3, -3, -3, -6, -7};
    const slong cubic_nontrivial_invariants[] = {2};
    const slong quartic_disc1412343_invariants[] = {4};

    FieldSetup cubic_setup = setup_from_coefficients(cubic, 3);
    if (!check_class_unit_pair("random cubic proven completion diagnostic",
                               cubic_setup,
                               silex::CertificationMode::proven, 1, 1)) {
        return 1;
    }

    // Zimmert's generation bound is small enough for the next two cubics,
    // the first quartic and the quartic of discriminant -35019 that the
    // factor-base build already covers it, so no honesty scan runs there.
    // The other boundary rows below still need the scan and check it.
    FieldSetup cubic_nontrivial_setup =
            setup_from_coefficients(cubic_nontrivial, 3);
    if (!check_class_unit_pair(
                "nontrivial cubic proven completion regression",
                cubic_nontrivial_setup, silex::CertificationMode::proven, 2,
                1, cubic_nontrivial_invariants, 1, 2, false, false)) {
        return 1;
    }

    FieldSetup cubic_seeded_h4_setup =
            setup_from_coefficients(cubic_seeded_h4, 3);
    if (!check_class_unit_pair(
                "deterministic random cubic proven completion regression",
                cubic_seeded_h4_setup, silex::CertificationMode::proven, 1,
                1, nullptr, -1, 2, false, false)) {
        return 1;
    }

    FieldSetup cubic_disc81_setup = setup_from_coefficients(cubic_disc81, 3);
    if (!check_class_unit_pair(
                "cubic discriminant 81 proven completion diagnostic",
                cubic_disc81_setup, silex::CertificationMode::proven, 1, 2)) {
        return 1;
    }

    FieldSetup cubic_disc2213_setup =
            setup_from_coefficients(cubic_disc2213, 3);
    if (!check_class_unit_pair(
                "cubic discriminant 2213 proven completion diagnostic",
                cubic_disc2213_setup, silex::CertificationMode::proven, 1,
                2)) {
        return 1;
    }

    FieldSetup quartic_setup = setup_from_coefficients(quartic, 4);
    if (!check_candidate_boundary_and_proven_pair(
                "quartic proven completion regression", quartic_setup, 1,
                1, 1, nullptr, -1, false)) {
        return 1;
    }

    FieldSetup quartic_x4_plus_1_setup =
            setup_from_coefficients(quartic_x4_plus_1, 4);
    if (!check_class_unit_pair(
                "quartic x^4 + 1 torsion replay", quartic_x4_plus_1_setup,
                silex::CertificationMode::proven, 1, 1, nullptr, 0, 8)) {
        return 1;
    }

    FieldSetup quartic_disc70640_setup =
            setup_from_coefficients(quartic_disc70640, 4);
    if (!check_candidate_boundary_and_proven_pair(
                "quartic discriminant -70640 proven completion regression",
                quartic_disc70640_setup, 3, 1, 2)) {
        return 1;
    }

    FieldSetup quartic_disc223479_setup =
            setup_from_coefficients(quartic_disc223479, 4);
    if (!check_candidate_boundary_and_proven_pair(
                "quartic discriminant -223479 proven completion regression",
                quartic_disc223479_setup, 1, 1, 2)) {
        return 1;
    }

    FieldSetup quartic_disc35019_setup =
            setup_from_coefficients(quartic_disc35019, 4);
    if (!check_candidate_boundary_and_proven_pair(
                "quartic discriminant -35019 proven completion regression",
                quartic_disc35019_setup, 1, 1, 2, nullptr, -1, false)) {
        return 1;
    }

    FieldSetup quartic_disc1412343_setup =
            setup_from_coefficients(quartic_disc1412343, 4);
    if (!check_candidate_boundary_and_proven_pair(
                "quartic discriminant -1412343 proven completion regression",
                quartic_disc1412343_setup, 4, 4, 2,
                quartic_disc1412343_invariants, 1)) {
        return 1;
    }

    FieldSetup quartic_disc6067408_setup =
            setup_from_coefficients(quartic_disc6067408, 4);
    if (!check_zero_resource_failure_atomicity(
                "quartic discriminant 6067408 zero-resource regression",
                quartic_disc6067408_setup,
                silex::CertificationMode::proven)) {
        return 1;
    }

    FieldSetup quartic_x4_minus_x_minus_1_setup =
            setup_from_coefficients(quartic_x4_minus_x_minus_1, 4);
    if (!check_class_unit_pair(
                "quartic x^4 - x - 1 proven completion diagnostic",
                quartic_x4_minus_x_minus_1_setup,
                silex::CertificationMode::proven, 1, 2)) {
        return 1;
    }

    FieldSetup quintic_setup = setup_from_coefficients(quintic, 5);
    if (!check_class_unit_pair("quintic proven completion diagnostic",
                               quintic_setup,
                               silex::CertificationMode::proven, 1, 2)) {
        return 1;
    }

    FieldSetup quintic_disc11119_setup =
            setup_from_coefficients(quintic_disc11119, 5);
    if (!check_class_unit_pair(
                "quintic discriminant -11119 proven completion diagnostic",
                quintic_disc11119_setup, silex::CertificationMode::proven, 1,
                3)) {
        return 1;
    }

    FieldSetup quintic_disc401370255_setup =
            setup_from_coefficients(quintic_disc401370255, 5);
    if (!check_candidate_boundary_and_proven_pair(
                "quintic discriminant -401370255 proven completion regression",
                quintic_disc401370255_setup, 1, 1, 3)) {
        return 1;
    }
    return 0;
}

int test_expanded_random_class_group_candidates() {
    const slong cubic_h8[] = {-1, -8, -4};
    const slong quartic_h4[] = {2, -2, -1, 1};

    FieldSetup cubic_setup = setup_from_coefficients(cubic_h8, 3);
    if (!check_class_group_candidate("random cubic H8 class candidate",
                                     cubic_setup, 1, 10)) {
        return 1;
    }

    FieldSetup quartic_setup = setup_from_coefficients(quartic_h4, 4);
    if (!check_class_group_candidate("random quartic H4 class candidate",
                                     quartic_setup, 1, 10)) {
        return 1;
    }

    return 0;
}

int test_random_quadratic_h4_proven_pair() {
    const slong quadratic[] = {1, -3};
    const char* pair_name = "random quadratic H4 class/unit proven";

    FieldSetup setup = setup_from_coefficients(quadratic, 2);
    sflint::Fmpz factor_base_bound;
    silex::ClassGroupComputeOptions options;
    if (!configure_matrix_options(options, factor_base_bound,
                                  setup.maximal_order,
                                  silex::CertificationMode::proven)) {
        std::cerr << pair_name << ": options unavailable\n";
        return 1;
    }

    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    if (!units.compute_with_class_group(
                class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128)) {
        std::cerr << pair_name << ": class/unit computation failed\n";
        return 1;
    }

    sflint::Fmpz class_order;
    if (!class_group.order(sflint::FmpzRef(class_order)) ||
        !sflint::fmpz_is_one(sflint::FmpzConstRef(class_order))) {
        std::cerr << pair_name << ": unexpected class order\n";
        return 1;
    }
    if (!units.is_set() || units.free_rank() != 1) {
        std::cerr << pair_name << ": unexpected unit rank\n";
        return 1;
    }
    if (class_group.certification_status() !=
        silex::CertificationMode::proven) {
        std::cerr << pair_name << ": class group not proven\n";
        return 1;
    }
    if (units.certification_status() != silex::CertificationMode::proven) {
        std::cerr << pair_name << ": unit group not proven\n";
        return 1;
    }
    if (class_group.unit_proof_status() != silex::ProofState::verified ||
        class_group.regulator_proof_status() != silex::ProofState::verified) {
        std::cerr << pair_name << ": missing verified unit proof metadata\n";
        return 1;
    }

    return 0;
}

// A `grh` cubic transaction is accepted by the analytic index-one test
// against the grh index-one Belabas-Friedman hR.  It records that
// check as `grh` together with the Belabas-Friedman audit data, and both
// labels stay `grh`.
int test_grh_cubic_records_bf_audit() {
    const slong cubic[] = {-1, -1, 0};
    const char* name = "grh cubic x^3 - x - 1 BF audit record";

    FieldSetup setup = setup_from_coefficients(cubic, 3);
    sflint::Fmpz factor_base_bound;
    silex::ClassGroupComputeOptions options;
    if (!configure_matrix_options(options, factor_base_bound,
                                  setup.maximal_order,
                                  silex::CertificationMode::grh)) {
        std::cerr << name << ": options unavailable\n";
        return 1;
    }
    // A `grh` request never evaluates the Belabas-Friedman validation
    // enclosure, so this cutoff is not the one recorded below.
    options.zeta_bf_max_cutoff = 5000;

    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    if (!units.compute_with_class_group(
                class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128)) {
        std::cerr << name << ": class/unit computation failed\n";
        return 1;
    }

    sflint::Fmpz class_order;
    assert(class_group.order(sflint::FmpzRef(class_order)) &&
           sflint::fmpz_is_one(sflint::FmpzConstRef(class_order)));
    assert(units.is_set() && units.free_rank() == 1);
    assert(class_group.certification_status() ==
           silex::CertificationMode::grh);
    assert(units.certification_status() == silex::CertificationMode::grh);
    assert(class_group.unit_proof_status() ==
           silex::ProofState::not_checked);
    assert(class_group.regulator_proof_status() ==
           silex::ProofState::not_checked);

    assert(class_group.analytic_class_regulator_status() ==
           silex::ProofState::verified);
    assert(class_group.analytic_class_regulator_certification() ==
           silex::CertificationMode::grh);
    assert(class_group.zeta_bf_proof_status() ==
           silex::ProofState::verified);
    const std::optional<silex::ClassGroupZetaBfProofRecord> record =
            class_group.zeta_bf_proof_record();
    assert(record.has_value());
    // The default zeta route's maximum cutoff (zeta.cpp kBfDefaultMaxCutoff).
    assert(record->max_cutoff == 20000);
    assert(record->cutoff > 0 && record->cutoff <= record->max_cutoff);
    assert(record->cutoff % 9 == 0);
    assert(record->requested_precision == 128);
    assert(record->work_precision >= 64);
    assert(sflint::arb_is_finite(record->error_bound));
    assert(sflint::arb_is_positive(record->error_bound));

    // The accepting hR is the grh index-one value: its cutoff is set by
    // Belabas-Friedman 2015, Theorem 7, so that the error bound is below
    // 1/4, which is enough for the index-one test.  It is coarser than the
    // default zeta route, whose cutoff aims at 2^-4 at this precision.
    sflint::Arb quarter;
    sflint::arb_set_d(quarter, 0.25);
    assert(sflint::arb_lt(record->error_bound, quarter));
    std::optional<silex::ZetaBfAuditResult> default_route =
            silex::zeta_class_regulator_product_bf_audit(
                    setup.maximal_order, record->max_cutoff,
                    record->requested_precision);
    assert(default_route.has_value());
    assert(record->cutoff < default_route->cutoff);
    assert(sflint::arb_gt(record->error_bound, default_route->error_bound));
    return 0;
}

// A real-quadratic `grh` transaction written as x^2 - d accepts against a
// Belabas-Friedman hR, as every other presentation does: a `grh` request
// takes the GRH residue (Belabas-Friedman 2015, Theorem 1) instead of the
// unconditional L(1, chi) sum.  It records that check as `grh` and never
// promotes its own labels.  A later explicit
// try_certify_with_units(proven) with proven units still promotes the
// class group, through the saturation proof it tries first on a real
// quadratic order.
// Q(sqrt(10)): h = 2, class group
// Z/2, fundamental unit 3 + sqrt(10), regulator 1.8184464592320668...
// (GP 2.17 quadclassunit(40) and bnfinit(x^2 - 10, 1)).
int test_real_quadratic_grh_record_and_later_promotion() {
    const slong quadratic[] = {-10, 0};
    const char* name = "grh real quadratic x^2 - 10 record";

    FieldSetup setup = setup_from_coefficients(quadratic, 2);
    sflint::Fmpz factor_base_bound;
    silex::ClassGroupComputeOptions options;
    if (!configure_matrix_options(options, factor_base_bound,
                                  setup.maximal_order,
                                  silex::CertificationMode::grh)) {
        std::cerr << name << ": options unavailable\n";
        return 1;
    }

    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    if (!units.compute_with_class_group(
                class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128)) {
        std::cerr << name << ": class/unit computation failed\n";
        return 1;
    }

    sflint::Fmpz class_order;
    assert(class_group.order(sflint::FmpzRef(class_order)) &&
           sflint::fmpz_cmp_ui(sflint::FmpzConstRef(class_order), 2) == 0);
    assert(class_group.invariant_count() == 1);
    sflint::Fmpz invariant;
    assert(class_group.invariant(sflint::FmpzRef(invariant), 0) &&
           sflint::fmpz_cmp_ui(sflint::FmpzConstRef(invariant), 2) == 0);
    assert(units.is_set() && units.free_rank() == 1);

    // log(3 + sqrt(10)).
    sflint::Arb expected_regulator;
    ::arb_sqrt_ui(expected_regulator.raw(), 10, 128);
    ::arb_add_ui(expected_regulator.raw(), expected_regulator.raw(), 3, 128);
    ::arb_log(expected_regulator.raw(), expected_regulator.raw(), 128);
    sflint::Arb regulator;
    assert(units.regulator(sflint::ArbRef(regulator)));
    ::arb_abs(regulator.raw(), regulator.raw());
    assert(::arb_overlaps(regulator.raw(), expected_regulator.raw()) != 0);

    // The transaction records the Belabas-Friedman check, with its audit
    // data, and keeps `grh`.
    assert(class_group.certification_status() ==
           silex::CertificationMode::grh);
    assert(units.certification_status() == silex::CertificationMode::grh);
    assert(class_group.analytic_class_regulator_status() ==
           silex::ProofState::verified);
    assert(class_group.analytic_class_regulator_certification() ==
           silex::CertificationMode::grh);
    assert(class_group.zeta_bf_proof_status() ==
           silex::ProofState::verified);
    assert(class_group.zeta_bf_proof_record().has_value());
    assert(class_group.class_unit_completeness_certification() ==
           silex::CertificationMode::grh);
    assert(class_group.class_unit_completeness_basis() ==
           silex::ClassUnitCompletenessBasis::belabas_friedman);
    assert(class_group.unit_proof_status() ==
           silex::ProofState::not_checked);

    // The transaction's own `grh` units cannot promote the class group.
    assert(!class_group.try_certify_with_units(
            units, silex::CertificationMode::proven, 128));
    assert(class_group.certification_status() ==
           silex::CertificationMode::grh);

    // A `proven` request on the same order is decided by the saturation
    // proof, tried before the L(1, chi) index-one test, so no analytic
    // check is recorded.
    silex::ClassGroupContext proven_class_group;
    silex::OrderUnitGroup proven_units;
    silex::ClassGroupComputeOptions proven_options = options;
    proven_options.requested_certification =
            silex::CertificationMode::proven;
    if (!proven_units.compute_with_class_group(
                proven_class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), proven_options,
                128)) {
        std::cerr << name << ": proven unit computation failed\n";
        return 1;
    }
    assert(proven_units.certification_status() ==
           silex::CertificationMode::proven);
    assert(proven_class_group.certification_status() ==
           silex::CertificationMode::proven);
    assert(proven_class_group.analytic_class_regulator_status() ==
           silex::ProofState::not_checked);
    assert(proven_class_group.analytic_class_regulator_certification() ==
           silex::CertificationMode::unknown);
    assert(proven_class_group.relation_saturation_record_count() == 1);

    // Separately proven units may promote the `grh` class group.  The
    // stored check assumes GRH and cannot promote by itself, so
    // try_certify_with_units proves saturation at the one prime 2 | h_cand
    // and keeps its verified record; the L(1, chi) test is not needed, so
    // when saturation decides the stored analytic check still reads `grh`.
    assert(class_group.relation_saturation_record_count() == 0);
    assert(class_group.try_certify_with_units(
            proven_units, silex::CertificationMode::proven, 128));
    assert(class_group.relation_saturation_record_count() == 1);
    assert(class_group.relation_saturation_status() ==
           silex::ProofState::verified);
    assert(class_group.certification_status() ==
           silex::CertificationMode::proven);
    assert(class_group.unit_proof_status() == silex::ProofState::verified);
    assert(class_group.regulator_proof_status() ==
           silex::ProofState::verified);
    assert(class_group.analytic_class_regulator_certification() ==
           silex::CertificationMode::grh);
    // try_certify_with_units changes only the class group.
    assert(units.certification_status() == silex::CertificationMode::grh);

    // When verified ell-local records already prove saturation at every
    // p | h_cand, promotion at precision 1, where the zeta product is
    // unavailable, runs through them and keeps them.
    silex::ClassGroupContext saturated_class_group;
    silex::OrderUnitGroup saturated_units;
    if (!saturated_units.compute_with_class_group(
                saturated_class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128)) {
        std::cerr << name << ": second grh computation failed\n";
        return 1;
    }
    assert(saturated_class_group.certification_status() ==
           silex::CertificationMode::grh);
    assert(saturated_class_group.try_certify_with_units(
            proven_units, silex::CertificationMode::unknown, 128));
    sflint::Fmpz ell;
    sflint::Fmpz aux_bound;
    sflint::fmpz_set_si(sflint::FmpzRef(ell), 2);
    sflint::fmpz_set_si(sflint::FmpzRef(aux_bound), 200);
    assert(saturated_class_group.try_prove_relation_saturation_with_units(
            proven_units, sflint::FmpzConstRef(ell),
            sflint::FmpzConstRef(aux_bound)));
    assert(saturated_class_group.relation_saturation_status() ==
           silex::ProofState::verified);
    assert(saturated_class_group.relation_saturation_record_count() == 1);
    assert(saturated_class_group.try_certify_with_units(
            proven_units, silex::CertificationMode::proven, 1));
    assert(saturated_class_group.certification_status() ==
           silex::CertificationMode::proven);
    assert(saturated_class_group.relation_saturation_status() ==
           silex::ProofState::verified);
    assert(saturated_class_group.relation_saturation_record_count() == 1);
    return 0;
}

// From |D| >= 2^34 a `grh` imaginary-quadratic transaction takes h from the
// GRH relation lattice: generation under GRH to min(BDF, Bach) and the
// analytic index-one test, without listing the reduced forms of
// discriminant D.  Listing them needs time and memory growing like sqrt|D|
// (about 1.4 GB at |D| = 1e14).  D = -(10^14 + 319) = -73 * 257 * 12143 *
// 438953 is above the 2^44 cap of the unconditional L(1, chi) route, so the
// index-one test uses a Belabas-Friedman hR and completeness is `grh`.
// (Below 2^34 the exact class number is listed; the rank-zero grh rows of
// test/data/class_unit_fields.json cover that route.)  h = 15815072,
// class group Z/2 x Z/2 x Z/3953768 (GP 2.17 quadclassunit(D).cyc and
// bnfinit(x^2 + 10^14 + 319).cyc).
int test_imaginary_quadratic_grh_large_discriminant() {
    const slong quadratic[] = {100000000000319, 0};
    const char* name = "grh imaginary quadratic x^2 + 10^14 + 319";

    FieldSetup setup = setup_from_coefficients(quadratic, 2);
    sflint::Fmpz factor_base_bound;
    silex::ClassGroupComputeOptions options;
    if (!configure_matrix_options(options, factor_base_bound,
                                  setup.maximal_order,
                                  silex::CertificationMode::grh)) {
        std::cerr << name << ": options unavailable\n";
        return 1;
    }

    // The form route must publish on its own here; the fallback to the LLL
    // route would publish the same h and labels.
    silex::detail::TestHookAccess::reset_imaginary_quadratic_family_fallbacks();
    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    if (!units.compute_with_class_group(
                class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128)) {
        std::cerr << name << ": class/unit computation failed\n";
        return 1;
    }
    assert(silex::detail::TestHookAccess::
                   imaginary_quadratic_family_fallbacks() == 0);

    sflint::Fmpz class_order;
    assert(class_group.order(sflint::FmpzRef(class_order)) &&
           sflint::fmpz_cmp_ui(sflint::FmpzConstRef(class_order),
                               15815072) == 0);
    const ulong expected_invariants[] = {2, 2, 3953768};
    assert(class_group.invariant_count() == 3);
    for (slong i = 0; i < 3; ++i) {
        sflint::Fmpz invariant;
        assert(class_group.invariant(sflint::FmpzRef(invariant), i) &&
               sflint::fmpz_cmp_ui(sflint::FmpzConstRef(invariant),
                                   expected_invariants[i]) == 0);
    }
    assert(units.is_set() && units.free_rank() == 0);
    assert(class_group.certification_status() ==
           silex::CertificationMode::grh);
    assert(units.certification_status() == silex::CertificationMode::grh);
    assert(class_group.factor_base_generation_certification() ==
           silex::CertificationMode::grh);
    assert(class_group.analytic_class_regulator_status() ==
           silex::ProofState::verified);
    assert(class_group.analytic_class_regulator_certification() ==
           silex::CertificationMode::grh);
    assert(class_group.class_unit_completeness_certification() ==
           silex::CertificationMode::grh);
    assert(class_group.class_unit_completeness_basis() ==
           silex::ClassUnitCompletenessBasis::belabas_friedman);
    return 0;
}

// Above the 2^44 cap of the unconditional L(1, chi) route: D = -(2^44 + 3) =
// -17592186044419.  The completeness basis is `belabas_friedman`.  h = 1148064 (GP 2.17 quadclassunit(D).no and
// bnfinit(x^2 + 17592186044419).no).
int test_imaginary_quadratic_grh_cutoff_boundary() {
    const slong quadratic[] = {17592186044419, 0};
    const char* name = "grh imaginary quadratic x^2 + 2^44 + 3";

    FieldSetup setup = setup_from_coefficients(quadratic, 2);
    sflint::Fmpz factor_base_bound;
    silex::ClassGroupComputeOptions options;
    if (!configure_matrix_options(options, factor_base_bound,
                                  setup.maximal_order,
                                  silex::CertificationMode::grh)) {
        std::cerr << name << ": options unavailable\n";
        return 1;
    }

    // The form route must publish on its own here; the fallback to the LLL
    // route would publish the same h and labels.
    silex::detail::TestHookAccess::reset_imaginary_quadratic_family_fallbacks();
    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    if (!units.compute_with_class_group(
                class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128)) {
        std::cerr << name << ": class/unit computation failed\n";
        return 1;
    }
    assert(silex::detail::TestHookAccess::
                   imaginary_quadratic_family_fallbacks() == 0);

    sflint::Fmpz class_order;
    assert(class_group.order(sflint::FmpzRef(class_order)) &&
           sflint::fmpz_cmp_ui(sflint::FmpzConstRef(class_order),
                               1148064) == 0);
    assert(class_group.class_unit_completeness_certification() ==
           silex::CertificationMode::grh);
    assert(class_group.class_unit_completeness_basis() ==
           silex::ClassUnitCompletenessBasis::belabas_friedman);
    return 0;
}

int check_imaginary_quadratic_grh_exact_route(slong constant,
                                              ulong expected_order,
                                              const ulong* expected_invariants,
                                              slong invariant_count,
                                              const char* name) {
    const slong quadratic[] = {constant, 0};
    FieldSetup setup = setup_from_coefficients(quadratic, 2);
    sflint::Fmpz factor_base_bound;
    silex::ClassGroupComputeOptions options;
    if (!configure_matrix_options(options, factor_base_bound,
                                  setup.maximal_order,
                                  silex::CertificationMode::grh)) {
        std::cerr << name << ": options unavailable\n";
        return 1;
    }

    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    if (!units.compute_with_class_group(
                class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128)) {
        std::cerr << name << ": class/unit computation failed\n";
        return 1;
    }

    sflint::Fmpz class_order;
    assert(class_group.order(sflint::FmpzRef(class_order)) &&
           sflint::fmpz_cmp_ui(sflint::FmpzConstRef(class_order),
                               expected_order) == 0);
    assert(class_group.invariant_count() == invariant_count);
    for (slong i = 0; i < invariant_count; ++i) {
        sflint::Fmpz invariant;
        assert(class_group.invariant(sflint::FmpzRef(invariant), i) &&
               sflint::fmpz_cmp_ui(sflint::FmpzConstRef(invariant),
                                   expected_invariants[i]) == 0);
    }
    assert(units.is_set() && units.free_rank() == 0);
    assert(class_group.certification_status() ==
           silex::CertificationMode::grh);
    assert(units.certification_status() == silex::CertificationMode::grh);
    assert(class_group.analytic_class_regulator_status() ==
           silex::ProofState::not_checked);
    assert(class_group.class_unit_completeness_certification() ==
           silex::CertificationMode::proven);
    assert(class_group.class_unit_completeness_basis() ==
           silex::ClassUnitCompletenessBasis::exact_class_number);
    return 0;
}

// Below 2^34 a `grh` imaginary-quadratic transaction takes its index from
// the exact class number; from 2^34 on it takes the GRH relation lattice
// (grh_imaginary_quadratic_lattice_min_abs_discriminant_bits = 35).  Both
// rows below are checked on the route and on the completeness basis, which
// differs between the routes: `exact_class_number` with
// analytic_class_regulator_status not_checked, versus `belabas_friedman`
// with that status verified.  D = -(10^9 + 3): h = 3680, Z/2 x Z/1840.
// D = -(2^34 - 1) = -17179869183 is the largest tested |D| on the exact
// route: h = 63424, Z/2 x Z/31712.  (GP 2.17 quadclassunit(D).cyc and
// bnfinit(x^2 - D).cyc.)
int test_imaginary_quadratic_grh_refine_uses_exact_index() {
    const ulong k9_invariants[] = {2, 1840};
    const ulong below_cutoff_invariants[] = {2, 31712};
    int status = 0;
    status |= check_imaginary_quadratic_grh_exact_route(
            1000000003, 3680, k9_invariants, 2,
            "grh imaginary quadratic x^2 + 10^9 + 3");
    status |= check_imaginary_quadratic_grh_exact_route(
            17179869183, 63424, below_cutoff_invariants, 2,
            "grh imaginary quadratic x^2 + 2^34 - 1");
    return status;
}

// Just above the lowered cutoff: D = -(2^34 + 3) = -17179869187 is the
// smallest tested |D| on the lattice route, so a cutoff moved higher fails
// this row; the row above pins the exact side.  h = 21452, Z/2 x Z/10726
// (GP 2.17 quadclassunit(D).cyc and bnfinit(x^2 + 17179869187).cyc).
int test_imaginary_quadratic_grh_lowered_cutoff_boundary() {
    const slong quadratic[] = {17179869187, 0};
    const char* name = "grh imaginary quadratic x^2 + 2^34 + 3";

    FieldSetup setup = setup_from_coefficients(quadratic, 2);
    sflint::Fmpz factor_base_bound;
    silex::ClassGroupComputeOptions options;
    if (!configure_matrix_options(options, factor_base_bound,
                                  setup.maximal_order,
                                  silex::CertificationMode::grh)) {
        std::cerr << name << ": options unavailable\n";
        return 1;
    }

    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    if (!units.compute_with_class_group(
                class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128)) {
        std::cerr << name << ": class/unit computation failed\n";
        return 1;
    }

    sflint::Fmpz class_order;
    assert(class_group.order(sflint::FmpzRef(class_order)) &&
           sflint::fmpz_cmp_ui(sflint::FmpzConstRef(class_order),
                               21452) == 0);
    assert(class_group.invariant_count() == 2);
    const ulong expected_invariants[] = {2, 10726};
    for (slong i = 0; i < 2; ++i) {
        sflint::Fmpz invariant;
        assert(class_group.invariant(sflint::FmpzRef(invariant), i) &&
               sflint::fmpz_cmp_ui(sflint::FmpzConstRef(invariant),
                                   expected_invariants[i]) == 0);
    }
    assert(class_group.certification_status() ==
           silex::CertificationMode::grh);
    assert(class_group.analytic_class_regulator_status() ==
           silex::ProofState::verified);
    assert(class_group.class_unit_completeness_certification() ==
           silex::CertificationMode::grh);
    assert(class_group.class_unit_completeness_basis() ==
           silex::ClassUnitCompletenessBasis::belabas_friedman);
    return 0;
}

}  // namespace

// Runs `test` with the grh small-field bound floored at the proven
// generation requirement at every degree
// (TestHookAccess::set_grh_small_field_floor_forced), as it was through
// degree 8 before kGrhSmallFieldUnflooredMaxDegree.  The tests run this way
// pin rules (relation budgets, rank-neutral relations, the Galois-image
// retry, the refill growth) on the floored bases they were written against;
// without the floor those fields run on the reference's smaller base
// (t-order-unit, test_grh_small_field_base_unfloored_through_degree_eight).
int with_grh_small_field_floor_forced(int (*test)()) {
    silex::detail::TestHookAccess::set_grh_small_field_floor_forced(true);
    const int status = test();
    silex::detail::TestHookAccess::set_grh_small_field_floor_forced(false);
    return status;
}

// The grh small-field attempt's budgets
// (grh_small_field_relation_budget, grh_small_field_candidate_budget):
// max(L_min, 2 KC + 2 RU + 5) relations, after reference buch2.c (2.17.3)
// line 3905, and kGrhSmallFieldCandidatesPerRelation candidates per
// budgeted relation.
// On x^3 - 11x^2 - 5x + 16 (D = 97637, totally real) the small base has
// KC = 17 prime ideals and the minimum-size base 22, so the budget is
// 2 * 17 + 2 * 3 + 5 = 45 relations.  The old budget of 22 relations left
// the attempt's relation matrix at rank 12 of 17 and forced the fallback
// to the minimum-size bound 76; with 45 the transaction publishes on the
// small base, bound 57, with the class group Z/2, unit rank 2, regulator
// 48.17053361161202165175443634015178917283... and generation verified
// (the base reaches the Zimmert-type generation bound 57).
// GP 2.17: bnf = bnfinit(x^3 - 11*x^2 - 5*x + 16, 1); bnf.cyc; bnf.reg;
// bnfcertify(bnf) (= 1).  The bound 57 is the floor at the twin-class
// requirement; main runs this test with the floor forced
// (with_grh_small_field_floor_forced).
int test_grh_small_field_budget_completes_rank_deficient_cubic() {
    namespace detail = silex::detail;
    if (detail::grh_small_field_relation_budget(17, 22, 2) != 45 ||
        detail::grh_small_field_relation_budget(5, 34, 2) != 34 ||
        detail::grh_small_field_relation_budget(6, 49, 3) != 49 ||
        detail::grh_small_field_relation_budget(4, 31, 1) != 31 ||
        detail::grh_small_field_candidate_budget(45) !=
                45 * detail::kGrhSmallFieldCandidatesPerRelation ||
        detail::grh_small_field_candidate_budget(WORD_MAX / 2) != WORD_MAX) {
        std::cerr << "grh small-field budgets: unexpected value\n";
        return 1;
    }

    const slong coefficients[] = {16, -5, -11};
    FieldSetup setup = setup_from_coefficients(coefficients, 3);
    sflint::Fmpz minimum_bound;
    detail::GrhSmallFieldBase small_field;
    if (!detail::grh_factor_base_bound(minimum_bound, setup.maximal_order,
                                       nullptr, nullptr, nullptr, nullptr,
                                       &small_field) ||
        !sflint::fmpz_equal_si(sflint::FmpzConstRef(minimum_bound), 76) ||
        !small_field.selected ||
        !sflint::fmpz_equal_si(sflint::FmpzConstRef(small_field.bound), 57) ||
        small_field.base.length() != 17 ||
        small_field.fallback_base_length != 22) {
        std::cerr << "grh small-field budgets: unexpected small base\n";
        return 1;
    }

    sflint::Fmpz factor_base_bound;
    silex::ClassGroupComputeOptions options;
    if (!configure_matrix_options(options, factor_base_bound,
                                  setup.maximal_order,
                                  silex::CertificationMode::grh)) {
        std::cerr << "grh small-field budgets: options unavailable\n";
        return 1;
    }
    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    detail::ClassUnitTransactionReport audit;
    if (!detail::compute_class_unit_transaction(
                units, class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128,
                audit) ||
        !audit.final_result_published) {
        std::cerr << "grh small-field budgets: transaction failed\n";
        return 1;
    }
    sflint::Fmpz class_order;
    if (!sflint::fmpz_equal_si(
                sflint::FmpzConstRef(audit.policy.selected_factor_base_bound),
                57)) {
        std::cerr << "grh small-field budgets: not published on the small "
                     "base\n";
        return 1;
    }
    if (class_group.certification_status() != silex::CertificationMode::grh ||
        units.certification_status() != silex::CertificationMode::grh) {
        std::cerr << "grh small-field budgets: unexpected label\n";
        return 1;
    }
    if (!class_group.order(sflint::FmpzRef(class_order)) ||
        !sflint::fmpz_equal_si(sflint::FmpzConstRef(class_order), 2) ||
        class_group.invariant_count() != 1 || units.free_rank() != 2) {
        std::cerr << "grh small-field budgets: unexpected group structure\n";
        return 1;
    }
    // The small base reaches the Zimmert-type generation bound 57, so
    // generation is proved here, as on the fallback base.
    if (class_group.factor_base_generation_status() !=
        silex::ProofState::verified) {
        std::cerr << "grh small-field budgets: generation not verified\n";
        return 1;
    }
    sflint::Arb reference;
    const auto regulator = units.regulator();
    if (::arb_set_str(reference.raw(),
                      "48.170533611612021651754436340151789172835481841129 "
                      "+/- 1e-45",
                      128) != 0 ||
        !regulator.has_value() ||
        ::arb_rel_accuracy_bits(regulator->raw()) < 100 ||
        ::arb_overlaps(regulator->raw(), reference.raw()) == 0) {
        std::cerr << "grh small-field budgets: unexpected regulator\n";
        return 1;
    }
    return 0;
}

// The grh small-field attempt leaves relations that were stored while the
// relation rank was below the generator count, and did not raise it, out of
// its relation budget (capped_relation_count).  On x^8 - 2 (signature
// (2, 3), unit rank 4) the small base has 12 prime ideals at bound 49 and
// the minimum-size base 34 at bound 100, so the budget is
// max(34, 2 * 12 + 2 * 5 + 5) = 39 relations.  Counting every stored
// relation, the first LLL slice used them all at relation rank 10 of 12
// (29 of the 39 did not raise the rank), had no presentation, and the
// transaction fell back to bound 100.  Now it publishes on the small base,
// bound 49: trivial class group, unit rank 4, regulator
// 49.17218820648522678837446370955154812..., generation verified.
// GP 2.17: bnf = bnfinit(x^8 - 2, 1); bnf.cyc; bnf.reg.  The bound 49 is
// the floor at the twin-class requirement; main runs this test with the
// floor forced (with_grh_small_field_floor_forced).
int test_grh_small_field_budget_skips_rank_neutral_relations() {
    namespace detail = silex::detail;
    const slong coefficients[] = {-2, 0, 0, 0, 0, 0, 0, 0};
    FieldSetup setup = setup_from_coefficients(coefficients, 8);
    sflint::Fmpz minimum_bound;
    detail::GrhSmallFieldBase small_field;
    if (!detail::grh_factor_base_bound(minimum_bound, setup.maximal_order,
                                       nullptr, nullptr, nullptr, nullptr,
                                       &small_field) ||
        !sflint::fmpz_equal_si(sflint::FmpzConstRef(minimum_bound), 100) ||
        !small_field.selected ||
        !sflint::fmpz_equal_si(sflint::FmpzConstRef(small_field.bound), 49) ||
        small_field.base.length() != 12 ||
        small_field.fallback_base_length != 34 ||
        detail::grh_small_field_relation_budget(12, 34, 4) != 39) {
        std::cerr << "grh small-field rank-neutral relations: unexpected "
                     "small base\n";
        return 1;
    }

    sflint::Fmpz factor_base_bound;
    silex::ClassGroupComputeOptions options;
    if (!configure_matrix_options(options, factor_base_bound,
                                  setup.maximal_order,
                                  silex::CertificationMode::grh)) {
        std::cerr << "grh small-field rank-neutral relations: options "
                     "unavailable\n";
        return 1;
    }
    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    detail::ClassUnitTransactionReport audit;
    if (!detail::compute_class_unit_transaction(
                units, class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128,
                audit) ||
        !audit.final_result_published) {
        std::cerr << "grh small-field rank-neutral relations: transaction "
                     "failed\n";
        return 1;
    }
    if (!sflint::fmpz_equal_si(
                sflint::FmpzConstRef(audit.policy.selected_factor_base_bound),
                49) ||
        class_group.generator_count() != 12) {
        std::cerr << "grh small-field rank-neutral relations: not published "
                     "on the small base\n";
        return 1;
    }
    if (class_group.certification_status() != silex::CertificationMode::grh ||
        units.certification_status() != silex::CertificationMode::grh ||
        class_group.factor_base_generation_status() !=
                silex::ProofState::verified) {
        std::cerr << "grh small-field rank-neutral relations: unexpected "
                     "label\n";
        return 1;
    }
    sflint::Fmpz class_order;
    if (!class_group.order(sflint::FmpzRef(class_order)) ||
        !sflint::fmpz_is_one(sflint::FmpzConstRef(class_order)) ||
        class_group.invariant_count() != 0 || units.free_rank() != 4) {
        std::cerr << "grh small-field rank-neutral relations: unexpected "
                     "group structure\n";
        return 1;
    }
    sflint::Arb reference;
    const auto regulator = units.regulator();
    if (::arb_set_str(reference.raw(),
                      "49.172188206485226788374463709551548122 +/- 1e-35",
                      128) != 0 ||
        !regulator.has_value() ||
        ::arb_rel_accuracy_bits(regulator->raw()) < 100 ||
        ::arb_overlaps(regulator->raw(), reference.raw()) == 0) {
        std::cerr << "grh small-field rank-neutral relations: unexpected "
                     "regulator\n";
        return 1;
    }
    return 0;
}

// The grh small-field attempt saturates its units at small primes once its
// relation search stalls (compute_with_relation_class_group_, after
// reference v0.38.6 Clgp.jl:_class_unit_group, lines 267-281).  On
// x^3 - 12x^2 - 15x - 1 (simplest cubic, a = 12; field discriminant 49,
// totally real) the attempt on the small base (bound 13) stops at its
// relation budget with candidate hR = 2R, index bound 3, and without the
// saturation it fell back to the minimum-size bound 144.  Saturation at 2
// finds the missing unit, the same grh validation then accepts, and the
// transaction publishes on the small base: trivial class group, unit rank 2,
// regulator 0.52545468212257238833882604544832450954...
// GP 2.17: bnf = bnfinit(x^3 - 12*x^2 - 15*x - 1, 1); bnf.cyc; bnf.reg;
// bnfcertify(bnf) (= 1).
int test_grh_small_field_saturation_publishes_small_base() {
    namespace detail = silex::detail;
    const slong coefficients[] = {-1, -15, -12};
    FieldSetup setup = setup_from_coefficients(coefficients, 3);
    sflint::Fmpz minimum_bound;
    detail::GrhSmallFieldBase small_field;
    if (!detail::grh_factor_base_bound(minimum_bound, setup.maximal_order,
                                       nullptr, nullptr, nullptr, nullptr,
                                       &small_field) ||
        !sflint::fmpz_equal_si(sflint::FmpzConstRef(minimum_bound), 144) ||
        !small_field.selected ||
        !sflint::fmpz_equal_si(sflint::FmpzConstRef(small_field.bound), 13)) {
        std::cerr << "grh small-field saturation: unexpected small base\n";
        return 1;
    }

    sflint::Fmpz factor_base_bound;
    silex::ClassGroupComputeOptions options;
    if (!configure_matrix_options(options, factor_base_bound,
                                  setup.maximal_order,
                                  silex::CertificationMode::grh)) {
        std::cerr << "grh small-field saturation: options unavailable\n";
        return 1;
    }
    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    detail::ClassUnitTransactionReport audit;
    if (!detail::compute_class_unit_transaction(
                units, class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128,
                audit) ||
        !audit.final_result_published) {
        std::cerr << "grh small-field saturation: transaction failed\n";
        return 1;
    }
    // The fallback restores the minimum-size bound, so the small bound here
    // means the attempt published.
    if (!sflint::fmpz_equal_si(
                sflint::FmpzConstRef(audit.policy.selected_factor_base_bound),
                13)) {
        std::cerr << "grh small-field saturation: not published on the "
                     "small base\n";
        return 1;
    }
    if (class_group.certification_status() != silex::CertificationMode::grh ||
        units.certification_status() != silex::CertificationMode::grh) {
        std::cerr << "grh small-field saturation: unexpected label\n";
        return 1;
    }
    sflint::Fmpz class_order;
    if (!class_group.order(sflint::FmpzRef(class_order)) ||
        !sflint::fmpz_equal_si(sflint::FmpzConstRef(class_order), 1) ||
        class_group.invariant_count() != 0 || units.free_rank() != 2) {
        std::cerr << "grh small-field saturation: unexpected group "
                     "structure\n";
        return 1;
    }
    sflint::Arb reference;
    const auto regulator = units.regulator();
    if (::arb_set_str(reference.raw(),
                      "0.52545468212257238833882604544832450954 +/- 1e-37",
                      128) != 0 ||
        !regulator.has_value() ||
        ::arb_rel_accuracy_bits(regulator->raw()) < 100 ||
        ::arb_overlaps(regulator->raw(), reference.raw()) == 0) {
        std::cerr << "grh small-field saturation: unexpected regulator\n";
        return 1;
    }
    return 0;
}

// One grh class/unit transaction on the field with monic integral
// polynomial `coefficients` (low to high, leading 1 omitted) of degree
// `degree`: true when it publishes the grh pair with class number
// `class_number`, unit rank `unit_rank` and a regulator overlapping
// `regulator`.  `bound`
// receives the selected factor-base bound (the small-field bound when the
// small-field attempt or its Galois-image retry published, the
// minimum-size bound after the fallback) and `images` the Galois-image
// relations stored in the published class group.
bool grh_class_unit_transaction(sflint::Fmpz& bound,
                                slong& images,
                                const slong* coefficients,
                                slong degree,
                                slong class_number,
                                slong unit_rank,
                                const char* regulator,
                                const silex::DiagnosticsContext* diagnostics =
                                        nullptr,
                                slong* rank_neutral_left_out = nullptr,
                                slong* relation_count = nullptr) {
    namespace detail = silex::detail;
    FieldSetup setup = setup_from_coefficients(coefficients, degree);
    sflint::Fmpz factor_base_bound;
    silex::ClassGroupComputeOptions options;
    if (!configure_matrix_options(options, factor_base_bound,
                                  setup.maximal_order,
                                  silex::CertificationMode::grh)) {
        return false;
    }
    options.diagnostics = diagnostics;
    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    detail::ClassUnitTransactionReport audit;
    if (!detail::compute_class_unit_transaction(
                units, class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128,
                audit) ||
        !audit.final_result_published ||
        class_group.certification_status() != silex::CertificationMode::grh ||
        units.certification_status() != silex::CertificationMode::grh) {
        return false;
    }
    sflint::Fmpz class_order;
    sflint::Arb reference;
    const auto published_regulator = units.regulator();
    if (!class_group.order(sflint::FmpzRef(class_order)) ||
        !sflint::fmpz_equal_si(sflint::FmpzConstRef(class_order),
                               class_number) ||
        units.free_rank() != unit_rank ||
        ::arb_set_str(reference.raw(), regulator, 128) != 0 ||
        !published_regulator.has_value() ||
        ::arb_overlaps(published_regulator->raw(), reference.raw()) == 0) {
        return false;
    }
    sflint::fmpz_set(sflint::FmpzRef(bound),
                     sflint::FmpzConstRef(
                             audit.policy.selected_factor_base_bound));
    images = detail::ClassGroupRelationSearchAccess::galois_image_relations(
            class_group);
    if (rank_neutral_left_out != nullptr) {
        *rank_neutral_left_out = detail::ClassGroupRelationSearchAccess::
                uncapped_rank_neutral_relations(class_group);
    }
    if (relation_count != nullptr) {
        *relation_count = class_group.relation_count();
    }
    return true;
}

// The grh small-field Galois-image retry (compute_class_unit_transaction).
// x^4 - 10x^3 - 6x^2 + 10x + 1 (simplest quartic, t = 10; totally real,
// cyclic of order 4, field discriminant 390224): with 2-relation refills
// throughout (the refill growth after rank-stalled rounds turned off, see
// test_grh_rank_stall_refill_growth for the default) the first attempt on
// the small base (bound 49) stalls below full unit rank: it stops after
// kGrhSmallFieldEarlyStallExtractions unit extractions below full rank
// (grh_small_field_early_rank_stall; before that limit it ran on to its
// relation budget, with the same result); the retry adds the images of its relations under the automorphisms
// (reference buch2.c 2.17.3 add_rel) and publishes on the small base, where
// without it the transaction fell back to the minimum-size bound 264.
// Trivial class group, unit rank 3, regulator
// 18.307001405872469213932667499922795904247568956747...
// x^4 - 8x^3 - 6x^2 + 8x + 1 (t = 8): the first attempt publishes on the
// small base (bound 13) and adds no images; regulator
// 4.5032585412471609150444282297925976155182947046374...
// With the small-field attempt disabled the t = 10 transaction runs on the
// minimum-size base alone and adds no images there either.
// GP 2.17: bnf = bnfinit(f, 1); bnf.cyc; bnf.reg; bnfcertify(bnf) (= 1).
int test_grh_small_field_galois_image_retry() {
    const slong t10[] = {1, 10, -6, -10};
    const slong t8[] = {1, 8, -6, -8};
    const char* t10_regulator =
            "18.307001405872469213932667499922795904247568956747 +/- 1e-45";
    sflint::Fmpz bound;
    slong images = -1;
    using silex::detail::TestHookAccess;
    unsigned long retries =
            TestHookAccess::grh_small_field_galois_image_retries();
    unsigned long early_stalls =
            TestHookAccess::grh_small_field_early_rank_stalls();
    TestHookAccess::set_rank_stall_refill_growth_disabled(true);
    const bool retried_ok = grh_class_unit_transaction(bound, images, t10, 4,
                                                       1, 3, t10_regulator);
    TestHookAccess::set_rank_stall_refill_growth_disabled(false);
    if (!retried_ok ||
        !sflint::fmpz_equal_si(sflint::FmpzConstRef(bound), 49) ||
        images <= 0) {
        std::cerr << "grh small-field Galois-image retry: t = 10 not "
                     "published on the small base with images\n";
        return 1;
    }
    if (TestHookAccess::grh_small_field_galois_image_retries() !=
        retries + 1) {
        std::cerr << "grh small-field Galois-image retry: t = 10 did not "
                     "retry once\n";
        return 1;
    }
    if (TestHookAccess::grh_small_field_early_rank_stalls() !=
        early_stalls + 1) {
        std::cerr << "grh small-field Galois-image retry: t = 10 first "
                     "attempt did not stop at the extraction limit\n";
        return 1;
    }
    early_stalls = TestHookAccess::grh_small_field_early_rank_stalls();
    images = -1;
    if (!grh_class_unit_transaction(
                bound, images, t8, 4, 1, 3,
                "4.5032585412471609150444282297925976155182947046374 "
                "+/- 1e-45") ||
        !sflint::fmpz_equal_si(sflint::FmpzConstRef(bound), 13) ||
        images != 0) {
        std::cerr << "grh small-field Galois-image retry: t = 8 first "
                     "attempt changed\n";
        return 1;
    }
    if (TestHookAccess::grh_small_field_early_rank_stalls() !=
        early_stalls) {
        std::cerr << "grh small-field Galois-image retry: t = 8 first "
                     "attempt stopped early\n";
        return 1;
    }
    images = -1;
    silex::detail::TestHookAccess::set_grh_small_field_disabled(true);
    const bool minimum_ok = grh_class_unit_transaction(
            bound, images, t10, 4, 1, 3, t10_regulator);
    silex::detail::TestHookAccess::set_grh_small_field_disabled(false);
    if (!minimum_ok ||
        !sflint::fmpz_equal_si(sflint::FmpzConstRef(bound), 264) ||
        images != 0) {
        std::cerr << "grh small-field Galois-image retry: minimum-size "
                     "base added images\n";
        return 1;
    }
    // x^4 - 7 (automorphisms x -> +-x; signature (2, 1)): the small base
    // lacks the prime of norm 9 above 3 (3 = P P' Q, N(Q) = 9), so it is not
    // stable under the automorphisms and the Galois-image step would add no
    // image.  With no relation left out of the relation budget (limit 0, the
    // rule before rank-neutral relations were left out), the first attempt
    // on the small base stalls below full unit rank; the transaction skips
    // the retry, which would only repeat the first attempt, and falls back to
    // the minimum-size bound 112.  With the default limit the first attempt
    // reaches full unit rank and publishes on the small base (bound 25, the
    // floor at the twin-class requirement; main runs this test with the
    // floor forced, with_grh_small_field_floor_forced), also without a
    // retry.  Class group C2, regulator
    // 14.229975145405511722395637833443108790...
    // GP 2.17: bnf = bnfinit(x^4 - 7, 1); bnf.cyc; bnf.reg;
    // bnfcertify(bnf) (= 1); nfgaloisconj(x^4 - 7); idealprimedec(nf, 3).
    const slong pure_x4_minus_7[] = {-7, 0, 0, 0};
    const char* x4_minus_7_regulator =
            "14.229975145405511722395637833443108790 +/- 1e-35";
    retries = TestHookAccess::grh_small_field_galois_image_retries();
    images = -1;
    TestHookAccess::set_grh_small_field_rank_neutral_relation_limit_override(
            0);
    const bool stalled_ok = grh_class_unit_transaction(
            bound, images, pure_x4_minus_7, 4, 2, 2, x4_minus_7_regulator);
    TestHookAccess::set_grh_small_field_rank_neutral_relation_limit_override(
            -1);
    if (!stalled_ok ||
        !sflint::fmpz_equal_si(sflint::FmpzConstRef(bound), 112) ||
        images != 0 ||
        TestHookAccess::grh_small_field_galois_image_retries() != retries ||
        TestHookAccess::grh_small_field_early_rank_stalls() !=
                early_stalls) {
        std::cerr << "grh small-field Galois-image retry: x^4 - 7 retried "
                     "on a base not stable under its automorphisms\n";
        return 1;
    }
    images = -1;
    if (!grh_class_unit_transaction(bound, images, pure_x4_minus_7, 4, 2, 2,
                                    x4_minus_7_regulator) ||
        !sflint::fmpz_equal_si(sflint::FmpzConstRef(bound), 25) ||
        images != 0 ||
        TestHookAccess::grh_small_field_galois_image_retries() != retries ||
        TestHookAccess::grh_small_field_early_rank_stalls() !=
                early_stalls) {
        std::cerr << "grh small-field Galois-image retry: x^4 - 7 not "
                     "published on the small base without a retry\n";
        return 1;
    }
    return 0;
}

// The grh refill growth after rank-stalled rounds
// (stalled_unit_relation_refill_target): from the fourth refill round whose
// unit extraction leaves the unit group below full rank, the next refill
// asks for twice the previous target, up to 8 relations.
// x^4 - 10x^3 - 6x^2 + 10x + 1 (simplest quartic, t = 10; h = 1, unit
// rank 3): with 2-relation refills the first attempt on the small base
// (bound 49) stalls below full rank until the early rank stall stops it
// and the Galois-image retry publishes with 13 relations
// (test_grh_small_field_galois_image_retry); with the growth the first
// attempt reaches full rank and publishes with 35 relations, no early
// stall, no retry and no images.
// x^4 - 7 (h = 2, unit rank 2): the first attempt publishes on the small
// base (bound 25, the floor at the twin-class requirement; main runs this
// test with the floor forced, with_grh_small_field_floor_forced) either
// way, with 34 relations from 2-relation refills and
// 36 with the growth.  Its relation budget is close: starting the growth at
// the third such round, or stopping it at 4 or 6, made this attempt run
// into the budget below full rank and leave the small base, so the row
// pins the rule.
// The relation counts are the published class_group relation_count; they
// change with any change to the refill schedule or the relation search.
// Regulators as in test_grh_small_field_galois_image_retry.
int test_grh_rank_stall_refill_growth() {
    using silex::detail::TestHookAccess;
    struct Row {
        const char* name;
        slong coefficients[4];
        slong class_number;
        slong unit_rank;
        const char* regulator;
        slong small_base_bound;
        slong relations_grown;
        slong relations_two;
    };
    const Row rows[] = {
            {"simplest quartic t = 10",
             {1, 10, -6, -10},
             1,
             3,
             "18.307001405872469213932667499922795904247568956747 +/- 1e-45",
             49,
             35,
             13},
            {"x^4 - 7",
             {-7, 0, 0, 0},
             2,
             2,
             "14.229975145405511722395637833443108790 +/- 1e-35",
             25,
             36,
             34},
    };
    for (const Row& row : rows) {
        const unsigned long retries =
                TestHookAccess::grh_small_field_galois_image_retries();
        const unsigned long early_stalls =
                TestHookAccess::grh_small_field_early_rank_stalls();
        sflint::Fmpz bound;
        slong images = -1;
        slong relations = -1;
        if (!grh_class_unit_transaction(bound, images, row.coefficients, 4,
                                        row.class_number, row.unit_rank,
                                        row.regulator, nullptr, nullptr,
                                        &relations) ||
            !sflint::fmpz_equal_si(sflint::FmpzConstRef(bound),
                                   row.small_base_bound) ||
            images != 0 ||
            TestHookAccess::grh_small_field_galois_image_retries() !=
                    retries ||
            TestHookAccess::grh_small_field_early_rank_stalls() !=
                    early_stalls) {
            std::cerr << "grh rank-stall refill growth: " << row.name
                      << " not published by the first small-field "
                         "attempt\n";
            return 1;
        }
        if (relations != row.relations_grown) {
            std::cerr << "grh rank-stall refill growth: " << row.name
                      << " published " << relations << " relations, "
                      << "expected " << row.relations_grown << "\n";
            return 1;
        }
        images = -1;
        relations = -1;
        TestHookAccess::set_rank_stall_refill_growth_disabled(true);
        const bool two_ok = grh_class_unit_transaction(
                bound, images, row.coefficients, 4, row.class_number,
                row.unit_rank, row.regulator, nullptr, nullptr, &relations);
        TestHookAccess::set_rank_stall_refill_growth_disabled(false);
        if (!two_ok || relations != row.relations_two) {
            std::cerr << "grh rank-stall refill growth: " << row.name
                      << " with 2-relation refills published " << relations
                      << " relations, expected " << row.relations_two
                      << "\n";
            return 1;
        }
    }
    return 0;
}

// The proven prepass finish-refinement growth (next_finish_refinement_batch,
// run_relation_production_prepass_route_): from the fourth analytic finish
// check that fails and leads to a refinement, a random-relation refinement
// asks for a batch that doubles 2, 4, 8, 16 and stays at 16, repeats its random
// sweep until it reaches that batch or a sweep adds nothing, and drops the
// part of that target it did not reach.
// x^4 - 10x^3 - 6x^2 + 10x + 1 (simplest quartic, t = 10; totally real,
// cyclic of order 4, h = 1, unit rank 3): with the reference refinement
// (growth turned off) about 70 finish checks fail, most followed by a
// random-relation refinement that asks for 1 or 2 relations, no sweep is
// repeated, and the computation publishes
// with 148 relations (142 kernel units).  With the growth one sweep adds 3
// relations (one per useful pivot), so a batch of 8 or 16 takes repeated
// sweeps; the computation publishes the same class group and regulator with
// 88 relations (82 kernel units).
// The relation counts are the published class_group relation_count and
// relation_kernel_unit_count; they change with any change to the
// refinement schedule or the relation search.  The field is Galois of
// degree 4, so its prepass would switch to the Galois-orbit search at the
// fourth failed check (kProvenGaloisImageStallStart, see
// test_proven_galois_crossover); the test keeps the plain prepass
// (TestHookAccess::set_proven_galois_crossover_disabled), whose long finish
// stall it is written against.  No other proven row of the measured corpus
// repeats a grown sweep.
struct ProvenGaloisCrossoverOff {
    ProvenGaloisCrossoverOff() noexcept {
        silex::detail::TestHookAccess::set_proven_galois_crossover_disabled(
                true);
    }
    ~ProvenGaloisCrossoverOff() noexcept {
        silex::detail::TestHookAccess::set_proven_galois_crossover_disabled(
                false);
    }
    ProvenGaloisCrossoverOff(const ProvenGaloisCrossoverOff&) = delete;
    ProvenGaloisCrossoverOff& operator=(const ProvenGaloisCrossoverOff&) =
            delete;
};

int test_proven_finish_refinement_growth() {
    namespace detail = silex::detail;
    using detail::TestHookAccess;
    const ProvenGaloisCrossoverOff crossover_off;
    const slong t10[] = {1, 10, -6, -10};
    const char* const t10_regulator =
            "18.307001405872469213932667499922795904247568956747 +/- 1e-45";
    const slong expected_relations[2] = {88, 148};
    const slong expected_kernel_units[2] = {82, 142};
    FieldSetup setup = setup_from_coefficients(t10, 4);
    sflint::Fmpz factor_base_bound;
    silex::ClassGroupComputeOptions options;
    if (!configure_matrix_options(options, factor_base_bound,
                                  setup.maximal_order,
                                  silex::CertificationMode::proven)) {
        std::cerr << "proven finish refinement growth: options "
                     "unavailable\n";
        return 1;
    }
    for (int disabled = 0; disabled < 2; ++disabled) {
        TestHookAccess::set_finish_refinement_growth_disabled(disabled != 0);
        TestHookAccess::reset_finish_refinement_repeat_sweeps();
        silex::ClassGroupContext class_group;
        silex::OrderUnitGroup units;
        detail::ClassUnitTransactionReport audit;
        const bool published = detail::compute_class_unit_transaction(
                units, class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128, audit);
        TestHookAccess::set_finish_refinement_growth_disabled(false);
        const unsigned long repeat_sweeps =
                TestHookAccess::finish_refinement_repeat_sweeps();
        if ((disabled != 0) != (repeat_sweeps == 0)) {
            std::cerr << "proven finish refinement growth: t = 10 (growth "
                      << (disabled != 0 ? "off" : "on") << ") repeated "
                      << repeat_sweeps << " random sweeps\n";
            return 1;
        }
        sflint::Fmpz class_order;
        sflint::Arb reference;
        const auto regulator = units.regulator();
        if (!published || !audit.final_result_published ||
            class_group.certification_status() !=
                    silex::CertificationMode::proven ||
            units.certification_status() !=
                    silex::CertificationMode::proven ||
            !class_group.order(sflint::FmpzRef(class_order)) ||
            !sflint::fmpz_is_one(sflint::FmpzConstRef(class_order)) ||
            units.free_rank() != 3 ||
            ::arb_set_str(reference.raw(), t10_regulator, 128) != 0 ||
            !regulator.has_value() ||
            ::arb_overlaps(regulator->raw(), reference.raw()) == 0) {
            std::cerr << "proven finish refinement growth: t = 10 not "
                         "published as proven with h = 1, unit rank 3 "
                         "(growth "
                      << (disabled != 0 ? "off" : "on") << ")\n";
            return 1;
        }
        if (class_group.relation_count() != expected_relations[disabled] ||
            class_group.relation_kernel_unit_count() !=
                    expected_kernel_units[disabled]) {
            std::cerr << "proven finish refinement growth: t = 10 (growth "
                      << (disabled != 0 ? "off" : "on") << ") published "
                      << class_group.relation_count() << " relations and "
                      << class_group.relation_kernel_unit_count()
                      << " kernel units, expected "
                      << expected_relations[disabled] << " and "
                      << expected_kernel_units[disabled] << "\n";
            return 1;
        }
    }
    // The repeat loop stops at the relation cap: the uncapped run publishes
    // at 88 relations, so a cap of 87 binds. The grown refinement still
    // repeats its sweep, the repeats end at the cap, and the transaction
    // declines without publishing any result or relations.
    {
        silex::ClassGroupComputeOptions capped = options;
        capped.max_relations = 87;
        TestHookAccess::reset_finish_refinement_repeat_sweeps();
        silex::ClassGroupContext class_group;
        silex::OrderUnitGroup units;
        detail::ClassUnitTransactionReport audit;
        (void)detail::compute_class_unit_transaction(
                units, class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), capped, 128, audit);
        const unsigned long repeat_sweeps =
                TestHookAccess::finish_refinement_repeat_sweeps();
        if (repeat_sweeps == 0 || audit.final_result_published ||
            class_group.relation_count() != 0) {
            std::cerr << "proven finish refinement growth: t = 10 with "
                         "max_relations 87 repeated "
                      << repeat_sweeps << " sweeps, published "
                      << audit.final_result_published << " with "
                      << class_group.relation_count() << " relations\n";
            return 1;
        }
    }
    return 0;
}

// A proven prepass random-relation refinement that grows its batch and finds
// no relation (TestHookAccess::set_finish_refinement_empty_passes) ends the
// prepass, as a reference refinement that finds no relation does, and the
// computation fails without publishing.  Only the grown surplus is dropped,
// so the scheduler's unmet request stays; dropping that request too would
// send the prepass back to the same failed finish check with the same
// random search.  x^4 - 10x^3 - 6x^2 + 10x + 1 (simplest quartic, t = 10)
// reaches a growing refinement after four failed finish checks of the plain
// prepass (the Galois-orbit crossover kept off, as in
// test_proven_finish_refinement_growth).
int test_proven_finish_refinement_empty_pass() {
    namespace detail = silex::detail;
    using detail::TestHookAccess;
    const ProvenGaloisCrossoverOff crossover_off;
    const slong t10[] = {1, 10, -6, -10};
    FieldSetup setup = setup_from_coefficients(t10, 4);
    sflint::Fmpz factor_base_bound;
    silex::ClassGroupComputeOptions options;
    if (!configure_matrix_options(options, factor_base_bound,
                                  setup.maximal_order,
                                  silex::CertificationMode::proven)) {
        std::cerr << "proven finish refinement empty pass: options "
                     "unavailable\n";
        return 1;
    }
    TestHookAccess::set_finish_refinement_empty_passes(1);
    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    detail::ClassUnitTransactionReport audit;
    const bool published = detail::compute_class_unit_transaction(
            units, class_group, setup.maximal_order,
            sflint::FmpzConstRef(factor_base_bound), options, 128, audit);
    const slong left = TestHookAccess::finish_refinement_empty_passes();
    TestHookAccess::set_finish_refinement_empty_passes(0);
    if (left != 0) {
        std::cerr << "proven finish refinement empty pass: t = 10 never "
                     "reached a growing refinement\n";
        return 1;
    }
    if (published || audit.final_result_published) {
        std::cerr << "proven finish refinement empty pass: t = 10 published "
                     "after a growing refinement that found no relation ("
                  << class_group.relation_count()
                  << " relations); the prepass should end there\n";
        return 1;
    }
    return 0;
}

// The proven prepass crossover to the Galois-orbit search
// (kProvenGaloisImageStallStart, run_relation_production_prepass_route_):
// after four failed analytic finish checks, the prepass of a degree-4
// Galois order trims its ideal lists to one prime per Galois orbit, adds
// the Galois images of its relations and divides candidates by their
// content (reference buch2.c 2.17.3: trim_list lines 3640-3653, add_rel
// lines 2380-2410, Fincke_Pohst_ideal lines 2540-2557), with the small_norm
// schedule started again.  x^4 - 10x^3 - 6x^2 + 10x + 1 (simplest quartic,
// t = 10) publishes the same class group and regulator as the plain
// prepass (88 relations, test_proven_finish_refinement_growth) with
// 26 relations (20 kernel units).  The counts change with any
// change to the relation search.
int test_proven_galois_crossover() {
    namespace detail = silex::detail;
    const slong t10[] = {1, 10, -6, -10};
    const char* const t10_regulator =
            "18.307001405872469213932667499922795904247568956747 +/- 1e-45";
    const slong expected_relations = 26;
    const slong expected_kernel_units = 20;
    FieldSetup setup = setup_from_coefficients(t10, 4);
    sflint::Fmpz factor_base_bound;
    silex::ClassGroupComputeOptions options;
    if (!configure_matrix_options(options, factor_base_bound,
                                  setup.maximal_order,
                                  silex::CertificationMode::proven)) {
        std::cerr << "proven Galois crossover: options unavailable\n";
        return 1;
    }
    // Orbit labels: every label is the smallest index of its orbit, the
    // primes of an orbit share (p, e, f), and an orbit has at most 4
    // primes (the group order divides it).  Some prime must move.
    {
        silex::FactorBase base(setup.maximal_order);
        detail::CyclotomicGaloisImages images;
        detail::SubfactorBaseSchedule schedule;
        if (!base.build_prime_ideal_norm_bounded(
                    sflint::FmpzConstRef(factor_base_bound)) ||
            !detail::prepare_field_automorphism_images(
                    images, setup.maximal_order) ||
            !detail::relation_search::build_factor_base_galois_orbit_labels(
                    schedule, base, images) ||
            static_cast<slong>(schedule.galois_orbit_labels.size()) !=
                    base.length()) {
            std::cerr << "proven Galois crossover: orbit labels unavailable\n";
            return 1;
        }
        const std::vector<slong>& labels = schedule.galois_orbit_labels;
        std::vector<slong> sizes(labels.size(), 0);
        bool moved = false;
        for (slong i = 0; i < base.length(); ++i) {
            const slong root = labels[static_cast<std::size_t>(i)];
            const silex::PrimeIdeal* a = base.prime_at(i);
            const silex::PrimeIdeal* b = base.prime_at(root);
            sflint::Fmpz pa, pb;
            if (root < 0 || root > i ||
                labels[static_cast<std::size_t>(root)] != root ||
                a == nullptr || b == nullptr ||
                !a->rational_prime(sflint::FmpzRef(pa)) ||
                !b->rational_prime(sflint::FmpzRef(pb)) ||
                ::fmpz_equal(pa.raw(), pb.raw()) == 0 ||
                a->ramification_index() != b->ramification_index() ||
                a->residue_degree() != b->residue_degree()) {
                std::cerr << "proven Galois crossover: bad orbit label at "
                          << i << "\n";
                return 1;
            }
            ++sizes[static_cast<std::size_t>(root)];
            moved = moved || root != i;
        }
        for (const slong size : sizes) {
            if (size != 0 && 4 % size != 0) {
                std::cerr << "proven Galois crossover: orbit of size "
                          << size << " does not divide 4\n";
                return 1;
            }
        }
        if (!moved) {
            std::cerr << "proven Galois crossover: no prime moves\n";
            return 1;
        }
    }
    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    detail::ClassUnitTransactionReport audit;
#if defined(SILEX_ENABLE_PROFILING) && SILEX_ENABLE_PROFILING
    long content_removed = 0;
    silex::DiagnosticsContext diagnostics;
    silex::diagnostics_context_init(diagnostics);
    silex::diagnostics_set_profiling(
            diagnostics, true,
            silex::diagnostics_module_bit(
                    silex::DiagnosticsModule::class_group),
            content_removed_callback, &content_removed);
    options.diagnostics = &diagnostics;
#endif
    const bool published = detail::compute_class_unit_transaction(
            units, class_group, setup.maximal_order,
            sflint::FmpzConstRef(factor_base_bound), options, 128, audit);
#if defined(SILEX_ENABLE_PROFILING) && SILEX_ENABLE_PROFILING
    if (content_removed == 0) {
        std::cerr << "proven Galois crossover: no candidate had its content "
                     "removed\n";
        return 1;
    }
#endif
    sflint::Fmpz class_order;
    sflint::Arb reference;
    const auto regulator = units.regulator();
    if (!published || !audit.final_result_published ||
        class_group.certification_status() !=
                silex::CertificationMode::proven ||
        units.certification_status() != silex::CertificationMode::proven ||
        !class_group.order(sflint::FmpzRef(class_order)) ||
        !sflint::fmpz_is_one(sflint::FmpzConstRef(class_order)) ||
        units.free_rank() != 3 ||
        ::arb_set_str(reference.raw(), t10_regulator, 128) != 0 ||
        !regulator.has_value() ||
        ::arb_overlaps(regulator->raw(), reference.raw()) == 0) {
        std::cerr << "proven Galois crossover: t = 10 not published as "
                     "proven with h = 1, unit rank 3\n";
        return 1;
    }
    if (class_group.relation_count() != expected_relations ||
        class_group.relation_kernel_unit_count() != expected_kernel_units) {
        std::cerr << "proven Galois crossover: t = 10 published "
                  << class_group.relation_count() << " relations and "
                  << class_group.relation_kernel_unit_count()
                  << " kernel units, expected " << expected_relations
                  << " and " << expected_kernel_units << "\n";
        return 1;
    }
    return 0;
}

// The grh small-field attempt's limit on rank-neutral relations left out of
// its relation budget (grh_small_field_rank_neutral_relation_limit,
// ClassGroupRelationSearchAccess::note_uncapped_rank_neutral_relation).  The
// limit is twice the budget, zero for a nonpositive budget and WORD_MAX when
// twice the budget overflows; a context leaves out no relation past its
// limit.  On x^8 - 2 (budget 39, so limit 78; see
// test_grh_small_field_budget_skips_rank_neutral_relations) the attempt
// leaves out fewer relations than the limit and publishes on the small base,
// bound 49.  With the limit forced to 5 it leaves out exactly 5, so the
// later rank-neutral relations count toward the budget again, and it still
// publishes on bound 49; with the limit forced to 1 the budget runs out
// below full rank and the transaction falls back to the minimum-size bound
// 100, as it did when every relation counted.  Trivial class group, unit
// rank 4, regulator 49.17218820648522678837446370955154812...
// GP 2.17: bnf = bnfinit(x^8 - 2, 1); bnf.cyc; bnf.reg.
int test_grh_small_field_rank_neutral_relation_limit() {
    namespace detail = silex::detail;
    using detail::TestHookAccess;
    using Access = detail::ClassGroupRelationSearchAccess;
    if (detail::grh_small_field_rank_neutral_relation_limit(-1) != 0 ||
        detail::grh_small_field_rank_neutral_relation_limit(0) != 0 ||
        detail::grh_small_field_rank_neutral_relation_limit(1) != 2 ||
        detail::grh_small_field_rank_neutral_relation_limit(39) != 78 ||
        detail::grh_small_field_rank_neutral_relation_limit(WORD_MAX / 2) !=
                2 * (WORD_MAX / 2) ||
        detail::grh_small_field_rank_neutral_relation_limit(
                WORD_MAX / 2 + 1) != WORD_MAX ||
        detail::grh_small_field_rank_neutral_relation_limit(WORD_MAX) !=
                WORD_MAX) {
        std::cerr << "grh small-field rank-neutral limit: unexpected limit "
                     "of a budget\n";
        return 1;
    }
    silex::ClassGroupContext context;
    if (Access::note_uncapped_rank_neutral_relation(context) ||
        Access::uncapped_rank_neutral_relations(context) != 0 ||
        !Access::set_rank_neutral_relation_limit(context, 0) ||
        Access::note_uncapped_rank_neutral_relation(context) ||
        !Access::set_rank_neutral_relation_limit(context, 1) ||
        !Access::note_uncapped_rank_neutral_relation(context) ||
        Access::note_uncapped_rank_neutral_relation(context) ||
        Access::uncapped_rank_neutral_relations(context) != 1 ||
        Access::capped_relation_count(context) != 0) {
        std::cerr << "grh small-field rank-neutral limit: a context left "
                     "out a relation past its limit\n";
        return 1;
    }

    const slong pure_x8_minus_2[] = {-2, 0, 0, 0, 0, 0, 0, 0};
    const char* regulator =
            "49.172188206485226788374463709551548122 +/- 1e-35";
    sflint::Fmpz bound;
    slong images = -1;
    slong left_out = -1;
    if (!grh_class_unit_transaction(bound, images, pure_x8_minus_2, 8, 1, 4,
                                    regulator, nullptr, &left_out) ||
        !sflint::fmpz_equal_si(sflint::FmpzConstRef(bound), 49) ||
        left_out <= 5 || left_out > 78) {
        std::cerr << "grh small-field rank-neutral limit: x^8 - 2 default "
                     "limit changed\n";
        return 1;
    }
    TestHookAccess::set_grh_small_field_rank_neutral_relation_limit_override(
            5);
    left_out = -1;
    const bool five_ok = grh_class_unit_transaction(
            bound, images, pure_x8_minus_2, 8, 1, 4, regulator, nullptr,
            &left_out);
    TestHookAccess::set_grh_small_field_rank_neutral_relation_limit_override(
            -1);
    if (!five_ok || !sflint::fmpz_equal_si(sflint::FmpzConstRef(bound), 49) ||
        left_out != 5) {
        std::cerr << "grh small-field rank-neutral limit: x^8 - 2 with limit "
                     "5 did not leave out exactly 5 relations\n";
        return 1;
    }
    TestHookAccess::set_grh_small_field_rank_neutral_relation_limit_override(
            1);
    const bool one_ok = grh_class_unit_transaction(
            bound, images, pure_x8_minus_2, 8, 1, 4, regulator);
    TestHookAccess::set_grh_small_field_rank_neutral_relation_limit_override(
            -1);
    if (!one_ok || !sflint::fmpz_equal_si(sflint::FmpzConstRef(bound), 100)) {
        std::cerr << "grh small-field rank-neutral limit: x^8 - 2 with limit "
                     "1 did not fall back to the minimum-size base\n";
        return 1;
    }
    return 0;
}

void count_unready_extraction_log(void* user,
                                  silex::DiagnosticsModule,
                                  silex::LogLevel,
                                  const char*,
                                  const char* message,
                                  const char*) noexcept {
    if (message != nullptr &&
        std::strstr(message, "did not yet produce a full-rank unit group") !=
                nullptr) {
        ++*static_cast<slong*>(user);
    }
}

// The early rank stall (grh_small_field_early_rank_stall) on a field where
// it must not stop the attempt: the first attempt on the small base is
// handed the stall storage (stable base, degree 6), and its K-th
// extraction below full unit rank prepares the automorphism data, finds
// none, and returns without stopping.  The attempt then reaches full rank
// and publishes on the small base: no early stop, no Galois-image retry,
// no images.
// x^6 - 28x^4 + 93x^3 - 92x^2 + 23x - 1 (signature (4, 1), field
// discriminant -450124, trivial automorphism group, class number 1, unit
// rank 4).  With 2-relation refills throughout (the refill growth after
// rank-stalled rounds turned off; with it the attempt reaches full rank
// after 4 such extractions) the first attempt makes at least
// kGrhSmallFieldEarlyStallExtractions (8 when written) unit extractions
// below full rank before it publishes; the count is read from the detail
// log of the extraction.  It depends on the defining polynomial through the
// embedding and relation order, so the polynomial is part of the fixture.
// GP 2.17: P = x^6 - 28*x^4 + 93*x^3 - 92*x^2 + 23*x - 1;
// nfdisc(P) (= -450124); #nfgaloisconj(P) (= 1); bnf = bnfinit(P, 1);
// bnf.cyc (= []); bnf.reg; bnfcertify(bnf) (= 1).
int test_grh_small_field_early_stall_without_automorphisms() {
    const slong sextic[] = {-1, 23, -92, 93, -28, 0};
    using silex::detail::TestHookAccess;
    slong unready = 0;
    silex::DiagnosticsContext diagnostics;
    silex::diagnostics_context_init(diagnostics);
    silex::diagnostics_set_logging(
            diagnostics, silex::LogLevel::detail,
            silex::diagnostics_module_bit(
                    silex::DiagnosticsModule::unit_group),
            count_unready_extraction_log, &unready);
    const unsigned long retries =
            TestHookAccess::grh_small_field_galois_image_retries();
    const unsigned long early_stalls =
            TestHookAccess::grh_small_field_early_rank_stalls();
    sflint::Fmpz bound;
    slong images = -1;
    TestHookAccess::set_rank_stall_refill_growth_disabled(true);
    const bool computed = grh_class_unit_transaction(
            bound, images, sextic, 6, 1, 4,
            "5.4523021715975588027565943168230461328997676 +/- 1e-35",
            &diagnostics);
    TestHookAccess::set_rank_stall_refill_growth_disabled(false);
    if (!computed) {
        std::cerr << "grh early stall without automorphisms: result "
                     "changed\n";
        return 1;
    }
    if (!sflint::fmpz_equal_si(sflint::FmpzConstRef(bound), 13)) {
        std::cerr << "grh early stall without automorphisms: the first "
                     "attempt on the small base (bound 13) did not "
                     "publish\n";
        return 1;
    }
    // The extraction count is read from the detail log, which a build with
    // SILEX_ENABLE_LOGGING off (the benchmarks preset) compiles out.
#if defined(SILEX_ENABLE_LOGGING) && SILEX_ENABLE_LOGGING
    if (unready < silex::detail::kGrhSmallFieldEarlyStallExtractions) {
        std::cerr << "grh early stall without automorphisms: only "
                  << unready << " extractions below full rank, the "
                     "extraction limit is not reached\n";
        return 1;
    }
#endif
    if (TestHookAccess::grh_small_field_early_rank_stalls() != early_stalls ||
        TestHookAccess::grh_small_field_galois_image_retries() != retries ||
        images != 0) {
        std::cerr << "grh early stall without automorphisms: the attempt "
                     "stopped or retried on a field without "
                     "automorphisms\n";
        return 1;
    }
    return 0;
}

// A wrong grh unit-rank deficit (relation_unit_rank_short) on the round
// that would count as the attempt's K-th extraction below full unit rank
// (kGrhSmallFieldEarlyStallExtractions) must not stop the attempt as
// rank-stalled without an extraction: that round runs its extraction, and
// the early stall fires only if the extraction is below full rank too.
// x^4 - 8x^3 - 6x^2 + 8x + 1 (simplest quartic, t = 8; cyclic of order 4,
// so the early stall finds automorphisms, as for t = 10 in
// test_grh_small_field_galois_image_retry) publishes from its first
// attempt on the small base (bound 13) and adds no images.  With the
// precheck forced short on K rounds, the first K - 1 skip their extraction
// and the K-th extracts: the attempt still publishes on the small base,
// without an early stop or a Galois-image retry.
// GP 2.17: bnf = bnfinit(x^4 - 8*x^3 - 6*x^2 + 8*x + 1, 1); bnf.cyc;
// bnf.reg; bnfcertify(bnf) (= 1).
int test_grh_unit_rank_precheck_wrong_deficit_at_early_stall() {
    const slong t8[] = {1, 8, -6, -8};
    using silex::detail::TestHookAccess;
    const slong limit = silex::detail::kGrhSmallFieldEarlyStallExtractions;
    const unsigned long retries =
            TestHookAccess::grh_small_field_galois_image_retries();
    const unsigned long early_stalls =
            TestHookAccess::grh_small_field_early_rank_stalls();
    const unsigned long skips = TestHookAccess::unit_rank_precheck_skips();
    sflint::Fmpz bound;
    slong images = -1;
    TestHookAccess::set_forced_unit_rank_precheck_short(limit);
    const bool computed = grh_class_unit_transaction(
            bound, images, t8, 4, 1, 3,
            "4.5032585412471609150444282297925976155182947046374 "
            "+/- 1e-45");
    TestHookAccess::set_forced_unit_rank_precheck_short(0);
    if (!computed ||
        !sflint::fmpz_equal_si(sflint::FmpzConstRef(bound), 13) ||
        images != 0) {
        std::cerr << "grh precheck wrong deficit at the early stall: t = 8 "
                     "not published from its first attempt\n";
        return 1;
    }
    if (TestHookAccess::grh_small_field_early_rank_stalls() != early_stalls ||
        TestHookAccess::grh_small_field_galois_image_retries() != retries) {
        std::cerr << "grh precheck wrong deficit at the early stall: the "
                     "attempt stopped or retried\n";
        return 1;
    }
    if (TestHookAccess::unit_rank_precheck_skips() !=
        skips + static_cast<unsigned long>(limit - 1)) {
        std::cerr << "grh precheck wrong deficit at the early stall: "
                  << TestHookAccess::unit_rank_precheck_skips() - skips
                  << " extractions skipped, expected " << limit - 1 << "\n";
        return 1;
    }
    return 0;
}

// The margin of the early rank stall (kGrhSmallFieldEarlyStallExtractions,
// grh_small_field_early_rank_stall) on the production path (no floor
// forced, default refills).  The stop fires at the K-th unit extraction
// below full rank of a first attempt, so K is safe when it exceeds every
// such run of an attempt that publishes, and cheapest when it exceeds the
// longest by one.  The longest on the measured grh corpus is 5, on
// simplest quartic t = 10, so K = 6: at K = 5 that row stops early and pays
// the Galois-image retry, and with any larger K this test fails too.
// x^4 - 10x^3 - 6x^2 + 10x + 1 (t = 10; D = 390224, h = 1, unit rank 3) and
// x^4 - 6x^3 - 6x^2 + 6x + 1 (t = 6; D = 35152, h = 1, unit rank 3, cyclic
// of order 4) publish from their first attempt on the small base: no early
// stop, no retry, no images; t = 10 makes exactly K - 1 extractions below
// full rank, t = 6 fewer (4).  x^4 - 7 (h = 2, unit rank 2), the corpus
// row that does need the retry, stops at the K-th such extraction (with
// K = 8 it ran on to its relation budget after 6) and publishes through the
// retry with images.  It now skips that first attempt and runs the retry
// directly (test_grh_small_field_direct_galois_image_retry), so this test
// runs with the direct retry disabled, the route of every field the
// direct-retry check declines.  Bounds: the small bases 49, 16 and 14.
// GP 2.17: bnf = bnfinit(f, 1); bnf.cyc; bnf.reg; bnfcertify(bnf) (= 1);
// nfdisc(f); polgalois(f) (t = 6: C(4)).
int grh_small_field_early_stall_margin_rows() {
    using silex::detail::TestHookAccess;
    const slong limit = silex::detail::kGrhSmallFieldEarlyStallExtractions;
    struct Row {
        const char* name;
        slong coefficients[4];
        slong class_number;
        slong unit_rank;
        const char* regulator;
        slong small_base_bound;
        bool retries;
    };
    const Row rows[] = {
            {"simplest quartic t = 10",
             {1, 10, -6, -10},
             1,
             3,
             "18.307001405872469213932667499922795904247568956747 +/- 1e-45",
             49,
             false},
            {"simplest quartic t = 6",
             {1, 6, -6, -6},
             1,
             3,
             "8.9306200100541384909665729219922797862049810554 +/- 1e-45",
             16,
             false},
            {"x^4 - 7",
             {-7, 0, 0, 0},
             2,
             2,
             "14.229975145405511722395637833443108790 +/- 1e-35",
             14,
             true},
    };
    slong longest_published_run = -1;
    for (const Row& row : rows) {
        const unsigned long retries =
                TestHookAccess::grh_small_field_galois_image_retries();
        const unsigned long early_stalls =
                TestHookAccess::grh_small_field_early_rank_stalls();
        TestHookAccess::reset_grh_small_field_last_unready_extractions();
        sflint::Fmpz bound;
        slong images = -1;
        if (!grh_class_unit_transaction(bound, images, row.coefficients, 4,
                                        row.class_number, row.unit_rank,
                                        row.regulator) ||
            !sflint::fmpz_equal_si(sflint::FmpzConstRef(bound),
                                   row.small_base_bound)) {
            std::cerr << "grh early stall margin: " << row.name
                      << " not published on the small base\n";
            return 1;
        }
        const slong unready =
                TestHookAccess::grh_small_field_last_unready_extractions();
        if (unready < 0) {
            std::cerr << "grh early stall margin: " << row.name
                      << " had no grh small-field first attempt that could "
                         "stop early\n";
            return 1;
        }
        const unsigned long expected = row.retries ? 1 : 0;
        if (TestHookAccess::grh_small_field_galois_image_retries() !=
                    retries + expected ||
            TestHookAccess::grh_small_field_early_rank_stalls() !=
                    early_stalls + expected ||
            (row.retries ? images <= 0 : images != 0)) {
            std::cerr << "grh early stall margin: " << row.name
                      << (row.retries ? " did not stop at the extraction "
                                        "limit and publish through"
                                      : " paid")
                      << " the Galois-image retry (" << unready
                      << " extractions below full rank, limit " << limit
                      << ")\n";
            return 1;
        }
        if (row.retries) {
            if (unready != limit) {
                std::cerr << "grh early stall margin: " << row.name
                          << " stopped after " << unready
                          << " extractions below full rank, limit "
                          << limit << "\n";
                return 1;
            }
        } else if (unready > longest_published_run) {
            longest_published_run = unready;
        }
    }
    if (longest_published_run != limit - 1) {
        std::cerr << "grh early stall margin: the longest run of "
                     "extractions below full rank on a publishing first "
                     "attempt is "
                  << longest_published_run << ", limit " << limit
                  << "; kGrhSmallFieldEarlyStallExtractions is no longer "
                     "one above it\n";
        return 1;
    }
    return 0;
}

int test_grh_small_field_early_stall_margin() {
    silex::detail::TestHookAccess::set_grh_small_field_direct_retry_disabled(
            true);
    const int status = grh_small_field_early_stall_margin_rows();
    silex::detail::TestHookAccess::set_grh_small_field_direct_retry_disabled(
            false);
    return status;
}

// The grh small-field direct Galois-image retry
// (compute_class_unit_transaction): on a field that can take the retry and
// that the direct-retry check finds not normal with automorphisms, the
// transaction skips the first attempt and runs the retry at once.
// x^4 - 7 (automorphisms x -> +-x, not normal; h = 2, unit rank 2) on the
// production path (no floor forced): the order bound over the first
// kGrhSmallFieldDirectRetryBoundPrimes tested primes is 2 (2 roots modulo
// 103), so it takes the direct retry and publishes on the small base
// (bound 14) with images, with no first attempt and so no early stall.
// With the direct retry disabled the first attempt stops at the early rank
// stall and the retry publishes the same result: the same base, class
// number, regulator, relation count and number of Galois-image relations.
// Simplest quartic t = 6 (cyclic of order 4, normal) declines and publishes
// from its first attempt, without images, as in
// test_grh_small_field_early_stall_margin.
// GP 2.17: bnf = bnfinit(f, 1); bnf.cyc; bnf.reg; bnfcertify(bnf) (= 1);
// nfgaloisconj(f); polrootsmod(f, 103).
int test_grh_small_field_direct_galois_image_retry() {
    using silex::detail::TestHookAccess;
    const slong pure_x4_minus_7[] = {-7, 0, 0, 0};
    const char* regulator =
            "14.229975145405511722395637833443108790 +/- 1e-35";
    struct Route {
        sflint::Fmpz bound;
        slong images = -1;
        slong relations = -1;
        unsigned long retries = 0;
        unsigned long direct = 0;
        unsigned long early_stalls = 0;
    };
    Route route[2];
    for (int disabled = 0; disabled < 2; ++disabled) {
        Route& r = route[disabled];
        const unsigned long retries =
                TestHookAccess::grh_small_field_galois_image_retries();
        const unsigned long direct =
                TestHookAccess::grh_small_field_direct_galois_image_retries();
        const unsigned long early_stalls =
                TestHookAccess::grh_small_field_early_rank_stalls();
        TestHookAccess::set_grh_small_field_direct_retry_disabled(
                disabled != 0);
        const bool ok = grh_class_unit_transaction(
                r.bound, r.images, pure_x4_minus_7, 4, 2, 2, regulator,
                nullptr, nullptr, &r.relations);
        TestHookAccess::set_grh_small_field_direct_retry_disabled(false);
        if (!ok) {
            std::cerr << "grh direct Galois-image retry: x^4 - 7 not "
                         "published"
                      << (disabled != 0 ? " with the direct retry disabled"
                                        : "")
                      << "\n";
            return 1;
        }
        r.retries =
                TestHookAccess::grh_small_field_galois_image_retries() -
                retries;
        r.direct = TestHookAccess::
                           grh_small_field_direct_galois_image_retries() -
                   direct;
        r.early_stalls =
                TestHookAccess::grh_small_field_early_rank_stalls() -
                early_stalls;
    }
    if (route[0].direct != 1 || route[0].retries != 1 ||
        route[0].early_stalls != 0) {
        std::cerr << "grh direct Galois-image retry: x^4 - 7 did not skip "
                     "its first attempt for the retry\n";
        return 1;
    }
    if (route[1].direct != 0 || route[1].retries != 1 ||
        route[1].early_stalls != 1) {
        std::cerr << "grh direct Galois-image retry: x^4 - 7 with the "
                     "direct retry disabled did not stall and retry\n";
        return 1;
    }
    if (!sflint::fmpz_equal_si(sflint::FmpzConstRef(route[0].bound), 14) ||
        !sflint::fmpz_equal(sflint::FmpzConstRef(route[0].bound),
                            sflint::FmpzConstRef(route[1].bound)) ||
        route[0].images <= 0 || route[0].images != route[1].images ||
        route[0].relations != route[1].relations) {
        std::cerr << "grh direct Galois-image retry: x^4 - 7 published "
                     "differently on the direct retry\n";
        return 1;
    }
    const slong t6[] = {1, 6, -6, -6};
    const unsigned long direct =
            TestHookAccess::grh_small_field_direct_galois_image_retries();
    const unsigned long retries =
            TestHookAccess::grh_small_field_galois_image_retries();
    sflint::Fmpz bound;
    slong images = -1;
    if (!grh_class_unit_transaction(
                bound, images, t6, 4, 1, 3,
                "8.9306200100541384909665729219922797862049810554 +/- 1e-45") ||
        !sflint::fmpz_equal_si(sflint::FmpzConstRef(bound), 16) ||
        images != 0 ||
        TestHookAccess::grh_small_field_direct_galois_image_retries() !=
                direct ||
        TestHookAccess::grh_small_field_galois_image_retries() != retries) {
        std::cerr << "grh direct Galois-image retry: the normal simplest "
                     "quartic t = 6 did not publish from its first "
                     "attempt\n";
        return 1;
    }
    // x^4 + 2x^3 + 3x^2 + 5x + 13 (S4, D = 331425, signature (0, 2),
    // class group C4) has 2, 0, 2 roots modulo 103, 107, 109, so the prefix
    // bound is 2, but no automorphism: the check prepares the data, finds
    // none and declines.  With no relation left out (limit 0) the first
    // attempt stalls below full unit rank; the retry must reuse the check's
    // answer and not run, and the transaction publishes as with the direct
    // retry disabled.
    // GP 2.17: bnf = bnfinit(f, 1); bnf.cyc; bnf.reg; bnfcertify(bnf) (= 1);
    // polgalois(f); nfgaloisconj(f); polrootsmod(f, p), p = 103, 107, 109.
    const slong s4[] = {13, 5, 3, 2};
    const char* s4_regulator =
            "10.470034332475654918808692520681673639084872288388 +/- 1e-45";
    Route s4_route[2];
    for (int disabled = 0; disabled < 2; ++disabled) {
        Route& r = s4_route[disabled];
        const unsigned long s4_retries =
                TestHookAccess::grh_small_field_galois_image_retries();
        const unsigned long s4_direct =
                TestHookAccess::grh_small_field_direct_galois_image_retries();
        TestHookAccess::set_grh_small_field_direct_retry_disabled(
                disabled != 0);
        TestHookAccess::
                set_grh_small_field_rank_neutral_relation_limit_override(0);
        const bool ok = grh_class_unit_transaction(
                r.bound, r.images, s4, 4, 4, 1, s4_regulator, nullptr,
                nullptr, &r.relations);
        TestHookAccess::
                set_grh_small_field_rank_neutral_relation_limit_override(-1);
        TestHookAccess::set_grh_small_field_direct_retry_disabled(false);
        r.retries = TestHookAccess::grh_small_field_galois_image_retries() -
                    s4_retries;
        r.direct = TestHookAccess::
                           grh_small_field_direct_galois_image_retries() -
                   s4_direct;
        if (!ok) {
            std::cerr << "grh direct Galois-image retry: the S4 quartic "
                         "x^4 + 2x^3 + 3x^2 + 5x + 13 not published\n";
            return 1;
        }
    }
    if (s4_route[0].direct != 0 || s4_route[0].retries != 0 ||
        s4_route[1].retries != 0 || s4_route[0].images != 0 ||
        !sflint::fmpz_equal(sflint::FmpzConstRef(s4_route[0].bound),
                            sflint::FmpzConstRef(s4_route[1].bound)) ||
        s4_route[0].relations != s4_route[1].relations) {
        std::cerr << "grh direct Galois-image retry: the S4 quartic "
                     "x^4 + 2x^3 + 3x^2 + 5x + 13 took a Galois-image retry\n";
        return 1;
    }
    return 0;
}

// A grh request of positive unit rank may take factor-base generation from
// GRH: its base contains every prime ideal of norm at most the GRH bound
// min(BDF, Bach) (Bach 1990, Thm 4; Belabas-Diaz y Diaz-Friedman 2008,
// Cor 2.2), so the analytic index-one test may accept although the base
// stays below the Minkowski-type bound (factor_base_class_group_bound; see
// docs/reference/algorithms_and_sources.rst, "Class groups and order
// units").  These fields used to fail closed for want of Minkowski-type
// coverage.  The pair must now be published with exactly the grh label on
// both objects, the class order must match the proven control, and the
// GRH coverage must never show up as unconditional evidence: generation is
// not `verified` and relation saturation is not `verified`.  The default
// (uncapped) resource options are used on purpose (max_relations =
// WORD_MAX), so a regression that loses the acceptance would show up as a
// ctest timeout rather than a silent cap.
// x^3 + x + 200: D = -1080004, class group Z/2 (GP 2.17
// bnfinit(x^3 + x + 200, 1)); x^2 - 100003: D = 400012, h = 1 (GP 2.17
// quadclassunit(400012)).
int test_grh_generation_below_minkowski_bound() {
    struct Row {
        const char* name;
        std::vector<slong> coefficients;
        ulong proven_class_order;
        // The grh policy's selected factor-base bound for this exact
        // field, as independently recorded by the CLI-driven
        // `assert_grh_generation_below_minkowski` in
        // test_class_unit_instance.py (its `factor_base_bound`).  Checked
        // below against the Minkowski-type bound computed here, so that a
        // change to either bound's sizing cannot silently turn this into a
        // test of unconditional generation.
        ulong grh_selected_factor_base_bound;
    };
    const Row rows[] = {
            {"grh cubic x^3 + x + 200 below the Minkowski-type bound",
             {200, 1, 0},
             2,
             76},
            {"grh real quadratic x^2 - 100003 below the Minkowski-type "
             "bound",
             {-100003, 0},
             1,
             160},
    };

    for (const Row& row : rows) {
        FieldSetup setup = setup_from_coefficients(
                row.coefficients.data(),
                static_cast<slong>(row.coefficients.size()));
        sflint::Fmpz factor_base_bound;
        silex::ClassGroupComputeOptions options;
        if (!configure_matrix_options(options, factor_base_bound,
                                      setup.maximal_order,
                                      silex::CertificationMode::grh)) {
            std::cerr << row.name << ": options unavailable\n";
            return 1;
        }
        // Precondition: the Minkowski-type bound must exceed the grh
        // policy's selected bound, or factor-base generation would verify
        // unconditionally and GRH generation would not be exercised.
        assert(sflint::fmpz_cmp_ui(
                       sflint::FmpzConstRef(factor_base_bound),
                       row.grh_selected_factor_base_bound) > 0);
        options.max_candidates = WORD_MAX;
        options.max_relations = WORD_MAX;

        silex::ClassGroupContext class_group;
        silex::OrderUnitGroup units;
        sflint::Fmpz grh_class_order;
        if (!units.compute_with_class_group(
                    class_group, setup.maximal_order,
                    sflint::FmpzConstRef(factor_base_bound), options, 128) ||
            class_group.certification_status() !=
                    silex::CertificationMode::grh ||
            units.certification_status() != silex::CertificationMode::grh ||
            !class_group.order(sflint::FmpzRef(grh_class_order)) ||
            sflint::fmpz_cmp_ui(sflint::FmpzConstRef(grh_class_order),
                                row.proven_class_order) != 0) {
            std::cerr << row.name << ": grh request did not succeed\n";
            return 1;
        }
        // GRH coverage is never reported as unconditional evidence.
        if (class_group.factor_base_generation_status() ==
                    silex::ProofState::verified ||
            class_group.factor_base_generation_checked_status() ==
                    silex::ProofState::verified ||
            class_group.relation_saturation_status() ==
                    silex::ProofState::verified) {
            std::cerr << row.name
                      << ": GRH generation reported as verified\n";
            return 1;
        }

        silex::ClassGroupComputeOptions proven_options;
        if (!configure_matrix_options(proven_options, factor_base_bound,
                                      setup.maximal_order,
                                      silex::CertificationMode::proven)) {
            std::cerr << row.name << ": proven options unavailable\n";
            return 1;
        }
        silex::ClassGroupContext proven_class_group;
        silex::OrderUnitGroup proven_units;
        sflint::Fmpz class_order;
        if (!proven_units.compute_with_class_group(
                    proven_class_group, setup.maximal_order,
                    sflint::FmpzConstRef(factor_base_bound), proven_options,
                    128) ||
            proven_class_group.certification_status() !=
                    silex::CertificationMode::proven ||
            !proven_class_group.order(sflint::FmpzRef(class_order)) ||
            sflint::fmpz_cmp_ui(sflint::FmpzConstRef(class_order),
                                row.proven_class_order) != 0) {
            std::cerr << row.name << ": proven control failed\n";
            return 1;
        }

        // Proven promotion still needs unconditional generation.  Proven
        // units, together with whatever analytic record the grh run left
        // (an unconditional L(1, chi) value for the real quadratic field),
        // must not promote a class group whose base covers only the GRH
        // bound, and the failed attempt leaves the grh label in place.
        if (class_group.try_certify_with_units(
                    proven_units, silex::CertificationMode::proven, 128) ||
            class_group.certification_status() !=
                    silex::CertificationMode::grh ||
            class_group.factor_base_generation_status() ==
                    silex::ProofState::verified) {
            std::cerr << row.name
                      << ": GRH-only generation promoted to proven\n";
            return 1;
        }
    }
    return 0;
}

// A `proven` class/unit computation on a real quadratic field with h > 1
// is certified by the saturation proof that try_certify_with_units runs
// before the unconditional L(1, chi) index-one test: with generation
// checked to the required bound, a verified ell-local record at every
// ell | h_cand (here only ell = 2) makes relation_saturation_status()
// `verified` (class_group.hpp), and no analytic check runs.  The `grh` run
// on the same field takes the
// grh acceptance route, which records a Belabas-Friedman analytic check
// (`grh`) and leaves relation saturation unchecked;
// try_certify_class_unit_with_zeta then proves that grh pair through the
// same unconditional index-one argument, computing L(1, chi) itself.  The
// grh run needs a factor base that reaches the Minkowski-type bound, which
// depends on the field:
//  - x^2 - 170 (discriminant 680, Cl = Z/2 x Z/2) runs on the production
//    path: its grh base is 13, equal to the bound
//    floor(sqrt(680) / 2) = 13.  A search of x^2 - n and the odd-
//    discriminant forms below |D| = 30000 found no other field with two
//    invariants, a grh base equal to the bound, and a successful proven run
//    (x^2 - 255 meets the first two but its proven run fails to compute).
//  - x^2 - 12905 (D = 5 * 29 * 89) and x^2 - 210 run with the small-field
//    floor forced (with_grh_small_field_floor_forced).  Unforced their grh
//    bases (18 and 13) fall short of the bounds 56 and 14, so they publish
//    grh/bdf generation and zeta promotion of the grh result fails closed;
//    the forced floor lifts them to the bounds.  These rows are
//    regression pins on a test-only base, not production coverage; the
//    invariants separate Z/2 x Z/8 from Z/4 x Z/4.
// Expected class groups from GP 2.17.4 bnfinit and bnfcertify:
// Q(sqrt(170)) has Cl = Z/2 x Z/2 (h = 4), Q(sqrt(12905)) has
// Cl = Z/2 x Z/8 (h = 16), Q(sqrt(210)) has Cl = Z/2 x Z/2 (h = 4).
struct RealQuadraticSaturationRow {
    slong radicand;
    ulong class_order;
    ulong invariants[2];
    const char* name;
};

int check_real_quadratic_h_gt_one_proven_saturation(
        const RealQuadraticSaturationRow* rows, std::size_t row_count) {
    for (std::size_t row_index = 0; row_index < row_count; ++row_index) {
        const RealQuadraticSaturationRow& row = rows[row_index];
        const slong quadratic[] = {-row.radicand, 0};
        FieldSetup setup = setup_from_coefficients(quadratic, 2);

        for (const silex::CertificationMode requested :
             {silex::CertificationMode::proven,
              silex::CertificationMode::grh}) {
            const bool proven = requested == silex::CertificationMode::proven;
            sflint::Fmpz factor_base_bound;
            silex::ClassGroupComputeOptions options;
            if (!configure_matrix_options(options, factor_base_bound,
                                          setup.maximal_order, requested)) {
                std::cerr << row.name << ": options unavailable\n";
                return 1;
            }

            silex::ClassGroupContext class_group;
            silex::OrderUnitGroup units;
            if (!units.compute_with_class_group(
                        class_group, setup.maximal_order,
                        sflint::FmpzConstRef(factor_base_bound), options,
                        128)) {
                std::cerr << row.name << ": class/unit computation failed\n";
                return 1;
            }

            sflint::Fmpz class_order;
            if (!class_group.order(sflint::FmpzRef(class_order)) ||
                sflint::fmpz_cmp_ui(sflint::FmpzConstRef(class_order),
                                    row.class_order) != 0 ||
                class_group.invariant_count() != 2 ||
                !units.is_set() || units.free_rank() != 1) {
                std::cerr << row.name << ": unexpected class/unit data\n";
                return 1;
            }
            if (class_group.certification_status() != requested ||
                units.certification_status() != requested) {
                std::cerr << row.name << ": unexpected labels\n";
                return 1;
            }
            // The proven run records no analytic check, the grh run a
            // Belabas-Friedman one.
            if (class_group.analytic_class_regulator_status() !=
                        (proven ? silex::ProofState::not_checked
                                : silex::ProofState::verified) ||
                class_group.analytic_class_regulator_certification() !=
                        (proven ? silex::CertificationMode::unknown
                                : silex::CertificationMode::grh)) {
                std::cerr << row.name << ": unexpected analytic check\n";
                return 1;
            }

            if (proven) {
                if (class_group.factor_base_generation_checked_status() !=
                            silex::ProofState::verified ||
                    class_group.relation_saturation_status() !=
                            silex::ProofState::verified ||
                    class_group.unit_proof_status() !=
                            silex::ProofState::verified ||
                    class_group.regulator_proof_status() !=
                            silex::ProofState::verified) {
                    std::cerr << row.name
                              << ": proven run left a proof component "
                                 "unverified\n";
                    return 1;
                }
                // One verified ell-local record, at 2 = the only prime
                // dividing h: the saturation proof set the status.  The
                // invariants separate Z/2 x Z/8 from Z/4 x Z/4.
                const std::optional<silex::ClassGroupRelationSaturationRecord>
                        record = class_group.relation_saturation_record(0);
                if (class_group.relation_saturation_record_count() != 1 ||
                    !record.has_value() ||
                    record->status != silex::ProofState::verified ||
                    !sflint::fmpz_equal_si(sflint::FmpzConstRef(record->ell),
                                           2)) {
                    std::cerr << row.name
                              << ": proven run lacks the saturation record\n";
                    return 1;
                }
                for (slong i = 0; i < 2; ++i) {
                    sflint::Fmpz invariant;
                    if (!class_group.invariant(sflint::FmpzRef(invariant),
                                               i) ||
                        sflint::fmpz_cmp_ui(sflint::FmpzConstRef(invariant),
                                            row.invariants[i]) != 0) {
                        std::cerr << row.name << ": unexpected invariants\n";
                        return 1;
                    }
                }
            } else if (class_group.factor_base_generation_checked_status() !=
                               silex::ProofState::verified ||
                       class_group.relation_saturation_status() !=
                               silex::ProofState::not_checked ||
                       class_group.relation_saturation_record_count() != 0 ||
                       class_group.unit_proof_status() !=
                               silex::ProofState::not_checked ||
                       class_group.regulator_proof_status() !=
                               silex::ProofState::not_checked) {
                // The grh acceptance route proves no unit index and runs no
                // saturation proof, so these stay as the run left them.
                std::cerr << row.name << ": grh run changed proof statuses\n";
                return 1;
            }

            // The public zeta entry point proves the grh pair: the
            // unconditional L(1, chi) index-one check proves the units and
            // saturates the relations at every prime.
            if (!proven &&
                (!class_group.try_certify_class_unit_with_zeta(units, 128) ||
                 class_group.certification_status() !=
                         silex::CertificationMode::proven ||
                 units.certification_status() !=
                         silex::CertificationMode::proven ||
                 class_group.relation_saturation_status() !=
                         silex::ProofState::verified ||
                 class_group.relation_saturation_record_count() != 0 ||
                 class_group.unit_proof_status() !=
                         silex::ProofState::verified ||
                 class_group.regulator_proof_status() !=
                         silex::ProofState::verified)) {
                std::cerr << row.name << ": zeta entry point did not prove "
                                         "the grh pair\n";
                return 1;
            }
        }
    }
    return 0;
}

// x^5 - 2x^4 + x^3 + x^2 - 3x + 1 (discriminant -11119), proven.  Source
// relation completion (buch2.c:Buchall_param) sets
// `cache.end = cache.last` after every small_norm pass, so after the
// validation target grows the next request comes from the rank deficit
// alone, and the relation-production prepass extends the first candidate.
// This pins that route and the fundamental-unit basis it publishes.  With a
// stale surplus target the extension made no progress, the candidate was
// restarted, and the result had 12 relations, 9 relation-kernel units and
// the free units 1 - x, -3 + x + x^2 - 2x^3 + x^4 and 1 - x + x^2.
int test_quintic_disc11119_proven_prepass_route() {
    const slong quintic_disc11119[] = {1, -3, 1, 1, -2};
    const char* name = "quintic discriminant -11119 proven prepass route";
    FieldSetup setup = setup_from_coefficients(quintic_disc11119, 5);

    sflint::Fmpz factor_base_bound;
    silex::ClassGroupComputeOptions options;
    if (!configure_matrix_options(options, factor_base_bound,
                                  setup.maximal_order,
                                  silex::CertificationMode::proven)) {
        std::cerr << name << ": options unavailable\n";
        return 1;
    }
    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    if (!units.compute_with_class_group(
                class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128)) {
        std::cerr << name << ": class/unit computation failed\n";
        return 1;
    }
    sflint::Fmpz class_order;
    if (!class_group.order(sflint::FmpzRef(class_order)) ||
        !sflint::fmpz_is_one(sflint::FmpzConstRef(class_order)) ||
        !units.is_set() || units.free_rank() != 3 ||
        class_group.certification_status() !=
                silex::CertificationMode::proven ||
        units.certification_status() != silex::CertificationMode::proven) {
        std::cerr << name << ": unexpected class/unit data\n";
        return 1;
    }
    // Regulator 1.1965526760412351038 (GP 2.17 bnfinit(x^5 - 2*x^4 + x^3 +
    // x^2 - 3*x + 1, 1).reg).
    sflint::Arb regulator;
    sflint::Arb expected_regulator;
    // The decimal is truncated, so widen it to a 2^-60 ball.
    if (!units.regulator(sflint::ArbRef(regulator)) ||
        ::arb_set_str(expected_regulator.raw(), "1.1965526760412351038",
                      128) != 0 ||
        (::arb_add_error_2exp_si(expected_regulator.raw(), -60), false) ||
        ::arb_overlaps(regulator.raw(), expected_regulator.raw()) == 0) {
        std::cerr << name << ": regulator does not match GP\n";
        return 1;
    }
    if (class_group.relation_count() != 22 ||
        class_group.relation_kernel_unit_count() != 19) {
        std::cerr << name << ": unexpected route, relations="
                  << class_group.relation_count() << " kernel_units="
                  << class_group.relation_kernel_unit_count() << "\n";
        return 1;
    }
    // FLINT strings of 2 - x + x^3 - x^4, 3 - x - x^2 + 2x^3 - x^4 and
    // -2 + 2x - 2x^3 + x^4.
    const char* const expected_units[] = {
            "5  2 -1 0 1 -1", "5  3 -1 -1 2 -1", "5  -2 2 0 -2 1"};
    for (slong i = 0; i < units.free_rank(); ++i) {
        silex::FactoredElement generator(setup.field);
        silex::Element expanded(setup.field);
        sflint::FmpqPoly value;
        if (!units.free_generator(generator, i) ||
            !generator.evaluate(expanded) ||
            !expanded.get_fmpq_poly(sflint::FmpqPolyRef(value))) {
            std::cerr << name << ": unit " << i << " unavailable\n";
            return 1;
        }
        char* text = ::fmpq_poly_get_str(value.raw());
        const bool match = std::strcmp(text, expected_units[i]) == 0;
        if (!match) {
            std::cerr << name << ": unit " << i << " is " << text << "\n";
        }
        ::flint_free(text);
        if (!match) {
            return 1;
        }
    }
    return 0;
}

int test_real_quadratic_h_gt_one_proven_saturation() {
    const RealQuadraticSaturationRow rows[] = {
            {170, 4, {2, 2}, "real quadratic x^2 - 170 saturation status"},
    };
    return check_real_quadratic_h_gt_one_proven_saturation(rows, 1);
}

int test_real_quadratic_h_gt_one_proven_saturation_floored() {
    const RealQuadraticSaturationRow rows[] = {
            {12905, 16, {2, 8},
             "real quadratic x^2 - 12905 saturation status (floored)"},
            {210, 4, {2, 2},
             "real quadratic x^2 - 210 saturation status (floored)"},
    };
    return check_real_quadratic_h_gt_one_proven_saturation(rows, 2);
}

// x^2 - x - 393757 (D = 1575029 = 1255^2 + 4), proven.  h = 89, Cl = Z/89,
// regulator 7.1348914864758365698 (GP 2.17 bnfinit(x^2 - x - 393757, 1) and
// bnfcertify = 1).  The class group is proven by relation saturation at
// ell = 89, which needs degree-one primes over auxiliary primes
// q = 1 mod 89.  The only such q below 1000 is 179, and it is inert
// (kronecker(D, 179) = -1); the first split one is 2671.  The proof scans q
// with no fixed bound, as source 2.17.3 buch3.c:primecertify does; a scan
// that stopped at q = 1000 found no column and failed closed.
int test_real_quadratic_proven_saturation_aux_prime_above_1000() {
    const slong quadratic[] = {-393757, -1};
    const char* name = "real quadratic D = 1575029 proven saturation at 89";
    FieldSetup setup = setup_from_coefficients(quadratic, 2);

    sflint::Fmpz factor_base_bound;
    silex::ClassGroupComputeOptions options;
    if (!configure_matrix_options(options, factor_base_bound,
                                  setup.maximal_order,
                                  silex::CertificationMode::proven)) {
        std::cerr << name << ": options unavailable\n";
        return 1;
    }
    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    if (!units.compute_with_class_group(
                class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128)) {
        std::cerr << name << ": class/unit computation failed\n";
        return 1;
    }
    sflint::Fmpz class_order;
    sflint::Fmpz invariant;
    if (!class_group.order(sflint::FmpzRef(class_order)) ||
        sflint::fmpz_cmp_ui(sflint::FmpzConstRef(class_order), 89) != 0 ||
        class_group.invariant_count() != 1 ||
        !class_group.invariant(sflint::FmpzRef(invariant), 0) ||
        sflint::fmpz_cmp_ui(sflint::FmpzConstRef(invariant), 89) != 0 ||
        !units.is_set() || units.free_rank() != 1 ||
        class_group.certification_status() !=
                silex::CertificationMode::proven ||
        units.certification_status() != silex::CertificationMode::proven ||
        class_group.relation_saturation_status() !=
                silex::ProofState::verified) {
        std::cerr << name << ": unexpected class/unit data\n";
        return 1;
    }
    bool ell_verified = false;
    for (slong i = 0; i < class_group.relation_saturation_record_count();
         ++i) {
        const std::optional<silex::ClassGroupRelationSaturationRecord>
                record = class_group.relation_saturation_record(i);
        if (record.has_value() &&
            sflint::fmpz_cmp_ui(sflint::FmpzConstRef(record->ell), 89) == 0 &&
            record->status == silex::ProofState::verified) {
            ell_verified = true;
        }
    }
    if (!ell_verified) {
        std::cerr << name << ": no verified saturation record at 89\n";
        return 1;
    }
    sflint::Arb regulator;
    sflint::Arb expected_regulator;
    // The decimal is truncated, so widen it to a 2^-60 ball.
    if (!units.regulator(sflint::ArbRef(regulator)) ||
        ::arb_set_str(expected_regulator.raw(), "7.1348914864758365698",
                      128) != 0 ||
        (::arb_add_error_2exp_si(expected_regulator.raw(), -60), false) ||
        ::arb_overlaps(regulator.raw(), expected_regulator.raw()) == 0) {
        std::cerr << name << ": regulator does not match GP\n";
        return 1;
    }
    return 0;
}

// x^2 - x - 25000001 (D = 100000005), proven.  h = 212, Cl = Z/2 x Z/106
// (invariants in increasing order), regulator 18.19753721763815524762
// (GP 2.17.4 bnfinit(pol, 1), bnfcertify = 1).  The saturation proof
// leaves verified records at ell = 2 and ell = 53; the row fails on main
// without T-252 and T-315 applied together (T-315 review).
int test_real_quadratic_proven_d100000005() {
    const slong quadratic[] = {-25000001, -1};
    const char* name = "real quadratic D = 100000005 proven";
    FieldSetup setup = setup_from_coefficients(quadratic, 2);

    sflint::Fmpz factor_base_bound;
    silex::ClassGroupComputeOptions options;
    if (!configure_matrix_options(options, factor_base_bound,
                                  setup.maximal_order,
                                  silex::CertificationMode::proven)) {
        std::cerr << name << ": options unavailable\n";
        return 1;
    }
    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    if (!units.compute_with_class_group(
                class_group, setup.maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128)) {
        std::cerr << name << ": class/unit computation failed\n";
        return 1;
    }
    sflint::Fmpz class_order;
    sflint::Fmpz inv0;
    sflint::Fmpz inv1;
    if (!class_group.order(sflint::FmpzRef(class_order)) ||
        sflint::fmpz_cmp_ui(sflint::FmpzConstRef(class_order), 212) != 0 ||
        class_group.invariant_count() != 2 ||
        !class_group.invariant(sflint::FmpzRef(inv0), 0) ||
        !class_group.invariant(sflint::FmpzRef(inv1), 1) ||
        sflint::fmpz_cmp_ui(sflint::FmpzConstRef(inv0), 2) != 0 ||
        sflint::fmpz_cmp_ui(sflint::FmpzConstRef(inv1), 106) != 0 ||
        !units.is_set() || units.free_rank() != 1 ||
        class_group.certification_status() !=
                silex::CertificationMode::proven ||
        units.certification_status() != silex::CertificationMode::proven ||
        class_group.relation_saturation_status() !=
                silex::ProofState::verified) {
        std::cerr << name << ": unexpected class/unit data\n";
        return 1;
    }
    for (const unsigned long ell : {2UL, 53UL}) {
        bool ell_verified = false;
        for (slong i = 0; i < class_group.relation_saturation_record_count();
             ++i) {
            const std::optional<silex::ClassGroupRelationSaturationRecord>
                    record = class_group.relation_saturation_record(i);
            if (record.has_value() &&
                sflint::fmpz_cmp_ui(sflint::FmpzConstRef(record->ell), ell) ==
                        0 &&
                record->status == silex::ProofState::verified) {
                ell_verified = true;
            }
        }
        if (!ell_verified) {
            std::cerr << name << ": no verified saturation record at " << ell
                      << "\n";
            return 1;
        }
    }
    sflint::Arb regulator;
    sflint::Arb expected_regulator;
    // The decimal is truncated, so widen it to a 2^-60 ball.
    if (!units.regulator(sflint::ArbRef(regulator)) ||
        ::arb_set_str(expected_regulator.raw(), "18.19753721763815524762",
                      128) != 0 ||
        (::arb_add_error_2exp_si(expected_regulator.raw(), -60), false) ||
        ::arb_overlaps(regulator.raw(), expected_regulator.raw()) == 0) {
        std::cerr << name << ": regulator does not match GP\n";
        return 1;
    }
    return 0;
}

// ---------------------------------------------------------------------------
// Failure atomicity of the certification routes (T-010, T-079).
//
// A failed try_certify_quadratic, try_certify_trivial_quotient,
// try_certify_class_unit_with_zeta_bf, or class_unit_with_units attempt must
// leave the class group exactly as it found it: records, statuses, and labels.
// The comparison is the full public pair snapshot plus the ell-local proof
// records, the completeness fields, and the analytic certification label.
// ---------------------------------------------------------------------------
namespace {

using AtomicityAccess = silex::detail::ClassGroupCertificationAccess;

struct CertificationExtras {
    silex::CertificationMode completeness = silex::CertificationMode::unknown;
    silex::ClassUnitCompletenessBasis basis =
            silex::ClassUnitCompletenessBasis::none;
    silex::CertificationMode analytic = silex::CertificationMode::unknown;
    bool structure_certified = false;
    bool assumes_grh = false;
    bool proof_present[4] = {false, false, false, false};
    silex::ProofState proof_status[4] = {};
    slong proof_rank[4] = {0, 0, 0, 0};
    slong proof_target[4] = {0, 0, 0, 0};
    slong proof_local[4] = {0, 0, 0, 0};
};

struct FullState {
    PairPublicSnapshot pair;
    CertificationExtras extras;
};

bool capture_full_state(FullState& out,
                        const silex::ClassGroupContext& class_group,
                        const silex::OrderUnitGroup& units) noexcept {
    if (!capture_pair_public_snapshot(out.pair, class_group, units)) {
        return false;
    }
    out.extras.completeness =
            class_group.class_unit_completeness_certification();
    out.extras.basis = class_group.class_unit_completeness_basis();
    out.extras.analytic = class_group.analytic_class_regulator_certification();
    out.extras.structure_certified =
            AtomicityAccess::generation_structure_certified(class_group);
    out.extras.assumes_grh =
            AtomicityAccess::analytic_class_regulator_assumes_grh(class_group);
    const slong ells[4] = {2, 3, 5, 7};
    for (int i = 0; i < 4; ++i) {
        sflint::Fmpz ell;
        sflint::fmpz_set_si(sflint::FmpzRef(ell), ells[i]);
        out.extras.proof_present[i] =
                AtomicityAccess::relation_saturation_proof_record(
                        class_group, sflint::FmpzConstRef(ell),
                        out.extras.proof_status[i], out.extras.proof_rank[i],
                        out.extras.proof_target[i], out.extras.proof_local[i]);
    }
    return true;
}

bool same_full_state(const FullState& left, const FullState& right) noexcept {
    if (!same_pair_public_snapshot(left.pair, right.pair) ||
        left.extras.completeness != right.extras.completeness ||
        left.extras.basis != right.extras.basis ||
        left.extras.analytic != right.extras.analytic ||
        left.extras.structure_certified != right.extras.structure_certified ||
        left.extras.assumes_grh != right.extras.assumes_grh) {
        return false;
    }
    for (int i = 0; i < 4; ++i) {
        if (left.extras.proof_present[i] != right.extras.proof_present[i] ||
            (left.extras.proof_present[i] &&
             (left.extras.proof_status[i] != right.extras.proof_status[i] ||
              left.extras.proof_rank[i] != right.extras.proof_rank[i] ||
              left.extras.proof_target[i] != right.extras.proof_target[i] ||
              left.extras.proof_local[i] != right.extras.proof_local[i]))) {
            return false;
        }
    }
    return true;
}

// Runs `attempt`, which must fail, and requires the full state to be equal
// before and after.
template <typename Attempt>
bool check_failed_route_is_atomic(const char* name,
                                  silex::ClassGroupContext& class_group,
                                  const silex::OrderUnitGroup& units,
                                  Attempt&& attempt) noexcept {
    FullState before;
    FullState after;
    if (!capture_full_state(before, class_group, units)) {
        std::cerr << name << ": snapshot before unavailable\n";
        return false;
    }
    if (attempt()) {
        std::cerr << name << ": the route was expected to fail\n";
        return false;
    }
    if (!capture_full_state(after, class_group, units) ||
        !same_full_state(before, after)) {
        std::cerr << name << ": failed route changed the class group\n";
        return false;
    }
    return true;
}

// Q(sqrt(radicand)) with a candidate class group, optionally carrying proven
// units and an ell = 2 saturation record.  The populated cases of the natural
// failures (no hook) are no-op guards: they catch a route that clears or
// rewrites the records before its gate, but the natural failures all happen
// before the saturation records are touched.  The hooked cases further down
// (CertificationFailureTestSeams) fail after the records are written, so
// they observe the restore of relation_saturation_records and
// relation_saturation_proof_records, and the snapshot reads
// generation_structure_certified and analytic_class_regulator_assumes_grh_
// directly.  generation_structure_certified is written only on the planned
// structure-certificate route (a relation module past its size limit, set
// by the class/unit transaction plan), which no small fixture reaches, so
// its restore is compared but never differs from false here.
struct AtomicityFixture {
    FieldSetup setup;
    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    sflint::Fmpz factor_base_bound;
};

bool build_atomicity_fixture(AtomicityFixture& fx,
                             slong radicand,
                             bool with_units_and_saturation,
                             slong bound_override = 0) noexcept {
    const slong coefficients[2] = {-radicand, 0};
    fx.setup = setup_from_coefficients(coefficients, 2);
    silex::ClassGroupComputeOptions unused;
    if (!configure_matrix_options(unused, fx.factor_base_bound,
                                  fx.setup.maximal_order,
                                  silex::CertificationMode::unknown)) {
        return false;
    }
    if (bound_override > 0) {
        sflint::fmpz_set_si(sflint::FmpzRef(fx.factor_base_bound),
                            bound_override);
    }
    silex::ClassGroupCandidateOptions options;
    options.max_candidates = 256;
    options.max_relations = 64;
    if (!fx.class_group.compute_candidate(
                fx.setup.maximal_order,
                sflint::FmpzConstRef(fx.factor_base_bound), options)) {
        return false;
    }
    if (!with_units_and_saturation) {
        return true;
    }
    if (!fx.units.compute(fx.setup.maximal_order) ||
        fx.units.certification_status() !=
                silex::CertificationMode::proven ||
        !fx.class_group.check_factor_base_generation_bound(
                sflint::FmpzConstRef(fx.factor_base_bound)) ||
        !fx.class_group.try_certify_with_units(
                fx.units, silex::CertificationMode::unknown, 80)) {
        return false;
    }
    sflint::Fmpz index_bound;
    sflint::Fmpz aux_bound;
    sflint::fmpz_set_si(sflint::FmpzRef(index_bound), 2);
    sflint::fmpz_set_si(sflint::FmpzRef(aux_bound), 31);
    return AtomicityAccess::
            try_prove_relation_saturation_index_bound_with_units(
                    fx.class_group, fx.units,
                    sflint::FmpzConstRef(index_bound),
                    sflint::FmpzConstRef(aux_bound)) &&
           fx.class_group.relation_saturation_record_count() > 0;
}

// try_certify_quadratic on a real quadratic field with h = 2: the route runs
// the generation check, which writes the checked bound, status, and records,
// and then rejects h_cand != 1.
int test_failed_try_certify_quadratic_is_atomic() {
    AtomicityFixture fx;
    if (!build_atomicity_fixture(fx, 10, false)) {
        std::cerr << "quadratic atomicity: fixture unavailable\n";
        return 1;
    }
    if (fx.class_group.factor_base_generation_checked_status() !=
        silex::ProofState::not_checked) {
        std::cerr << "quadratic atomicity: generation already checked\n";
        return 1;
    }
    if (!check_failed_route_is_atomic(
                "real quadratic h = 2 try_certify_quadratic",
                fx.class_group, fx.units, [&]() noexcept {
                    return fx.class_group.try_certify_quadratic(
                            silex::CertificationMode::proven);
                })) {
        return 1;
    }
    // The same route on a context that already holds proven units and an
    // ell = 2 saturation record.
    AtomicityFixture populated;
    if (!build_atomicity_fixture(populated, 10, true)) {
        std::cerr << "quadratic atomicity: populated fixture unavailable\n";
        return 1;
    }
    if (!check_failed_route_is_atomic(
                "populated real quadratic try_certify_quadratic",
                populated.class_group, populated.units, [&]() noexcept {
                    return populated.class_group.try_certify_quadratic(
                            silex::CertificationMode::proven);
                })) {
        return 1;
    }
    // An imaginary quadratic field whose factor base is too small to prove
    // generation is rejected at the exact-route gate.
    AtomicityFixture imaginary;
    if (!build_atomicity_fixture(imaginary, -47, false, 2)) {
        std::cerr << "quadratic atomicity: imaginary fixture unavailable\n";
        return 1;
    }
    if (imaginary.class_group.factor_base_generation_status() ==
        silex::ProofState::verified) {
        std::cerr << "quadratic atomicity: generation unexpectedly verified\n";
        return 1;
    }
    if (!check_failed_route_is_atomic(
                "imaginary quadratic unproved generation",
                imaginary.class_group, imaginary.units, [&]() noexcept {
                    return imaginary.class_group.try_certify_quadratic(
                            silex::CertificationMode::proven);
                })) {
        return 1;
    }
    return 0;
}

// try_certify_trivial_quotient on h = 2 with verified units and an ell = 2
// saturation record: the route rejects h != 1 before the point where a
// successful h = 1 certification clears the records, so this only guards
// against an early clear; it does not exercise record restoration.
int test_failed_try_certify_trivial_quotient_is_atomic() {
    AtomicityFixture fx;
    if (!build_atomicity_fixture(fx, 10, true)) {
        std::cerr << "trivial quotient atomicity: fixture unavailable\n";
        return 1;
    }
    if (fx.class_group.unit_proof_status() != silex::ProofState::verified) {
        std::cerr << "trivial quotient atomicity: units not verified\n";
        return 1;
    }
    return check_failed_route_is_atomic(
                   "h = 2 try_certify_trivial_quotient", fx.class_group,
                   fx.units, [&]() noexcept {
                       return fx.class_group.try_certify_trivial_quotient(
                               silex::CertificationMode::proven);
                   })
                   ? 0
                   : 1;
}

// class_unit_with_units given an hR that is a multiple of the true product:
// the route records nothing it cannot back, after having run the generation
// check.
int test_failed_class_unit_with_units_is_atomic() {
    AtomicityFixture fx;
    if (!build_atomicity_fixture(fx, 10, false)) {
        std::cerr << "class_unit_with_units atomicity: fixture unavailable\n";
        return 1;
    }
    if (!fx.units.compute(fx.setup.maximal_order) ||
        fx.units.certification_status() != silex::CertificationMode::proven) {
        std::cerr << "class_unit_with_units atomicity: units unavailable\n";
        return 1;
    }
    sflint::Arb product;
    if (!fx.units.class_regulator_product(
                sflint::ArbRef(product), fx.class_group, 192)) {
        std::cerr << "class_unit_with_units atomicity: product unavailable\n";
        return 1;
    }
    sflint::Arb wrong_product;
    sflint::arb_mul_ui(wrong_product, product, 3, 192);
    return check_failed_route_is_atomic(
                   "class_unit_with_units with hR times three",
                   fx.class_group, fx.units, [&]() noexcept {
                       return AtomicityAccess::try_certify_class_unit_with_units(
                               fx.class_group, fx.units,
                               sflint::ArbConstRef(wrong_product), 192,
                               false);
                   })
                   ? 0
                   : 1;
}

// try_certify_class_unit_with_zeta_bf at 4 bits of precision: the audit and
// the generation check run (the check writes the checked bound, status, and
// per-prime records on a context that has not been checked), then the index
// test cannot certify and the route fails.
int test_failed_try_certify_zeta_bf_is_atomic() {
    AtomicityFixture fresh;
    if (!build_atomicity_fixture(fresh, 10, false) ||
        !fresh.units.compute(fresh.setup.maximal_order) ||
        fresh.units.certification_status() !=
                silex::CertificationMode::proven ||
        fresh.class_group.factor_base_generation_checked_status() !=
                silex::ProofState::not_checked) {
        std::cerr << "zeta_bf atomicity: fresh fixture unavailable\n";
        return 1;
    }
    if (!check_failed_route_is_atomic(
                "unchecked real quadratic zeta_bf at 4 bits",
                fresh.class_group, fresh.units, [&]() noexcept {
                    return fresh.class_group
                            .try_certify_class_unit_with_zeta_bf(
                                    fresh.units, 20000, 4);
                })) {
        return 1;
    }

    AtomicityFixture populated;
    if (!build_atomicity_fixture(populated, 10, true)) {
        std::cerr << "zeta_bf atomicity: populated fixture unavailable\n";
        return 1;
    }
    if (!check_failed_route_is_atomic(
                "populated real quadratic zeta_bf at 4 bits",
                populated.class_group, populated.units, [&]() noexcept {
                    return populated.class_group
                            .try_certify_class_unit_with_zeta_bf(
                                    populated.units, 20000, 4);
                })) {
        return 1;
    }
    // A cutoff of one term is rejected by the audit before any write; it runs
    // on its own fixture so an earlier call cannot have changed the state.
    AtomicityFixture cutoff;
    if (!build_atomicity_fixture(cutoff, 10, true)) {
        std::cerr << "zeta_bf atomicity: cutoff fixture unavailable\n";
        return 1;
    }
    return check_failed_route_is_atomic(
                   "populated real quadratic zeta_bf cutoff one",
                   cutoff.class_group, cutoff.units, [&]() noexcept {
                       return cutoff.class_group
                               .try_certify_class_unit_with_zeta_bf(
                                       cutoff.units, 1, 192);
                   })
                   ? 0
                   : 1;
}

// Imaginary quadratic Q(sqrt(-47)), h = 5, with rank-zero units: the
// exact-order routes fail after the generation check and, for the publish
// failure, after the ell = 5 saturation records are written.  Each case
// starts from a fresh fixture.  The failure is injected
// (CertificationFailureTestSeams): a fresh candidate never has the wrong
// order, and publication cannot otherwise fail once the records are written.
bool build_imaginary_fixture(AtomicityFixture& fx) noexcept {
    if (!build_atomicity_fixture(fx, -47, false)) {
        return false;
    }
    sflint::Fmpz order;
    return fx.units.compute(fx.setup.maximal_order) &&
           fx.units.is_set() && fx.units.free_rank() == 0 &&
           fx.class_group.order(sflint::FmpzRef(order)) &&
           sflint::fmpz_cmp_ui(sflint::FmpzConstRef(order), 5) == 0 &&
           fx.class_group.factor_base_generation_checked_status() ==
                   silex::ProofState::not_checked;
}

// Ends a hooked case: the armed seam must have been consumed (otherwise the
// route failed before reaching it and the case tested nothing new).  Always
// disarms.
bool finish_hooked_case(bool ok) {
    const bool consumed =
            !silex::detail::TestHookAccess::certification_failure_pending();
    silex::detail::TestHookAccess::disarm_certification_failures();
    if (!consumed) {
        std::cerr << "hooked case: the armed seam was not reached\n";
    }
    return ok && consumed;
}

int test_hooked_imaginary_failures_are_atomic() {
    using silex::detail::TestHookAccess;
    int status = 0;
    {
        AtomicityFixture fx;
        if (!build_imaginary_fixture(fx)) {
            std::cerr << "hooked imaginary: fixture unavailable\n";
            return 1;
        }
        TestHookAccess::arm_exact_order_publish_failure();
        const bool ok = check_failed_route_is_atomic(
                "imaginary h = 5 try_certify_quadratic, publish fails",
                fx.class_group, fx.units, [&]() noexcept {
                    return fx.class_group.try_certify_quadratic(
                            silex::CertificationMode::proven);
                });
        status |= finish_hooked_case(ok) ? 0 : 1;
    }
    {
        AtomicityFixture fx;
        if (!build_imaginary_fixture(fx)) {
            std::cerr << "hooked imaginary: fixture unavailable\n";
            return 1;
        }
        TestHookAccess::arm_exact_order_mismatch();
        const bool ok = check_failed_route_is_atomic(
                "imaginary h = 5 try_certify_quadratic, h_cand mismatch",
                fx.class_group, fx.units, [&]() noexcept {
                    return fx.class_group.try_certify_quadratic(
                            silex::CertificationMode::proven);
                });
        status |= finish_hooked_case(ok) ? 0 : 1;
    }
    {
        // T-067: the rank-zero exact route with index one and h > 1 writes
        // the generation check and the ell = 5 records, then publication
        // fails.
        AtomicityFixture fx;
        if (!build_imaginary_fixture(fx)) {
            std::cerr << "hooked imaginary: fixture unavailable\n";
            return 1;
        }
        TestHookAccess::arm_exact_order_publish_failure();
        const bool ok = check_failed_route_is_atomic(
                "rank-zero imaginary h = 5 exact index route, publish fails",
                fx.class_group, fx.units, [&]() noexcept {
                    sflint::Fmpz index;
                    return AtomicityAccess::
                            rank_zero_quadratic_class_index_bound(
                                    sflint::FmpzRef(index), fx.class_group,
                                    fx.units,
                                    silex::CertificationMode::proven);
                });
        status |= finish_hooked_case(ok) ? 0 : 1;
    }
    return status;
}

// try_certify_class_unit_with_zeta_bf with the audit record written and the
// route then failing (the injected failure stands for a failing
// try_promote_proven_certification_): the analytic status, the GRH flag
// (set for degree two), and the audit record must be restored.
int test_hooked_zeta_bf_failure_is_atomic() {
    using silex::detail::TestHookAccess;
    int status = 0;
    for (const bool populated : {false, true}) {
        AtomicityFixture fx;
        if (!build_atomicity_fixture(fx, 10, populated) ||
            !fx.units.compute(fx.setup.maximal_order) ||
            fx.units.certification_status() !=
                    silex::CertificationMode::proven) {
            std::cerr << "hooked zeta_bf: fixture unavailable\n";
            return 1;
        }
        TestHookAccess::arm_zeta_bf_record_failure();
        const bool ok = check_failed_route_is_atomic(
                populated ? "populated zeta_bf, record then failure"
                          : "unchecked zeta_bf, record then failure",
                fx.class_group, fx.units, [&]() noexcept {
                    return fx.class_group
                            .try_certify_class_unit_with_zeta_bf(
                                    fx.units, 20000, 64);
                });
        status |= finish_hooked_case(ok) ? 0 : 1;
    }
    return status;
}

}  // namespace

int main() {
    int status = 0;
    status |= test_failed_try_certify_quadratic_is_atomic();
    status |= test_failed_try_certify_trivial_quotient_is_atomic();
    status |= test_failed_class_unit_with_units_is_atomic();
    status |= test_hooked_imaginary_failures_are_atomic();
    status |= test_hooked_zeta_bf_failure_is_atomic();
    status |= test_failed_try_certify_zeta_bf_is_atomic();
    status |= test_public_paired_certification_request_validation();
    status |=
            test_public_paired_cross_order_failure_preserves_existing_outputs();
    status |= test_stable_class_group_rows();
    status |= test_analytic_finish_subset_matches_full_check();
    status |= test_analytic_finish_subset_index_falls_back();
    status |= test_analytic_finish_subset_grh_gated_off();
    status |= test_analytic_finish_subset_skipped_after_defect();
    status |= test_degree_one_shortcut_records();
    status |= test_release_target_proven_transactions();
    status |= test_exact_edge_transactions();
    status |= test_higher_degree_completion_boundaries();
    status |= test_expanded_random_class_group_candidates();
    status |= test_random_quadratic_h4_proven_pair();
    status |= test_grh_cubic_records_bf_audit();
    status |= test_real_quadratic_grh_record_and_later_promotion();
    status |= test_imaginary_quadratic_grh_large_discriminant();
    status |= test_imaginary_quadratic_grh_cutoff_boundary();
    status |= test_imaginary_quadratic_grh_lowered_cutoff_boundary();
    status |= test_imaginary_quadratic_grh_refine_uses_exact_index();
    status |= test_grh_generation_below_minkowski_bound();
    status |= with_grh_small_field_floor_forced(
            test_grh_small_field_budget_completes_rank_deficient_cubic);
    status |= with_grh_small_field_floor_forced(
            test_grh_small_field_budget_skips_rank_neutral_relations);
    status |= test_grh_small_field_saturation_publishes_small_base();
    status |= with_grh_small_field_floor_forced(
            test_grh_small_field_galois_image_retry);
    status |= with_grh_small_field_floor_forced(
            test_grh_rank_stall_refill_growth);
    status |= test_proven_finish_refinement_growth();
    status |= test_proven_finish_refinement_empty_pass();
    status |= test_proven_galois_crossover();
    // Assumes the floored grh base (floor forced).
    status |= with_grh_small_field_floor_forced(
            test_grh_small_field_rank_neutral_relation_limit);
    status |= test_grh_small_field_early_stall_without_automorphisms();
    status |= test_grh_unit_rank_precheck_wrong_deficit_at_early_stall();
    status |= test_grh_small_field_early_stall_margin();
    status |= test_grh_small_field_direct_galois_image_retry();
    status |= test_real_quadratic_h_gt_one_proven_saturation();
    // Assumes the floored grh base (floor forced).
    status |= with_grh_small_field_floor_forced(
            test_real_quadratic_h_gt_one_proven_saturation_floored);
    status |= test_quintic_disc11119_proven_prepass_route();
    status |= test_real_quadratic_proven_saturation_aux_prime_above_1000();
    status |= test_real_quadratic_proven_d100000005();
    return status;
}
