#include "order_unit_internal.hpp"

#include "../class_group/class_group_internal.hpp"

#include <utility>

#include <flint/fmpz_mat.h>

#include <silex/archimedean.hpp>

namespace silex::detail {

namespace {

bool hnf_finish_workspace_unit_log_matrix(
        flint::ArbMat& out,
        HnfFinishWorkspace& workspace,
        const ClassGroupContext& class_group,
        EmbeddingContext& embeddings,
        slong precision,
        HnfUnitLogKernel kernel_rows) noexcept {
    if (!sync_hnf_finish_workspace(workspace, class_group)) {
        return false;
    }

    const slong relation_count = workspace.processed_relation_count;
    const slong unit_columns = relation_count - workspace.relation_rank;
    slong places = 0;
    if (!compact_places(places, embeddings) ||
        flint::arb_mat_nrows_value(out) != unit_columns ||
        flint::arb_mat_ncols_value(out) != places) {
        return false;
    }

    slong first_new_relation = 0;
    if (workspace.relation_logs_valid) {
        if (workspace.relation_log_precision == precision) {
            if (workspace.logged_relation_count < 0 ||
                workspace.logged_relation_count > relation_count ||
                flint::arb_mat_nrows_value(workspace.relation_logs) !=
                        workspace.logged_relation_count ||
                flint::arb_mat_ncols_value(workspace.relation_logs) !=
                        places) {
                return false;
            }
            first_new_relation = workspace.logged_relation_count;
        }
    }

    if (!workspace.relation_logs_valid ||
        workspace.relation_log_precision != precision ||
        first_new_relation != relation_count) {
        flint::ArbMat relation_logs(relation_count, places);
        for (slong row = 0; row < first_new_relation; ++row) {
            for (slong place = 0; place < places; ++place) {
                flint::arb_set(
                        flint::arb_mat_entry_ref(relation_logs, row, place),
                        flint::arb_mat_entry_ref(
                                flint::ArbMatConstRef(
                                        workspace.relation_logs),
                                row, place));
            }
        }

        const NumberField* field = class_group.parent() == nullptr
                ? nullptr
                : class_group.parent()->parent();
        if (field == nullptr) {
            return false;
        }
        flint::ArbVec row_logs(places);
        Element generator(*field);
        for (slong row = first_new_relation; row < relation_count; ++row) {
            if (!class_group.relation_generator(generator, row) ||
                !silex::logarithmic_embedding(
                        flint::ArbVecRef(row_logs), embeddings, generator,
                        LogEmbeddingMode::product, precision)) {
                return false;
            }
            for (slong place = 0; place < places; ++place) {
                flint::arb_set(
                        flint::arb_mat_entry_ref(relation_logs, row, place),
                        flint::ArbConstRef(row_logs.data() + place));
            }
        }

        workspace.relation_logs = std::move(relation_logs);
        workspace.relation_log_precision = precision;
        workspace.logged_relation_count = relation_count;
        workspace.relation_logs_valid = true;
        workspace.unit_logs = flint::ArbMat(0, 0);
        workspace.unit_log_precision = 0;
        workspace.unit_logs_valid = false;
    }

    // The unit rows are the workspace's kernel rows of `kernel_rows`'s kind
    // (see hnf_finish_workspace_kernel).  The finish rows are a basis of the
    // kernel lattice that can differ from the rows computed without a
    // workspace, since the workspace extends the reduction of an earlier
    // finish kernel.  The witness rows are the finish rows when the finish
    // kernel of this sync came first, and the rows computed without a
    // workspace otherwise; the witness extraction reads the same cached
    // rows (hnf_finish_workspace_witness_coefficients).
    const bool finish_kernel = kernel_rows == HnfUnitLogKernel::finish;
    if (workspace.unit_logs_valid &&
        workspace.unit_logs_finish_kernel != finish_kernel) {
        workspace.unit_logs = flint::ArbMat(0, 0);
        workspace.unit_log_precision = 0;
        workspace.unit_logs_valid = false;
    }
    if (workspace.unit_logs_valid) {
        if (workspace.unit_log_precision != precision ||
            flint::arb_mat_nrows_value(workspace.unit_logs) != unit_columns ||
            flint::arb_mat_ncols_value(workspace.unit_logs) != places) {
            return false;
        }
        flint::arb_mat_set(flint::ArbMatRef(out),
                           flint::ArbMatConstRef(workspace.unit_logs));
        return true;
    }

    const flint::FmpzMat* const kernel =
            hnf_finish_workspace_kernel(workspace, class_group, finish_kernel);
    if (kernel == nullptr || flint::fmpz_mat_nrows(*kernel) != unit_columns ||
        flint::fmpz_mat_ncols(*kernel) != relation_count) {
        return false;
    }

    flint::ArbMat unit_logs(unit_columns, places);
    for (slong dep = 0; dep < unit_columns; ++dep) {
        for (slong relation = 0; relation < relation_count; ++relation) {
            const auto exponent = flint::fmpz_mat_entry(
                    flint::FmpzMatConstRef(*kernel), dep, relation);
            if (flint::fmpz_is_zero(exponent)) {
                continue;
            }
            for (slong place = 0; place < places; ++place) {
                flint::arb_addmul_fmpz(
                        flint::arb_mat_entry_ref(unit_logs, dep, place),
                        flint::arb_mat_entry_ref(
                                flint::ArbMatConstRef(
                                        workspace.relation_logs),
                                relation, place),
                        exponent, precision);
            }
        }
    }

    workspace.unit_logs = std::move(unit_logs);
    workspace.unit_log_precision = precision;
    workspace.unit_logs_valid = true;
    workspace.unit_logs_finish_kernel = finish_kernel;
    flint::arb_mat_set(flint::ArbMatRef(out),
                       flint::ArbMatConstRef(workspace.unit_logs));
    return true;
}

}  // namespace

bool hnf_unit_log_matrix(flint::ArbMat& out,
                              const ClassGroupContext& class_group,
                              EmbeddingContext& embeddings,
                              HnfFinishWorkspace* workspace,
                              slong precision,
                              HnfUnitLogKernel kernel_rows) noexcept {
    const Order* order = class_group.parent();
    const NumberField* field = order == nullptr ? nullptr : order->parent();
    if (field == nullptr || !class_group.has_factor_base() ||
        embeddings.parent() == nullptr ||
        !embeddings.parent()->has_same_data(*field) ||
        precision <= 0 ||
        class_group.relation_count() < class_group.relation_rank() ||
        class_group.generator_count() <= 0 ||
        class_group.relation_rank() > class_group.generator_count()) {
        return false;
    }

    if (workspace != nullptr) {
        return hnf_finish_workspace_unit_log_matrix(
                out, *workspace, class_group, embeddings, precision,
                kernel_rows);
    }

    // witness: the witness extraction (exact_hnf_relation_units) composes
    // the units from the rows of the same function, so the logs below are
    // those of the witnessed units.  finish: a basis of the same kernel
    // lattice for the analytic finish's count and regulator product, never
    // combined with witnesses.
    const slong relation_count = class_group.relation_count();
    flint::FmpzMat kernel(0, 0);
    const bool have_kernel = kernel_rows == HnfUnitLogKernel::finish
            ? hnf_unit_finish_coefficients(kernel, class_group)
            : hnf_unit_witness_coefficients(kernel, class_group);
    if (!have_kernel ||
        flint::fmpz_mat_ncols(kernel) != relation_count ||
        flint::fmpz_mat_nrows(kernel) !=
                relation_count - class_group.relation_rank()) {
        return false;
    }

    slong places = 0;
    const slong unit_columns = flint::fmpz_mat_nrows(kernel);
    if (!compact_places(places, embeddings) ||
        flint::arb_mat_nrows_value(out) != unit_columns ||
        flint::arb_mat_ncols_value(out) != places) {
        return false;
    }

    flint::ArbMat relation_logs(relation_count, places);
    flint::ArbVec row(places);
    Element generator(*field);
    for (slong i = 0; i < relation_count; ++i) {
        if (!class_group.relation_generator(generator, i) ||
            !silex::logarithmic_embedding(flint::ArbVecRef(row), embeddings,
                                          generator,
                                          LogEmbeddingMode::product,
                                          precision)) {
            return false;
        }

        for (slong j = 0; j < places; ++j) {
            arb_set(arb_mat_entry(relation_logs.raw(), i, j),
                    row.data() + j);
        }
    }

    for (slong i = 0; i < unit_columns; ++i) {
        for (slong j = 0; j < places; ++j) {
            flint::arb_zero(flint::arb_mat_entry_ref(out, i, j));
        }
    }

    // reference relation_completion_parameters carries HNF column operations in C and checks
    // Ar = real_i(A) for the zero/HNF-unit columns.  The kernel rows are
    // retained-relation dependencies: the zero rows of FLINT's row-oriented
    // hnf = transform * relation_rows, or a checked LLL basis of the same
    // left kernel (finish_relation_kernel_basis).
    for (slong dep = 0; dep < unit_columns; ++dep) {
        for (slong relation = 0; relation < relation_count; ++relation) {
            const auto exponent = flint::fmpz_mat_entry(
                    flint::FmpzMatConstRef(kernel), dep, relation);
            if (flint::fmpz_is_zero(exponent)) {
                continue;
            }

            for (slong place = 0; place < places; ++place) {
                flint::arb_addmul_fmpz(
                        flint::arb_mat_entry_ref(out, dep, place),
                        flint::arb_mat_entry_ref(
                                flint::ArbMatConstRef(relation_logs),
                                relation, place),
                        exponent, precision);
            }
        }
    }

    return true;
}

}  // namespace silex::detail
