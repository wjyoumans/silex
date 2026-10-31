#include <silex/fmpz_smat.hpp>

#include "fmpz_smat_internal.hpp"

#include <silex/diagnostics.hpp>
#include <silex/flint/fmpz.hpp>
#include <silex/flint/fmpz_mat.hpp>
#include <silex/flint/nmod_mat.hpp>

#include <flint/flint.h>
#include <flint/nmod.h>
#include <flint/ulong_extras.h>

#include <algorithm>
#include <cstddef>
#include <vector>

namespace silex::detail {

SquareAbsDetRoute fmpz_mat_square_abs_det(flint::FmpzRef out,
        flint::FmpzMatConstRef matrix) noexcept {
    const fmpz_mat_struct* raw = matrix.raw();
    const slong n = ::fmpz_mat_nrows(raw);
    // A non-square input goes to fmpz_mat_det, which rejects it, so the
    // diagonal scan never reads past the last column.
    bool upper_triangular = (n == ::fmpz_mat_ncols(raw));
    for (slong i = 1; i < n && upper_triangular; ++i) {
        for (slong j = 0; j < i; ++j) {
            if (!::fmpz_is_zero(fmpz_mat_entry(raw, i, j))) {
                upper_triangular = false;
                break;
            }
        }
    }
    if (!upper_triangular) {
        ::fmpz_mat_det(out.raw(), raw);
        ::fmpz_abs(out.raw(), out.raw());
        return SquareAbsDetRoute::determinant;
    }
    ::fmpz_one(out.raw());
    for (slong i = 0; i < n; ++i) {
        ::fmpz_mul(out.raw(), out.raw(), fmpz_mat_entry(raw, i, i));
    }
    ::fmpz_abs(out.raw(), out.raw());
    return SquareAbsDetRoute::diagonal_product;
}

namespace {

slong fmpz_mat_row_first_nonzero_from(const fmpz_mat_t matrix,
                                      slong row,
                                      slong first_column) noexcept {
    const slong cols = ::fmpz_mat_ncols(matrix);
    for (slong j = first_column; j < cols; ++j) {
        if (::fmpz_is_zero(::fmpz_mat_entry(matrix, row, j)) == 0) {
            return j;
        }
    }
    return -1;
}

// Reduces every entry above a pivot into [0, pivot), the normalization of
// FLINT's canonical row HNF (fmpz_mat_hnf).  Reducing row i2 by pivot row i
// changes row i2 only in columns from pivots[i] on, so one pass with i
// increasing leaves every earlier pivot column reduced.
void reduce_above_hnf_pivots(fmpz_mat_t hnf,
                             const std::vector<slong>& pivots) noexcept {
    const slong cols = ::fmpz_mat_ncols(hnf);
    const slong rank = static_cast<slong>(pivots.size());
    flint::Fmpz quotient;
    for (slong i = 1; i < rank; ++i) {
        const slong pivot_col = pivots[static_cast<std::size_t>(i)];
        const fmpz* pivot = ::fmpz_mat_entry(hnf, i, pivot_col);
        for (slong above = 0; above < i; ++above) {
            const fmpz* entry = ::fmpz_mat_entry(hnf, above, pivot_col);
            if (::fmpz_sgn(entry) >= 0 && ::fmpz_cmp(entry, pivot) < 0) {
                continue;
            }
            ::fmpz_fdiv_q(quotient.raw(), entry, pivot);
            for (slong j = pivot_col; j < cols; ++j) {
                const fmpz* pivot_row_entry = ::fmpz_mat_entry(hnf, i, j);
                if (::fmpz_is_zero(pivot_row_entry) == 0) {
                    ::fmpz_submul(::fmpz_mat_entry(hnf, above, j),
                                  quotient.raw(), pivot_row_entry);
                }
            }
        }
    }
}

}  // namespace

// This is the row-addition step of Pernet and Stein's HNF algorithm as FLINT
// implements it (FLINT 3.6.0 src/fmpz_mat/hnf_pernet_stein.c, add_rows): each
// new row is eliminated against the pivot rows with unimodular extended-gcd
// row operations (a plain row subtraction when the pivot divides the entry, a
// local shortcut where FLINT always calls fmpz_xgcd), a surviving row becomes
// a new pivot row, and entries above the pivots are reduced again.
// C. Pernet and W. Stein, "Fast computation of Hermite normal forms of random
// integer matrices", J. Number Theory 130 (2010), 1675-1683.  The canonical
// row HNF of a lattice is unique, so the result equals fmpz_mat_hnf of the
// stacked rows.  It is the same adaptation as hnf_add_rows in
// src/class_group/class_relation_module_context.cpp.
//
// The code below is derived from that FLINT routine:
//
//   Copyright (C) 2014, 2015 Alex J. Best
//   This file is part of FLINT, licensed under the GNU Lesser General Public
//   License, version 3 or (at your option) any later version
//   (LGPL-3.0-or-later); see <https://www.gnu.org/licenses/>.
//
// The adaptation is distributed with Silex under GPL-3.0-or-later.
// Intentional deviations from FLINT: the divisible-entry shortcut above, a
// pivot-index walk with bubble insertion of new pivot rows, and skipped
// reductions when entries are already reduced.
bool fmpz_mat_hnf_add_rows(slong& rank, flint::FmpzMatRef matrix_ref,
                           slong hnf_rows) noexcept {
    rank = 0;
    fmpz_mat_struct* matrix = matrix_ref.raw();
    if (matrix == nullptr) {
        return false;
    }
    const slong rows = ::fmpz_mat_nrows(matrix);
    const slong cols = ::fmpz_mat_ncols(matrix);
    if (hnf_rows < 0 || hnf_rows > rows || hnf_rows > cols) {
        return false;
    }

    std::vector<slong> pivots;
    pivots.reserve(static_cast<std::size_t>(std::min(rows, cols)));
    for (slong i = 0; i < hnf_rows; ++i) {
        const slong first = pivots.empty() ? 0 : pivots.back() + 1;
        const slong pivot_col =
                fmpz_mat_row_first_nonzero_from(matrix, i, 0);
        if (pivot_col < first ||
            ::fmpz_sgn(::fmpz_mat_entry(matrix, i, pivot_col)) <= 0) {
            return false;
        }
        pivots.push_back(pivot_col);
    }
    rank = hnf_rows;

    flint::Fmpz gcd;
    flint::Fmpz pivot_coeff;
    flint::Fmpz row_coeff;
    flint::Fmpz pivot_cofactor;
    flint::Fmpz row_cofactor;
    flint::Fmpz combined;
    for (slong source = hnf_rows; source < rows; ++source) {
        // Rows [rank, source) are zero, so moving the new row up to `rank`
        // keeps the pivot rows contiguous.
        if (source != rank) {
            ::fmpz_mat_swap_rows(matrix, nullptr, rank, source);
        }
        const slong added = rank;
        bool pivot_rows_changed = false;
        slong pivot_index = 0;
        slong lead = fmpz_mat_row_first_nonzero_from(matrix, added, 0);
        while (lead >= 0) {
            while (pivot_index < rank &&
                   pivots[static_cast<std::size_t>(pivot_index)] < lead) {
                ++pivot_index;
            }
            if (pivot_index == rank ||
                pivots[static_cast<std::size_t>(pivot_index)] != lead) {
                break;
            }

            fmpz* pivot = ::fmpz_mat_entry(matrix, pivot_index, lead);
            fmpz* entry = ::fmpz_mat_entry(matrix, added, lead);
            if (::fmpz_divisible(entry, pivot) != 0) {
                ::fmpz_divexact(row_cofactor.raw(), entry, pivot);
                for (slong j = lead; j < cols; ++j) {
                    const fmpz* pivot_row_entry =
                            ::fmpz_mat_entry(matrix, pivot_index, j);
                    if (::fmpz_is_zero(pivot_row_entry) == 0) {
                        ::fmpz_submul(::fmpz_mat_entry(matrix, added, j),
                                      row_cofactor.raw(), pivot_row_entry);
                    }
                }
            } else {
                // [pivot_row; added] <- [s t; -b/g a/g] [pivot_row; added]
                // with s a + t b = g = gcd(a, b): determinant one, new pivot g.
                ::fmpz_xgcd(gcd.raw(), pivot_coeff.raw(), row_coeff.raw(),
                            pivot, entry);
                ::fmpz_divexact(pivot_cofactor.raw(), pivot, gcd.raw());
                ::fmpz_divexact(row_cofactor.raw(), entry, gcd.raw());
                for (slong j = lead; j < cols; ++j) {
                    fmpz* pivot_row_entry =
                            ::fmpz_mat_entry(matrix, pivot_index, j);
                    fmpz* added_entry = ::fmpz_mat_entry(matrix, added, j);
                    ::fmpz_mul(combined.raw(), pivot_coeff.raw(),
                               pivot_row_entry);
                    ::fmpz_addmul(combined.raw(), row_coeff.raw(),
                                  added_entry);
                    ::fmpz_mul(added_entry, added_entry,
                               pivot_cofactor.raw());
                    ::fmpz_submul(added_entry, row_cofactor.raw(),
                                  pivot_row_entry);
                    ::fmpz_swap(pivot_row_entry, combined.raw());
                }
                pivot_rows_changed = true;
            }
            ++pivot_index;
            lead = fmpz_mat_row_first_nonzero_from(matrix, added, lead + 1);
        }

        if (lead < 0) {
            // The new row lies in the span of the pivot rows; it is now zero.
            if (pivot_rows_changed) {
                reduce_above_hnf_pivots(matrix, pivots);
            }
            continue;
        }

        if (::fmpz_sgn(::fmpz_mat_entry(matrix, added, lead)) < 0) {
            for (slong j = lead; j < cols; ++j) {
                fmpz* added_entry = ::fmpz_mat_entry(matrix, added, j);
                ::fmpz_neg(added_entry, added_entry);
            }
        }
        for (slong i = added; i > pivot_index; --i) {
            ::fmpz_mat_swap_rows(matrix, nullptr, i, i - 1);
        }
        pivots.insert(pivots.begin() + pivot_index, lead);
        ++rank;
        reduce_above_hnf_pivots(matrix, pivots);
    }
    return true;
}

}  // namespace silex::detail

namespace silex::fmpz_smat {
namespace {

slong next_alloc(slong old_alloc, slong min_alloc) noexcept {
    slong new_alloc = (old_alloc > 0) ? 2 * old_alloc : 1;
    if (new_alloc < min_alloc) {
        new_alloc = min_alloc;
    }
    return new_alloc;
}

void nmod_row_clear(ulong* row, slong n) noexcept {
    for (slong i = 0; i < n; ++i) {
        row[i] = 0;
    }
}

slong nmod_row_first_nonzero(const ulong* row, slong n) noexcept {
    for (slong i = 0; i < n; ++i) {
        if (row[i] != 0) {
            return i;
        }
    }
    return -1;
}

void nmod_row_submul(ulong* row,
        const ulong* basis_row,
        slong n,
        ulong c,
        nmod_t mod) noexcept {
    if (c == 0) {
        return;
    }
    for (slong i = 0; i < n; ++i) {
        if (basis_row[i] != 0) {
            const ulong tmp = nmod_mul(c, basis_row[i], mod);
            row[i] = nmod_sub(row[i], tmp, mod);
        }
    }
}

void nmod_row_normalize(ulong* row, slong n, ulong c, nmod_t mod) noexcept {
    for (slong i = 0; i < n; ++i) {
        row[i] = nmod_mul(row[i], c, mod);
    }
}

slong trimmed_nonzero_rows(const fmpz_mat_t matrix) noexcept {
    slong rows = fmpz_mat_nrows(matrix);
    while (rows > 0 && fmpz_mat_is_zero_row(matrix, rows - 1) != 0) {
        --rows;
    }
    for (slong i = 0; i < rows; ++i) {
        if (fmpz_mat_is_zero_row(matrix, i) != 0) {
            return -1;
        }
    }
    return rows;
}

slong fmpz_mat_row_first_nonzero(const fmpz_mat_t matrix,
                                 slong row) noexcept {
    const slong cols = fmpz_mat_ncols(matrix);
    for (slong j = 0; j < cols; ++j) {
        if (::fmpz_is_zero(::fmpz_mat_entry(matrix, row, j)) == 0) {
            return j;
        }
    }
    return -1;
}

bool row_reduces_to_zero_mod_hnf(bool& reduces_to_zero,
                                 const SparseRow& row,
                                 const fmpz_mat_t hnf,
                                 slong rank,
                                 slong ambient_dim) noexcept {
    reduces_to_zero = false;
    if (fmpz_mat_nrows(hnf) != rank ||
        fmpz_mat_ncols(hnf) != ambient_dim ||
        !row.fits_columns(ambient_dim)) {
        return false;
    }

    flint::FmpzMat remainder(1, ambient_dim);
    row.get_fmpz_mat_row(flint::FmpzMatRef(remainder), 0);

    flint::Fmpz quotient;
    for (slong i = 0; i < rank; ++i) {
        const slong pivot_col = fmpz_mat_row_first_nonzero(hnf, i);
        if (pivot_col < 0) {
            return false;
        }

        const fmpz* pivot = ::fmpz_mat_entry(hnf, i, pivot_col);
        fmpz* entry = ::fmpz_mat_entry(remainder.raw(), 0, pivot_col);
        if (::fmpz_is_zero(entry) != 0) {
            continue;
        }
        if (::fmpz_divisible(entry, pivot) == 0) {
            return true;
        }

        ::fmpz_fdiv_q(quotient.raw(), entry, pivot);
        for (slong j = pivot_col; j < ambient_dim; ++j) {
            fmpz* remainder_entry = ::fmpz_mat_entry(remainder.raw(), 0, j);
            const fmpz* hnf_entry = ::fmpz_mat_entry(hnf, i, j);
            if (::fmpz_is_zero(hnf_entry) == 0) {
                ::fmpz_submul(remainder_entry, quotient.raw(), hnf_entry);
            }
        }
    }

    reduces_to_zero = fmpz_mat_is_zero_row(remainder.raw(), 0) != 0;
    return true;
}

}  // namespace

void SparseRow::swap(SparseRow& other) noexcept {
    cols_.swap(other.cols_);
    vals_.swap(other.vals_);
}

bool SparseRow::set(const SparseRow& other) noexcept {
    if (this == &other) {
        return true;
    }
    const slong other_length = other.length();
    if (!assure_alloc(other_length)) {
        return false;
    }
    cols_.resize(static_cast<std::size_t>(other_length));
    for (slong i = 0; i < other_length; ++i) {
        cols_[static_cast<std::size_t>(i)] =
                other.cols_[static_cast<std::size_t>(i)];
        fmpz_set(vals_.data() + i, other.vals_.data() + i);
    }
    return true;
}

std::span<const slong> SparseRow::columns() const noexcept {
    return std::span<const slong>(cols_.data(), cols_.size());
}

flint::FmpzVecConstRef SparseRow::values() const noexcept {
    return flint::FmpzVecConstRef(vals_.data(), length());
}

slong SparseRow::col(slong i) const {
    if (i < 0 || i >= length()) {
        flint_throw(FLINT_ERROR, "SparseRow::col: index out of range\n");
    }
    return cols_[static_cast<std::size_t>(i)];
}

void SparseRow::get_value(flint::FmpzRef out, slong i) const {
    if (i < 0 || i >= length()) {
        flint_throw(FLINT_ERROR, "SparseRow::get_value: index out of range\n");
    }
    flint::fmpz_set(out, vals_.data() + i);
}

void SparseRow::get_entry(flint::FmpzRef out, slong col) const {
    if (col < 0) {
        flint_throw(FLINT_ERROR, "SparseRow::get_entry: column index out of range\n");
    }
    bool found = false;
    const slong pos = find(col, &found);
    if (found) {
        flint::fmpz_set(out, vals_.data() + pos);
    } else {
        flint::fmpz_zero(out);
    }
}

bool SparseRow::set_entry(slong col, flint::FmpzConstRef value) noexcept {
    if (col < 0) {
        return false;
    }

    bool found = false;
    const slong pos = find(col, &found);
    const slong old_length = length();
    if (found) {
        if (flint::fmpz_is_zero(value)) {
            for (slong i = pos; i + 1 < old_length; ++i) {
                fmpz_set(vals_.data() + i, vals_.data() + i + 1);
            }
            cols_.erase(cols_.begin() + pos);
        } else {
            fmpz_set(vals_.data() + pos, value.raw());
        }
        return true;
    }

    if (flint::fmpz_is_zero(value)) {
        return true;
    }

    if (!assure_alloc(old_length + 1)) {
        return false;
    }
    for (slong i = old_length; i > pos; --i) {
        fmpz_set(vals_.data() + i, vals_.data() + i - 1);
    }
    cols_.insert(cols_.begin() + pos, col);
    fmpz_set(vals_.data() + pos, value.raw());
    return true;
}

bool SparseRow::append_entry(slong col, flint::FmpzConstRef value) noexcept {
    const slong old_length = length();
    if (col < 0 ||
        (old_length > 0 &&
         col <= cols_[static_cast<std::size_t>(old_length - 1)])) {
        return false;
    }
    if (flint::fmpz_is_zero(value)) {
        return true;
    }
    if (!assure_alloc(old_length + 1)) {
        return false;
    }
    cols_.push_back(col);
    fmpz_set(vals_.data() + old_length, value.raw());
    return true;
}

bool SparseRow::set_fmpz_mat_row(flint::FmpzMatConstRef matrix, slong row) noexcept {
    if (matrix.raw() == nullptr || row < 0 || row >= flint::fmpz_mat_nrows(matrix)) {
        return false;
    }

    SparseRow tmp;
    for (slong j = 0; j < flint::fmpz_mat_ncols(matrix); ++j) {
        if (!tmp.append_entry(j, flint::fmpz_mat_entry(matrix, row, j))) {
            return false;
        }
    }
    swap(tmp);
    return true;
}

void SparseRow::get_fmpz_mat_row(flint::FmpzMatRef matrix, slong row) const {
    if (matrix.raw() == nullptr || row < 0 || row >= flint::fmpz_mat_nrows(matrix)) {
        flint_throw(FLINT_ERROR, "SparseRow::get_fmpz_mat_row: row index out of range\n");
    }
    const slong ncols = flint::fmpz_mat_ncols(matrix);
    if (!fits(ncols)) {
        flint_throw(FLINT_ERROR, "SparseRow::get_fmpz_mat_row: output has too few columns\n");
    }

    for (slong j = 0; j < ncols; ++j) {
        flint::fmpz_zero(flint::fmpz_mat_entry(matrix, row, j));
    }
    for (slong j = 0; j < length(); ++j) {
        flint::fmpz_set(flint::fmpz_mat_entry(
                                matrix, row,
                                cols_[static_cast<std::size_t>(j)]),
                        vals_.data() + j);
    }
}

flint::FmpzMat SparseRow::to_fmpz_mat_row(slong ncols) const {
    if (!fits(ncols)) {
        flint_throw(FLINT_ERROR, "SparseRow::to_fmpz_mat_row: output has too few columns\n");
    }
    flint::FmpzMat matrix(1, ncols);
    get_fmpz_mat_row(flint::FmpzMatRef(matrix), 0);
    return matrix;
}

void SparseRow::dot_fmpz_mat_row(flint::FmpzRef out,
        flint::FmpzMatConstRef matrix,
        slong row) const {
    if (matrix.raw() == nullptr || row < 0 || row >= flint::fmpz_mat_nrows(matrix)) {
        flint_throw(FLINT_ERROR, "SparseRow::dot_fmpz_mat_row: row index out of range\n");
    }
    if (!fits(flint::fmpz_mat_ncols(matrix))) {
        flint_throw(FLINT_ERROR, "SparseRow::dot_fmpz_mat_row: input has too few columns\n");
    }

    flint::Fmpz acc;
    flint::Fmpz tmp;
    // Sparse/dense dot kernel: keep direct FLINT entry access visible.
    for (slong j = 0; j < length(); ++j) {
        fmpz_mul(tmp.raw(), vals_.data() + j,
                 fmpz_mat_entry(matrix.raw(), row,
                                cols_[static_cast<std::size_t>(j)]));
        fmpz_add(acc.raw(), acc.raw(), tmp.raw());
    }
    fmpz_set(out.raw(), acc.raw());
}

void SparseRow::get_nmod_mat_row(flint::NmodMatRef matrix, slong row) const {
    if (matrix.raw() == nullptr || row < 0 || row >= flint::nmod_mat_nrows(matrix)) {
        flint_throw(FLINT_ERROR, "SparseRow::get_nmod_mat_row: row index out of range\n");
    }
    const slong ncols = flint::nmod_mat_ncols(matrix);
    if (!fits(ncols)) {
        flint_throw(FLINT_ERROR, "SparseRow::get_nmod_mat_row: output has too few columns\n");
    }

    for (slong j = 0; j < ncols; ++j) {
        flint::nmod_mat_set_entry(matrix, row, j, 0);
    }
    for (slong j = 0; j < length(); ++j) {
        flint::nmod_mat_set_entry(
                matrix, row, cols_[static_cast<std::size_t>(j)],
                fmpz_get_nmod(vals_.data() + j, matrix.raw()->mod));
    }
}

bool SparseRow::assure_alloc(slong alloc) noexcept {
    if (alloc <= vals_.length()) {
        return true;
    }

    const slong new_alloc = next_alloc(vals_.length(), alloc);
    cols_.reserve(static_cast<std::size_t>(new_alloc));
    flint::FmpzVec new_vals(new_alloc);
    for (slong i = 0; i < length(); ++i) {
        fmpz_set(new_vals.data() + i, vals_.data() + i);
    }
    vals_.swap(new_vals);
    return true;
}

slong SparseRow::find(slong col, bool* found) const noexcept {
    slong lo = 0;
    const slong row_length = length();
    slong hi = row_length;
    while (lo < hi) {
        const slong mid = lo + (hi - lo) / 2;
        if (cols_[static_cast<std::size_t>(mid)] < col) {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    *found = (lo < row_length &&
              cols_[static_cast<std::size_t>(lo)] == col);
    return lo;
}

bool SparseRow::fits(slong ncols) const noexcept {
    const slong row_length = length();
    if (row_length == 0) {
        return true;
    }
    return cols_[static_cast<std::size_t>(row_length - 1)] < ncols;
}

SparseMat::SparseMat(slong ncols) : cols_(ncols) {
    if (ncols < 0) {
        flint_throw(FLINT_ERROR, "SparseMat::SparseMat: negative column count\n");
    }
}

void SparseMat::swap(SparseMat& other) noexcept {
    row_data_.swap(other.row_data_);
    std::swap(cols_, other.cols_);
    std::swap(nnz_, other.nnz_);
}

bool SparseMat::set(const SparseMat& other) noexcept {
    if (this == &other) {
        return true;
    }

    SparseMat tmp(other.cols_);
    tmp.row_data_.reserve(other.row_data_.size());
    for (slong i = 0; i < other.nrows(); ++i) {
        tmp.row_data_.emplace_back();
        if (!tmp.row_data_.back().set(
                    other.row_data_[static_cast<std::size_t>(i)])) {
            return false;
        }
    }
    tmp.nnz_ = other.nnz_;
    swap(tmp);
    return true;
}

bool SparseMat::append_row(const SparseRow& row) noexcept {
    if (!row.fits(cols_)) {
        return false;
    }
    row_data_.emplace_back();
    if (!row_data_.back().set(row)) {
        row_data_.pop_back();
        return false;
    }
    nnz_ += row.length();
    return true;
}

void SparseMat::pop_last_row() noexcept {
    nnz_ -= row_data_.back().length();
    row_data_.pop_back();
}

bool SparseMat::append_fmpz_mat_row(flint::FmpzMatConstRef matrix, slong row) noexcept {
    if (matrix.raw() == nullptr || row < 0 || row >= flint::fmpz_mat_nrows(matrix) ||
        flint::fmpz_mat_ncols(matrix) != cols_) {
        return false;
    }

    SparseRow sparse_row;
    if (!sparse_row.set_fmpz_mat_row(matrix, row)) {
        return false;
    }
    return append_row(sparse_row);
}

bool SparseMat::set_row(slong row_index, const SparseRow& row) noexcept {
    if (row_index < 0 || row_index >= nrows() || !row.fits(cols_)) {
        return false;
    }

    SparseRow tmp;
    if (!tmp.set(row)) {
        return false;
    }
    SparseRow& target = row_data_[static_cast<std::size_t>(row_index)];
    nnz_ -= target.length();
    target.swap(tmp);
    nnz_ += target.length();
    return true;
}

const SparseRow& SparseMat::row_ref(slong row_index) const {
    if (row_index < 0 || row_index >= nrows()) {
        flint_throw(FLINT_ERROR, "SparseMat::row_ref: row index out of range\n");
    }
    return row_data_[static_cast<std::size_t>(row_index)];
}

void SparseMat::get_row(SparseRow& row, slong row_index) const {
    if (row_index < 0 || row_index >= nrows()) {
        flint_throw(FLINT_ERROR, "SparseMat::get_row: row index out of range\n");
    }
    row.set(row_data_[static_cast<std::size_t>(row_index)]);
}

void SparseMat::get_entry(flint::FmpzRef out, slong row, slong col) const {
    if (row < 0 || row >= nrows() || col < 0 || col >= cols_) {
        flint_throw(FLINT_ERROR, "SparseMat::get_entry: index out of range\n");
    }
    row_data_[static_cast<std::size_t>(row)].get_entry(out, col);
}

void SparseMat::get_fmpz_mat(flint::FmpzMatRef matrix) const {
    if (matrix.raw() == nullptr || flint::fmpz_mat_nrows(matrix) != nrows() ||
        flint::fmpz_mat_ncols(matrix) != cols_) {
        flint_throw(FLINT_ERROR, "SparseMat::get_fmpz_mat: output has wrong dimensions\n");
    }

    flint::fmpz_mat_zero(matrix);
    for (slong i = 0; i < nrows(); ++i) {
        row_data_[static_cast<std::size_t>(i)].get_fmpz_mat_row(matrix, i);
    }
}

flint::FmpzMat SparseMat::to_fmpz_mat() const {
    flint::FmpzMat matrix(nrows(), cols_);
    get_fmpz_mat(matrix);
    return matrix;
}

void SparseMat::set_fmpz_mat(flint::FmpzMatConstRef matrix) noexcept {
    if (matrix.raw() == nullptr) {
        return;
    }
    SparseMat tmp(flint::fmpz_mat_ncols(matrix));
    for (slong i = 0; i < flint::fmpz_mat_nrows(matrix); ++i) {
        tmp.append_fmpz_mat_row(matrix, i);
    }
    swap(tmp);
}

void SparseMat::mul_fmpz_mat(flint::FmpzMatRef out,
        flint::FmpzMatConstRef right) const {
    if (out.raw() == nullptr || right.raw() == nullptr ||
        flint::fmpz_mat_nrows(right) != cols_ ||
        flint::fmpz_mat_nrows(out) != nrows() ||
        flint::fmpz_mat_ncols(out) != flint::fmpz_mat_ncols(right)) {
        flint_throw(FLINT_ERROR, "SparseMat::mul_fmpz_mat: incompatible dimensions\n");
    }

    if (out.raw() == right.raw()) {
        flint::FmpzMat tmp(nrows(), flint::fmpz_mat_ncols(right));
        mul_fmpz_mat(tmp, right);
        flint::fmpz_mat_swap(out, tmp);
        return;
    }

    flint::fmpz_mat_zero(out);
    flint::Fmpz tmp;
    // Sparse-times-dense kernel: raw entries avoid hiding the accumulation cost.
    for (slong i = 0; i < nrows(); ++i) {
        const SparseRow& sparse_row = row_data_[static_cast<std::size_t>(i)];
        for (slong j = 0; j < sparse_row.length(); ++j) {
            const slong col = sparse_row.cols_[static_cast<std::size_t>(j)];
            for (slong k = 0; k < flint::fmpz_mat_ncols(right); ++k) {
                fmpz_mul(tmp.raw(), sparse_row.vals_.data() + j,
                        fmpz_mat_entry(right.raw(), col, k));
                fmpz_add(fmpz_mat_entry(out.raw(), i, k),
                        fmpz_mat_entry(out.raw(), i, k), tmp.raw());
            }
        }
    }
}

void SparseMat::transpose(SparseMat& out) const noexcept {
    SparseMat tmp(nrows());
    SparseRow empty;
    for (slong i = 0; i < cols_; ++i) {
        tmp.append_row(empty);
    }

    for (slong i = 0; i < nrows(); ++i) {
        const SparseRow& sparse_row = row_data_[static_cast<std::size_t>(i)];
        for (slong j = 0; j < sparse_row.length(); ++j) {
            const slong col = sparse_row.cols_[static_cast<std::size_t>(j)];
            tmp.row_data_[static_cast<std::size_t>(col)].set_entry(
                    i, sparse_row.vals_.data() + j);
            ++tmp.nnz_;
        }
    }
    out.swap(tmp);
}

void SparseMat::get_nmod_mat(flint::NmodMatRef matrix) const {
    if (matrix.raw() == nullptr || flint::nmod_mat_nrows(matrix) != nrows() ||
        flint::nmod_mat_ncols(matrix) != cols_) {
        flint_throw(FLINT_ERROR, "SparseMat::get_nmod_mat: output has wrong dimensions\n");
    }

    flint::nmod_mat_zero(matrix);
    for (slong i = 0; i < nrows(); ++i) {
        row_data_[static_cast<std::size_t>(i)].get_nmod_mat_row(matrix, i);
    }
}

bool SparseMat::rank_mod_prime_ui(slong* rank, ulong p) const noexcept {
    if (rank == nullptr || !n_is_prime(p)) {
        return false;
    }

    flint::NmodMat matrix(nrows(), cols_, p);
    get_nmod_mat(matrix.raw());
    *rank = nmod_mat_rank(matrix.raw());
    return true;
}

ModRankContext::ModRankContext() noexcept = default;

ModRankContext::~ModRankContext() noexcept {
    ambient_dim_ = 0;
    rank_ = 0;
    prime_ = 0;
    is_set_ = false;
}

void ModRankContext::swap(ModRankContext& other) noexcept {
    basis_.swap(other.basis_);
    pivots_.swap(other.pivots_);
    std::swap(ambient_dim_, other.ambient_dim_);
    std::swap(rank_, other.rank_);
    std::swap(prime_, other.prime_);
    std::swap(is_set_, other.is_set_);
}

bool ModRankContext::set(const ModRankContext& other) noexcept {
    if (this == &other) {
        return true;
    }
    if (!other.is_set_) {
        ModRankContext empty;
        swap(empty);
        return true;
    }

    ModRankContext copy;
    if (!copy.set_prime_ui(other.ambient_dim_, other.prime_)) {
        return false;
    }
    ::nmod_mat_set(copy.basis_.raw(), other.basis_.raw());
    copy.pivots_ = other.pivots_;
    copy.rank_ = other.rank_;

    swap(copy);
    return true;
}

bool ModRankContext::set_prime_ui(slong ambient_dim, ulong p) noexcept {
    if (ambient_dim < 0 || !n_is_prime(p)) {
        return false;
    }

    flint::NmodMat basis(ambient_dim, ambient_dim, p);
    std::vector<slong> pivots(static_cast<std::size_t>(ambient_dim));

    basis_.swap(basis);

    pivots_.swap(pivots);
    ambient_dim_ = ambient_dim;
    rank_ = 0;
    prime_ = p;
    is_set_ = true;
    return true;
}

void ModRankContext::reset() noexcept {
    flint::nmod_mat_zero(basis_);
    rank_ = 0;
}

bool ModRankContext::add_row(bool* independent, const SparseRow& row) noexcept {
    return add_row_recording(independent, row, nullptr, nullptr, nullptr);
}

bool ModRankContext::add_row_recording(bool* independent,
                                       const SparseRow& row,
                                       slong* position,
                                       std::vector<ulong>* eliminated,
                                       slong* displaced_pivot) noexcept {
    if (independent == nullptr || !is_set_ || !row.fits_columns(ambient_dim_)) {
        return false;
    }
    const bool recording = position != nullptr && eliminated != nullptr &&
                           displaced_pivot != nullptr;

    const slong n = ambient_dim_;
    nmod_t mod;
    nmod_init(&mod, prime_);
    std::vector<ulong> vector(static_cast<std::size_t>(n));
    nmod_row_clear(vector.data(), n);

    for (slong i = 0; i < row.length(); ++i) {
        vector[static_cast<std::size_t>(
                row.cols_[static_cast<std::size_t>(i)])] =
                fmpz_get_nmod(row.vals_.data() + i, mod);
    }

    // Modular row-reduction kernel: raw row pointers feed FLINT nmod row ops.
    for (slong i = 0; i < rank_; ++i) {
        const slong pivot = pivots_[static_cast<std::size_t>(i)];
        const ulong c = vector[static_cast<std::size_t>(pivot)];
        if (c != 0) {
            ulong* const basis_row = nmod_mat_entry_ptr(basis_.raw(), i, 0);
            nmod_row_submul(vector.data(), basis_row, n, c, mod);
        }
    }

    const slong pivot = nmod_row_first_nonzero(vector.data(), n);
    if (pivot < 0) {
        *independent = false;
        return true;
    }

    const ulong inv = nmod_inv(vector[static_cast<std::size_t>(pivot)], mod);
    nmod_row_normalize(vector.data(), n, inv, mod);

    slong pos = 0;
    while (pos < rank_ &&
           pivots_[static_cast<std::size_t>(pos)] < pivot) {
        ++pos;
    }

    if (recording) {
        eliminated->assign(static_cast<std::size_t>(rank_), 0);
        *position = pos;
        *displaced_pivot = pivots_[static_cast<std::size_t>(rank_)];
    }
    for (slong i = 0; i < rank_; ++i) {
        const ulong c = nmod_mat_entry(basis_.raw(), i, pivot);
        if (c != 0) {
            if (recording) {
                (*eliminated)[static_cast<std::size_t>(i)] = c;
            }
            ulong* const basis_row = nmod_mat_entry_ptr(basis_.raw(), i, 0);
            nmod_row_submul(basis_row, vector.data(), n, c, mod);
        }
    }

    for (slong i = rank_; i > pos; --i) {
        pivots_[static_cast<std::size_t>(i)] =
                pivots_[static_cast<std::size_t>(i - 1)];
        for (slong j = 0; j < n; ++j) {
            nmod_mat_entry(basis_.raw(), i, j) =
                    nmod_mat_entry(basis_.raw(), i - 1, j);
        }
    }

    pivots_[static_cast<std::size_t>(pos)] = pivot;
    for (slong j = 0; j < n; ++j) {
        nmod_mat_entry(basis_.raw(), pos, j) =
                vector[static_cast<std::size_t>(j)];
    }
    ++rank_;
    *independent = true;

    return true;
}

// Inverts add_row_recording exactly.  The independent add normalized the new
// row v to v[pivot] = 1, replaced every earlier basis row b by
// b - b[pivot] v, inserted v at `position` and shifted the later rows down
// one slot.  Adding eliminated[k] v back to old row k restores it mod p; the
// rows then move back up.  Rows at or after rank_ are zero in every
// ModRankContext (set_prime_ui and reset zero them, set copies them, and
// add_row writes only rows below the new rank), so the vacated row is zeroed
// and the overwritten pivot slot is restored from the record.
bool ModRankContext::undo_add_row(slong position,
                                  const std::vector<ulong>& eliminated,
                                  slong displaced_pivot) noexcept {
    if (!is_set_ || rank_ <= 0 || position < 0 || position >= rank_ ||
        eliminated.size() != static_cast<std::size_t>(rank_ - 1)) {
        return false;
    }

    const slong n = ambient_dim_;
    nmod_t mod;
    nmod_init(&mod, prime_);
    const ulong* const added = nmod_mat_entry_ptr(basis_.raw(), position, 0);
    for (slong i = 0; i < rank_; ++i) {
        if (i == position) {
            continue;
        }
        const slong old_index = i < position ? i : i - 1;
        const ulong c = eliminated[static_cast<std::size_t>(old_index)];
        if (c == 0) {
            continue;
        }
        ulong* const basis_row = nmod_mat_entry_ptr(basis_.raw(), i, 0);
        for (slong j = 0; j < n; ++j) {
            if (added[j] != 0) {
                basis_row[j] = nmod_add(basis_row[j],
                                        nmod_mul(c, added[j], mod), mod);
            }
        }
    }

    for (slong i = position; i + 1 < rank_; ++i) {
        pivots_[static_cast<std::size_t>(i)] =
                pivots_[static_cast<std::size_t>(i + 1)];
        for (slong j = 0; j < n; ++j) {
            nmod_mat_entry(basis_.raw(), i, j) =
                    nmod_mat_entry(basis_.raw(), i + 1, j);
        }
    }
    --rank_;
    pivots_[static_cast<std::size_t>(rank_)] = displaced_pivot;
    for (slong j = 0; j < n; ++j) {
        nmod_mat_entry(basis_.raw(), rank_, j) = 0;
    }
    return true;
}

bool ModRankContext::same_state_as(const ModRankContext& other) const noexcept {
    if (is_set_ != other.is_set_) {
        return false;
    }
    if (!is_set_) {
        return true;
    }
    return ambient_dim_ == other.ambient_dim_ && rank_ == other.rank_ &&
           prime_ == other.prime_ && pivots_ == other.pivots_ &&
           ::nmod_mat_equal(basis_.raw(), other.basis_.raw()) != 0;
}

bool ModRankContext::row_is_independent(
        bool* independent,
        const SparseRow& row) const noexcept {
    if (independent == nullptr || !is_set_ ||
        !row.fits_columns(ambient_dim_)) {
        return false;
    }

    const slong n = ambient_dim_;
    nmod_t mod;
    nmod_init(&mod, prime_);
    std::vector<ulong> vector(static_cast<std::size_t>(n));
    nmod_row_clear(vector.data(), n);

    for (slong i = 0; i < row.length(); ++i) {
        vector[static_cast<std::size_t>(
                row.cols_[static_cast<std::size_t>(i)])] =
                fmpz_get_nmod(row.vals_.data() + i, mod);
    }

    for (slong i = 0; i < rank_; ++i) {
        const slong pivot = pivots_[static_cast<std::size_t>(i)];
        const ulong c = vector[static_cast<std::size_t>(pivot)];
        if (c == 0) {
            continue;
        }
        for (slong j = 0; j < n; ++j) {
            const ulong product = nmod_mul(
                    c, nmod_mat_entry(basis_.raw(), i, j), mod);
            vector[static_cast<std::size_t>(j)] = nmod_sub(
                    vector[static_cast<std::size_t>(j)], product, mod);
        }
    }

    *independent = nmod_row_first_nonzero(vector.data(), n) >= 0;
    return true;
}

bool ModRankContext::add_fmpz_mat_row(bool* independent,
        flint::FmpzMatConstRef matrix,
        slong row) noexcept {
    if (matrix.raw() == nullptr || row < 0 || row >= flint::fmpz_mat_nrows(matrix) ||
        flint::fmpz_mat_ncols(matrix) != ambient_dim_) {
        return false;
    }

    SparseRow sparse_row;
    if (!sparse_row.set_fmpz_mat_row(matrix, row)) {
        return false;
    }
    return add_row(independent, sparse_row);
}

HnfContext::HnfContext() noexcept
    : basis_(0), hnf_rows_(0), pending_dependent_rows_(0) {}

HnfContext::~HnfContext() noexcept {
    ambient_dim_ = 0;
    rank_ = 0;
    hnf_rows_processed_ = 0;
    has_mod_rank_ = false;
    hnf_valid_ = false;
    hnf_transform_valid_ = false;
    index_valid_ = false;
}

void HnfContext::swap(HnfContext& other) noexcept {
    std::swap(diagnostics_, other.diagnostics_);
    basis_.swap(other.basis_);
    hnf_rows_.swap(other.hnf_rows_);
    pending_dependent_rows_.swap(other.pending_dependent_rows_);
    mod_rank_.swap(other.mod_rank_);
    hnf_.swap(other.hnf_);
    hnf_transform_.swap(other.hnf_transform_);
    index_.swap(other.index_);
    std::swap(ambient_dim_, other.ambient_dim_);
    std::swap(rank_, other.rank_);
    std::swap(hnf_rows_processed_, other.hnf_rows_processed_);
    std::swap(has_mod_rank_, other.has_mod_rank_);
    std::swap(hnf_valid_, other.hnf_valid_);
    std::swap(hnf_transform_valid_, other.hnf_transform_valid_);
    std::swap(index_valid_, other.index_valid_);
    std::swap(stale_basis_, other.stale_basis_);
    std::swap(stale_hnf_rows_, other.stale_hnf_rows_);
    std::swap(stale_mod_rank_, other.stale_mod_rank_);
}

bool HnfContext::set(const HnfContext& other) noexcept {
    SILEX_PROFILE_SCOPE(diagnostics_, DiagnosticsModule::class_group,
                        "fmpz_smat.hnf_context.set");
    HnfContext tmp;
    tmp.diagnostics_ = diagnostics_;
    tmp.basis_ = SparseMat(other.ambient_dim_);
    tmp.hnf_rows_ = SparseMat(other.ambient_dim_);
    tmp.pending_dependent_rows_ = SparseMat(other.ambient_dim_);
    {
        SILEX_PROFILE_SCOPE(diagnostics_, DiagnosticsModule::class_group,
                            "fmpz_smat.hnf_context.set.sparse_copy");
        if (!tmp.basis_.set(other.basis_) ||
            !tmp.hnf_rows_.set(other.hnf_rows_) ||
            !tmp.pending_dependent_rows_.set(
                    other.pending_dependent_rows_)) {
            return false;
        }
    }

    {
        SILEX_PROFILE_SCOPE(diagnostics_, DiagnosticsModule::class_group,
                            "fmpz_smat.hnf_context.set.dense_copy");
        tmp.hnf_ = flint::FmpzMat(flint::fmpz_mat_nrows(other.hnf_),
                                  flint::fmpz_mat_ncols(other.hnf_));
        tmp.hnf_transform_ = flint::FmpzMat(
                flint::fmpz_mat_nrows(other.hnf_transform_),
                flint::fmpz_mat_ncols(other.hnf_transform_));
        flint::fmpz_mat_set(tmp.hnf_, other.hnf_);
        flint::fmpz_mat_set(tmp.hnf_transform_, other.hnf_transform_);
    }
    flint::fmpz_set(tmp.index_, other.index_);
    tmp.ambient_dim_ = other.ambient_dim_;
    tmp.rank_ = other.rank_;
    tmp.hnf_rows_processed_ = other.hnf_rows_processed_;
    tmp.has_mod_rank_ = false;
    tmp.hnf_valid_ = other.hnf_valid_;
    tmp.hnf_transform_valid_ = other.hnf_transform_valid_;
    tmp.index_valid_ = other.index_valid_;
    // The copied members are as stale as the source's; the flags travel
    // with them.
    tmp.stale_basis_ = other.stale_basis_;
    tmp.stale_hnf_rows_ = other.stale_hnf_rows_;
    tmp.stale_mod_rank_ = other.stale_mod_rank_;

    if (other.has_mod_rank_) {
        SILEX_PROFILE_SCOPE(diagnostics_, DiagnosticsModule::class_group,
                            "fmpz_smat.hnf_context.set.mod_rank_copy");
        if (!tmp.mod_rank_.set(other.mod_rank_)) {
            return false;
        }
        tmp.has_mod_rank_ = true;
    }

    swap(tmp);
    return true;
}

bool HnfContext::reset(slong ambient_dim, ulong p) noexcept {
    if (ambient_dim < 0) {
        return false;
    }

    HnfContext tmp;
    tmp.diagnostics_ = diagnostics_;
    tmp.basis_ = SparseMat(ambient_dim);
    tmp.hnf_rows_ = SparseMat(ambient_dim);
    tmp.pending_dependent_rows_ = SparseMat(ambient_dim);
    tmp.hnf_ = flint::FmpzMat(0, ambient_dim);
    tmp.hnf_transform_ = flint::FmpzMat(0, 0);
    tmp.ambient_dim_ = ambient_dim;
    tmp.rank_ = 0;
    tmp.hnf_rows_processed_ = 0;
    tmp.has_mod_rank_ = false;
    tmp.hnf_valid_ = false;
    tmp.hnf_transform_valid_ = false;
    tmp.index_valid_ = false;
    flint::fmpz_zero(tmp.index_);

    if (p != 0) {
        if (!tmp.mod_rank_.set_prime_ui(ambient_dim, p)) {
            return false;
        }
        tmp.has_mod_rank_ = true;
    }

    swap(tmp);
    return true;
}

bool HnfContext::reset_precomputed_hnf(flint::FmpzMatConstRef hnf,
                                       ulong p) noexcept {
    if (hnf.raw() == nullptr || flint::fmpz_mat_nrows(hnf) < 0 ||
        flint::fmpz_mat_nrows(hnf) > flint::fmpz_mat_ncols(hnf)) {
        return false;
    }

    HnfContext tmp;
    tmp.diagnostics_ = diagnostics_;
    if (!tmp.reset(flint::fmpz_mat_ncols(hnf), p)) {
        return false;
    }
    tmp.rank_ = flint::fmpz_mat_nrows(hnf);
    tmp.hnf_ = flint::FmpzMat(tmp.rank_, tmp.ambient_dim_);
    if (!tmp.replace_hnf(hnf.raw())) {
        return false;
    }

    swap(tmp);
    return true;
}

bool HnfContext::add_row(bool* independent, const SparseRow& row) noexcept {
    return add_row(independent, nullptr, row);
}

bool HnfContext::add_row(bool* independent,
                         bool* index_refined,
                         const SparseRow& row) noexcept {
    SILEX_PROFILE_SCOPE(diagnostics_, DiagnosticsModule::class_group,
                        "fmpz_smat.hnf_context.add_row");
    if (independent == nullptr || !row.fits_columns(ambient_dim_)) {
        return false;
    }
    if (index_refined != nullptr) {
        *index_refined = false;
    }

    if (rank_ >= ambient_dim_) {
        bool refined = false;
        {
            SILEX_PROFILE_SCOPE(
                    diagnostics_, DiagnosticsModule::class_group,
                    "fmpz_smat.hnf_context.add_row.refine_dependent");
            if (!refine_dependent(refined, row)) {
                return false;
            }
            if (index_refined != nullptr) {
                *index_refined = refined;
            }
        }
        *independent = false;
        return true;
    }

    bool row_modular_dependent = false;
    if (!materialize_mod_rank()) {
        return false;
    }
    if (has_mod_rank_ && mod_rank_.rank() == rank_) {
        bool mod_independent = false;
        {
            SILEX_PROFILE_SCOPE(
                    diagnostics_, DiagnosticsModule::class_group,
                    "fmpz_smat.hnf_context.add_row.mod_rank");
            if (!mod_rank_.add_row(&mod_independent, row)) {
                return false;
            }
        }
        if (mod_independent) {
            {
                SILEX_PROFILE_SCOPE(
                        diagnostics_, DiagnosticsModule::class_group,
                        "fmpz_smat.hnf_context.add_row.accept_independent");
                if (!accept_independent(row)) {
                    return false;
                }
            }
            *independent = true;
            return true;
        }
        row_modular_dependent = true;
    }

    if (row_modular_dependent) {
        bool in_current_lattice = false;
        {
            SILEX_PROFILE_SCOPE(
                    diagnostics_, DiagnosticsModule::class_group,
                    "fmpz_smat.hnf_context.add_row.hnf_lattice_member");
            if (!row_reduces_to_zero_in_current_lattice(
                        in_current_lattice, row)) {
                return false;
            }
        }
        if (in_current_lattice) {
            *independent = false;
            return true;
        }
    }

    if (!materialize_basis()) {
        return false;
    }
    flint::FmpzMat candidate(rank_ + 1, ambient_dim_);
    {
        SILEX_PROFILE_SCOPE(
                diagnostics_, DiagnosticsModule::class_group,
                "fmpz_smat.hnf_context.add_row.rank_candidate_build");
        if (rank_ > 0) {
            flint::FmpzMatWindow basis_window(
                    candidate, 0, 0, rank_, ambient_dim_);
            basis_.get_fmpz_mat(basis_window.ref());
        }
        row.get_fmpz_mat_row(candidate.raw(), rank_);
    }
    slong candidate_rank = 0;
    {
        SILEX_PROFILE_SCOPE(diagnostics_, DiagnosticsModule::class_group,
                            "fmpz_smat.hnf_context.add_row.rank");
        candidate_rank = fmpz_mat_rank(candidate.raw());
    }

    if (candidate_rank > rank_) {
        {
            SILEX_PROFILE_SCOPE(
                    diagnostics_, DiagnosticsModule::class_group,
                    "fmpz_smat.hnf_context.add_row.accept_independent");
            if (!accept_independent(row)) {
                return false;
            }
        }
        *independent = true;
        return true;
    }

    {
        SILEX_PROFILE_SCOPE(diagnostics_, DiagnosticsModule::class_group,
                            "fmpz_smat.hnf_context.add_row.refine_dependent");
        bool refined = false;
        if (!refine_dependent(refined, row)) {
            return false;
        }
        if (index_refined != nullptr) {
            *index_refined = refined;
        }
    }
    *independent = false;
    return true;
}

bool HnfContext::add_fmpz_mat_row(bool* independent,
        flint::FmpzMatConstRef matrix,
        slong row) noexcept {
    return add_fmpz_mat_row(independent, nullptr, matrix, row);
}

bool HnfContext::add_fmpz_mat_row(bool* independent,
        bool* index_refined,
        flint::FmpzMatConstRef matrix,
        slong row) noexcept {
    if (matrix.raw() == nullptr || row < 0 || row >= flint::fmpz_mat_nrows(matrix) ||
        flint::fmpz_mat_ncols(matrix) != ambient_dim_) {
        return false;
    }

    SparseRow sparse_row;
    if (!sparse_row.set_fmpz_mat_row(matrix, row)) {
        return false;
    }
    return add_row(independent, index_refined, sparse_row);
}

bool HnfContext::add_row_defer_dependent(bool* independent,
                                         const SparseRow& row) noexcept {
    SILEX_PROFILE_SCOPE(diagnostics_, DiagnosticsModule::class_group,
                        "fmpz_smat.hnf_context.add_row_defer_dependent");
    if (independent == nullptr || !row.fits_columns(ambient_dim_)) {
        return false;
    }

    if (rank_ >= ambient_dim_) {
        {
            SILEX_PROFILE_SCOPE(
                    diagnostics_, DiagnosticsModule::class_group,
                    "fmpz_smat.hnf_context.add_row_defer_dependent.store_pending");
            if (!pending_dependent_rows_.append_row(row)) {
                return false;
            }
        }
        invalidate_index();
        *independent = false;
        return true;
    }

    bool row_modular_dependent = false;
    if (!materialize_mod_rank()) {
        return false;
    }
    if (has_mod_rank_ && mod_rank_.rank() == rank_) {
        bool mod_independent = false;
        {
            SILEX_PROFILE_SCOPE(
                    diagnostics_, DiagnosticsModule::class_group,
                    "fmpz_smat.hnf_context.add_row_defer_dependent.mod_rank");
            if (!mod_rank_.add_row(&mod_independent, row)) {
                return false;
            }
        }
        if (mod_independent) {
            {
                SILEX_PROFILE_SCOPE(
                        diagnostics_, DiagnosticsModule::class_group,
                        "fmpz_smat.hnf_context.add_row_defer_dependent.accept_independent");
                if (!accept_independent(row)) {
                    return false;
                }
            }
            *independent = true;
            return true;
        }
        row_modular_dependent = true;
    }

    if (row_modular_dependent) {
        bool in_current_lattice = false;
        {
            SILEX_PROFILE_SCOPE(
                    diagnostics_, DiagnosticsModule::class_group,
                    "fmpz_smat.hnf_context.add_row_defer_dependent.hnf_lattice_member");
            if (!row_reduces_to_zero_in_current_lattice(
                        in_current_lattice, row)) {
                return false;
            }
        }
        if (in_current_lattice) {
            {
                SILEX_PROFILE_SCOPE(
                        diagnostics_, DiagnosticsModule::class_group,
                        "fmpz_smat.hnf_context.add_row_defer_dependent.store_pending");
                if (!pending_dependent_rows_.append_row(row)) {
                    return false;
                }
            }
            invalidate_index();
            *independent = false;
            return true;
        }
    }

    if (!materialize_basis()) {
        return false;
    }
    flint::FmpzMat candidate(rank_ + 1, ambient_dim_);
    {
        SILEX_PROFILE_SCOPE(
                diagnostics_, DiagnosticsModule::class_group,
                "fmpz_smat.hnf_context.add_row_defer_dependent.rank_candidate_build");
        if (rank_ > 0) {
            flint::FmpzMatWindow basis_window(
                    candidate, 0, 0, rank_, ambient_dim_);
            basis_.get_fmpz_mat(basis_window.ref());
        }
        row.get_fmpz_mat_row(flint::FmpzMatRef(candidate), rank_);
    }

    slong candidate_rank = 0;
    {
        SILEX_PROFILE_SCOPE(
                diagnostics_, DiagnosticsModule::class_group,
                "fmpz_smat.hnf_context.add_row_defer_dependent.rank");
        candidate_rank = fmpz_mat_rank(candidate.raw());
    }

    if (candidate_rank > rank_) {
        {
            SILEX_PROFILE_SCOPE(
                    diagnostics_, DiagnosticsModule::class_group,
                    "fmpz_smat.hnf_context.add_row_defer_dependent.accept_independent");
            if (!accept_independent(row)) {
                return false;
            }
        }
        *independent = true;
        return true;
    }

    {
        SILEX_PROFILE_SCOPE(
                diagnostics_, DiagnosticsModule::class_group,
                "fmpz_smat.hnf_context.add_row_defer_dependent.store_pending");
        if (!pending_dependent_rows_.append_row(row)) {
            return false;
        }
    }
    invalidate_index();
    *independent = false;
    return true;
}

bool HnfContext::add_fmpz_mat_row_defer_dependent(
        bool* independent,
        flint::FmpzMatConstRef matrix,
        slong row) noexcept {
    if (matrix.raw() == nullptr || row < 0 ||
        row >= flint::fmpz_mat_nrows(matrix) ||
        flint::fmpz_mat_ncols(matrix) != ambient_dim_) {
        return false;
    }

    SparseRow sparse_row;
    if (!sparse_row.set_fmpz_mat_row(matrix, row)) {
        return false;
    }
    return add_row_defer_dependent(independent, sparse_row);
}

bool HnfContext::get_hnf(flint::FmpzMatRef matrix) noexcept {
    if (matrix.raw() == nullptr || !refresh(false) ||
        flint::fmpz_mat_nrows(matrix) != rank_ ||
        flint::fmpz_mat_ncols(matrix) != ambient_dim_) {
        return false;
    }
    flint::fmpz_mat_set(matrix, hnf_);
    return true;
}

bool HnfContext::get_hnf_rows(flint::FmpzMatRef matrix) noexcept {
    if (matrix.raw() == nullptr || !refresh(false) ||
        flint::fmpz_mat_nrows(matrix) != rank_ ||
        flint::fmpz_mat_ncols(matrix) != ambient_dim_) {
        return false;
    }
    if (stale_hnf_rows_) {
        // A stale hnf_rows_ stands for hnf_ (see the header).
        flint::fmpz_mat_set(matrix, hnf_);
        return true;
    }
    hnf_rows_.get_fmpz_mat(matrix);
    return true;
}

bool HnfContext::get_hnf_transform(flint::FmpzMatRef matrix) noexcept {
    if (matrix.raw() == nullptr || !refresh(true) ||
        flint::fmpz_mat_nrows(matrix) != rank_ ||
        flint::fmpz_mat_ncols(matrix) != rank_) {
        return false;
    }
    flint::fmpz_mat_set(matrix, hnf_transform_);
    return true;
}

bool HnfContext::full_rank_index(flint::FmpzRef index) noexcept {
    if (index.raw() == nullptr || rank_ < ambient_dim_ ||
        !refresh(false) || !index_valid_) {
        return false;
    }
    flint::fmpz_set(index, index_);
    return true;
}

bool HnfContext::fmpz_mat_row_reduces_to_zero(
        bool& reduces_to_zero,
        flint::FmpzMatConstRef matrix,
        slong row) noexcept {
    reduces_to_zero = false;
    if (matrix.raw() == nullptr || row < 0 ||
        row >= flint::fmpz_mat_nrows(matrix) ||
        flint::fmpz_mat_ncols(matrix) != ambient_dim_) {
        return false;
    }

    SparseRow sparse_row;
    if (!sparse_row.set_fmpz_mat_row(matrix, row)) {
        return false;
    }
    return row_reduces_to_zero_in_current_lattice(reduces_to_zero,
                                                  sparse_row);
}

bool HnfContext::refresh(bool require_transform) noexcept {
    SILEX_PROFILE_SCOPE(diagnostics_, DiagnosticsModule::class_group,
                        "fmpz_smat.hnf_context.refresh");
    const slong pending_rows = pending_dependent_rows_.nrows();
    if (hnf_valid_ && hnf_rows_processed_ == rank_ && pending_rows == 0 &&
        (!require_transform || hnf_transform_valid_)) {
        return true;
    }

    // Everything below rewrites hnf_, so the copies replace_hnf deferred
    // must be built from the current hnf_ first, unless this refresh
    // rebuilds them from the new hnf_ (pending rows: basis_ and the mod
    // rank; always: hnf_rows_).  A deferred basis_ is read below only for
    // rows accepted since replace_hnf, which accept_independent has
    // materialized already, so these calls only guard the invariant.
    if (pending_rows == 0 &&
        (!materialize_basis() || !materialize_mod_rank())) {
        return false;
    }

    if (rank_ == 0) {
        hnf_ = flint::FmpzMat(0, ambient_dim_);
        hnf_transform_ = flint::FmpzMat(0, 0);
        hnf_rows_ = SparseMat(ambient_dim_);
        stale_hnf_rows_ = false;
        pending_dependent_rows_ = SparseMat(ambient_dim_);
        hnf_valid_ = true;
        hnf_transform_valid_ = true;
        hnf_rows_processed_ = rank_;
        invalidate_index();
        return true;
    }

    const bool rebuild_transform_from_basis =
            require_transform && hnf_valid_ &&
            hnf_rows_processed_ == rank_ && pending_rows == 0 &&
            !hnf_transform_valid_;
    const slong old_rows =
            (hnf_valid_ && !rebuild_transform_from_basis)
                    ? flint::fmpz_mat_nrows(hnf_)
                    : 0;
    const slong first_new_row =
            (hnf_valid_ && !rebuild_transform_from_basis)
                    ? hnf_rows_processed_
                    : 0;
    const slong new_rows = rank_ - first_new_row;
    if (old_rows < 0 || first_new_row < 0 || first_new_row > rank_ ||
        new_rows < 0) {
        return false;
    }

    if (new_rows > 0 && !materialize_basis()) {
        return false;
    }

    const slong dense_rows = old_rows + new_rows + pending_rows;
    const bool compute_transform = require_transform && pending_rows == 0;
    flint::FmpzMat dense(dense_rows, ambient_dim_);
    flint::FmpzMat hnf_full(0, 0);
    flint::FmpzMat transform(compute_transform ? dense_rows : 0,
                             compute_transform ? dense_rows : 0);
    {
        SILEX_PROFILE_SCOPE(diagnostics_, DiagnosticsModule::class_group,
                            "fmpz_smat.hnf_context.refresh.dense_build");
        slong out_row = 0;
        if (old_rows > 0) {
            flint::FmpzMatWindow old_window(
                    dense, 0, 0, old_rows, ambient_dim_);
            flint::fmpz_mat_set(old_window.ref(),
                                flint::FmpzMatConstRef(hnf_));
            out_row = old_rows;
        }
        for (slong i = first_new_row; i < rank_; ++i) {
            basis_.row_ref(i).get_fmpz_mat_row(
                    flint::FmpzMatRef(dense), out_row);
            ++out_row;
        }
        for (slong i = 0; i < pending_rows; ++i) {
            pending_dependent_rows_.row_ref(i).get_fmpz_mat_row(
                    flint::FmpzMatRef(dense), out_row);
            ++out_row;
        }
        if (out_row != flint::fmpz_mat_nrows(dense)) {
            return false;
        }
    }
    slong incremental_rank = -1;
    if (compute_transform) {
        SILEX_PROFILE_SCOPE(diagnostics_, DiagnosticsModule::class_group,
                            "fmpz_smat.hnf_context.refresh.hnf_transform");
        hnf_full = flint::FmpzMat(dense_rows, ambient_dim_);
        ::fmpz_mat_hnf_transform(hnf_full.raw(), transform.raw(), dense.raw());
    } else {
        SILEX_PROFILE_SCOPE(diagnostics_, DiagnosticsModule::class_group,
                            "fmpz_smat.hnf_context.refresh.hnf");
        // The first old_rows rows of `dense` are the retained HNF, which is
        // canonical because every producer of hnf_ (this refresh,
        // refine_dependent via fmpz_mat_hnf, and reset_precomputed_hnf from
        // hnf_add_rows, fmpz_mat_hnf or fmpz_mat_hnf_modular) stores a
        // canonical HNF; accept_independent only explains why it is retained.
        // So only the new and pending rows need eliminating against it.  The
        // full-rank and empty-HNF cases keep fmpz_mat_hnf.
        bool incremental = false;
        if (old_rows > 0 && old_rows < ambient_dim_) {
            SILEX_PROFILE_SCOPE(
                    diagnostics_, DiagnosticsModule::class_group,
                    "fmpz_smat.hnf_context.refresh.hnf.add_rows");
            incremental = detail::fmpz_mat_hnf_add_rows(
                    incremental_rank, flint::FmpzMatRef(dense), old_rows);
        }
        if (incremental) {
            hnf_full.swap(dense);
        } else {
            // fmpz_mat_hnf_add_rows leaves `dense` unchanged when it fails.
            incremental_rank = -1;
            hnf_full = flint::FmpzMat(dense_rows, ambient_dim_);
            ::fmpz_mat_hnf(hnf_full.raw(), dense.raw());
        }
    }

    const slong rows = trimmed_nonzero_rows(hnf_full.raw());
    if (rows != rank_ ||
        (incremental_rank >= 0 && incremental_rank != rows)) {
        return false;
    }

    {
        SILEX_PROFILE_SCOPE(diagnostics_, DiagnosticsModule::class_group,
                            "fmpz_smat.hnf_context.refresh.compress");
        flint::FmpzMatConstWindow hnf_window(
                hnf_full, 0, 0, rows, ambient_dim_);
        hnf_ = flint::FmpzMat(rows, ambient_dim_);
        flint::fmpz_mat_set(hnf_, hnf_window.const_ref());
        hnf_transform_ =
                (pending_rows > 0 || require_transform)
                        ? flint::FmpzMat(rows, rank_)
                        : flint::FmpzMat(0, 0);
        if (pending_rows > 0) {
            flint::fmpz_mat_one(flint::FmpzMatRef(hnf_transform_));
        } else if (compute_transform && rows > 0) {
            flint::FmpzMatConstWindow transform_window(
                    transform, 0, 0, rows, rank_);
            flint::fmpz_mat_set(hnf_transform_,
                                transform_window.const_ref());
        }

        hnf_rows_ = SparseMat(ambient_dim_);
        hnf_rows_.set_fmpz_mat(hnf_.raw());
        stale_hnf_rows_ = false;
        if (pending_rows > 0) {
            basis_ = SparseMat(ambient_dim_);
            basis_.set_fmpz_mat(hnf_.raw());
            stale_basis_ = false;
            hnf_transform_valid_ = true;
        } else {
            hnf_transform_valid_ = require_transform;
        }
        pending_dependent_rows_ = SparseMat(ambient_dim_);
    }
    hnf_valid_ = true;
    hnf_rows_processed_ = rank_;
    update_index_from_hnf();
    if (pending_rows > 0) {
        SILEX_PROFILE_SCOPE(diagnostics_, DiagnosticsModule::class_group,
                            "fmpz_smat.hnf_context.refresh.mod_rank");
        if (!rebuild_mod_rank()) {
            return false;
        }
        stale_mod_rank_ = false;
    }
    return true;
}

bool HnfContext::accept_independent(const SparseRow& row) noexcept {
    if (!materialize_basis() || !basis_.append_row(row)) {
        return false;
    }
    ++rank_;
    // Match the C fmpz_smat_hnf_ctx and reference's hnfadd direction: keep the
    // existing HNF as a checkpoint and fold in newly accepted rows on refresh.
    invalidate_index();
    hnf_transform_valid_ = false;
    return true;
}

bool HnfContext::row_reduces_to_zero_in_current_lattice(
        bool& reduces_to_zero,
        const SparseRow& row) noexcept {
    reduces_to_zero = false;
    return refresh(false) &&
           row_reduces_to_zero_mod_hnf(reduces_to_zero, row, hnf_.raw(),
                                       rank_, ambient_dim_);
}

bool HnfContext::refine_dependent(bool& index_refined,
                                  const SparseRow& row) noexcept {
    SILEX_PROFILE_SCOPE(diagnostics_, DiagnosticsModule::class_group,
                        "fmpz_smat.hnf_context.refine_dependent");
    index_refined = false;

    bool remainder_zero = false;
    {
        SILEX_PROFILE_SCOPE(
                diagnostics_, DiagnosticsModule::class_group,
                "fmpz_smat.hnf_context.refine_dependent.hnf_remainder");
        if (!row_reduces_to_zero_in_current_lattice(remainder_zero, row)) {
            return false;
        }
    }
    if (remainder_zero) {
        return true;
    }

    flint::FmpzMat candidate(rank_ + 1, ambient_dim_);
    {
        SILEX_PROFILE_SCOPE(
                diagnostics_, DiagnosticsModule::class_group,
                "fmpz_smat.hnf_context.refine_dependent.candidate_build");
        if (rank_ > 0) {
            // refresh(false) above leaves hnf_rows_ equal to hnf_ or stale
            // (standing for hnf_), so read hnf_ directly.
            flint::FmpzMatWindow hnf_rows_window(
                    candidate, 0, 0, rank_, ambient_dim_);
            flint::fmpz_mat_set(hnf_rows_window.ref(),
                                flint::FmpzMatConstRef(hnf_));
        }
        row.get_fmpz_mat_row(candidate.raw(), rank_);
    }

    flint::FmpzMat hnf_full(rank_ + 1, ambient_dim_);
    {
        SILEX_PROFILE_SCOPE(
                diagnostics_, DiagnosticsModule::class_group,
                "fmpz_smat.hnf_context.refine_dependent.hnf");
        ::fmpz_mat_hnf(hnf_full.raw(), candidate.raw());
    }

    const slong rows = trimmed_nonzero_rows(hnf_full.raw());
    if (rows != rank_) {
        return false;
    }

    flint::FmpzMatConstWindow hnf_window(hnf_full, 0, 0, rows, ambient_dim_);
    flint::FmpzMat hnf_new(rows, ambient_dim_);
    flint::fmpz_mat_set(hnf_new, hnf_window.const_ref());

    index_refined = fmpz_mat_equal(hnf_new.raw(), hnf_.raw()) == 0;
    bool ok = true;
    if (index_refined) {
        SILEX_PROFILE_SCOPE(
                diagnostics_, DiagnosticsModule::class_group,
                "fmpz_smat.hnf_context.refine_dependent.replace_hnf");
        ok = replace_hnf(hnf_new.raw());
    }
    return ok;
}

bool HnfContext::replace_hnf(const fmpz_mat_t hnf) noexcept {
    SILEX_PROFILE_SCOPE(diagnostics_, DiagnosticsModule::class_group,
                        "fmpz_smat.hnf_context.replace_hnf");
    if (fmpz_mat_nrows(hnf) != rank_ || fmpz_mat_ncols(hnf) != ambient_dim_) {
        return false;
    }
    fmpz_mat_set(hnf_.raw(), hnf);
    hnf_transform_ = flint::FmpzMat(rank_, rank_);
    flint::fmpz_mat_one(flint::FmpzMatRef(hnf_transform_));
    hnf_valid_ = true;
    hnf_transform_valid_ = true;
    hnf_rows_processed_ = rank_;
    update_index_from_hnf();
    // basis_ and hnf_rows_ (both the rows of hnf_) and the mod rank are built
    // on first use; see the stale flags in the header.  A checkpoint that is
    // only read through get_hnf_rows never builds them.
    stale_basis_ = true;
    stale_hnf_rows_ = true;
    stale_mod_rank_ = has_mod_rank_;
    return true;
}

bool HnfContext::materialize_basis() noexcept {
    if (!stale_basis_) {
        return true;
    }
    basis_ = SparseMat(ambient_dim_);
    basis_.set_fmpz_mat(hnf_.raw());
    stale_basis_ = false;
    return true;
}

bool HnfContext::materialize_mod_rank() noexcept {
    if (!stale_mod_rank_) {
        return true;
    }
    SILEX_PROFILE_SCOPE(diagnostics_, DiagnosticsModule::class_group,
                        "fmpz_smat.hnf_context.materialize_mod_rank");
    // rebuild_mod_rank changes mod_rank_ only on success, so a failure
    // leaves the flag set and the deferred state intact.
    if (!rebuild_mod_rank()) {
        return false;
    }
    stale_mod_rank_ = false;
    return true;
}

void HnfContext::invalidate_index() noexcept {
    flint::fmpz_zero(index_);
    index_valid_ = false;
}

void HnfContext::update_index_from_hnf() noexcept {
    invalidate_index();
    if (rank_ == ambient_dim_ && rank_ > 0) {
        detail::fmpz_mat_square_abs_det(index_, hnf_);
        index_valid_ = !flint::fmpz_is_zero(index_);
    }
}

bool HnfContext::rebuild_mod_rank() noexcept {
    if (!has_mod_rank_) {
        return true;
    }
    const ulong p = mod_rank_.prime();
    ModRankContext rebuilt;
    if (!rebuilt.set_prime_ui(ambient_dim_, p)) {
        return false;
    }
    bool independent = false;
    for (slong i = 0; i < rank_; ++i) {
        if (!rebuilt.add_fmpz_mat_row(&independent, hnf_.raw(), i)) {
            return false;
        }
    }
    mod_rank_.swap(rebuilt);
    return true;
}

}  // namespace silex::fmpz_smat
