// Extension of an ideal of an order to an overorder.  Internal routine; see
// ideal_extension_internal.hpp for the contract.
//
// Source lineage:
// - reference v0.38.6, src/NumFieldOrd/NfOrd/Ideal/Arithmetic.jl:920,
//   `extend(A::AbsNumFieldOrderIdeal, O::AbsNumFieldOrder)`: the extension
//   A O is the Z-span of the d^2 products X[i] * Y[j] of the basis X of O and
//   the basis Y of A mapped into O.
// - Its callers in reference v0.38.6 src/NumFieldOrd/NfOrd/PicardGroup.jl:57
//   and 214 (`extend(F, OK)` of the conductor) and :79 (`extend(p, OK)` of a
//   prime of the suborder), which the non-maximal unit group needs.
// The row conventions are the reference's: an order basis matrix has the
// basis elements as rows in power-basis coordinates, and an ideal basis has
// its generators as rows in coordinates of its order.
//
// Local mechanics that differ from the reference without changing the
// lattice:
// - The d^2 x d product matrix is put in HNF with FLINT's `fmpz_mat_hnf`
//   and its first d rows kept, instead of the reference's
//   `_hnf_modular_eldiv(M, minimum(A), :lowerleft)` and its last d rows.  The
//   modulus there only bounds intermediate entries; the row span is the
//   same.  The basis is then normalized through Silex's ideal HNF, as
//   detail::ideal_contract (src/order/conductor.cpp) does.
// - The reference's zero-ideal branch has no counterpart: a Silex ideal
//   always has a full-rank HNF.

#include "ideal_extension_internal.hpp"

#include <flint/fmpq_mat.h>
#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>

#include <silex/flint/fmpq_mat.hpp>
#include <silex/flint/fmpz_mat.hpp>
#include <silex/ideal.hpp>
#include <silex/order.hpp>

#include "ideal_access_internal.hpp"
#include "../order/order_internal.hpp"

namespace silex::detail {

namespace {

// `basis_matrix(sub) * basis_mat_inv(over)`: the basis of `sub` in
// coordinates of `over`.  Fails unless the result is integral, that is,
// unless `sub` is contained in `over` (the reference's assumption
// "order(A) \subseteq O", checked here).
bool suborder_basis_in_overorder(flint::FmpzMat& out,
                                 const Order& sub,
                                 const Order& over) noexcept {
    const slong n = sub.degree();
    flint::FmpqMat sub_basis(n, n);
    flint::FmpqMat over_basis(n, n);
    flint::FmpqMat over_basis_inv(n, n);
    flint::FmpqMat product(n, n);
    flint::FmpzMat integral(n, n);
    if (!sub.get_basis(flint::FmpqMatRef(sub_basis)) ||
        !over.get_basis(flint::FmpqMatRef(over_basis)) ||
        ::fmpq_mat_inv(over_basis_inv.raw(), over_basis.raw()) == 0) {
        return false;
    }
    ::fmpq_mat_mul(product.raw(), sub_basis.raw(), over_basis_inv.raw());
    if (::fmpq_mat_get_fmpz_mat(integral.raw(), product.raw()) == 0) {
        return false;
    }
    out.swap(integral);
    return true;
}

}  // namespace

bool ideal_extend(Ideal& out,
                  const Ideal& ideal,
                  const Order& overorder) noexcept {
    if (!out.is_defined() || out.parent() == nullptr ||
        !out.parent()->has_same_data(overorder) || !ideal.is_defined() ||
        ideal.parent() == nullptr || !ideal.has_hnf() ||
        !order_has_parented_basis(overorder) ||
        !order_has_parented_basis(*ideal.parent()) ||
        !ideal.parent()->parent()->has_same_data(*overorder.parent()) ||
        ideal.parent()->degree() != overorder.degree() ||
        overorder.degree() <= 0) {
        return false;
    }

    // if order(A) === O: return A
    if (ideal.parent()->has_same_data(overorder)) {
        return out.set(ideal);
    }

    const slong n = overorder.degree();

    // Y = map(O, basis(A)): the ideal's basis rows, in coordinates of its
    // order, times the suborder basis in overorder coordinates.
    flint::FmpzMat sub_in_over(n, n);
    flint::FmpzMat ideal_basis(n, n);
    if (!suborder_basis_in_overorder(sub_in_over, *ideal.parent(),
                                     overorder) ||
        !ideal.get_hnf(flint::FmpzMatRef(ideal_basis))) {
        return false;
    }
    flint::FmpzMat generators(n, n);
    ::fmpz_mat_mul(generators.raw(), ideal_basis.raw(), sub_in_over.raw());

    // Row i * n + l of the overorder's multiplication table holds the
    // coordinates of X[i] * X[l], so X[i] * Y[j] = sum_l Y[j][l] X[i] X[l].
    Order over(overorder);
    const flint::FmpzMat* table = OrderAccess::multiplication_table(over);
    if (table == nullptr || fmpz_mat_nrows(table->raw()) != n * n ||
        fmpz_mat_ncols(table->raw()) != n) {
        return false;
    }

    // M[(i - 1) * d + j, k] = coordinates(X[i] * Y[j])[k]
    flint::FmpzMat products(n * n, n);
    for (slong i = 0; i < n; ++i) {
        for (slong j = 0; j < n; ++j) {
            for (slong k = 0; k < n; ++k) {
                fmpz* entry = fmpz_mat_entry(products.raw(), i * n + j, k);
                for (slong l = 0; l < n; ++l) {
                    ::fmpz_addmul(entry,
                                  fmpz_mat_entry(generators.raw(), j, l),
                                  fmpz_mat_entry(table->raw(), i * n + l, k));
                }
            }
        }
    }

    // HNF of the product rows; the lattice has full rank n (it contains the
    // generators Y[j] = 1 * Y[j]), so the first n rows span it and the rest
    // are zero.
    flint::FmpzMat products_hnf(n * n, n);
    ::fmpz_mat_hnf(products_hnf.raw(), products.raw());
    flint::FmpzMat extended(n, n);
    for (slong i = 0; i < n; ++i) {
        for (slong j = 0; j < n; ++j) {
            ::fmpz_set(fmpz_mat_entry(extended.raw(), i, j),
                       fmpz_mat_entry(products_hnf.raw(), i, j));
        }
    }

    // ideal(O, M): the Z-span of all products X[i] * Y[j] is closed under
    // multiplication by the overorder basis, so it is an ideal of the
    // overorder by construction.
    Ideal candidate(*out.parent());
    if (!IdealAccess::set_known_ideal_hnf(
                candidate, flint::FmpzMatConstRef(extended))) {
        return false;
    }
    out.swap(candidate);
    return true;
}

}  // namespace silex::detail
