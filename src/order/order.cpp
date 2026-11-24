#include <silex/order.hpp>

#include <flint/fmpq.h>
#include <flint/fmpq_mat.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz_mat.h>
#include <flint/fmpz_mod.h>
#include <flint/fmpz_mod_mat.h>
#include <flint/fmpz_mod_poly.h>
#include <flint/fmpz_mod_poly_factor.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_vec.h>
#include <flint/nf_elem.h>
#include <flint/nmod.h>

#include <silex/archimedean.hpp>
#include <silex/diagnostics.hpp>
#include <silex/embedding.hpp>
#include <silex/flint/arb_mat.hpp>
#include <silex/flint/fmpq.hpp>
#include <silex/flint/fmpq_poly.hpp>
#include <silex/flint/fmpz_factor.hpp>
#include <silex/flint/fmpz_mod_ctx.hpp>
#include <silex/flint/fmpz_mod_mat.hpp>
#include <silex/flint/fmpz_mod_poly.hpp>
#include <silex/flint/fmpz_mod_poly_factor.hpp>
#include <silex/flint/fmpz_poly.hpp>
#include <silex/flint/fmpz_vec.hpp>
#include <silex/flint/nf_elem.hpp>
#include <silex/ideal.hpp>
#include <silex/order_element.hpp>

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <memory>
#include <utility>
#include <vector>

#include "../element/fmpz_poly_product_internal.hpp"
#include "../number_field/number_field_internal.hpp"
#include "order_internal.hpp"

namespace silex {

namespace detail {

struct OrderData {
    NumberField parent_;
    slong degree_ = 0;
    flint::FmpqMat basis_{0, 0};
    flint::FmpqMat basis_inv_{0, 0};
    mutable flint::FmpzMat trace_mat_{0, 0};
    flint::FmpzMat mul_table_{0, 0};
    mutable flint::ArbMat minkowski_embedding_rows_{0, 0};
    mutable EmbeddingContext minkowski_embedding_context_;
    mutable flint::Fmpz discriminant_;
    // [this order : Z[theta]], filled on first use by
    // OrderAccess::equation_order_index.  It depends only on the basis and
    // the parent field, which never change for one OrderData: set_basis and
    // the factories build a fresh OrderData, so a new basis starts uncached.
    mutable flint::Fmpz equation_order_index_;
    bool has_basis_ = false;
    bool has_basis_inv_ = false;
    mutable bool has_trace_mat_ = false;
    bool has_mul_table_ = false;
    mutable slong minkowski_embedding_precision_ = 0;
    mutable bool has_minkowski_embedding_rows_ = false;
    mutable bool has_discriminant_ = false;
    mutable bool has_equation_order_index_ = false;
    // Whether basis_ is exactly the identity.  Written together with basis_
    // (Order::set, Order::set_basis) and never afterwards, so concurrent
    // const readers need no synchronisation; meaningful only when the order
    // has a basis.
    bool basis_is_identity_ = false;
    // Decompositions of index-divisor primes, filled by decompose_prime
    // through OrderAccess::store_index_divisor_decomposition.  Like the index
    // above they depend only on the basis and the parent field.  Each entry
    // is boxed so a stored decomposition never moves.
    struct IndexDivisorDecomposition {
        flint::Fmpz p;
        std::vector<IndexDivisorPrimeRecord> primes;
    };
    mutable std::vector<std::unique_ptr<IndexDivisorDecomposition>>
            index_divisor_decompositions_;
    // Set by OrderAccess::set_monogenic_generator_absent once the monogenic
    // generator search has failed on this basis (it depends only on the
    // basis, like the index above).
    mutable bool monogenic_generator_absent_ = false;
    // Characteristic polynomials of basis elements with their
    // discriminants, filled through OrderAccess::store_basis_element_charpoly
    // (depend only on the basis, like the index above).  Each entry is boxed
    // so a stored entry never moves.
    mutable std::vector<std::unique_ptr<BasisElementCharpoly>>
            basis_element_charpolys_;
    // Residue degrees above rational primes read from the defining
    // polynomial, filled through
    // OrderAccess::store_defining_polynomial_residue_degrees (they depend
    // on the parent field only).  Entries are sorted
    // by p; entry k holds the degrees
    // defining_polynomial_residue_degrees_[offset, offset + length).
    struct DefiningPolynomialResidueDegreeEntry {
        ulong p = 0;
        std::size_t offset = 0;
        std::size_t length = 0;
    };
    mutable std::vector<DefiningPolynomialResidueDegreeEntry>
            defining_polynomial_residue_degree_entries_;
    mutable std::vector<slong> defining_polynomial_residue_degrees_;
    bool maximality_is_known_ = false;
    bool maximal_ = false;
    OrderSpecialization specialization_;
};

}  // namespace detail

namespace {

// The maximal order of Q(zeta_n) defined by Phi_n is its equation order
// Z[zeta_n] (Washington, GTM 83, Thm. 2.6), so a maximal order whose basis is
// the power basis of such a field records CyclotomicOrderData{n}.  An order
// carrying QuadraticOrderData (Phi_4 = x^2 + 1 under the quadratic backend)
// keeps it, so Order::quadratic_conductor is unchanged.  The relative class
// number diagnostic reads this specialization.
void record_cyclotomic_specialization(detail::OrderData& data) noexcept {
    if (!data.basis_is_identity_ ||
        std::holds_alternative<QuadraticOrderData>(data.specialization_)) {
        return;
    }
    const ulong n = detail::NumberFieldAccess::cyclotomic_index(data.parent_);
    if (n == 0) {
        return;
    }
    data.specialization_ = CyclotomicOrderData{static_cast<slong>(n)};
}

bool entries_are_integral(const fmpq_mat_t matrix) noexcept {
    for (slong i = 0; i < fmpq_mat_nrows(matrix); ++i) {
        for (slong j = 0; j < fmpq_mat_ncols(matrix); ++j) {
            if (fmpz_is_one(fmpq_mat_entry_den(matrix, i, j)) == 0) {
                return false;
            }
        }
    }
    return true;
}

void set_elem_from_power_row(nf_elem_t out,
                             const fmpq_mat_t basis,
                             slong row,
                             const nf_struct* field) noexcept {
    flint::FmpqPoly polynomial;
    for (slong j = 0; j < fmpq_mat_ncols(basis); ++j) {
        fmpq_poly_set_coeff_fmpq(polynomial.raw(), j,
                                 fmpq_mat_entry(basis, row, j));
    }
    nf_elem_set_fmpq_poly(out, polynomial.raw(), field);
}

void power_row_from_elem(fmpq_mat_t row,
                         const nf_elem_t element,
                         const nf_struct* field,
                         slong degree) noexcept {
    flint::Fmpq coeff;
    fmpq_mat_zero(row);
    for (slong j = 0; j < degree; ++j) {
        nf_elem_get_coeff_fmpq(coeff.raw(), element, j, field);
        fmpq_set(fmpq_mat_entry(row, 0, j), coeff.raw());
    }
}

bool coordinates_are_integral(const fmpq_mat_t power_row,
                              const fmpq_mat_t basis_inv) noexcept {
    flint::FmpqMat coords(1, fmpq_mat_ncols(basis_inv));
    fmpq_mat_mul(coords.raw(), power_row, basis_inv);
    return entries_are_integral(coords.raw());
}

bool basis_contains_one(const fmpq_mat_t basis_inv) noexcept {
    const slong n = fmpq_mat_nrows(basis_inv);
    flint::FmpqMat one(1, n);
    fmpq_one(fmpq_mat_entry(one.raw(), 0, 0));
    return coordinates_are_integral(one.raw(), basis_inv);
}

bool basis_is_closed(const fmpq_mat_t basis,
                     const fmpq_mat_t basis_inv,
                     const nf_struct* field,
                     slong degree) noexcept {
    flint::NfElemVec elems(degree, field);
    if (degree > 0 && elems.data() == nullptr) {
        return false;
    }

    for (slong i = 0; i < degree; ++i) {
        set_elem_from_power_row(elems.data() + i, basis, i, field);
    }

    flint::NfElem product(field);
    flint::FmpqMat row(1, degree);
    for (slong i = 0; i < degree; ++i) {
        for (slong j = i; j < degree; ++j) {
            nf_elem_mul(product.raw(), elems.data() + i, elems.data() + j,
                        field);
            power_row_from_elem(row.raw(), product.raw(), field, degree);
            if (!coordinates_are_integral(row.raw(), basis_inv)) {
                return false;
            }
        }
    }
    return true;
}

bool fmpq_poly_is_monic_integral(const fmpq_poly_t polynomial) noexcept {
    const slong degree = fmpq_poly_degree(polynomial);
    if (degree < 1) {
        return false;
    }

    flint::Fmpq coeff;
    for (slong i = 0; i <= degree; ++i) {
        fmpq_poly_get_coeff_fmpq(coeff.raw(), polynomial, i);
        if (fmpz_is_one(fmpq_denref(coeff.raw())) == 0) {
            return false;
        }
    }

    fmpq_poly_get_coeff_fmpq(coeff.raw(), polynomial, degree);
    return fmpz_is_one(fmpq_numref(coeff.raw())) != 0;
}

void fmpq_poly_get_fmpz_mod_poly(flint::FmpzModPoly& out,
                                 const fmpq_poly_t polynomial,
                                 const flint::FmpzModCtx& ctx) noexcept {
    flint::Fmpz coeff;
    const slong degree = fmpq_poly_degree(polynomial);
    for (slong i = 0; i <= degree; ++i) {
        fmpq_poly_get_coeff_fmpz(coeff.raw(), polynomial, i);
        fmpz_mod_poly_set_coeff_fmpz(out.raw(), i, coeff.raw(), ctx.raw());
    }
}

void squarefree_kernel(flint::FmpzModPoly& out,
                       const flint::FmpzModPolyFactor& factorization,
                       const flint::FmpzModCtx& ctx) noexcept {
    fmpz_mod_poly_one(out.raw(), ctx.raw());
    for (slong i = 0; i < factorization.raw()->num; ++i) {
        fmpz_mod_poly_mul(out.raw(), out.raw(),
                          factorization.raw()->poly + i, ctx.raw());
    }
}

// Dedekind's criterion for Z[theta] = Z[x]/(f), f monic integral: with
// f = prod t_i^e_i mod p, g = prod t_i and h = f/g mod p (monic lifts), Z[theta]
// is p-maximal iff gcd(F, g, h) = 1 mod p, where F = (f - g h)/p.  Cohen,
// GTM 138, Thm 6.1.4 (2) and Alg 6.1.8 steps 4-6; the upstream anchor is
// listed in docs/reference/algorithms_and_sources.rst.  The caller
// guarantees that f is monic integral.
bool monic_equation_order_is_p_maximal(const fmpq_poly_t polynomial,
                                       const fmpz_t prime) noexcept {
    flint::FmpzModCtx ctx(prime);
    flint::FmpzModPoly reduced(ctx);
    flint::FmpzModPoly radical(ctx);
    flint::FmpzModPoly cofactor(ctx);
    flint::FmpzModPoly remainder(ctx);
    flint::FmpzModPoly quotient(ctx);
    flint::FmpzModPoly gcd(ctx);
    flint::FmpzModPolyFactor factorization(ctx);
    flint::FmpzPoly f;
    flint::FmpzPoly g;
    flint::FmpzPoly h;
    flint::FmpzPoly gh;

    fmpq_poly_get_fmpz_mod_poly(reduced, polynomial, ctx);
    fmpz_mod_poly_factor(factorization.raw(), reduced.raw(), ctx.raw());
    squarefree_kernel(radical, factorization, ctx);
    fmpz_mod_poly_divrem(cofactor.raw(), remainder.raw(), reduced.raw(),
                         radical.raw(), ctx.raw());

    fmpq_poly_get_numerator(f.raw(), polynomial);
    fmpz_mod_poly_get_fmpz_poly(g.raw(), radical.raw(), ctx.raw());
    fmpz_mod_poly_get_fmpz_poly(h.raw(), cofactor.raw(), ctx.raw());
    detail::checked_fmpz_poly_mul(gh.raw(), g.raw(), h.raw());
    fmpz_poly_sub(f.raw(), f.raw(), gh.raw());
    fmpz_poly_scalar_divexact_fmpz(f.raw(), f.raw(), prime);
    fmpz_mod_poly_set_fmpz_poly(quotient.raw(), f.raw(), ctx.raw());

    fmpz_mod_poly_gcd(gcd.raw(), radical.raw(), cofactor.raw(), ctx.raw());
    fmpz_mod_poly_gcd(gcd.raw(), gcd.raw(), quotient.raw(), ctx.raw());
    return fmpz_mod_poly_degree(gcd.raw(), ctx.raw()) == 0;
}

bool element_set_mod_poly(Element& out,
                          const flint::FmpzModPoly& polynomial,
                          const flint::FmpzModCtx& ctx) noexcept {
    flint::FmpqPoly rational;
    flint::Fmpz coeff;
    const slong degree = fmpz_mod_poly_degree(polynomial.raw(), ctx.raw());
    for (slong i = 0; i <= degree; ++i) {
        fmpz_mod_poly_get_coeff_fmpz(coeff.raw(), polynomial.raw(), i, ctx.raw());
        fmpq_poly_set_coeff_fmpz(rational.raw(), i, coeff.raw());
    }
    return out.set_fmpq_poly(flint::FmpqPolyConstRef(rational));
}

bool order_element_set_fmpz(OrderElement& out,
                            const Order& order,
                            flint::FmpzConstRef value) noexcept {
    Element element(*order.parent());
    flint::FmpqPoly polynomial;
    fmpq_poly_set_coeff_fmpz(polynomial.raw(), 0, value.raw());
    return element.set_fmpq_poly(flint::FmpqPolyConstRef(polynomial)) &&
           out.set_element(element);
}

bool order_one_mod_vec(flint::FmpzVec& one,
                       const fmpq_mat_t basis_inv,
                       const flint::FmpzModCtx& ctx) noexcept {
    const slong n = one.length();
    flint::FmpqMat power(1, n);
    flint::FmpqMat coords(1, n);

    fmpq_one(fmpq_mat_entry(power.raw(), 0, 0));
    fmpq_mat_mul(coords.raw(), power.raw(), basis_inv);

    for (slong j = 0; j < n; ++j) {
        if (fmpz_is_one(fmpq_mat_entry_den(coords.raw(), 0, j)) == 0) {
            return false;
        }

        fmpz_mod_set_fmpz(one.data() + j,
                          fmpq_mat_entry_num(coords.raw(), 0, j), ctx.raw());
    }
    return true;
}

// Multiplication table of the lattice with power-basis rows `basis` (inverse
// `basis_inv`): row i * degree + j holds the coordinates of w_i * w_j.  Each
// product is formed in the field with nf_elem_mul and mapped to coordinates
// with one rational row-times-matrix product.  Fails, leaving `out`
// unchanged, when some product has non-integral coordinates.  Works for any
// field polynomial; multiplication_table_integer below is the faster exact
// construction used when the polynomial is monic integral, and this routine
// is kept as its fallback and as the reference the tests compare it with.
bool multiplication_table_reference(flint::FmpzMat& out,
                                    const fmpq_mat_t basis,
                                    const fmpq_mat_t basis_inv,
                                    const nf_struct* field,
                                    slong degree) noexcept {
    flint::NfElemVec elems(degree, field);
    if (degree > 0 && elems.data() == nullptr) {
        return false;
    }

    for (slong i = 0; i < degree; ++i) {
        set_elem_from_power_row(elems.data() + i, basis, i, field);
    }

    flint::NfElem product(field);
    flint::FmpqMat power(1, degree);
    flint::FmpqMat coords(1, degree);
    flint::FmpzMat table(degree * degree, degree);

    for (slong i = 0; i < degree; ++i) {
        for (slong j = i; j < degree; ++j) {
            nf_elem_mul(product.raw(), elems.data() + i, elems.data() + j,
                        field);
            power_row_from_elem(power.raw(), product.raw(), field, degree);
            fmpq_mat_mul(coords.raw(), power.raw(), basis_inv);
            if (!entries_are_integral(coords.raw())) {
                return false;
            }
            for (slong k = 0; k < degree; ++k) {
                fmpz_set(fmpz_mat_entry(table.raw(), i * degree + j, k),
                         fmpq_mat_entry_num(coords.raw(), 0, k));
                if (i != j) {
                    fmpz_set(fmpz_mat_entry(table.raw(), j * degree + i, k),
                             fmpq_mat_entry_num(coords.raw(), 0, k));
                }
            }
        }
    }

    out.swap(table);
    return true;
}

enum class IntegerTableResult { built, not_integral, not_applicable };

// The same table as multiplication_table_reference, by exact integer
// arithmetic, for a field polynomial f that is monic in Z[x] of degree n.
// Write the basis as rows A_i / d_i (A_i integral, d_i > 0) and basis_inv as
// B / e (B integral, e > 0).  Then w_i * w_j = (A_i * A_j mod f) / (d_i d_j),
// the remainder taken in Z[x] (f is monic), and its coordinates are
// (A_i * A_j mod f) B / (d_i d_j e).  All n(n+1)/2 products i <= j are
// multiplied by B in one integer matrix product and each entry is divided
// exactly by d_i d_j e; a nonzero remainder is a non-integral coordinate, the
// case in which the reference fails.  The entries are therefore the same
// integers the reference computes.  Returns not_applicable, leaving `out`
// unchanged, when f is not monic integral of degree n.
IntegerTableResult multiplication_table_integer(flint::FmpzMat& out,
                                                const fmpq_mat_t basis,
                                                const fmpq_mat_t basis_inv,
                                                const nf_struct* field,
                                                slong n) noexcept {
    const fmpq_poly_struct* field_poly = field->pol;
    if (n < 1 || fmpq_poly_degree(field_poly) != n ||
        !fmpz_is_one(fmpq_poly_denref(field_poly)) ||
        !fmpz_is_one(fmpq_poly_numref(field_poly) + n)) {
        return IntegerTableResult::not_applicable;
    }
    const fmpz* f = fmpq_poly_numref(field_poly);

    flint::FmpzMat numerators(n, n);
    flint::FmpzVec row_dens(n);
    fmpq_mat_get_fmpz_mat_rowwise(numerators.raw(), row_dens.data(), basis);
    flint::FmpzMat inv_numerator(n, n);
    flint::Fmpz inv_den;
    fmpq_mat_get_fmpz_mat_matwise(inv_numerator.raw(), inv_den.raw(),
                                  basis_inv);

    // Length of each basis row as a polynomial (trailing zeros dropped).  A
    // basis row is nonzero because the basis is invertible.
    std::vector<slong> lengths(static_cast<std::size_t>(n));
    for (slong i = 0; i < n; ++i) {
        slong length = n;
        while (length > 0 &&
               fmpz_is_zero(fmpz_mat_entry(numerators.raw(), i, length - 1))) {
            --length;
        }
        if (length == 0) {
            return IntegerTableResult::not_applicable;
        }
        lengths[static_cast<std::size_t>(i)] = length;
    }

    const slong pairs = n * (n + 1) / 2;
    flint::FmpzMat products(pairs, n);
    flint::FmpzVec scratch(2 * n - 1);
    slong pair = 0;
    for (slong i = 0; i < n; ++i) {
        for (slong j = i; j < n; ++j, ++pair) {
            const fmpz* left = fmpz_mat_entry(numerators.raw(), i, 0);
            const fmpz* right = fmpz_mat_entry(numerators.raw(), j, 0);
            slong left_length = lengths[static_cast<std::size_t>(i)];
            slong right_length = lengths[static_cast<std::size_t>(j)];
            if (left_length < right_length) {
                std::swap(left, right);
                std::swap(left_length, right_length);
            }
            const slong length = left_length + right_length - 1;
            detail::checked_fmpz_poly_mul_raw(scratch.data(), left, left_length,
                                              right, right_length);
            // Remainder modulo the monic f, highest coefficient first.
            for (slong k = length - 1; k >= n; --k) {
                fmpz* lead = scratch.data() + k;
                if (!fmpz_is_zero(lead)) {
                    for (slong m = 0; m < n; ++m) {
                        fmpz_submul(scratch.data() + k - n + m, lead, f + m);
                    }
                    fmpz_zero(lead);
                }
            }
            fmpz* product_row = fmpz_mat_entry(products.raw(), pair, 0);
            for (slong k = 0; k < n; ++k) {
                if (k < length) {
                    fmpz_swap(product_row + k, scratch.data() + k);
                } else {
                    fmpz_zero(product_row + k);
                }
            }
        }
    }

    // An identity inverse (the power basis) leaves the products as they are.
    const bool identity =
            fmpz_is_one(inv_den.raw()) && fmpz_mat_is_one(inv_numerator.raw());
    flint::FmpzMat coords(identity ? 0 : pairs, identity ? 0 : n);
    if (!identity) {
        fmpz_mat_mul(coords.raw(), products.raw(), inv_numerator.raw());
    }
    const flint::FmpzMat& scaled = identity ? products : coords;

    flint::FmpzMat table(n * n, n);
    flint::Fmpz divisor;
    flint::Fmpz remainder;
    pair = 0;
    for (slong i = 0; i < n; ++i) {
        for (slong j = i; j < n; ++j, ++pair) {
            fmpz_mul(divisor.raw(), row_dens.data() + i, row_dens.data() + j);
            fmpz_mul(divisor.raw(), divisor.raw(), inv_den.raw());
            const bool unit_divisor = fmpz_is_one(divisor.raw());
            fmpz* entry_row = fmpz_mat_entry(table.raw(), i * n + j, 0);
            const fmpz* scaled_row = fmpz_mat_entry(scaled.raw(), pair, 0);
            for (slong k = 0; k < n; ++k) {
                if (unit_divisor) {
                    fmpz_set(entry_row + k, scaled_row + k);
                } else {
                    fmpz_tdiv_qr(entry_row + k, remainder.raw(),
                                 scaled_row + k, divisor.raw());
                    if (!fmpz_is_zero(remainder.raw())) {
                        return IntegerTableResult::not_integral;
                    }
                }
            }
            if (i != j) {
                _fmpz_vec_set(fmpz_mat_entry(table.raw(), j * n + i, 0),
                              entry_row, n);
            }
        }
    }

    out.swap(table);
    return IntegerTableResult::built;
}

// The order multiplication table: the exact integer construction when the
// field polynomial is monic integral, otherwise the reference.  Degrees 1
// and 2 keep the reference, whose cost there is below the integer
// construction's setup.  Fails, leaving `out` unchanged, when some product
// has non-integral coordinates.
bool multiplication_table_from_basis(flint::FmpzMat& out,
                                     const fmpq_mat_t basis,
                                     const fmpq_mat_t basis_inv,
                                     const nf_struct* field,
                                     slong degree) noexcept {
    if (degree > 2) {
        switch (multiplication_table_integer(out, basis, basis_inv, field,
                                             degree)) {
        case IntegerTableResult::built:
            return true;
        case IntegerTableResult::not_integral:
            return false;
        case IntegerTableResult::not_applicable:
            break;
        }
    }
    return multiplication_table_reference(out, basis, basis_inv, field,
                                          degree);
}

void mod_vec_set(flint::FmpzVec& dest,
                 const flint::FmpzVec& src) noexcept {
    for (slong i = 0; i < dest.length(); ++i) {
        fmpz_set(dest.data() + i, src.data() + i);
    }
}

// The multiplication table of an order reduced modulo p once, for products
// in O/pO.  Row i * n + j holds the coordinates of w_i * w_j modulo p.  When
// p fits a word (and `allow_word`), the entries are word residues (`words`,
// row-major, with `mod`); otherwise they are fmpz residues in [0, p)
// (`entries`).
struct ModMulTable {
    slong degree = 0;
    bool word = false;
    nmod_t mod{};
    std::vector<ulong> words;
    flint::FmpzMat entries{0, 0};
};

bool reduce_multiplication_table(ModMulTable& out,
                                 const flint::FmpzMat& table,
                                 const flint::FmpzModCtx& ctx,
                                 bool allow_word) noexcept {
    const slong n = fmpz_mat_ncols(table.raw());
    if (n <= 0 || fmpz_mat_nrows(table.raw()) != n * n) {
        return false;
    }

    const fmpz* modulus = fmpz_mod_ctx_modulus(ctx.raw());
    out.degree = n;
    out.word = allow_word && fmpz_abs_fits_ui(modulus) != 0;
    if (out.word) {
        nmod_init(&out.mod, fmpz_get_ui(modulus));
        out.words.assign(static_cast<std::size_t>(n * n * n), 0);
        for (slong row = 0; row < n * n; ++row) {
            for (slong k = 0; k < n; ++k) {
                out.words[static_cast<std::size_t>(row * n + k)] =
                        fmpz_fdiv_ui(fmpz_mat_entry(table.raw(), row, k),
                                     out.mod.n);
            }
        }
        out.entries = flint::FmpzMat(0, 0);
        return true;
    }

    flint::FmpzMat reduced(n * n, n);
    for (slong row = 0; row < n * n; ++row) {
        for (slong k = 0; k < n; ++k) {
            fmpz_mod_set_fmpz(fmpz_mat_entry(reduced.raw(), row, k),
                              fmpz_mat_entry(table.raw(), row, k), ctx.raw());
        }
    }
    out.entries = std::move(reduced);
    out.words.clear();
    return true;
}

// out = a * b in O/pO on word residues.  Each output coordinate
// sum_{i,j} a_i b_j T_{ij,k} is accumulated unreduced in three words (low,
// middle, high) and reduced once, so it is the same residue in [0, p) as a
// sum reduced after every term.  `acc` holds 3 * n words of scratch; `out`
// may alias `a` or `b`.
void word_coords_mul(ulong* out,
                     const ulong* a,
                     const ulong* b,
                     const ModMulTable& table,
                     ulong* acc) noexcept {
    const slong n = table.degree;
    const nmod_t mod = table.mod;
    const ulong* const entries = table.words.data();
    for (slong k = 0; k < 3 * n; ++k) {
        acc[k] = 0;
    }
    for (slong i = 0; i < n; ++i) {
        if (a[i] == 0) {
            continue;
        }
        for (slong j = 0; j < n; ++j) {
            if (b[j] == 0) {
                continue;
            }
            const ulong ab = nmod_mul(a[i], b[j], mod);
            const ulong* const row = entries + (i * n + j) * n;
            for (slong k = 0; k < n; ++k) {
                ulong hi = 0;
                ulong lo = 0;
                umul_ppmm(hi, lo, ab, row[k]);
                ulong* const sum = acc + 3 * k;
                add_sssaaaaaa(sum[2], sum[1], sum[0], sum[2], sum[1], sum[0],
                              UWORD(0), hi, lo);
            }
        }
    }
    for (slong k = 0; k < n; ++k) {
        const ulong* const sum = acc + 3 * k;
        ulong top = 0;
        ulong value = 0;
        NMOD_RED(top, sum[2], mod);
        NMOD_RED3(value, top, sum[1], sum[0], mod);
        out[k] = value;
    }
}

// c = a * b in O/pO on fmpz residues in [0, p), accumulated unreduced with
// one reduction per output coordinate.  `c` may alias `a` or `b`.
void fmpz_coords_mul(flint::FmpzVec& c,
                     const flint::FmpzVec& a,
                     const flint::FmpzVec& b,
                     const ModMulTable& table,
                     const flint::FmpzModCtx& ctx) noexcept {
    const slong n = c.length();
    flint::FmpzVec out(n);
    flint::Fmpz ab;

    for (slong i = 0; i < n; ++i) {
        if (fmpz_is_zero(a.data() + i) != 0) {
            continue;
        }
        for (slong j = 0; j < n; ++j) {
            if (fmpz_is_zero(b.data() + j) != 0) {
                continue;
            }
            fmpz_mod_mul(ab.raw(), a.data() + i, b.data() + j, ctx.raw());
            for (slong k = 0; k < n; ++k) {
                fmpz_addmul(out.data() + k, ab.raw(),
                            fmpz_mat_entry(table.entries.raw(), i * n + j, k));
            }
        }
    }
    for (slong k = 0; k < n; ++k) {
        fmpz_mod_set_fmpz(c.data() + k, out.data() + k, ctx.raw());
    }
}

// res = base^exponent in O/pO by right-to-left binary powering, for
// coordinate vectors `base` and `one` with entries in [0, p).  Every entry
// of `res` is the canonical residue in [0, p).
void mod_vec_pow_fmpz(flint::FmpzVec& res,
                      const flint::FmpzVec& base,
                      flint::FmpzConstRef exponent,
                      const flint::FmpzVec& one,
                      const ModMulTable& table,
                      const flint::FmpzModCtx& ctx) noexcept {
    const slong n = res.length();
    const flint_bitcnt_t bits = fmpz_bits(exponent.raw());

    if (table.word) {
        // acc, b, then 3 * n words of product scratch.
        std::vector<ulong> scratch(static_cast<std::size_t>(5 * n), 0);
        ulong* const acc = scratch.data();
        ulong* const b = acc + n;
        ulong* const product = b + n;
        for (slong i = 0; i < n; ++i) {
            acc[i] = fmpz_fdiv_ui(one.data() + i, table.mod.n);
            b[i] = fmpz_fdiv_ui(base.data() + i, table.mod.n);
        }
        for (flint_bitcnt_t bit = 0; bit < bits; ++bit) {
            if (fmpz_tstbit(exponent.raw(), bit) != 0) {
                word_coords_mul(acc, acc, b, table, product);
            }
            if (bit + 1 < bits) {
                word_coords_mul(b, b, b, table, product);
            }
        }
        for (slong i = 0; i < n; ++i) {
            fmpz_set_ui(res.data() + i, acc[i]);
        }
        return;
    }

    flint::FmpzVec acc(n);
    flint::FmpzVec b(n);
    mod_vec_set(acc, one);
    mod_vec_set(b, base);
    for (flint_bitcnt_t bit = 0; bit < bits; ++bit) {
        if (fmpz_tstbit(exponent.raw(), bit) != 0) {
            fmpz_coords_mul(acc, acc, b, table, ctx);
        }
        if (bit + 1 < bits) {
            fmpz_coords_mul(b, b, b, table, ctx);
        }
    }
    mod_vec_set(res, acc);
}

bool discriminant_square_index_ok(Order& suborder,
                                  Order& overorder,
                                  flint::FmpzConstRef index) noexcept {
    flint::Fmpz sub_disc;
    flint::Fmpz over_disc;
    flint::Fmpz rhs;

    if (!suborder.discriminant(flint::FmpzRef(sub_disc)) ||
        !overorder.discriminant(flint::FmpzRef(over_disc))) {
        return false;
    }

    fmpz_mul(rhs.raw(), index.raw(), index.raw());
    fmpz_mul(rhs.raw(), rhs.raw(), over_disc.raw());
    return fmpz_equal(sub_disc.raw(), rhs.raw()) != 0;
}

void power_trace_matrix(fmpq_mat_t out,
                        const nf_struct* field,
                        slong degree) noexcept {
    const slong length = 2 * degree - 1;
    flint::NfElemVec powers(length, field);
    flint::Fmpq trace;

    nf_elem_one(powers.data(), field);
    for (slong i = 1; i < length; ++i) {
        nf_elem_mul_gen(powers.data() + i, powers.data() + i - 1, field);
    }

    for (slong i = 0; i < degree; ++i) {
        for (slong j = 0; j < degree; ++j) {
            nf_elem_trace(trace.raw(), powers.data() + i + j, field);
            fmpq_set(fmpq_mat_entry(out, i, j), trace.raw());
        }
    }
}

bool output_shape(flint::FmpqMatRef matrix, slong rows, slong cols) noexcept {
    return fmpq_mat_nrows(matrix.raw()) == rows &&
           fmpq_mat_ncols(matrix.raw()) == cols;
}

bool output_shape(flint::FmpzMatRef matrix, slong rows, slong cols) noexcept {
    return fmpz_mat_nrows(matrix.raw()) == rows &&
           fmpz_mat_ncols(matrix.raw()) == cols;
}

void quadratic_field_discriminant(flint::FmpzRef out,
                                  flint::FmpzConstRef radicand) noexcept {
    if (flint::fmpz_fdiv_ui(radicand, 4) == 1) {
        flint::fmpz_set(out, radicand);
    } else {
        flint::fmpz_mul_ui(out, radicand, 4);
    }
}

void quadratic_basis(flint::FmpqMatRef out,
                     flint::FmpzConstRef radicand,
                     flint::FmpzConstRef conductor) noexcept {
    fmpq_mat_zero(out.raw());
    fmpq_one(fmpq_mat_entry(out.raw(), 0, 0));

    if (flint::fmpz_fdiv_ui(radicand, 4) == 1) {
        fmpq_set_fmpz(fmpq_mat_entry(out.raw(), 1, 0), conductor.raw());
        fmpq_div_2exp(fmpq_mat_entry(out.raw(), 1, 0),
                      fmpq_mat_entry(out.raw(), 1, 0), 1);
        fmpq_set_fmpz(fmpq_mat_entry(out.raw(), 1, 1), conductor.raw());
        fmpq_div_2exp(fmpq_mat_entry(out.raw(), 1, 1),
                      fmpq_mat_entry(out.raw(), 1, 1), 1);
    } else {
        fmpq_set_fmpz(fmpq_mat_entry(out.raw(), 1, 1), conductor.raw());
    }
}

}  // namespace

namespace detail {

bool order_coords_pow_mod_p(flint::FmpzVec& out,
                            const flint::FmpzVec& base,
                            flint::FmpzConstRef exponent,
                            const flint::FmpzVec& one,
                            const flint::FmpzMat& multiplication_table,
                            flint::FmpzConstRef p,
                            bool allow_word) noexcept {
    const slong n = fmpz_mat_ncols(multiplication_table.raw());
    if (fmpz_cmp_ui(p.raw(), 1) <= 0 || fmpz_sgn(exponent.raw()) < 0 ||
        out.length() != n || base.length() != n || one.length() != n) {
        return false;
    }
    for (slong i = 0; i < n; ++i) {
        if (fmpz_sgn(base.data() + i) < 0 || fmpz_sgn(one.data() + i) < 0 ||
            fmpz_cmp(base.data() + i, p.raw()) >= 0 ||
            fmpz_cmp(one.data() + i, p.raw()) >= 0) {
            return false;
        }
    }

    flint::FmpzModCtx ctx(p.raw());
    ModMulTable table;
    if (!reduce_multiplication_table(table, multiplication_table, ctx,
                                     allow_word)) {
        return false;
    }
    mod_vec_pow_fmpz(out, base, exponent, one, table, ctx);
    return true;
}

bool order_multiplication_table_by_route(flint::FmpzMat& out,
                                         const flint::FmpqMat& basis,
                                         const flint::FmpqMat& basis_inv,
                                         const NumberField& field,
                                         MultiplicationTableRoute route) noexcept {
    const slong n = field.degree();
    if (!field.is_defined() || n < 1 ||
        fmpq_mat_nrows(basis.raw()) != n || fmpq_mat_ncols(basis.raw()) != n ||
        fmpq_mat_nrows(basis_inv.raw()) != n ||
        fmpq_mat_ncols(basis_inv.raw()) != n) {
        return false;
    }
    const nf_struct* raw_field = field.raw_flint_field();
    switch (route) {
    case MultiplicationTableRoute::automatic:
        return multiplication_table_from_basis(out, basis.raw(),
                                               basis_inv.raw(), raw_field, n);
    case MultiplicationTableRoute::reference:
        return multiplication_table_reference(out, basis.raw(),
                                              basis_inv.raw(), raw_field, n);
    case MultiplicationTableRoute::integer:
        return multiplication_table_integer(out, basis.raw(), basis_inv.raw(),
                                            raw_field, n) ==
               IntegerTableResult::built;
    }
    return false;
}

}  // namespace detail

namespace {

bool detect_quadratic_conductor(flint::FmpzRef conductor,
                                const NumberField& parent,
                                flint::FmpqMatConstRef basis) noexcept {
    if (parent.backend_kind() != NumberFieldBackendKind::quadratic ||
        parent.degree() != 2 ||
        fmpq_mat_nrows(basis.raw()) != 2 ||
        fmpq_mat_ncols(basis.raw()) != 2) {
        return false;
    }

    flint::Fmpz radicand;
    if (!parent.quadratic_radicand(flint::FmpzRef(radicand))) {
        return false;
    }

    if (fmpq_mat_is_one(basis.raw()) != 0) {
        if (fmpz_fdiv_ui(radicand.raw(), 4) == 1) {
            fmpz_set_ui(conductor.raw(), 2);
        } else {
            fmpz_one(conductor.raw());
        }
        return true;
    }

    if (fmpq_equal_si(fmpq_mat_entry(basis.raw(), 0, 0), 1) == 0 ||
        fmpq_is_zero(fmpq_mat_entry(basis.raw(), 0, 1)) == 0) {
        return false;
    }

    if (fmpz_fdiv_ui(radicand.raw(), 4) == 1) {
        if (fmpq_equal(fmpq_mat_entry(basis.raw(), 1, 0),
                       fmpq_mat_entry(basis.raw(), 1, 1)) == 0) {
            return false;
        }
        flint::Fmpq doubled;
        fmpq_mul_2exp(doubled.raw(), fmpq_mat_entry(basis.raw(), 1, 1), 1);
        const bool ok = fmpz_is_one(fmpq_denref(doubled.raw())) != 0 &&
                        fmpz_sgn(fmpq_numref(doubled.raw())) > 0;
        if (ok) {
            fmpz_set(conductor.raw(), fmpq_numref(doubled.raw()));
        }
        return ok;
    }

    if (fmpq_is_zero(fmpq_mat_entry(basis.raw(), 1, 0)) == 0 ||
        fmpz_is_one(fmpq_mat_entry_den(basis.raw(), 1, 1)) == 0 ||
        fmpz_sgn(fmpq_mat_entry_num(basis.raw(), 1, 1)) <= 0) {
        return false;
    }

    fmpz_set(conductor.raw(), fmpq_mat_entry_num(basis.raw(), 1, 1));
    return true;
}

}  // namespace

namespace detail {

bool order_minkowski_embedding_rows(
        flint::ArbMatRef out,
        const Order& order,
        slong precision,
        const DiagnosticsContext* diagnostics) noexcept {
    if (!order.is_defined() || !order.data_->has_basis_ || precision <= 0) {
        return false;
    }

    const OrderData& data = *order.data_;
    const slong degree = data.degree_;
    if (degree <= 0 ||
        flint::arb_mat_nrows_value(out) != degree ||
        flint::arb_mat_ncols_value(out) != degree) {
        return false;
    }

    if (data.has_minkowski_embedding_rows_ &&
        data.minkowski_embedding_precision_ >= precision &&
        flint::arb_mat_nrows_value(data.minkowski_embedding_rows_) == degree &&
        flint::arb_mat_ncols_value(data.minkowski_embedding_rows_) == degree) {
        SILEX_PROFILE_EVENT(
                diagnostics, DiagnosticsModule::class_group,
                "order.minkowski_embedding_rows.cache_hit");
        flint::arb_mat_set(out,
                           flint::ArbMatConstRef(data.minkowski_embedding_rows_));
        return true;
    }
    if (!data.has_minkowski_embedding_rows_) {
        SILEX_PROFILE_EVENT(
                diagnostics, DiagnosticsModule::class_group,
                "order.minkowski_embedding_rows.cache_empty");
    } else if (data.minkowski_embedding_precision_ < precision) {
        SILEX_PROFILE_EVENT(
                diagnostics, DiagnosticsModule::class_group,
                "order.minkowski_embedding_rows.cache_precision_miss");
    } else {
        SILEX_PROFILE_EVENT(
                diagnostics, DiagnosticsModule::class_group,
                "order.minkowski_embedding_rows.cache_shape_miss");
    }

    SILEX_PROFILE_SCOPE(
            diagnostics, DiagnosticsModule::class_group,
            "order.minkowski_embedding_rows.build");
    flint::ArbMat rows(degree, degree);
    EmbeddingContext& embeddings = data.minkowski_embedding_context_;
    if (!embeddings.is_defined() && !embeddings.define(data.parent_)) {
        return false;
    }
    OrderElement order_element(order);
    Element element(data.parent_);
    flint::FmpzMat coordinates(1, degree);
    flint::ArbMat row(1, degree);
    if (!embeddings.is_defined() || !order_element.is_defined() ||
        !element.is_defined()) {
        return false;
    }
    {
        SILEX_PROFILE_SCOPE(
                diagnostics, DiagnosticsModule::class_group,
                "order.minkowski_embedding_rows.refine");
        if (!embeddings.refine(precision, diagnostics)) {
            return false;
        }
    }

    // Cache the order-basis weighted embedding rows. Ideal bases are still
    // multiplied into them by the caller.
    for (slong i = 0; i < degree; ++i) {
        {
            SILEX_PROFILE_SCOPE(
                    diagnostics, DiagnosticsModule::class_group,
                    "order.minkowski_embedding_rows.element");
            flint::fmpz_mat_zero(flint::FmpzMatRef(coordinates));
            flint::fmpz_one(flint::fmpz_mat_entry(
                    flint::FmpzMatRef(coordinates), 0, i));
            if (!order_element.set_coordinates(
                        flint::FmpzMatConstRef(coordinates)) ||
                !order_element.get_element(element)) {
                return false;
            }
        }

        {
            SILEX_PROFILE_SCOPE(
                    diagnostics, DiagnosticsModule::class_group,
                    "order.minkowski_embedding_rows.row");
            if (!minkowski_embedding(flint::ArbMatRef(row), embeddings, element,
                                     MinkowskiEmbeddingMode::weighted,
                                     precision)) {
                return false;
            }
        }

        {
            SILEX_PROFILE_SCOPE(
                    diagnostics, DiagnosticsModule::class_group,
                    "order.minkowski_embedding_rows.copy");
            for (slong j = 0; j < degree; ++j) {
                flint::arb_set(flint::arb_mat_entry_ref(rows, i, j),
                               flint::arb_mat_entry_ref(row, 0, j));
            }
        }
    }

    {
        SILEX_PROFILE_SCOPE(
                diagnostics, DiagnosticsModule::class_group,
                "order.minkowski_embedding_rows.store");
        data.minkowski_embedding_rows_ = std::move(rows);
        data.minkowski_embedding_precision_ = precision;
        data.has_minkowski_embedding_rows_ = true;
        flint::arb_mat_set(
                out, flint::ArbMatConstRef(data.minkowski_embedding_rows_));
    }
    return true;
}

}  // namespace detail

bool Order::set_quadratic_metadata(flint::FmpzConstRef conductor) noexcept {
    if (!is_defined() ||
        data_->parent_.backend_kind() != NumberFieldBackendKind::quadratic ||
        data_->degree_ != 2 || flint::fmpz_sgn(conductor) <= 0) {
        return false;
    }

    flint::Fmpz radicand;
    flint::Fmpz field_discriminant;
    if (!data_->parent_.quadratic_radicand(flint::FmpzRef(radicand))) {
        return false;
    }

    quadratic_field_discriminant(flint::FmpzRef(field_discriminant),
                                 flint::FmpzConstRef(radicand));
    flint::fmpz_mul(flint::FmpzRef(data_->discriminant_),
                    flint::FmpzConstRef(field_discriminant), conductor);
    flint::fmpz_mul(flint::FmpzRef(data_->discriminant_),
                    flint::FmpzConstRef(data_->discriminant_), conductor);
    data_->has_discriminant_ = true;
    data_->maximality_is_known_ = true;
    data_->maximal_ = flint::fmpz_is_one(conductor);
    data_->specialization_ = QuadraticOrderData(conductor);
    return true;
}

bool Order::set_quadratic_order(flint::FmpzConstRef conductor) noexcept {
    if (!is_defined() ||
        data_->parent_.backend_kind() != NumberFieldBackendKind::quadratic ||
        data_->degree_ != 2 || flint::fmpz_sgn(conductor) <= 0) {
        return false;
    }

    flint::Fmpz radicand;
    if (!data_->parent_.quadratic_radicand(flint::FmpzRef(radicand))) {
        return false;
    }

    Order candidate(data_->parent_);
    flint::FmpqMat basis(2, 2);
    quadratic_basis(flint::FmpqMatRef(basis), flint::FmpzConstRef(radicand),
                    conductor);
    if (!candidate.set_basis(flint::FmpqMatConstRef(basis)) ||
        !candidate.set_quadratic_metadata(conductor)) {
        return false;
    }

    swap(candidate);
    return true;
}

Order::Order(const NumberField& parent) noexcept {
    define(parent);
}

Order::~Order() noexcept = default;

Order::Order(const Order& other) noexcept = default;

Order& Order::operator=(const Order& other) noexcept = default;

Order::Order(Order&& other) noexcept {
    swap(other);
}

Order& Order::operator=(Order&& other) noexcept {
    if (this != &other) {
        clear();
        swap(other);
    }
    return *this;
}

void Order::swap(Order& other) noexcept {
    data_.swap(other.data_);
}

void Order::clear() noexcept {
    data_.reset();
}

bool Order::define(const NumberField& parent) noexcept {
    if (!parent.is_defined()) {
        return false;
    }

    Order next;
    next.data_ = std::make_shared<detail::OrderData>();
    next.data_->parent_ = parent;
    next.data_->degree_ = parent.degree();
    next.data_->basis_ = flint::FmpqMat(next.data_->degree_, next.data_->degree_);
    next.data_->basis_inv_ = flint::FmpqMat(next.data_->degree_, next.data_->degree_);
    next.data_->trace_mat_ = flint::FmpzMat(next.data_->degree_, next.data_->degree_);
    next.data_->mul_table_ = flint::FmpzMat(next.data_->degree_ * next.data_->degree_, next.data_->degree_);

    swap(next);
    return true;
}

bool Order::define_equation_order(const NumberField& parent) noexcept {
    Order next = Order::equation_order(parent);
    if (!next.is_defined()) {
        return false;
    }

    swap(next);
    return true;
}

Order Order::equation_order(const NumberField& parent) noexcept {
    if (!parent.is_defined()) {
        return {};
    }

    Order next(parent);
    if (!next.is_defined()) {
        return {};
    }

    flint::FmpqMat identity(parent.degree(), parent.degree());
    fmpq_mat_one(identity.raw());
    if (!next.set_basis(flint::FmpqMatConstRef(identity))) {
        return {};
    }

    next.data_->specialization_ = EquationOrderData{};
    if (next.data_->degree_ == 1) {
        next.data_->maximality_is_known_ = true;
        next.data_->maximal_ = true;
    } else if (next.data_->degree_ == 2 &&
               parent.backend_kind() == NumberFieldBackendKind::quadratic) {
        flint::Fmpz radicand;
        flint::Fmpz conductor;
        if (!parent.quadratic_radicand(flint::FmpzRef(radicand))) {
            return {};
        }
        if (fmpz_fdiv_ui(radicand.raw(), 4) == 1) {
            fmpz_set_ui(conductor.raw(), 2);
        } else {
            fmpz_one(conductor.raw());
        }
        if (!next.set_quadratic_metadata(flint::FmpzConstRef(conductor))) {
            return {};
        }
    }

    return next;
}

Order Order::from_basis(const NumberField& parent,
                        flint::FmpqMatConstRef basis) noexcept {
    Order next(parent);
    if (!next.is_defined() || !next.set_basis(basis)) {
        return {};
    }
    return next;
}

Order Order::quadratic_order(const NumberField& parent,
                             flint::FmpzConstRef conductor) noexcept {
    Order next(parent);
    if (!next.is_defined() || !next.set_quadratic_order(conductor)) {
        return {};
    }
    return next;
}

bool Order::set(const Order& other) noexcept {
    if (this == &other) {
        return true;
    }
    if (!other.is_defined()) {
        clear();
        return true;
    }

    Order copy(other.data_->parent_);
    if (!copy.is_defined()) {
        return false;
    }

    fmpq_mat_set(copy.data_->basis_.raw(), other.data_->basis_.raw());
    fmpq_mat_set(copy.data_->basis_inv_.raw(), other.data_->basis_inv_.raw());
    fmpz_mat_set(copy.data_->trace_mat_.raw(), other.data_->trace_mat_.raw());
    fmpz_mat_set(copy.data_->mul_table_.raw(), other.data_->mul_table_.raw());
    fmpz_set(copy.data_->discriminant_.raw(), other.data_->discriminant_.raw());
    fmpz_set(copy.data_->equation_order_index_.raw(),
             other.data_->equation_order_index_.raw());

    copy.data_->has_basis_ = other.data_->has_basis_;
    copy.data_->has_basis_inv_ = other.data_->has_basis_inv_;
    copy.data_->has_trace_mat_ = other.data_->has_trace_mat_;
    copy.data_->has_mul_table_ = other.data_->has_mul_table_;
    copy.data_->has_discriminant_ = other.data_->has_discriminant_;
    copy.data_->has_equation_order_index_ =
            other.data_->has_equation_order_index_;
    copy.data_->basis_is_identity_ = other.data_->basis_is_identity_;
    copy.data_->maximality_is_known_ = other.data_->maximality_is_known_;
    copy.data_->maximal_ = other.data_->maximal_;
    copy.data_->specialization_ = other.data_->specialization_;

    swap(copy);
    return true;
}

bool Order::is_defined() const noexcept {
    return data_ != nullptr && data_->parent_.is_defined();
}

bool Order::has_same_data(const Order& other) const noexcept {
    return data_ != nullptr && data_ == other.data_;
}

const NumberField* Order::parent() const noexcept {
    return is_defined() ? &data_->parent_ : nullptr;
}

slong Order::degree() const noexcept {
    return is_defined() ? data_->degree_ : 0;
}

bool Order::has_basis() const noexcept {
    return is_defined() && data_->has_basis_;
}

bool Order::is_equation_order() const noexcept {
    return detail::OrderAccess::basis_is_identity(*this);
}

bool Order::maximality_known() const noexcept {
    return is_defined() && data_->maximality_is_known_;
}

bool Order::is_maximal() const noexcept {
    return is_defined() && data_->maximality_is_known_ && data_->maximal_;
}

void Order::record_maximality(bool is_maximal_value) noexcept {
    if (!is_defined()) {
        return;
    }
    data_->maximality_is_known_ = true;
    data_->maximal_ = is_maximal_value;
}

void Order::clear_maximality() noexcept {
    if (!is_defined()) {
        return;
    }
    data_->maximality_is_known_ = false;
    data_->maximal_ = false;
}

bool Order::set_basis(flint::FmpqMatConstRef basis) noexcept {
    if (!is_defined() ||
        fmpq_mat_nrows(basis.raw()) != data_->degree_ ||
        fmpq_mat_ncols(basis.raw()) != data_->degree_) {
        return false;
    }

    flint::FmpqMat basis_inv(data_->degree_, data_->degree_);
    if (fmpq_mat_inv(basis_inv.raw(), basis.raw()) == 0) {
        return false;
    }
    if (!basis_contains_one(basis_inv.raw())) {
        return false;
    }
    if (!basis_is_closed(basis.raw(), basis_inv.raw(),
                         data_->parent_.raw_flint_field(), data_->degree_)) {
        return false;
    }

    Order next(data_->parent_);
    if (!next.is_defined()) {
        return false;
    }
    fmpq_mat_set(next.data_->basis_.raw(), basis.raw());
    fmpq_mat_set(next.data_->basis_inv_.raw(), basis_inv.raw());
    next.data_->has_basis_ = true;
    next.data_->has_basis_inv_ = true;
    const bool basis_is_one = fmpq_mat_is_one(basis.raw()) != 0;
    next.data_->basis_is_identity_ = basis_is_one;
    if (basis_is_one) {
        next.data_->specialization_ = EquationOrderData{};
        if (next.data_->degree_ == 1) {
            next.data_->maximality_is_known_ = true;
            next.data_->maximal_ = true;
        }
    }
    flint::Fmpz conductor;
    if (detect_quadratic_conductor(flint::FmpzRef(conductor),
                                   data_->parent_, basis)) {
        if (!next.set_quadratic_metadata(flint::FmpzConstRef(conductor))) {
            return false;
        }
    }

    swap(next);
    return true;
}

bool Order::get_basis(flint::FmpqMatRef out) const noexcept {
    if (!is_defined() || !data_->has_basis_ ||
        !output_shape(out, data_->degree_, data_->degree_)) {
        return false;
    }
    fmpq_mat_set(out.raw(), data_->basis_.raw());
    return true;
}

std::optional<flint::FmpqMat> Order::basis() const noexcept {
    if (!is_defined() || !data_->has_basis_) {
        return std::nullopt;
    }
    flint::FmpqMat out(data_->degree_, data_->degree_);
    if (!get_basis(flint::FmpqMatRef(out))) {
        return std::nullopt;
    }
    return out;
}

bool Order::coordinates(flint::FmpqMatRef out,
                        const Element& element) const noexcept {
    if (!is_defined() || !data_->has_basis_ || !data_->has_basis_inv_ ||
        !element.has_parent(data_->parent_) ||
        !output_shape(out, 1, data_->degree_)) {
        return false;
    }

    flint::FmpqMat power(1, data_->degree_);
    flint::FmpqMat coords(1, data_->degree_);
    power_row_from_elem(power.raw(), element.raw_flint_element(),
                        data_->parent_.raw_flint_field(), data_->degree_);
    fmpq_mat_mul(coords.raw(), power.raw(), data_->basis_inv_.raw());
    fmpq_mat_set(out.raw(), coords.raw());
    return true;
}

std::optional<flint::FmpqMat> Order::coordinates(
        const Element& element) const noexcept {
    if (!is_defined()) {
        return std::nullopt;
    }
    flint::FmpqMat out(1, data_->degree_);
    if (!coordinates(flint::FmpqMatRef(out), element)) {
        return std::nullopt;
    }
    return out;
}

bool Order::contains(const Element& element) const noexcept {
    if (!is_defined() || !data_->has_basis_ || !element.has_parent(data_->parent_)) {
        return false;
    }

    flint::FmpqMat coords(1, data_->degree_);
    return coordinates(flint::FmpqMatRef(coords), element) &&
           entries_are_integral(coords.raw());
}

bool Order::trace_matrix(flint::FmpzMatRef out) const noexcept {
    if (!is_defined() || !data_->has_basis_ ||
        !output_shape(out, data_->degree_, data_->degree_)) {
        return false;
    }

    if (!data_->has_trace_mat_) {
        flint::FmpqMat power_trace(data_->degree_, data_->degree_);
        flint::FmpqMat trace_basis_left(data_->degree_, data_->degree_);
        flint::FmpqMat trace_basis(data_->degree_, data_->degree_);
        flint::FmpqMat basis_transpose(data_->degree_, data_->degree_);
        flint::FmpzMat trace_integer(data_->degree_, data_->degree_);

        power_trace_matrix(power_trace.raw(), data_->parent_.raw_flint_field(),
                           data_->degree_);
        fmpq_mat_mul(trace_basis_left.raw(), data_->basis_.raw(),
                     power_trace.raw());
        fmpq_mat_transpose(basis_transpose.raw(), data_->basis_.raw());
        fmpq_mat_mul(trace_basis.raw(), trace_basis_left.raw(),
                     basis_transpose.raw());
        if (fmpq_mat_get_fmpz_mat(trace_integer.raw(), trace_basis.raw()) == 0) {
            return false;
        }

        fmpz_mat_set(data_->trace_mat_.raw(), trace_integer.raw());
        data_->has_trace_mat_ = true;
    }

    fmpz_mat_set(out.raw(), data_->trace_mat_.raw());
    return true;
}

bool Order::discriminant(flint::FmpzRef out) const noexcept {
    if (!is_defined() || !data_->has_basis_) {
        return false;
    }

    if (!data_->has_discriminant_) {
        flint::FmpzMat trace(data_->degree_, data_->degree_);
        if (!trace_matrix(flint::FmpzMatRef(trace))) {
            return false;
        }
        fmpz_mat_det(data_->discriminant_.raw(), data_->trace_mat_.raw());
        data_->has_discriminant_ = true;
    }

    fmpz_set(out.raw(), data_->discriminant_.raw());
    return true;
}

bool Order::multiplication_table(flint::FmpzMatRef out) noexcept {
    if (!is_defined() || !data_->has_basis_ ||
        !output_shape(out, data_->degree_ * data_->degree_, data_->degree_)) {
        return false;
    }

    const flint::FmpzMat* table =
            detail::OrderAccess::multiplication_table(*this);
    if (table == nullptr) {
        return false;
    }

    fmpz_mat_set(out.raw(), table->raw());
    return true;
}

bool Order::index_in(flint::FmpzRef out, const Order& overorder) const noexcept {
    return order_index(out, *this, overorder);
}

bool Order::p_radical(Ideal& out, flint::FmpzConstRef prime) const noexcept {
    if (!is_defined() || !data_->has_basis_ || out.parent() == nullptr ||
        !out.parent()->has_same_data(*this) ||
        fmpz_is_prime(prime.raw()) == 0) {
        return false;
    }

    const slong n = data_->degree_;

    // The p-radical of O/pO is the kernel of x -> x^q for q = p^j >= n
    // (Cohen, GTM 138, Lemma 6.1.6); this holds for any order.  The shortcut
    // below, I_p = (p, g(theta)) with g the squarefree kernel of f mod p,
    // needs Z[theta] with f monic integral, so the equation order of any
    // other defining polynomial (f non-monic with theta integral) takes the
    // kernel route as well.
    if (!is_equation_order() ||
        !fmpq_poly_is_monic_integral(data_->parent_.raw_flint_field()->pol)) {
        flint::FmpzModCtx ctx(prime.raw());
        flint::FmpzModMat phi(n, n, ctx);
        flint::FmpzModMat kernel(n, n, ctx);
        flint::FmpzMat mul_table(n * n, n);
        ModMulTable reduced_table;
        flint::FmpzMat rows(n, n);
        flint::Fmpz q;
        flint::Fmpz entry;
        flint::FmpzVec one(n);
        flint::FmpzVec base(n);
        flint::FmpzVec image(n);
        Ideal candidate(*this);

        if (!order_one_mod_vec(one, data_->basis_inv_.raw(), ctx) ||
            !multiplication_table_from_basis(mul_table, data_->basis_.raw(),
                                             data_->basis_inv_.raw(),
                                             data_->parent_.raw_flint_field(),
                                             n) ||
            !reduce_multiplication_table(reduced_table, mul_table, ctx,
                                         true)) {
            return false;
        }

        fmpz_set(q.raw(), prime.raw());
        while (fmpz_cmp_si(q.raw(), n) <= 0) {
            fmpz_mul(q.raw(), q.raw(), prime.raw());
        }

        for (slong j = 0; j < n; ++j) {
            _fmpz_vec_zero(base.data(), n);
            fmpz_one(base.data() + j);
            mod_vec_pow_fmpz(image, base, flint::FmpzConstRef(q), one,
                             reduced_table, ctx);

            for (slong i = 0; i < n; ++i) {
                fmpz_set(fmpz_mod_mat_entry(phi.raw(), i, j), image.data() + i);
            }
        }

        const slong nullity = fmpz_mod_mat_nullspace(kernel.raw(),
                                                     phi.raw(), ctx.raw());
        rows = flint::FmpzMat(n + nullity, n);

        for (slong i = 0; i < n; ++i) {
            fmpz_set(fmpz_mat_entry(rows.raw(), i, i), prime.raw());
        }

        for (slong j = 0; j < nullity; ++j) {
            for (slong i = 0; i < n; ++i) {
                fmpz_mod_mat_get_entry(entry.raw(), kernel.raw(), i, j,
                                       ctx.raw());
                fmpz_set(fmpz_mat_entry(rows.raw(), n + j, i), entry.raw());
            }
        }

        return candidate.set_rows(flint::FmpzMatConstRef(rows)) &&
               out.set(candidate);
    }

    Ideal p_ideal(*this);
    Ideal generator_ideal(*this);
    Ideal candidate(*this);
    OrderElement p_element(*this);
    OrderElement generator(*this);
    Element generator_element(data_->parent_);
    if (!p_ideal.is_defined() || !generator_ideal.is_defined() ||
        !candidate.is_defined() || !p_element.is_defined() ||
        !generator.is_defined() ||
        !order_element_set_fmpz(p_element, *this, prime) ||
        !p_ideal.set_principal(p_element)) {
        return false;
    }

    if (n == 1) {
        return candidate.set(p_ideal) && out.set(candidate);
    }

    flint::FmpzModCtx ctx(prime.raw());
    flint::FmpzModPoly reduced(ctx);
    flint::FmpzModPoly kernel(ctx);
    flint::FmpzModPolyFactor factorization(ctx);

    fmpq_poly_get_fmpz_mod_poly(reduced, data_->parent_.raw_flint_field()->pol, ctx);
    fmpz_mod_poly_factor(factorization.raw(), reduced.raw(), ctx.raw());
    squarefree_kernel(kernel, factorization, ctx);

    if (fmpz_mod_poly_is_zero(kernel.raw(), ctx.raw()) != 0) {
        return candidate.set(p_ideal) && out.set(candidate);
    }

    if (!element_set_mod_poly(generator_element, kernel, ctx) ||
        !generator.set_element(generator_element) ||
        !generator_ideal.set_principal(generator) ||
        !candidate.add(p_ideal, generator_ideal)) {
        return false;
    }

    return out.set(candidate);
}

bool Order::pmaximal_overorder(const Order& input,
                               flint::FmpzConstRef prime) noexcept {
    if (!is_defined() || !input.has_basis() || this == &input ||
        !data_->parent_.has_same_data(input.data_->parent_) ||
        fmpz_is_prime(prime.raw()) == 0) {
        return false;
    }

    Order candidate(data_->parent_);
    if (data_->degree_ == 1) {
        if (!candidate.set(input)) {
            return false;
        }
        candidate.record_maximality(true);
        swap(candidate);
        return true;
    }

    if (const auto* quadratic =
            std::get_if<QuadraticOrderData>(&input.data_->specialization_)) {
        flint::Fmpz conductor;
        fmpz_remove(conductor.raw(), quadratic->conductor.raw(),
                    prime.raw());
        if (!candidate.set_quadratic_order(flint::FmpzConstRef(conductor))) {
            return false;
        }

        swap(candidate);
        return true;
    }

    // Dedekind's criterion settles p-maximality of Z[theta] without the
    // multiplier ring; when it holds, the loop below would return the input.
    const fmpq_poly_struct* polynomial = data_->parent_.raw_flint_field()->pol;
    if (input.is_equation_order() && fmpq_poly_is_monic_integral(polynomial) &&
        monic_equation_order_is_p_maximal(polynomial, prime.raw())) {
        return candidate.set(input) && (swap(candidate), true);
    }

    Order current(data_->parent_);
    Order next(data_->parent_);
    flint::Fmpz p_squared;
    flint::Fmpz disc;
    flint::Fmpz index;

    if (!current.set(input)) {
        return false;
    }

    fmpz_mul(p_squared.raw(), prime.raw(), prime.raw());

    for (;;) {
        if (!current.discriminant(flint::FmpzRef(disc))) {
            return false;
        }

        if (fmpz_divisible(disc.raw(), p_squared.raw()) == 0) {
            return candidate.set(current) && (swap(candidate), true);
        }

        Ideal radical(current);
        if (!current.p_radical(radical, prime) ||
            !radical.multiplier_ring(next) ||
            !order_index(flint::FmpzRef(index), current, next)) {
            return false;
        }

        if (fmpz_is_one(index.raw()) != 0) {
            return candidate.set(current) && (swap(candidate), true);
        }

        if (fmpz_divisible(index.raw(), prime.raw()) == 0 ||
            !discriminant_square_index_ok(current, next,
                                          flint::FmpzConstRef(index))) {
            return false;
        }

        current.swap(next);
    }
}

bool Order::maximal_order(const Order& input) noexcept {
    if (!is_defined() || !input.has_basis() || this == &input ||
        !data_->parent_.has_same_data(input.data_->parent_)) {
        return false;
    }

    Order candidate(data_->parent_);
    if (data_->degree_ == 1) {
        if (!candidate.set(input)) {
            return false;
        }
        candidate.record_maximality(true);
        record_cyclotomic_specialization(*candidate.data_);
        swap(candidate);
        return true;
    }

    if (std::holds_alternative<QuadraticOrderData>(input.data_->specialization_)) {
        flint::Fmpz one;
        fmpz_one(one.raw());
        if (!candidate.set_quadratic_order(flint::FmpzConstRef(one))) {
            return false;
        }

        swap(candidate);
        return true;
    }

    Order current(data_->parent_);
    Order next(data_->parent_);
    flint::Fmpz disc;
    flint::FmpzFactor factorization;

    if (!current.set(input) ||
        !current.discriminant(flint::FmpzRef(disc)) ||
        fmpz_is_zero(disc.raw()) != 0) {
        return false;
    }

    fmpz_abs(disc.raw(), disc.raw());
    fmpz_factor(factorization.raw(), disc.raw());

    // For an equation-order input Z[theta] with f monic integral, current
    // always contains Z[theta], so its index in O_K divides [O_K : Z[theta]].
    // When Z[theta] is p-maximal that index is prime to p, so current is
    // p-maximal and pmaximal_overorder would return it unchanged (Cohen,
    // GTM 138, p. 306: the criterion holds for any order containing Z[theta]
    // with index prime to p; Thm 6.1.3).
    const fmpq_poly_struct* polynomial = data_->parent_.raw_flint_field()->pol;
    const bool dedekind_applies = input.is_equation_order() &&
                                  fmpq_poly_is_monic_integral(polynomial);

    for (slong i = 0; i < factorization.raw()->num; ++i) {
        if (factorization.raw()->exp[i] < 2) {
            continue;
        }

        if (dedekind_applies &&
            monic_equation_order_is_p_maximal(
                    polynomial, factorization.raw()->p + i)) {
            continue;
        }

        if (!next.pmaximal_overorder(
                    current,
                    flint::FmpzConstRef(factorization.raw()->p + i))) {
            return false;
        }

        current.swap(next);
    }

    if (!candidate.set(current)) {
        return false;
    }
    candidate.record_maximality(true);
    record_cyclotomic_specialization(*candidate.data_);
    swap(candidate);
    return true;
}


bool Order::quadratic_conductor(flint::FmpzRef out) const noexcept {
    if (!is_defined()) {
        return false;
    }
    const auto* quadratic = std::get_if<QuadraticOrderData>(&data_->specialization_);
    if (quadratic == nullptr) {
        return false;
    }
    fmpz_set(out.raw(), quadratic->conductor.raw());
    return true;
}

bool order_index(flint::FmpzRef out,
                 const Order& suborder,
                 const Order& overorder) noexcept {
    if (!suborder.has_basis() || !overorder.has_basis() ||
        !suborder.data_->parent_.is_defined() ||
        !suborder.data_->parent_.has_same_data(overorder.data_->parent_)) {
        return false;
    }

    const slong n = suborder.degree();
    flint::FmpqMat conversion(n, n);
    flint::FmpzMat integer_conversion(n, n);
    flint::Fmpz det;

    fmpq_mat_mul(conversion.raw(), suborder.data_->basis_.raw(),
                 overorder.data_->basis_inv_.raw());
    if (fmpq_mat_get_fmpz_mat(integer_conversion.raw(), conversion.raw()) == 0) {
        return false;
    }

    fmpz_mat_det(det.raw(), integer_conversion.raw());
    if (fmpz_is_zero(det.raw()) != 0) {
        return false;
    }

    fmpz_abs(out.raw(), det.raw());
    return true;
}

namespace {

// [order : Z[theta]] by the basis comparison: order_index of
// Order::equation_order of `parent` in `order`.  False when the equation
// order is not defined or `order` does not contain Z[theta].
bool equation_order_index_by_basis(flint::Fmpz& out,
                                   const NumberField& parent,
                                   const Order& order) noexcept {
    Order equation = Order::equation_order(parent);
    return equation.is_defined() &&
           order_index(flint::FmpzRef(out), equation, order);
}

// [O_K : Z[theta]] for a known-maximal `order` O_K whose field has a monic
// integral defining polynomial f, from disc(f) = [O_K : Z[theta]]^2 disc(O_K)
// (Cohen, GTM 138, Proposition 4.4.4; Z[theta] lies in O_K because theta is
// integral, and disc(f) is the discriminant of Z[theta]).  False, with `out`
// unchanged, when `order` is not known maximal, f is not monic integral,
// disc(O_K) is unavailable or zero, or disc(f) / disc(O_K) is not an exact
// positive square; the caller then keeps the basis comparison.
bool maximal_order_equation_index_from_discriminants(
        flint::Fmpz& out,
        const NumberField& parent,
        const Order& order) noexcept {
    const nf_struct* raw_field = parent.raw_flint_field();
    if (!order.is_maximal() || raw_field == nullptr ||
        !fmpq_poly_is_monic_integral(raw_field->pol)) {
        return false;
    }
    flint::Fmpz field_discriminant;
    if (!order.discriminant(flint::FmpzRef(field_discriminant)) ||
        fmpz_is_zero(field_discriminant.raw()) != 0) {
        return false;
    }
    flint::FmpzPoly polynomial;
    fmpq_poly_get_numerator(polynomial.raw(), raw_field->pol);
    flint::Fmpz polynomial_discriminant;
    fmpz_poly_discriminant(polynomial_discriminant.raw(), polynomial.raw());
    flint::Fmpz quotient;
    flint::Fmpz remainder;
    fmpz_tdiv_qr(quotient.raw(), remainder.raw(),
                 polynomial_discriminant.raw(), field_discriminant.raw());
    if (fmpz_is_zero(remainder.raw()) == 0 || fmpz_sgn(quotient.raw()) <= 0) {
        return false;
    }
    flint::Fmpz root;
    fmpz_sqrtrem(root.raw(), remainder.raw(), quotient.raw());
    if (fmpz_is_zero(remainder.raw()) == 0) {
        return false;
    }
    fmpz_swap(out.raw(), root.raw());
    return true;
}

}  // namespace

namespace detail {

bool OrderAccess::equation_order_index(flint::FmpzRef out,
                                       const Order& order) noexcept {
    if (!order.has_basis()) {
        return false;
    }

    OrderData& data = *order.data_;
    if (!data.has_equation_order_index_) {
        flint::Fmpz index;
        if (maximal_order_equation_index_from_discriminants(
                    index, data.parent_, order)) {
#ifndef NDEBUG
            flint::Fmpz checked;
            assert(!equation_order_index_by_basis(checked, data.parent_,
                                                  order) ||
                   fmpz_equal(checked.raw(), index.raw()) != 0);
#endif
        } else if (!equation_order_index_by_basis(index, data.parent_,
                                                  order)) {
            return false;
        }
        fmpz_set(data.equation_order_index_.raw(), index.raw());
        data.has_equation_order_index_ = true;
    }

    fmpz_set(out.raw(), data.equation_order_index_.raw());
    return true;
}

const flint::FmpqMat* OrderAccess::basis(const Order& order) noexcept {
    if (!order.has_basis()) {
        return nullptr;
    }
    return &order.data_->basis_;
}

const flint::FmpzMat* OrderAccess::multiplication_table(Order& order) noexcept {
    if (!order.is_defined() || !order.data_->has_basis_) {
        return nullptr;
    }

    OrderData& data = *order.data_;
    if (!data.has_mul_table_) {
        flint::FmpzMat table(data.degree_ * data.degree_, data.degree_);
        if (!multiplication_table_from_basis(table, data.basis_.raw(),
                                             data.basis_inv_.raw(),
                                             data.parent_.raw_flint_field(),
                                             data.degree_)) {
            return nullptr;
        }

        fmpz_mat_set(data.mul_table_.raw(), table.raw());
        data.has_mul_table_ = true;
    }

    return &data.mul_table_;
}

const EmbeddingContext* OrderAccess::minkowski_embedding_context(
        const Order& order) noexcept {
    if (!order.has_basis()) {
        return nullptr;
    }
    return &order.data_->minkowski_embedding_context_;
}

const flint::ArbMat* OrderAccess::cached_minkowski_embedding_rows(
        slong& precision,
        const Order& order) noexcept {
    if (!order.has_basis()) {
        return nullptr;
    }
    const OrderData& data = *order.data_;
    if (!data.has_minkowski_embedding_rows_ ||
        flint::arb_mat_nrows_value(data.minkowski_embedding_rows_) !=
                data.degree_ ||
        flint::arb_mat_ncols_value(data.minkowski_embedding_rows_) !=
                data.degree_) {
        return nullptr;
    }
    precision = data.minkowski_embedding_precision_;
    return &data.minkowski_embedding_rows_;
}

bool OrderAccess::basis_is_identity(const Order& order) noexcept {
    if (!order.has_basis()) {
        return false;
    }
    return order.data_->basis_is_identity_;
}

slong OrderAccess::cyclotomic_order_index(const Order& order) noexcept {
    if (!order.is_defined()) {
        return 0;
    }
    const auto* cyclotomic =
            std::get_if<CyclotomicOrderData>(&order.data_->specialization_);
    return cyclotomic == nullptr ? 0 : cyclotomic->n;
}

const std::vector<IndexDivisorPrimeRecord>*
OrderAccess::index_divisor_decomposition(const Order& order,
                                         flint::FmpzConstRef p) noexcept {
    if (!order.has_basis()) {
        return nullptr;
    }
    for (const auto& entry : order.data_->index_divisor_decompositions_) {
        if (fmpz_equal(entry->p.raw(), p.raw()) != 0) {
            return &entry->primes;
        }
    }
    return nullptr;
}

void OrderAccess::store_index_divisor_decomposition(
        const Order& order,
        flint::FmpzConstRef p,
        std::vector<IndexDivisorPrimeRecord>&& primes) noexcept {
    if (!order.has_basis() || index_divisor_decomposition(order, p) != nullptr) {
        return;
    }
    auto entry = std::make_unique<OrderData::IndexDivisorDecomposition>();
    fmpz_set(entry->p.raw(), p.raw());
    entry->primes = std::move(primes);
    order.data_->index_divisor_decompositions_.push_back(std::move(entry));
}

bool OrderAccess::monogenic_generator_absent(const Order& order) noexcept {
    return order.has_basis() && order.data_->monogenic_generator_absent_;
}

void OrderAccess::set_monogenic_generator_absent(const Order& order) noexcept {
    if (order.has_basis()) {
        order.data_->monogenic_generator_absent_ = true;
    }
}

const BasisElementCharpoly* OrderAccess::basis_element_charpoly(
        const Order& order,
        slong index) noexcept {
    if (!order.has_basis()) {
        return nullptr;
    }
    for (const auto& entry : order.data_->basis_element_charpolys_) {
        if (entry->index == index) {
            return entry.get();
        }
    }
    return nullptr;
}

const BasisElementCharpoly* OrderAccess::store_basis_element_charpoly(
        const Order& order,
        slong index,
        flint::FmpzPoly&& charpoly,
        flint::Fmpz&& discriminant) noexcept {
    if (!order.has_basis() || index < 0 || index >= order.degree()) {
        return nullptr;
    }
    if (const BasisElementCharpoly* stored =
                basis_element_charpoly(order, index);
        stored != nullptr) {
        return stored;
    }
    auto entry = std::make_unique<BasisElementCharpoly>();
    entry->index = index;
    entry->charpoly = std::move(charpoly);
    fmpz_swap(entry->discriminant.raw(), discriminant.raw());
    const BasisElementCharpoly* stored = entry.get();
    order.data_->basis_element_charpolys_.push_back(std::move(entry));
    return stored;
}

namespace {

using DefiningPolynomialResidueDegreeEntries = std::vector<
        OrderData::DefiningPolynomialResidueDegreeEntry>;

DefiningPolynomialResidueDegreeEntries::const_iterator
defining_polynomial_residue_degree_entry(
        const DefiningPolynomialResidueDegreeEntries& entries,
        ulong p) noexcept {
    return std::lower_bound(
            entries.begin(), entries.end(), p,
            [](const OrderData::DefiningPolynomialResidueDegreeEntry& entry,
               ulong prime) { return entry.p < prime; });
}

}  // namespace

bool OrderAccess::defining_polynomial_residue_degrees(
        std::vector<slong>& out,
        const Order& order,
        ulong p) noexcept {
    if (!order.has_basis()) {
        return false;
    }
    const OrderData& data = *order.data_;
    const auto entry = defining_polynomial_residue_degree_entry(
            data.defining_polynomial_residue_degree_entries_, p);
    if (entry == data.defining_polynomial_residue_degree_entries_.end() ||
        entry->p != p) {
        return false;
    }
    const auto first = data.defining_polynomial_residue_degrees_.begin() +
                       static_cast<std::ptrdiff_t>(entry->offset);
    out.assign(first, first + static_cast<std::ptrdiff_t>(entry->length));
    return true;
}

void OrderAccess::store_defining_polynomial_residue_degrees(
        const Order& order,
        ulong p,
        const std::vector<slong>& degrees) noexcept {
    if (!order.has_basis() || degrees.empty()) {
        return;
    }
    OrderData& data = *order.data_;
    auto& entries = data.defining_polynomial_residue_degree_entries_;
    const auto entry = defining_polynomial_residue_degree_entry(entries, p);
    if (entry != entries.end() && entry->p == p) {
        return;
    }
    const std::size_t offset = data.defining_polynomial_residue_degrees_.size();
    data.defining_polynomial_residue_degrees_.insert(
            data.defining_polynomial_residue_degrees_.end(), degrees.begin(),
            degrees.end());
    entries.insert(entry, OrderData::DefiningPolynomialResidueDegreeEntry{
                                  p, offset, degrees.size()});
}

}  // namespace detail

}  // namespace silex
