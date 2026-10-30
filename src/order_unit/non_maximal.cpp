// Unit group of a non-maximal order O from a proven unit group of the
// maximal order O_K: OrderUnitGroup::compute_from_maximal_order_units.
//
// Source lineage, reference v0.38.6, src/NumFieldOrd/NfOrd/PicardGroup.jl:
// - `_unit_group_non_maximal` (line 133): O^x is the kernel of
//   O_K^x -> (O_K/F)^x / (O/F)^x, F the conductor of O in O_K, from the
//   exact sequence 1 -> O^x -> O_K^x -> (O_K/F)^x / (O/F)^x.  The units of
//   O_K are mapped by their discrete logarithms and the kernel is taken in
//   the integer lattice of exponent vectors.  compute_from_maximal_order_units.
// - `OO_mod_F_mod_O_mod_F` (line 55; Kluners and Pauli, Computing residue
//   class rings and Picard groups of orders, Algorithm 8.1): the quotient is
//   the direct sum over the primes p of O containing F of
//   prod_{q | p} (O_K/q^(v_q(F O_K)))^x modulo the image of (O/p^m)^x, where
//   m = max ceil(v_q(F O_K) / v_q(p O_K)) over those q, so that
//   p^m O_p is contained in F O_p.  conductor_prime_groups.
// - `_multgrp_mod_pv(p, m, p^m; method = :quadratic)` (ResidueRingMultGrp.jl
//   line 116) on the prime p of O, of which `OO_mod_F_mod_O_mod_F` reads only
//   the generators: a primitive element of O/p (`_primitive_element_mod_p`,
//   line 209, arithmetic in quo(O, p), the residue ring defined by the basis
//   of p) and the generators of (1 + p)/(1 + p^m) from the quadratic steps
//   (1 + p^k)/(1 + p^min(2k, m)), k = 1, 2, 4, ... (`_iterative_method`,
//   lines 263-330, `_quadratic_method`, line 437).
//   order_prime_power_unit_generators.
// The groups (O_K/q^e)^x and their discrete logarithms are the port in
// src/residue_ring/unit_group.cpp.
//
// Deviations from the reference:
// - Residue field of O at p.  As in the reference, O/p is the quotient of O
//   by the HNF basis of p (quo(O, p)): products are reduced modulo that
//   lattice.  The primitive element is the first in a fixed order
//   (detail::SmallDigitVectors on the coordinates where the HNF of p has the
//   pivot p) instead of a random draw, with the reference's test
//   x^((N(p) - 1)/l) != 1 for every prime l | N(p) - 1.
// - Generators of (1 + p^k)/(1 + p^min(2k, m)).  The reference takes the
//   Smith generators 1 + x of p^k/p^min(2k, m); this port takes 1 + b for
//   the HNF basis b of p^k.  Both sets generate the same subgroup, which is
//   all `OO_mod_F_mod_O_mod_F` uses (it forms quo(G, gens)), and the tame
//   generator is not raised to the exponent of (1 + p)/(1 + p^m).  The
//   quotient group, and so the kernel, is the same.
// - Kernel.  The reference forms each local quotient H_p, the map O_K^x ->
//   H = (+) H_p, its kernel and the kernel's Smith form.  This port takes
//   one HNF of the stacked lattice [U | I; S | 0], with U the discrete logs
//   of the O_K units (free generators, then the torsion generator) and S the
//   discrete logs of the (O/p^m)^x generators together with the relations of
//   each (O_K/F_p)^x: the rows whose left block vanishes are the exponent
//   vectors of O^x.  The published free generators are the HNF rows of that
//   kernel, prod u_j^(e_j) zeta^t, kept in factored form; the torsion part is
//   computed again by set_units from O, and must have the order w/d that the
//   kernel's last pivot d predicts.
// - Units of O_K.  The reference uses the explicit unit group of O_K
//   (`unit_group(OK)`).  This port evaluates each factored free generator of
//   the given O_K^x once to an element of O_K for its discrete logarithms;
//   that evaluation is the cost of large compact units.
// - Fail closed.  Every step returns false, leaving the output unchanged,
//   where the reference would raise.  This includes a prime q of O_K over F
//   without a residue polynomial (q over an index divisor of a
//   polynomial-defined field): ResidueUnitGroup needs ResidueField at q,
//   where the reference's ResidueField(O_K, q) also covers index divisors.

#include <silex/order_unit.hpp>

#include "compute_internal.hpp"
#include "order_unit_internal.hpp"
#include "../ideal/ideal_extension_internal.hpp"
#include "../order/order_internal.hpp"
#include "../residue_ring/unit_group_internal.hpp"

#include <flint/fmpz.h>
#include <flint/fmpz_factor.h>
#include <flint/fmpz_mat.h>

#include <silex/embedding.hpp>
#include <silex/flint/fmpz_factor.hpp>
#include <silex/ideal_factorization.hpp>

#include <algorithm>
#include <utility>
#include <vector>

namespace silex {
namespace {

using flint::Fmpz;
using flint::FmpzMat;

bool ideal_hnf(FmpzMat& out, const Ideal& ideal) noexcept {
    FmpzMat next(ideal.degree(), ideal.degree());
    if (!ideal.get_hnf(flint::FmpzMatRef(next))) {
        return false;
    }
    out.swap(next);
    return true;
}

// Reduces the coordinates of `element` modulo the lattice of an upper
// triangular HNF basis (canonical representatives).
bool reduce_mod_hnf(OrderElement& element, const FmpzMat& hnf) noexcept {
    const slong n = fmpz_mat_ncols(hnf.raw());
    FmpzMat row(1, n);
    if (!element.get_coordinates(flint::FmpzMatRef(row))) {
        return false;
    }
    Fmpz q;
    for (slong i = 0; i < n; ++i) {
        fmpz_fdiv_q(q.raw(), fmpz_mat_entry(row.raw(), 0, i),
                    fmpz_mat_entry(hnf.raw(), i, i));
        if (fmpz_is_zero(q.raw()) != 0) {
            continue;
        }
        for (slong j = i; j < n; ++j) {
            fmpz_submul(fmpz_mat_entry(row.raw(), 0, j), q.raw(),
                        fmpz_mat_entry(hnf.raw(), i, j));
        }
    }
    return element.set_coordinates(flint::FmpzMatConstRef(row));
}

// base^exponent modulo the HNF lattice, exponent >= 0.
bool pow_mod_hnf(OrderElement& out,
                 const OrderElement& base,
                 const Fmpz& exponent,
                 const FmpzMat& hnf) noexcept {
    const Order& order = *base.parent();
    OrderElement result(order);
    OrderElement reduced(order);
    if (fmpz_sgn(exponent.raw()) < 0 || !result.set_si(1) ||
        !reduce_mod_hnf(result, hnf) || !reduced.set(base) ||
        !reduce_mod_hnf(reduced, hnf)) {
        return false;
    }
    OrderElement product(order);
    for (slong bit = static_cast<slong>(fmpz_bits(exponent.raw())) - 1;
         bit >= 0; --bit) {
        if (!product.multiply(result, result) ||
            !reduce_mod_hnf(product, hnf)) {
            return false;
        }
        result.swap(product);
        if (fmpz_tstbit(exponent.raw(), static_cast<ulong>(bit)) != 0) {
            if (!product.multiply(result, reduced) ||
                !reduce_mod_hnf(product, hnf)) {
                return false;
            }
            result.swap(product);
        }
    }
    out.swap(result);
    return true;
}

// Reference `_primitive_element_mod_p` (ResidueRingMultGrp.jl:209) for a
// prime p of any order, in quo(O, p): an element of O whose class generates
// (O/p)^x, of order N(p) - 1.  The HNF of p has pivots 1 or the rational
// prime (p contains it), and the coordinates with pivot p carry the
// representatives of O/p; candidates run over them in SmallDigitVectors
// order.
bool primitive_element_mod_prime(OrderElement& out,
                                 const Ideal& prime,
                                 const FmpzMat& prime_hnf,
                                 const Fmpz& rational_prime,
                                 const Fmpz& norm) noexcept {
    const Order& order = *prime.parent();
    const slong n = order.degree();
    Fmpz unit_count;
    fmpz_sub_ui(unit_count.raw(), norm.raw(), 1);

    std::vector<slong> free_positions;
    for (slong i = 0; i < n; ++i) {
        const fmpz* pivot = fmpz_mat_entry(prime_hnf.raw(), i, i);
        if (fmpz_is_one(pivot) != 0) {
            continue;
        }
        if (fmpz_equal(pivot, rational_prime.raw()) == 0) {
            return false;
        }
        free_positions.push_back(i);
    }
    if (free_positions.empty()) {
        return false;
    }

    std::vector<Fmpz> cofactors;
    {
        flint::FmpzFactor factorization;
        fmpz_factor(factorization.raw(), unit_count.raw());
        for (slong i = 0; i < factorization.raw()->num; ++i) {
            Fmpz cofactor;
            fmpz_divexact(cofactor.raw(), unit_count.raw(),
                          factorization.raw()->p + i);
            cofactors.push_back(std::move(cofactor));
        }
    }

    OrderElement one(order);
    if (!one.set_si(1) || !reduce_mod_hnf(one, prime_hnf)) {
        return false;
    }
    detail::SmallDigitVectors vectors;
    if (!vectors.start(static_cast<slong>(free_positions.size()),
                       rational_prime)) {
        return false;
    }
    FmpzMat row(1, n);
    OrderElement candidate(order);
    OrderElement power(order);
    while (vectors.next()) {
        fmpz_mat_zero(row.raw());
        for (std::size_t k = 0; k < free_positions.size(); ++k) {
            fmpz_set(fmpz_mat_entry(row.raw(), 0, free_positions[k]),
                     vectors.digit(static_cast<slong>(k)).raw());
        }
        if (!candidate.set_coordinates(flint::FmpzMatConstRef(row))) {
            return false;
        }
        // The digits sit on pivot-p coordinates below p, so the candidate is
        // reduced and nonzero modulo p.
        bool primitive = true;
        for (const Fmpz& cofactor : cofactors) {
            if (!pow_mod_hnf(power, candidate, cofactor, prime_hnf)) {
                return false;
            }
            if (power.equal(one)) {
                primitive = false;
                break;
            }
        }
        if (primitive) {
            out.swap(candidate);
            return true;
        }
    }
    return false;
}

bool ideal_power(Ideal& out, const Ideal& base, slong exponent) noexcept {
    const Order& order = *base.parent();
    Ideal power(order);
    if (exponent < 1 || !power.set(base)) {
        return false;
    }
    for (slong i = 1; i < exponent; ++i) {
        Ideal next(order);
        if (!next.multiply(power, base)) {
            return false;
        }
        power.swap(next);
    }
    out.swap(power);
    return true;
}

// Generators of (O/p^m)^x for a prime p of the (possibly non-maximal) order
// O, as reference `OO_mod_F_mod_O_mod_F` reads them from
// `_multgrp_mod_pv(p, m, p^m; method = :quadratic)`: a primitive element of
// O/p (omitted when O/p = F_2), then 1 + b for the HNF basis b of p^k on the
// quadratic steps k = 1, 2, 4, ... below m.  (O/p^m)^x maps onto (O/p)^x
// with kernel (1 + p)/(1 + p^m), and (1 + p^k)/(1 + p^min(2k, m)) is
// isomorphic to p^k/p^min(2k, m) by 1 + x -> x, so these generate.
bool order_prime_power_unit_generators(std::vector<OrderElement>& out,
                                       const Ideal& prime,
                                       slong m) noexcept {
    const Order& order = *prime.parent();
    const slong n = order.degree();
    FmpzMat prime_hnf(0, 0);
    Fmpz norm;
    Fmpz rational_prime;
    if (m < 1 || !ideal_hnf(prime_hnf, prime) ||
        !prime.norm(flint::FmpzRef(norm)) || fmpz_cmp_ui(norm.raw(), 2) < 0) {
        return false;
    }
    // The rational prime under p: N(p) is a power of it.
    {
        flint::FmpzFactor factorization;
        fmpz_factor(factorization.raw(), norm.raw());
        if (factorization.raw()->num != 1) {
            return false;
        }
        fmpz_set(rational_prime.raw(), factorization.raw()->p);
    }

    std::vector<OrderElement> generators;
    if (fmpz_cmp_ui(norm.raw(), 2) > 0) {
        OrderElement tame(order);
        if (!primitive_element_mod_prime(tame, prime, prime_hnf,
                                         rational_prime, norm)) {
            return false;
        }
        generators.push_back(std::move(tame));
    }

    OrderElement one(order);
    if (!one.set_si(1)) {
        return false;
    }
    FmpzMat row(1, n);
    for (slong lower = 1; lower < m; lower = std::min(2 * lower, m)) {
        Ideal power(order);
        FmpzMat power_hnf(0, 0);
        if (!ideal_power(power, prime, lower) ||
            !ideal_hnf(power_hnf, power)) {
            return false;
        }
        for (slong i = 0; i < n; ++i) {
            for (slong j = 0; j < n; ++j) {
                fmpz_set(fmpz_mat_entry(row.raw(), 0, j),
                         fmpz_mat_entry(power_hnf.raw(), i, j));
            }
            OrderElement generator(order);
            if (!generator.set_coordinates(flint::FmpzMatConstRef(row)) ||
                !generator.add(generator, one)) {
                return false;
            }
            generators.push_back(std::move(generator));
        }
    }
    out.swap(generators);
    return true;
}

bool to_order(OrderElement& out,
              const OrderElement& element,
              const Order& target) noexcept {
    Element value(*target.parent());
    OrderElement converted(target);
    if (!element.get_element(value) || !converted.set_element(value)) {
        return false;
    }
    out.swap(converted);
    return true;
}

// One prime p of O containing the conductor: the O_K-ideal
// F_p = prod_{q | p} q^(v_q(F O_K)), its unit group, and the generators of
// (O/p^m)^x as elements of O_K.
struct ConductorPrimeGroup {
    detail::ResidueUnitGroup group;
    std::vector<OrderElement> order_unit_generators;
};

// Reference `OO_mod_F_mod_O_mod_F` (PicardGroup.jl:55), up to the quotient:
// for each prime p of O over the conductor, (O_K/F_p)^x and the images of
// the generators of (O/p^m)^x.
bool conductor_prime_groups(std::vector<ConductorPrimeGroup>& out,
                            const Order& order,
                            const Order& maximal,
                            const Ideal& conductor_in_maximal) noexcept {
    std::vector<ConductorPrimeGroup> groups;
    if (conductor_in_maximal.is_one()) {
        out.swap(groups);
        return true;
    }
    IdealFactorization factorization(maximal);
    if (!factorization.factor(conductor_in_maximal)) {
        return false;
    }
    const slong count = factorization.length();

    // Group the primes q of O_K over F by their contraction p = q cap O.
    std::vector<Ideal> contractions;
    std::vector<std::vector<slong>> members;
    for (slong i = 0; i < count; ++i) {
        PrimeIdeal q(maximal);
        Ideal q_ideal(maximal);
        Ideal p(order);
        if (!factorization.prime(q, i) || !q.get_ideal(q_ideal) ||
            !detail::ideal_contract(p, q_ideal, order)) {
            return false;
        }
        std::size_t k = 0;
        for (; k < contractions.size(); ++k) {
            if (contractions[k].equal(p)) {
                break;
            }
        }
        if (k == contractions.size()) {
            contractions.push_back(std::move(p));
            members.emplace_back();
        }
        members[k].push_back(i);
    }

    for (std::size_t k = 0; k < contractions.size(); ++k) {
        const Ideal& p = contractions[k];
        Ideal p_maximal(maximal);
        if (!detail::ideal_extend(p_maximal, p, maximal)) {
            return false;
        }
        // m = max ceil(v_q(F O_K) / v_q(p O_K)), and F_p.
        slong m = 0;
        Ideal local(maximal);
        if (!local.one()) {
            return false;
        }
        for (slong i : members[k]) {
            PrimeIdeal q(maximal);
            Ideal q_ideal(maximal);
            Ideal q_power(maximal);
            Ideal next(maximal);
            slong f = 0;
            slong e = 0;
            if (!factorization.prime(q, i) ||
                !factorization.exponent(f, i) || !q.get_ideal(q_ideal) ||
                !q.valuation(e, p_maximal) || e < 1 || f < 1 ||
                !ideal_power(q_power, q_ideal, f) ||
                !next.multiply(local, q_power)) {
                return false;
            }
            local.swap(next);
            m = std::max(m, (f + e - 1) / e);
        }

        ConductorPrimeGroup entry;
        std::vector<OrderElement> generators;
        if (!entry.group.set_modulus(local) ||
            !order_prime_power_unit_generators(generators, p, m)) {
            return false;
        }
        for (const OrderElement& generator : generators) {
            OrderElement lifted(maximal);
            if (!to_order(lifted, generator, maximal)) {
                return false;
            }
            entry.order_unit_generators.push_back(std::move(lifted));
        }
        groups.push_back(std::move(entry));
    }
    out.swap(groups);
    return true;
}

bool append_discrete_log(FmpzMat& matrix,
                         slong row,
                         slong column,
                         const detail::ResidueUnitGroup& group,
                         const OrderElement& element) noexcept {
    const slong s = group.generator_count();
    FmpzMat log(1, s);
    if (!group.discrete_log(flint::FmpzMatRef(log), element)) {
        return false;
    }
    for (slong j = 0; j < s; ++j) {
        fmpz_set(fmpz_mat_entry(matrix.raw(), row, column + j),
                 fmpz_mat_entry(log.raw(), 0, j));
    }
    return true;
}

}  // namespace

bool OrderUnitGroup::compute_from_maximal_order_units(
        const Order& order,
        const OrderUnitGroup& maximal_order_units) noexcept {
    SILEX_PROFILE_SCOPE(diagnostics_, DiagnosticsModule::unit_group,
                        "unit_group.compute_from_maximal_order_units");
    const Order* maximal_parent = maximal_order_units.parent();
    if (!order.is_defined() || order.parent() == nullptr ||
        !order.has_basis() || maximal_parent == nullptr ||
        !maximal_order_units.is_set() ||
        maximal_order_units.certification_status() !=
                CertificationMode::proven ||
        !maximal_parent->is_maximal() ||
        maximal_parent->parent() == nullptr ||
        !order.parent()->has_same_data(*maximal_parent->parent())) {
        return false;
    }
    const Order maximal(*maximal_parent);
    const NumberField& field = *order.parent();
    const slong rank = maximal_order_units.free_rank();
    const slong columns_units = rank + 1;

    // The conductor F of O in O_K, as an ideal of O_K (`extend(F, OK)`).
    Ideal conductor(order);
    Ideal conductor_in_maximal(maximal);
    if (!detail::order_conductor(conductor, order, maximal) ||
        !detail::ideal_extend(conductor_in_maximal, conductor, maximal)) {
        return false;
    }

    // The O_K units as elements: free generators, then the torsion generator.
    std::vector<FactoredElement> free_units;
    std::vector<OrderElement> unit_elements;
    for (slong j = 0; j < rank; ++j) {
        FactoredElement unit(field);
        Element value(field);
        OrderElement element(maximal);
        if (!maximal_order_units.free_generator(unit, j) ||
            !unit.evaluate(value) || !element.set_element(value)) {
            return false;
        }
        free_units.push_back(std::move(unit));
        unit_elements.push_back(std::move(element));
    }
    Fmpz torsion_order;
    OrderElement torsion(maximal);
    Element torsion_value(field);
    if (!maximal_order_units.torsion_order(flint::FmpzRef(torsion_order)) ||
        !maximal_order_units.torsion_generator(torsion) ||
        !torsion.get_element(torsion_value) ||
        fmpz_sgn(torsion_order.raw()) <= 0 ||
        !fmpz_fits_si(torsion_order.raw())) {
        return false;
    }
    {
        OrderElement copy(maximal);
        if (!copy.set(torsion)) {
            return false;
        }
        unit_elements.push_back(std::move(copy));
    }

    std::vector<ConductorPrimeGroup> groups;
    if (!conductor_prime_groups(groups, order, maximal,
                                conductor_in_maximal)) {
        return false;
    }

    // Stacked lattice [U | I; S | 0] (see the deviation list above).
    slong log_columns = 0;
    slong subgroup_rows = 0;
    for (const ConductorPrimeGroup& g : groups) {
        log_columns += g.group.generator_count();
        subgroup_rows += static_cast<slong>(g.order_unit_generators.size()) +
                         g.group.generator_count();
    }
    const slong total_columns = log_columns + columns_units;
    FmpzMat lattice(columns_units + subgroup_rows, total_columns);
    for (slong j = 0; j < columns_units; ++j) {
        fmpz_one(fmpz_mat_entry(lattice.raw(), j, log_columns + j));
    }
    slong column = 0;
    slong row = columns_units;
    for (const ConductorPrimeGroup& g : groups) {
        const slong s = g.group.generator_count();
        for (slong j = 0; j < columns_units; ++j) {
            if (!append_discrete_log(
                        lattice, j, column, g.group,
                        unit_elements[static_cast<std::size_t>(j)])) {
                return false;
            }
        }
        for (const OrderElement& generator : g.order_unit_generators) {
            if (!append_discrete_log(lattice, row, column, g.group,
                                     generator)) {
                return false;
            }
            ++row;
        }
        flint::FmpzVec invariants(s);
        if (!g.group.invariants(flint::FmpzVecRef(invariants.data(), s))) {
            return false;
        }
        for (slong i = 0; i < s; ++i) {
            fmpz_set(fmpz_mat_entry(lattice.raw(), row, column + i),
                     invariants.data() + i);
            ++row;
        }
        column += s;
    }

    FmpzMat hnf(fmpz_mat_nrows(lattice.raw()), total_columns);
    fmpz_mat_hnf(hnf.raw(), lattice.raw());

    // The kernel rows: zero on the discrete-log block.  The kernel has full
    // rank rank + 1 (it contains [H] Z^(rank + 1)), so its HNF is square
    // upper triangular on the last columns.
    FmpzMat kernel(columns_units, columns_units);
    slong found = 0;
    for (slong i = 0; i < fmpz_mat_nrows(hnf.raw()); ++i) {
        bool left_zero = true;
        for (slong j = 0; j < log_columns && left_zero; ++j) {
            left_zero = fmpz_is_zero(fmpz_mat_entry(hnf.raw(), i, j)) != 0;
        }
        bool right_zero = true;
        for (slong j = 0; j < columns_units && right_zero; ++j) {
            right_zero = fmpz_is_zero(fmpz_mat_entry(
                                 hnf.raw(), i, log_columns + j)) != 0;
        }
        if (!left_zero || right_zero) {
            continue;
        }
        if (found >= columns_units) {
            return false;
        }
        for (slong j = 0; j < columns_units; ++j) {
            fmpz_set(fmpz_mat_entry(kernel.raw(), found, j),
                     fmpz_mat_entry(hnf.raw(), i, log_columns + j));
        }
        ++found;
    }
    if (found != columns_units) {
        return false;
    }
    for (slong i = 0; i < columns_units; ++i) {
        if (fmpz_sgn(fmpz_mat_entry(kernel.raw(), i, i)) <= 0) {
            return false;
        }
    }
    // zeta^d generates the torsion of O, which has order w / d.
    const fmpz* torsion_pivot =
            fmpz_mat_entry(kernel.raw(), rank, rank);
    Fmpz order_torsion;
    if (fmpz_divisible(torsion_order.raw(), torsion_pivot) == 0) {
        return false;
    }
    fmpz_divexact(order_torsion.raw(), torsion_order.raw(), torsion_pivot);

    // Free generators prod u_j^(e_j) zeta^(t mod d) from the kernel rows.
    std::vector<FactoredElement> generators;
    for (slong i = 0; i < rank; ++i) {
        FactoredElement generator(field);
        if (!generator.one()) {
            return false;
        }
        for (slong j = 0; j < rank; ++j) {
            const fmpz* e = fmpz_mat_entry(kernel.raw(), i, j);
            if (fmpz_is_zero(e) != 0) {
                continue;
            }
            if (fmpz_fits_si(e) == 0) {
                return false;
            }
            FactoredElement power(field);
            FactoredElement product(field);
            if (!power.pow_si(free_units[static_cast<std::size_t>(j)],
                              fmpz_get_si(e)) ||
                !product.multiply(generator, power)) {
                return false;
            }
            generator.swap(product);
        }
        Fmpz t;
        fmpz_mod(t.raw(), fmpz_mat_entry(kernel.raw(), i, rank),
                 torsion_pivot);
        if (fmpz_is_zero(t.raw()) == 0 &&
            !generator.push(torsion_value, fmpz_get_si(t.raw()))) {
            return false;
        }
        generators.push_back(std::move(generator));
    }

    OrderUnitGroup candidate(order);
    candidate.set_diagnostics(diagnostics_);
    EmbeddingContext embeddings(field);
    if (!candidate.is_defined() ||
        !candidate.set_units(order,
                             FactoredElementSpan(generators.data(),
                                                 generators.size()),
                             embeddings, detail::kDefaultComputePrecision) ||
        !fmpz_equal(candidate.torsion_order_.raw(), order_torsion.raw())) {
        return false;
    }
    candidate.certification_ = CertificationMode::proven;
    swap(candidate);
    return true;
}

}  // namespace silex
