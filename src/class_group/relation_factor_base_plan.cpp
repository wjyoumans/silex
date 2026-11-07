#include "relation_factor_base_plan_internal.hpp"
#include "relation_module_limits_internal.hpp"

#include <silex/factor_base.hpp>
#include <silex/flint/fmpq.hpp>
#include <silex/flint/fmpz_mod_poly.hpp>
#include <silex/flint/fmpz_mod_poly_factor.hpp>
#include <silex/flint/fmpz_poly.hpp>
#include <silex/flint/nmod_poly.hpp>
#include <silex/flint/nmod_poly_factor.hpp>
#include <silex/ideal_factorization.hpp>
#include <silex/signature.hpp>

#include "../factor_base/factor_base_internal.hpp"

#include <flint/fmpq_poly.h>
#include <flint/fmpz_poly.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_factor.h>
#include <flint/ulong_extras.h>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>
#include <vector>

namespace silex::detail {

ZetaBfResidueDegreeCache* relation_factor_base_plan_residue_degrees(
        RelationFactorBasePlan& plan,
        const Order& order) noexcept {
    return plan.valid && plan.order.has_same_data(order)
            ? &plan.residue_degrees
            : nullptr;
}

const ZetaBfResidueDegreeCache* relation_factor_base_plan_residue_degrees(
        const RelationFactorBasePlan& plan,
        const Order& order) noexcept {
    return plan.valid && plan.order.has_same_data(order)
            ? &plan.residue_degrees
            : nullptr;
}

namespace relation_search {
namespace {

struct ResidueDegreeGroup {
    slong residue_degree = 0;
    slong count = 0;
};

bool defining_polynomial_is_monic_integral(
        const fmpq_poly_t polynomial) noexcept {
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

void reduce_defining_polynomial(
        flint::FmpzModPoly& out,
        const fmpq_poly_t polynomial,
        const flint::FmpzModCtx& ctx) noexcept {
    flint::Fmpz coeff;
    const slong degree = fmpq_poly_degree(polynomial);
    for (slong i = 0; i <= degree; ++i) {
        fmpq_poly_get_coeff_fmpz(coeff.raw(), polynomial, i);
        fmpz_mod_poly_set_coeff_fmpz(out.raw(), i, coeff.raw(), ctx.raw());
    }
}

bool push_residue_degree_group(std::vector<ResidueDegreeGroup>& groups,
                               slong residue_degree) noexcept {
    if (residue_degree <= 0) {
        return false;
    }
    auto found = std::find_if(
            groups.begin(), groups.end(),
            [residue_degree](const ResidueDegreeGroup& group) {
                return group.residue_degree == residue_degree;
            });
    if (found == groups.end()) {
        groups.push_back(ResidueDegreeGroup{residue_degree, 1});
    } else {
        ++found->count;
    }
    return true;
}

void sort_residue_degree_groups(
        std::vector<ResidueDegreeGroup>& groups) noexcept {
    std::sort(groups.begin(), groups.end(),
              [](const ResidueDegreeGroup& left,
                 const ResidueDegreeGroup& right) {
                  return left.residue_degree < right.residue_degree;
              });
}

// Generic route of prime_degree_groups_from_nonindex_polynomial: the
// distinct monic irreducible factors of `polynomial` modulo p from
// fmpz_mod_poly_factor, one group entry per distinct factor (the
// multiplicity of a factor is its ramification index, not a separate prime).
bool nonindex_groups_generic(std::vector<ResidueDegreeGroup>& groups,
                             const fmpq_poly_t polynomial,
                             flint::FmpzConstRef rational_prime) noexcept {
    flint::FmpzModCtx ctx(rational_prime.raw());
    flint::FmpzModPoly reduced(ctx);
    flint::FmpzModPolyFactor factorization(ctx);
    reduce_defining_polynomial(reduced, polynomial, ctx);
    fmpz_mod_poly_factor(factorization.raw(), reduced.raw(), ctx.raw());
    const slong num_factors = factorization.raw()->num;
    if (num_factors <= 0) {
        return false;
    }

    groups.reserve(static_cast<std::size_t>(num_factors));
    for (slong i = 0; i < num_factors; ++i) {
        const slong residue_degree =
                fmpz_mod_poly_degree(factorization.raw()->poly + i,
                                     ctx.raw());
        if (!push_residue_degree_group(groups, residue_degree)) {
            return false;
        }
    }
    return true;
}

// Word-size route of prime_degree_groups_from_nonindex_polynomial: the
// same groups as nonindex_groups_generic, from FLINT's nmod_poly
// square-free and distinct-degree factorizations, without splitting the
// distinct-degree parts into irreducible factors.
//
// nmod_poly_factor_distinct_deg requires a monic squarefree input.  Here f
// is monic, so f mod p is monic, but p not dividing the equation-order
// index [O_K : Z[theta]] does not make f mod p squarefree: disc(f) =
// [O_K : Z[theta]]^2 disc(K) (Cohen, GTM 138, Proposition 4.4.4), so f mod
// p is squarefree exactly when p does not divide disc(f), and a ramified
// prime p that does not divide the index gives f mod p = prod g_i^(e_i)
// with some e_i > 1 (Dedekind-Kummer, Cohen, GTM 138, Theorem 4.8.13; for
// example x^2 + 1 modulo 2).  So f mod p is first split by
// nmod_poly_factor_squarefree into squarefree parts h_k, h_k the product of
// the g_i with e_i = k; each part is monic and squarefree, and its
// distinct-degree factorization gives the degrees of its g_i.  Each g_i
// lies in exactly one part, so this is one group entry per distinct
// irreducible factor, as the generic route gives (the square-free and
// distinct-degree stages of polynomial factorization over F_p, Cohen,
// GTM 138, Section 3.4, without the final equal-degree splitting).
bool nonindex_groups_word_size(std::vector<ResidueDegreeGroup>& groups,
                               const fmpq_poly_t polynomial,
                               ulong rational_prime) noexcept {
    const slong degree = fmpq_poly_degree(polynomial);
    flint::NmodPoly reduced(rational_prime);
    flint::Fmpz coeff;
    for (slong i = 0; i <= degree; ++i) {
        fmpq_poly_get_coeff_fmpz(coeff.raw(), polynomial, i);
        nmod_poly_set_coeff_ui(reduced.raw(), i,
                               fmpz_fdiv_ui(coeff.raw(), rational_prime));
    }
    if (nmod_poly_degree(reduced.raw()) != degree || degree < 1) {
        return false;
    }

    flint::NmodPolyFactor squarefree_parts;
    nmod_poly_factor_squarefree(squarefree_parts.raw(), reduced.raw());
    const slong num_parts = squarefree_parts.raw()->num;
    if (num_parts <= 0) {
        return false;
    }
    std::vector<slong> part_degrees(static_cast<std::size_t>(degree) + 1);
    slong* part_degree_data = part_degrees.data();
    slong total_degree = 0;
    for (slong k = 0; k < num_parts; ++k) {
        nmod_poly_struct* part = squarefree_parts.raw()->p + k;
        const slong exponent = squarefree_parts.raw()->exp[k];
        const slong part_degree = nmod_poly_degree(part);
        if (part_degree < 1 || exponent < 1) {
            return false;
        }
        total_degree += exponent * part_degree;
        nmod_poly_make_monic(part, part);
        flint::NmodPolyFactor distinct_degree;
        nmod_poly_factor_distinct_deg(distinct_degree.raw(), part,
                                      &part_degree_data);
        const slong num_blocks = distinct_degree.raw()->num;
        if (num_blocks <= 0) {
            return false;
        }
        for (slong i = 0; i < num_blocks; ++i) {
            const slong residue_degree =
                    part_degrees[static_cast<std::size_t>(i)];
            const slong block_degree =
                    nmod_poly_degree(distinct_degree.raw()->p + i);
            if (residue_degree <= 0 || block_degree < residue_degree ||
                block_degree % residue_degree != 0) {
                return false;
            }
            for (slong c = 0; c < block_degree / residue_degree; ++c) {
                if (!push_residue_degree_group(groups, residue_degree)) {
                    return false;
                }
            }
        }
    }
    return total_degree == degree;
}

bool prime_degree_groups_from_nonindex_polynomial(
        std::vector<ResidueDegreeGroup>& groups,
        const Order& order,
        flint::FmpzConstRef rational_prime,
        flint::FmpzConstRef equation_order_index,
        NonindexResidueDegreeRoute route) noexcept {
    groups.clear();
    const NumberField* field = order.parent();
    const nf_struct* raw_field =
            field == nullptr ? nullptr : field->raw_flint_field();
    if (raw_field == nullptr || !order.is_maximal() ||
        !defining_polynomial_is_monic_integral(raw_field->pol) ||
        fmpz_divisible(equation_order_index.raw(),
                       rational_prime.raw()) != 0) {
        return false;
    }

    // This fast path needs only residue degrees and multiplicities, so it
    // factors the defining polynomial modulo the non-index prime directly
    // (Dedekind-Kummer, Cohen, GTM 138, Theorem 4.8.13).
    const bool word_size = fmpz_sgn(rational_prime.raw()) > 0 &&
                           fmpz_abs_fits_ui(rational_prime.raw()) != 0;
    const bool use_word_size =
            route == NonindexResidueDegreeRoute::word_size ||
            (route == NonindexResidueDegreeRoute::automatic && word_size);
    bool ok = false;
    if (use_word_size) {
        ok = word_size && nonindex_groups_word_size(
                                  groups, raw_field->pol,
                                  fmpz_get_ui(rational_prime.raw()));
    } else {
        ok = nonindex_groups_generic(groups, raw_field->pol, rational_prime);
    }
    if (!ok) {
        groups.clear();
        return false;
    }
    sort_residue_degree_groups(groups);
    return true;
}

bool prime_degree_groups(
        std::vector<ResidueDegreeGroup>& groups,
        const Order& order,
        flint::FmpzConstRef rational_prime,
        flint::FmpzConstRef equation_order_index) noexcept {
    if (prime_degree_groups_from_nonindex_polynomial(
                groups, order, rational_prime, equation_order_index,
                NonindexResidueDegreeRoute::automatic)) {
        return true;
    }

    groups.clear();
    PrimeIdealList decomposed;
    if (!decompose_prime(decomposed, order, rational_prime)) {
        return false;
    }

    for (slong i = 0; i < decomposed.size(); ++i) {
        const PrimeIdeal* prime = decomposed.at(i);
        if (prime == nullptr) {
            return false;
        }
        const slong residue_degree = prime->residue_degree();
        if (residue_degree <= 0) {
            return false;
        }
        if (!push_residue_degree_group(groups, residue_degree)) {
            return false;
        }
    }

    sort_residue_degree_groups(groups);
    return true;
}

struct PrimeDegreeCacheEntry {
    slong prime = 0;
    std::vector<ResidueDegreeGroup> groups;
};

struct PrimeDegreeCache {
    std::vector<PrimeDegreeCacheEntry> entries;
    flint::Fmpz last_cached_prime;
    flint::Fmpz equation_order_index;
    // Optional decompositions of the same maximal order from the
    // norm-bounded factor-base builds (entry k for the k-th rational prime,
    // see PrimeDecompositionCache), read instead of factoring a prime again.
    // Only a cache whose entries start at the prime 2 (entries.size() is
    // then the position of the next prime) may carry one.
    const PrimeDecompositionCache* seed = nullptr;
};

// The residue-degree groups of the next prime of `cache` from the
// decomposition its seed holds for it, when the seed is bound to `order`
// and holds that prime decomposed (not as a placeholder); false otherwise,
// with `groups` empty.  The groups are those prime_degree_groups gives: the
// residue degrees of the prime ideals above p, with multiplicities.
bool prime_degree_groups_from_seed(std::vector<ResidueDegreeGroup>& groups,
                                   const PrimeDegreeCache& cache,
                                   const Order& order) noexcept {
    groups.clear();
    const PrimeDecompositionCache* seed = cache.seed;
    const std::size_t position = cache.entries.size();
    if (seed == nullptr || position >= seed->decompositions.size() ||
        position >= seed->skipped_smallest_residue_degree.size() ||
        seed->skipped_smallest_residue_degree[position] != 0 ||
        !same_order_parent(&seed->order, &order)) {
        return false;
    }
    const PrimeIdealList& decomposed = seed->decompositions[position];
    if (decomposed.size() <= 0) {
        return false;
    }
    for (slong i = 0; i < decomposed.size(); ++i) {
        const PrimeIdeal* prime = decomposed.at(i);
        if (prime == nullptr ||
            !push_residue_degree_group(groups, prime->residue_degree())) {
            groups.clear();
            return false;
        }
    }
    sort_residue_degree_groups(groups);
    return true;
}

bool export_prime_degree_cache(
        ZetaBfResidueDegreeCache& out,
        const PrimeDegreeCache& source) noexcept {
    ZetaBfResidueDegreeCache next;
    next.entries.reserve(source.entries.size());
    for (const PrimeDegreeCacheEntry& source_entry : source.entries) {
        if (source_entry.prime < 2 || source_entry.groups.empty()) {
            return false;
        }
        const std::size_t offset = next.residue_degrees.size();
        for (const ResidueDegreeGroup& group : source_entry.groups) {
            if (group.residue_degree <= 0 || group.count <= 0 ||
                static_cast<std::size_t>(group.count) >
                        next.residue_degrees.max_size() -
                                next.residue_degrees.size()) {
                return false;
            }
            for (slong i = 0; i < group.count; ++i) {
                next.residue_degrees.push_back(group.residue_degree);
            }
        }
        const std::size_t length = next.residue_degrees.size() - offset;
        if (length == 0) {
            return false;
        }
        next.entries.push_back(ZetaBfResidueDegreeCacheEntry{
                static_cast<ulong>(source_entry.prime), offset, length});
    }
    next.lookup_hint = 0;
    out = std::move(next);
    return !out.entries.empty();
}

bool append_next_prime_degree_cache(
        PrimeDegreeCache& cache,
        const Order& order,
        const DiagnosticsContext* diagnostics) noexcept {
    flint::Fmpz next_prime;
    flint::fmpz_nextprime(flint::FmpzRef(next_prime),
                          flint::FmpzConstRef(cache.last_cached_prime));
    if (!flint::fmpz_fits_si(flint::FmpzConstRef(next_prime))) {
        return false;
    }

    PrimeDegreeCacheEntry entry;
    entry.prime = flint::fmpz_get_si(flint::FmpzConstRef(next_prime));
    {
        SILEX_PROFILE_SCOPE(
                diagnostics, DiagnosticsModule::class_group,
                "class_group.relation_factor_base_plan.prime_decomposition");
        const bool from_seed = prime_degree_groups_from_seed(
                entry.groups, cache, order);
        if (from_seed) {
            SILEX_PROFILE_EVENT(
                    diagnostics, DiagnosticsModule::class_group,
                    "class_group.relation_factor_base_plan.prime_degrees_from_seed");
        }
        if (!from_seed &&
            !prime_degree_groups(
                    entry.groups, order, flint::FmpzConstRef(next_prime),
                    flint::FmpzConstRef(cache.equation_order_index))) {
            return false;
        }
    }
    cache.entries.push_back(std::move(entry));
    flint::fmpz_set(flint::FmpzRef(cache.last_cached_prime),
                    flint::FmpzConstRef(next_prime));
    return true;
}

// The index [O_K : Z[theta]] of the equation order in a maximal `order` by
// Order::equation_order and order_index (the route
// equation_order_index_for_prime_degrees falls back to); false when either
// is unavailable.
bool equation_order_index_by_order_index(flint::Fmpz& out,
                                         const Order& order) noexcept {
    if (!order.is_maximal() || order.parent() == nullptr) {
        return false;
    }
    Order equation = Order::equation_order(*order.parent());
    return equation.is_defined() &&
           order_index(flint::FmpzRef(out), equation, order);
}

// Records the index of the equation order in a maximal `order`, which lets
// prime_degree_groups factor the defining polynomial directly at the primes
// not dividing it.  Left zero (every prime decomposed) when unavailable.
void set_prime_degree_cache_index(PrimeDegreeCache& cache,
                                  const Order& order) noexcept {
    flint::Fmpz index;
    if (equation_order_index_for_prime_degrees(index, order)) {
        flint::fmpz_set(flint::FmpzRef(cache.equation_order_index),
                        flint::FmpzConstRef(index));
    }
}

bool extend_prime_degree_cache(PrimeDegreeCache& cache,
                               const Order& order,
                               slong bound,
                               const DiagnosticsContext* diagnostics)
        noexcept {
    if (bound <= 1) {
        return true;
    }

    while (cache.entries.empty() || cache.entries.back().prime <= bound) {
        if (!append_next_prime_degree_cache(cache, order, diagnostics)) {
            return false;
        }
    }
    return true;
}

bool append_next_quadratic_prime_degree_cache(
        PrimeDegreeCache& cache,
        flint::FmpzConstRef discriminant) noexcept {
    flint::Fmpz next_prime;
    flint::fmpz_nextprime(flint::FmpzRef(next_prime),
                          flint::FmpzConstRef(cache.last_cached_prime));
    if (!flint::fmpz_fits_si(flint::FmpzConstRef(next_prime))) {
        return false;
    }

    PrimeDegreeCacheEntry entry;
    entry.prime = flint::fmpz_get_si(flint::FmpzConstRef(next_prime));
    const int splitting = flint::fmpz_kronecker(
            discriminant, flint::FmpzConstRef(next_prime));
    if (splitting < 0) {
        entry.groups.push_back(ResidueDegreeGroup{2, 1});
    } else {
        entry.groups.push_back(
                ResidueDegreeGroup{1, splitting > 0 ? 2 : 1});
    }
    cache.entries.emplace_back(std::move(entry));
    flint::fmpz_set(flint::FmpzRef(cache.last_cached_prime),
                    flint::FmpzConstRef(next_prime));
    return true;
}

bool extend_quadratic_prime_degree_cache(
        PrimeDegreeCache& cache,
        flint::FmpzConstRef discriminant,
        slong bound) noexcept {
    if (bound <= 1) {
        return true;
    }
    while (cache.entries.empty() || cache.entries.back().prime <= bound) {
        if (!append_next_quadratic_prime_degree_cache(cache, discriminant)) {
            return false;
        }
    }
    return true;
}

// True when the cache holds a prime above `bound`, which is exactly when
// extending it to `bound` succeeded.
bool prime_degree_cache_covers(const PrimeDegreeCache& cache,
                               slong bound) noexcept {
    return !cache.entries.empty() && cache.entries.back().prime > bound;
}

// Preserve grouped residue-degree order and the in-place update of the
// retained lower-bound values. Sorted prime-ideal norms are not equivalent.
bool insert_nth_ideal_group(std::vector<flint::Fmpz>& values,
                            flint::FmpzConstRef norm,
                            slong count) noexcept {
    if (count <= 0) {
        return false;
    }
    const slong n = static_cast<slong>(values.size());
    slong k = 0;
    while (k < n &&
           flint::fmpz_cmp(
                   flint::FmpzConstRef(values[static_cast<std::size_t>(k)]),
                   norm) <= 0) {
        ++k;
    }
    if (k >= n) {
        return true;
    }

    for (slong l = k + count; l < n; ++l) {
        flint::fmpz_set(
                flint::FmpzRef(values[static_cast<std::size_t>(l)]),
                flint::FmpzConstRef(
                        values[static_cast<std::size_t>(l - count)]));
    }
    slong l = 0;
    for (; l < count && k + l < n; ++l) {
        flint::fmpz_set(
                flint::FmpzRef(values[static_cast<std::size_t>(k + l)]),
                norm);
    }
    while (l <= k) {
        flint::fmpz_set(
                flint::FmpzRef(values[static_cast<std::size_t>(l - 1)]),
                norm);
        ++l;
    }
    return true;
}

bool nth_ideal_lower_bound(flint::Fmpz& out,
                           const Order& order,
                           PrimeDegreeCache& prime_cache,
                           const DiagnosticsContext* diagnostics) noexcept {
    const slong degree = order.degree();
    if (degree <= 0) {
        return false;
    }
    if (degree == 1) {
        flint::fmpz_one(flint::FmpzRef(out));
        return true;
    }

    std::vector<flint::Fmpz> values(static_cast<std::size_t>(degree));
    for (flint::Fmpz& value : values) {
        flint::fmpz_set_si(flint::FmpzRef(value),
                           std::numeric_limits<slong>::max());
    }
    std::size_t prime_index = 0;
    while (true) {
        if (prime_index >= prime_cache.entries.size() &&
            !append_next_prime_degree_cache(prime_cache, order,
                                            diagnostics)) {
            return false;
        }
        const PrimeDegreeCacheEntry& entry =
                prime_cache.entries[prime_index];
        ++prime_index;

        if (!entry.groups.empty() &&
            entry.groups.front().residue_degree != degree) {
            for (std::size_t group_index = entry.groups.size();
                 group_index > 0;
                 --group_index) {
                const ResidueDegreeGroup& group =
                        entry.groups[group_index - 1];
                flint::Fmpz norm;
                flint::fmpz_set_ui(flint::FmpzRef(norm),
                                    static_cast<ulong>(entry.prime));
                flint::fmpz_pow_ui(flint::FmpzRef(norm),
                                    flint::FmpzConstRef(norm),
                                    static_cast<ulong>(
                                            group.residue_degree));
                if (!flint::fmpz_abs_fits_ui(flint::FmpzConstRef(norm))) {
                    continue;
                }
                if (!insert_nth_ideal_group(
                            values, flint::FmpzConstRef(norm),
                            group.count)) {
                    return false;
                }
            }
        }

        if (flint::fmpz_cmp_ui(
                    flint::FmpzConstRef(
                            values[static_cast<std::size_t>(degree - 1)]),
                    static_cast<ulong>(entry.prime)) < 0) {
            break;
        }
    }

    flint::fmpz_set(
            flint::FmpzRef(out),
            flint::FmpzConstRef(
                    values[static_cast<std::size_t>(degree - 1)]));
    return true;
}

bool analytic_bound_satisfied(PrimeDegreeCache& cache,
                              const Order& order,
                              slong degree,
                              slong real_embeddings,
                              double log_discriminant,
                              slong bound,
                              const DiagnosticsContext* diagnostics) noexcept {
    if (bound <= 1) {
        return false;
    }
    if (!extend_prime_degree_cache(cache, order, bound, diagnostics)) {
        return false;
    }

    constexpr double kPi = 3.141592653589793238462643383279502884;
    constexpr double kPiSquaredOverTwo = kPi * kPi / 2.0;
    constexpr double kC2 = 3.663862376709;
    constexpr double kC3 = 3.801387092431;
    const double c_n =
            static_cast<double>(real_embeddings) * kC2 +
            static_cast<double>(degree) * kPiSquaredOverTwo;
    const double c_d =
            log_discriminant - static_cast<double>(degree) * kC3 -
            static_cast<double>(real_embeddings) * kPi / 2.0;

    const double log_c = std::log(static_cast<double>(bound));
    double sa = 0.0;
    double sb = 0.0;

    for (const PrimeDegreeCacheEntry& entry : cache.entries) {
        const slong prime_si = entry.prime;
        if (prime_si > bound) {
            break;
        }

        const double log_p = std::log(static_cast<double>(prime_si));
        const double log_c_over_log_p = log_c / log_p;
        for (const ResidueDegreeGroup& group : entry.groups) {
            const slong residue_degree = group.residue_degree;
            if (static_cast<double>(residue_degree) > log_c_over_log_p) {
                break;
            }
            const double log_norm =
                    static_cast<double>(residue_degree) * log_p;
            const double norm =
                    std::pow(static_cast<double>(prime_si),
                             static_cast<double>(residue_degree));
            if (!std::isfinite(norm) || norm <= 0.0) {
                return false;
            }
            const double q = 1.0 / std::sqrt(norm);
            double a = log_norm * q;
            double b = log_norm * a;
            const slong m = static_cast<slong>(
                    log_c_over_log_p /
                    static_cast<double>(residue_degree));
            if (m > 1) {
                const double inv1_q = 1.0 / (1.0 - q);
                const double q_to_m =
                        std::pow(q, static_cast<double>(m));
                a *= (1.0 - q_to_m) * inv1_q;
                b *= (1.0 -
                      q_to_m *
                              (static_cast<double>(m + 1) -
                               static_cast<double>(m) * q)) *
                     inv1_q * inv1_q;
            }
            sa += static_cast<double>(group.count) * a;
            sb += static_cast<double>(group.count) * b;
        }
    }

    return c_d + (c_n + 2.0 * sb) / log_c - 2.0 * sa < -1e-8;
}

bool compute_analytic_bound(flint::Fmpz& out,
                            const Order& order,
                            slong degree,
                            slong real_embeddings,
                            double log_discriminant,
                            double log_discriminant_squared,
                            PrimeDegreeCache& prime_cache,
                            const DiagnosticsContext* diagnostics) noexcept {
    const double raw_max = 4.0 * log_discriminant_squared;
    if (!std::isfinite(raw_max) || raw_max < 1.0 ||
        raw_max >
                static_cast<double>(std::numeric_limits<slong>::max() / 2)) {
        return false;
    }
    const slong max_bound = static_cast<slong>(raw_max);
    slong low = 1;
    slong high = 1;
    while (!analytic_bound_satisfied(prime_cache, order, degree,
                                     real_embeddings, log_discriminant,
                                     high, diagnostics)) {
        // The search below returns a value above every failing `high` and
        // the result is clamped to max_bound, so once the criterion fails at
        // some `high >= max_bound` the result is max_bound.  Stop doubling
        // there.  The cache check keeps a failed cache extension at the
        // current `high` (which also reads as "not satisfied") on the old
        // path, so such a failure still fails.  Failures that the old loop
        // would only have met extending the cache above the cap are no
        // longer reached.  The exported prime cache may also be shorter in
        // a cap case (it stops at the first prime above the capping
        // `high`); it is a performance-only cache, so results are
        // unchanged.
        if (high >= max_bound &&
            prime_degree_cache_covers(prime_cache, high)) {
            AnalyticBoundCapSeams::record(false);
            flint::fmpz_set_si(flint::FmpzRef(out), max_bound);
            return true;
        }
        low = high;
        if (high > std::numeric_limits<slong>::max() / 2) {
            return false;
        }
        high *= 2;
    }
    while (high - low > 1) {
        const slong test = low + (high - low) / 2;
        if (analytic_bound_satisfied(prime_cache, order, degree,
                                     real_embeddings, log_discriminant,
                                     test, diagnostics)) {
            high = test;
        } else {
            low = test;
        }
    }

    slong bound =
            (high == 2 &&
             analytic_bound_satisfied(prime_cache, order, degree,
                                      real_embeddings, log_discriminant,
                                      1, diagnostics))
                    ? 1
                    : high;
    if (bound > max_bound) {
        bound = max_bound;
    }
    if (bound < 1) {
        bound = 1;
    }
    flint::fmpz_set_si(flint::FmpzRef(out), bound);
    return true;
}

bool compute_quadratic_analytic_bound(
        flint::Fmpz& out,
        const Order& order,
        flint::FmpzConstRef discriminant,
        double log_discriminant,
        double log_discriminant_squared,
        PrimeDegreeCache& prime_cache) noexcept {
    const double raw_max = 4.0 * log_discriminant_squared;
    if (!std::isfinite(raw_max) || raw_max < 1.0 ||
        raw_max >
                static_cast<double>(std::numeric_limits<slong>::max() / 2)) {
        return false;
    }
    const slong max_bound = static_cast<slong>(raw_max);
    const auto bound_satisfied = [&](slong bound) noexcept {
        return extend_quadratic_prime_degree_cache(
                       prime_cache, discriminant, bound) &&
               analytic_bound_satisfied(
                       prime_cache, order, 2, 0, log_discriminant, bound,
                       nullptr);
    };

    slong low = 1;
    slong high = 1;
    while (!bound_satisfied(high)) {
        // Same cap as compute_analytic_bound: the result would be clamped
        // to max_bound.
        if (high >= max_bound &&
            prime_degree_cache_covers(prime_cache, high)) {
            AnalyticBoundCapSeams::record(true);
            flint::fmpz_set_si(flint::FmpzRef(out), max_bound);
            return true;
        }
        low = high;
        if (high > std::numeric_limits<slong>::max() / 2) {
            return false;
        }
        high *= 2;
    }
    while (high - low > 1) {
        const slong test = low + (high - low) / 2;
        if (bound_satisfied(test)) {
            high = test;
        } else {
            low = test;
        }
    }

    slong bound = high == 2 && bound_satisfied(1) ? 1 : high;
    if (bound > max_bound) {
        bound = max_bound;
    }
    if (bound < 1) {
        bound = 1;
    }
    flint::fmpz_set_si(flint::FmpzRef(out), bound);
    return true;
}

}  // namespace

// reference buch1.c:is_bad (2.17.3, lines 364-374).  For p = 2 the residue
// is |D| mod 16, because kernel/none/level1.h:mod16 reads the low word of the
// sign-magnitude integer; the 8 - r flip for D < 0 is then applied to that
// residue.  For odd p the test is p^2 | D.
bool quadratic_prime_is_bad(flint::FmpzConstRef discriminant,
                            flint::FmpzConstRef rational_prime) noexcept {
    if (flint::fmpz_equal_si(rational_prime, 2)) {
        flint::Fmpz magnitude;
        flint::fmpz_abs(flint::FmpzRef(magnitude), discriminant);
        ulong residue =
                ::fmpz_fdiv_ui(magnitude.raw(), UWORD(16)) >> 1U;
        if (residue != 0 && flint::fmpz_sgn(discriminant) < 0) {
            residue = 8U - residue;
        }
        return residue < 4U;
    }

    flint::Fmpz square;
    flint::fmpz_mul(flint::FmpzRef(square), rational_prime, rational_prime);
    return flint::fmpz_divisible(discriminant,
                                flint::FmpzConstRef(square));
}

// reference buch1.c:nthidealquad (2.17.3, lines 377-386).  Its loop is
// "while ((p = next prime) && n > 0)", which advances p once more after the
// n-th suitable prime is counted, so the result is the prime that follows
// the n-th prime p with !is_bad(D, p) and kronecker(D, p) >= 0.
bool quadratic_nth_suitable_ideal_bound(
        flint::Fmpz& out,
        flint::FmpzConstRef discriminant,
        slong count) noexcept {
    if (count <= 0) {
        return false;
    }
    flint::Fmpz rational_prime;
    flint::fmpz_one(flint::FmpzRef(rational_prime));
    for (;;) {
        flint::fmpz_nextprime(flint::FmpzRef(rational_prime),
                              flint::FmpzConstRef(rational_prime));
        if (count == 0) {
            break;
        }
        if (!quadratic_prime_is_bad(
                    discriminant, flint::FmpzConstRef(rational_prime)) &&
            flint::fmpz_kronecker(
                    discriminant,
                    flint::FmpzConstRef(rational_prime)) >= 0) {
            --count;
        }
    }
    flint::fmpz_set(flint::FmpzRef(out),
                    flint::FmpzConstRef(rational_prime));
    return true;
}

// reference buch1.c:Buchquad_i (2.17.3, lines 1000-1004 and 1057):
// drc = |D| as a double, LOGD = log(drc),
// cp = (ulong)exp(sqrt(LOGD * log(LOGD) / 8.0)), raised to 20 if smaller,
// and the factor-base bound LIMC is raised to cp when below it.  That
// routine serves both signs of D, but Silex routes real quadratic orders
// through the generic plan (buch2.c:Buchall_param, which has no such floor),
// so only the imaginary quadratic plan applies it.
bool quadratic_working_bound_floor(slong& out,
                                   flint::FmpzConstRef discriminant) noexcept {
    flint::Fmpz magnitude;
    flint::fmpz_abs(flint::FmpzRef(magnitude), discriminant);
    const double log_discriminant =
            std::log(flint::fmpz_get_d(flint::FmpzConstRef(magnitude)));
    const double raw = std::exp(std::sqrt(
            log_discriminant * std::log(log_discriminant) / 8.0));
    if (!std::isfinite(raw) || raw < 0.0 ||
        raw >= static_cast<double>(std::numeric_limits<slong>::max())) {
        return false;
    }
    const slong floor_value = static_cast<slong>(raw);
    out = floor_value < 20 ? 20 : floor_value;
    return true;
}

bool build_relation_factor_base_plan(
        RelationFactorBasePlan& out,
        const Order& order,
        const DiagnosticsContext* diagnostics) noexcept {
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                        "class_group.relation_factor_base_plan");
    if (order.parent() == nullptr) {
        return false;
    }
    const slong degree = order.degree();
    if (degree <= 0) {
        return false;
    }

    RelationFactorBasePlan next;
    if (degree == 1) {
        flint::fmpz_one(flint::FmpzRef(next.working_bound));
        next.order = order;
        next.valid = true;
        out = std::move(next);
        return true;
    }

    flint::Fmpz discriminant;
    flint::Fmpz abs_discriminant;
    if (!order.discriminant(flint::FmpzRef(discriminant)) ||
        flint::fmpz_is_zero(flint::FmpzConstRef(discriminant))) {
        return false;
    }
    flint::fmpz_abs(flint::FmpzRef(abs_discriminant),
                    flint::FmpzConstRef(discriminant));
    const double discriminant_d =
            flint::fmpz_get_d(flint::FmpzConstRef(abs_discriminant));
    if (!std::isfinite(discriminant_d) || discriminant_d <= 1.0) {
        return false;
    }

    Signature signature_value;
    if (!signature(signature_value, *order.parent()) ||
        signature_value.degree() != degree) {
        return false;
    }
    const double log_discriminant = std::log(discriminant_d);
    const double log_discriminant_squared =
            log_discriminant * log_discriminant;

    PrimeDegreeCache prime_cache;
    set_prime_degree_cache_index(prime_cache, order);
    flint::Fmpz analytic_bound;
    {
        SILEX_PROFILE_SCOPE(
                diagnostics, DiagnosticsModule::class_group,
                "class_group.relation_factor_base_plan.analytic_bound");
        if (!compute_analytic_bound(
                    analytic_bound, order, degree, signature_value.r1(),
                    log_discriminant, log_discriminant_squared, prime_cache,
                    diagnostics)) {
            return false;
        }
    }

    flint::Fmpz nth_ideal_bound;
    {
        SILEX_PROFILE_SCOPE(
                diagnostics, DiagnosticsModule::class_group,
                "class_group.relation_factor_base_plan.nth_ideal");
        if (!nth_ideal_lower_bound(nth_ideal_bound, order, prime_cache,
                                   diagnostics)) {
            return false;
        }
    }
    if (flint::fmpz_cmp(flint::FmpzConstRef(analytic_bound),
                       flint::FmpzConstRef(nth_ideal_bound)) >= 0) {
        flint::fmpz_set(flint::FmpzRef(next.working_bound),
                        flint::FmpzConstRef(analytic_bound));
    } else {
        flint::fmpz_set(flint::FmpzRef(next.working_bound),
                        flint::FmpzConstRef(nth_ideal_bound));
    }
    if (!export_prime_degree_cache(next.residue_degrees, prime_cache)) {
        return false;
    }
    next.order = order;
    next.valid = true;
    out = std::move(next);
    return true;
}

bool build_maximal_imaginary_quadratic_factor_base_plan(
        RelationFactorBasePlan& out,
        const Order& order,
        const DiagnosticsContext* diagnostics,
        bool* declined,
        const flint::Fmpz* grh_generation_bound) noexcept {
    if (declined != nullptr) {
        *declined = false;
    }
    SILEX_PROFILE_SCOPE(
            diagnostics, DiagnosticsModule::class_group,
            "class_group.maximal_imaginary_quadratic_factor_base_plan");
    flint::Fmpz discriminant;
    if (!maximal_imaginary_quadratic_form_order(discriminant, order)) {
        return false;
    }

    flint::Fmpz absolute_discriminant;
    flint::fmpz_abs(flint::FmpzRef(absolute_discriminant),
                    flint::FmpzConstRef(discriminant));
    const double discriminant_d =
            flint::fmpz_get_d(flint::FmpzConstRef(absolute_discriminant));
    if (!std::isfinite(discriminant_d) || discriminant_d <= 1.0) {
        return false;
    }
    const double log_discriminant = std::log(discriminant_d);
    const double log_discriminant_squared =
            log_discriminant * log_discriminant;

    PrimeDegreeCache prime_cache;
    flint::Fmpz analytic_bound;
    flint::Fmpz nth_ideal_bound;
    if (!compute_quadratic_analytic_bound(
                analytic_bound, order,
                flint::FmpzConstRef(discriminant), log_discriminant,
                log_discriminant_squared, prime_cache) ||
        !quadratic_nth_suitable_ideal_bound(
                nth_ideal_bound, flint::FmpzConstRef(discriminant), 2)) {
        return false;
    }
    slong bound_floor = 0;
    if (!quadratic_working_bound_floor(
                bound_floor, flint::FmpzConstRef(discriminant))) {
        return false;
    }

    RelationFactorBasePlan next;
    if (flint::fmpz_cmp(flint::FmpzConstRef(analytic_bound),
                        flint::FmpzConstRef(nth_ideal_bound)) >= 0) {
        flint::fmpz_set(flint::FmpzRef(next.working_bound),
                        flint::FmpzConstRef(analytic_bound));
    } else {
        flint::fmpz_set(flint::FmpzRef(next.working_bound),
                        flint::FmpzConstRef(nth_ideal_bound));
    }
    if (::fmpz_cmp_si(next.working_bound.raw(), bound_floor) < 0) {
        flint::fmpz_set_si(flint::FmpzRef(next.working_bound), bound_floor);
    }
    next.order = order;
    next.valid = true;
    if (!specialize_maximal_imaginary_quadratic_factor_base_plan(
                next, order, diagnostics, declined,
                grh_generation_bound) ||
        !flint::fmpz_fits_si(flint::FmpzConstRef(next.working_bound)) ||
        !extend_quadratic_prime_degree_cache(
                prime_cache, flint::FmpzConstRef(discriminant),
                flint::fmpz_get_si(
                        flint::FmpzConstRef(next.working_bound))) ||
        !export_prime_degree_cache(next.residue_degrees, prime_cache)) {
        return false;
    }
    out = std::move(next);
    return true;
}

bool relation_factor_base_restart_limit(flint::Fmpz& out,
                                        const Order& order) noexcept {
    flint::Fmpz discriminant;
    flint::Fmpz abs_discriminant;
    if (!order.discriminant(flint::FmpzRef(discriminant)) ||
        flint::fmpz_is_zero(flint::FmpzConstRef(discriminant))) {
        return false;
    }
    flint::fmpz_abs(flint::FmpzRef(abs_discriminant),
                    flint::FmpzConstRef(discriminant));
    const double discriminant_d =
            flint::fmpz_get_d(flint::FmpzConstRef(abs_discriminant));
    if (!std::isfinite(discriminant_d) || discriminant_d <= 1.0) {
        return false;
    }

    const double log_discriminant = std::log(discriminant_d);
    const double raw_bound = 4.0 * log_discriminant * log_discriminant;
    if (!std::isfinite(raw_bound) || raw_bound < 2.0 ||
        raw_bound >
                static_cast<double>(std::numeric_limits<slong>::max())) {
        return false;
    }

    flint::fmpz_set_si(flint::FmpzRef(out),
                       static_cast<slong>(raw_bound));
    return true;
}

bool next_relation_factor_base_bound_to_limit(
        flint::Fmpz& out,
        flint::FmpzConstRef current,
        flint::FmpzConstRef limit) noexcept {
    if (!flint::fmpz_fits_si(current) ||
        !flint::fmpz_fits_si(limit)) {
        return false;
    }
    const slong current_si = flint::fmpz_get_si(current);
    const slong limit_si = flint::fmpz_get_si(limit);
    if (current_si < 1 || limit_si < 1 || current_si >= limit_si) {
        return false;
    }

    slong next = current_si;
    if (static_cast<double>(current_si) <=
        static_cast<double>(limit_si) / 13.333) {
        if (current_si > std::numeric_limits<slong>::max() / 2) {
            return false;
        }
        next = 2 * current_si;
    } else {
        const slong increment = limit_si / 20 > 1 ? limit_si / 20 : 1;
        if (current_si > std::numeric_limits<slong>::max() - increment) {
            return false;
        }
        next = current_si + increment;
    }
    if (next > limit_si) {
        next = limit_si;
    }
    if (next <= current_si) {
        return false;
    }

    flint::fmpz_set_si(flint::FmpzRef(out), next);
    return true;
}

bool next_relation_factor_base_bound(
        flint::Fmpz& out,
        flint::FmpzConstRef current,
        flint::FmpzConstRef limit) noexcept {
    if (!flint::fmpz_fits_si(current) ||
        !flint::fmpz_fits_si(limit)) {
        return false;
    }
    if (flint::fmpz_get_si(current) > flint::fmpz_get_si(limit) / 2) {
        return false;
    }
    return next_relation_factor_base_bound_to_limit(out, current, limit);
}

namespace {

// Whether the norm-bounded factor base of the maximal order of discriminant
// D < 0 up to `bound` has more prime ideals than kRelationModuleMaxColumns:
// two of norm p for each split p <= bound, one for each ramified p <= bound,
// and one of norm p^2 for each inert p with p^2 <= bound.  Stops counting at
// the limit.
bool quadratic_base_exceeds_relation_module_limit(
        bool& out,
        flint::FmpzConstRef discriminant,
        flint::FmpzConstRef bound) noexcept {
    out = false;
    if (!flint::fmpz_abs_fits_ui(bound) || flint::fmpz_sgn(bound) <= 0) {
        return false;
    }
    const ulong limit = flint::fmpz_get_ui(bound);
    const slong override_columns =
            QuadraticStructureCertificateTestSeams::column_limit();
    const slong max_columns = override_columns > 0
            ? override_columns
            : kRelationModuleMaxColumns;
    slong ideals = 0;
    flint::Fmpz rational_prime;
    for (ulong p = 2; p <= limit; p = n_nextprime(p, 1)) {
        flint::fmpz_set_ui(flint::FmpzRef(rational_prime), p);
        const int symbol = flint::fmpz_kronecker(
                discriminant, flint::FmpzConstRef(rational_prime));
        if (symbol > 0) {
            ideals += 2;
        } else if (symbol == 0 || p <= limit / p) {
            ideals += 1;
        }
        if (ideals > max_columns) {
            out = true;
            break;
        }
    }
    return true;
}

// Debug check of the postcondition of
// specialize_maximal_imaginary_quadratic_factor_base_plan: the working bound
// reaches the generation bound, or the plan keeps its compact base and sets
// the structure-certificate switch.  The maximal imaginary quadratic relation
// backend makes the same comparison and fails closed when neither holds, so
// this keeps that failed branch unreachable from a specialized plan.
[[maybe_unused]] bool quadratic_plan_has_generation_route(
        const RelationFactorBasePlan& plan,
        const Order& order) noexcept {
    if (plan.imaginary_quadratic_structure_certificate) {
        return true;
    }
    flint::Fmpz generation_bound;
    return factor_base_class_group_bound(
                   flint::FmpzRef(generation_bound), order) &&
           flint::fmpz_cmp(flint::FmpzConstRef(plan.working_bound),
                           flint::FmpzConstRef(generation_bound)) >= 0;
}

}  // namespace

bool specialize_maximal_imaginary_quadratic_factor_base_plan(
        RelationFactorBasePlan& plan,
        const Order& order,
        const DiagnosticsContext* diagnostics,
        bool* declined,
        const flint::Fmpz* grh_generation_bound) noexcept {
    if (declined != nullptr) {
        *declined = false;
    }
    flint::Fmpz discriminant;
    plan.maximal_imaginary_quadratic_form_route = false;
    plan.imaginary_quadratic_grh_generation = false;
    if (grh_generation_bound != nullptr &&
        flint::fmpz_sgn(flint::FmpzConstRef(*grh_generation_bound)) <= 0) {
        return false;
    }
    if (!plan.valid || !plan.order.has_same_data(order) ||
        !maximal_imaginary_quadratic_form_order(discriminant, order)) {
        return false;
    }

    flint::Fmpz absolute_discriminant;
    flint::fmpz_abs(flint::FmpzRef(absolute_discriminant),
                    flint::FmpzConstRef(discriminant));
    const slong minimum_split_primes =
            ::fmpz_bits(absolute_discriminant.raw()) > 16 ? 3 : 2;

    flint::Fmpz restart_limit;
    if (!relation_factor_base_restart_limit(restart_limit, order)) {
        return false;
    }
    const bool exceptional_discriminant_minus_three =
            flint::fmpz_equal_si(
                    flint::FmpzConstRef(discriminant), -3);
    if (!exceptional_discriminant_minus_three) {
        SILEX_PROFILE_SCOPE(
                diagnostics, DiagnosticsModule::class_group,
                "class_group.relation_factor_base_plan."
                "quadratic_split_restart");
        for (;;) {
            slong split_primes = 0;
            flint::Fmpz rational_prime;
            flint::fmpz_one(flint::FmpzRef(rational_prime));
            for (;;) {
                flint::fmpz_nextprime(
                        flint::FmpzRef(rational_prime),
                        flint::FmpzConstRef(rational_prime));
                if (flint::fmpz_cmp(
                            flint::FmpzConstRef(rational_prime),
                            flint::FmpzConstRef(plan.working_bound)) > 0) {
                    break;
                }
                if (flint::fmpz_kronecker(
                            flint::FmpzConstRef(discriminant),
                            flint::FmpzConstRef(rational_prime)) > 0) {
                    ++split_primes;
                }
            }
            if (split_primes >= minimum_split_primes) {
                break;
            }

            flint::Fmpz next_bound;
            if (!next_relation_factor_base_bound_to_limit(
                        next_bound,
                        flint::FmpzConstRef(plan.working_bound),
                        flint::FmpzConstRef(restart_limit))) {
                return false;
            }
            plan.working_bound.swap(next_bound);
        }
    }

    {
        SILEX_PROFILE_SCOPE(
                diagnostics, DiagnosticsModule::class_group,
                "class_group.relation_factor_base_plan."
                "quadratic_generation_bound");
        plan.imaginary_quadratic_structure_certificate = false;
        if (grh_generation_bound != nullptr) {
            // A `grh` transaction: generation is assumed under GRH from
            // the prime ideals of norm at most the GRH bound (Bach 1990,
            // Thm 4; Belabas-Diaz y Diaz-Friedman 2008, Cor 2.2), so the
            // base is lifted to that bound when it stops short.  The GRH
            // bound is O(log^2 |D|), far below the unconditional
            // generation bound, so the plan neither declines nor needs the
            // structure certificate.
            if (flint::fmpz_cmp(
                        flint::FmpzConstRef(plan.working_bound),
                        flint::FmpzConstRef(*grh_generation_bound)) < 0) {
                flint::fmpz_set(flint::FmpzRef(plan.working_bound),
                                flint::FmpzConstRef(*grh_generation_bound));
            }
            plan.imaginary_quadratic_grh_generation = true;
            plan.maximal_imaginary_quadratic_form_route = true;
            return true;
        }
        flint::Fmpz generation_bound;
        if (!factor_base_class_group_bound(
                    flint::FmpzRef(generation_bound), order)) {
            return false;
        }
        if (flint::fmpz_cmp(
                    flint::FmpzConstRef(plan.working_bound),
                    flint::FmpzConstRef(generation_bound)) < 0) {
            // A field of another backend kind than quadratic keeps the
            // generic route whenever its compact base stops short of the
            // generation bound, as it did before this route followed the
            // family.  The generic plan keeps a compact base (bound 50 for
            // D = -100000031), while this plan would lift the base to the
            // generation bound (5773 there) and reconstruct a witness for
            // every Hermite row of its relation lattice, seconds against
            // milliseconds.  Nor can such a field take the structure
            // certificate, which reads the quadratic backend's radicand
            // and residue roots (class_group.cpp,
            // QuadraticStructureCertificate).
            if (order.parent()->backend_kind() !=
                NumberFieldBackendKind::quadratic) {
                if (declined != nullptr) {
                    *declined = true;
                }
                return false;
            }
            bool exceeds_limit = false;
            if (!quadratic_base_exceeds_relation_module_limit(
                        exceeds_limit, flint::FmpzConstRef(discriminant),
                        flint::FmpzConstRef(generation_bound))) {
                return false;
            }
            if (exceeds_limit) {
                // The base up to the generation bound cannot be built, so
                // keep the compact base and certify the class group by its
                // structure (ClassGroupGenerationBasis::
                // structure_certificate).
                plan.imaginary_quadratic_structure_certificate = true;
            } else if (::fmpz_bits(absolute_discriminant.raw()) >
                       static_cast<flint_bitcnt_t>(
                               kImaginaryQuadraticFormLiftMaxBits)) {
                // A radicand field with |D| >= 2^17 whose base up to the
                // generation bound fits the limit keeps the generic plan,
                // as a field of generic kind does above: lifting the base
                // would witness every Hermite row of the larger lattice
                // (kImaginaryQuadraticFormLiftMaxBits).  The transaction
                // then runs the generic relation route, certified by the
                // factor-base honesty check as on x^2 - x + c.
                if (declined != nullptr) {
                    *declined = true;
                }
                return false;
            } else {
                plan.working_bound.swap(generation_bound);
            }
        }
    }
    assert(quadratic_plan_has_generation_route(plan, order));
    plan.maximal_imaginary_quadratic_form_route = true;
    return true;
}

// The reference's nthideal (buch2.c 2.17.3:603-637) for `order`, on a
// prime cache of its own, reading the residue degrees of a prime from
// `seed` when it holds the prime decomposed; see nth_ideal_lower_bound.
bool nth_ideal_bound(flint::Fmpz& out,
                     const Order& order,
                     const DiagnosticsContext* diagnostics,
                     const PrimeDecompositionCache* seed) noexcept {
    if (order.parent() == nullptr || order.degree() <= 0) {
        return false;
    }
    PrimeDegreeCache prime_cache;
    prime_cache.seed = seed;
    set_prime_degree_cache_index(prime_cache, order);
    return nth_ideal_lower_bound(out, order, prime_cache, diagnostics);
}

bool equation_order_index_from_discriminant_values(
        flint::Fmpz& out,
        flint::FmpzConstRef polynomial_discriminant,
        flint::FmpzConstRef field_discriminant) noexcept {
    if (fmpz_is_zero(field_discriminant.raw()) != 0) {
        return false;
    }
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

bool equation_order_index_from_discriminants(flint::Fmpz& out,
                                             const Order& order) noexcept {
    if (!order.is_maximal() || order.parent() == nullptr) {
        return false;
    }
    const nf_struct* raw_field = order.parent()->raw_flint_field();
    if (raw_field == nullptr ||
        !defining_polynomial_is_monic_integral(raw_field->pol)) {
        return false;
    }
    flint::Fmpz field_discriminant;
    if (!order.discriminant(flint::FmpzRef(field_discriminant))) {
        return false;
    }
    flint::FmpzPoly polynomial;
    fmpq_poly_get_numerator(polynomial.raw(), raw_field->pol);
    flint::Fmpz polynomial_discriminant;
    fmpz_poly_discriminant(polynomial_discriminant.raw(), polynomial.raw());
    return equation_order_index_from_discriminant_values(
            out, flint::FmpzConstRef(polynomial_discriminant),
            flint::FmpzConstRef(field_discriminant));
}

bool equation_order_index_for_prime_degrees(flint::Fmpz& out,
                                            const Order& order) noexcept {
    if (equation_order_index_from_discriminants(out, order)) {
#ifndef NDEBUG
        flint::Fmpz checked;
        assert(!equation_order_index_by_order_index(checked, order) ||
               fmpz_equal(checked.raw(), out.raw()) != 0);
#endif
        return true;
    }
    return equation_order_index_by_order_index(out, order);
}

bool nonindex_prime_residue_degrees(
        std::vector<slong>& out,
        const Order& order,
        flint::FmpzConstRef rational_prime,
        flint::FmpzConstRef equation_order_index,
        NonindexResidueDegreeRoute route) noexcept {
    out.clear();
    std::vector<ResidueDegreeGroup> groups;
    if (!prime_degree_groups_from_nonindex_polynomial(
                groups, order, rational_prime, equation_order_index, route)) {
        return false;
    }
    for (const ResidueDegreeGroup& group : groups) {
        out.insert(out.end(), static_cast<std::size_t>(group.count),
                   group.residue_degree);
    }
    return true;
}

}  // namespace relation_search

bool maximal_imaginary_quadratic_form_order(flint::Fmpz& discriminant,
                                            const Order& order) noexcept {
    if (order.parent() == nullptr || order.degree() != 2 ||
        !order.is_maximal()) {
        return false;
    }
    if (order.parent()->backend_kind() == NumberFieldBackendKind::quadratic) {
        flint::Fmpz conductor;
        if (!order.quadratic_conductor(flint::FmpzRef(conductor)) ||
            !flint::fmpz_is_one(flint::FmpzConstRef(conductor))) {
            return false;
        }
    } else if (ImaginaryQuadraticFormRouteTestSeams::force_generic()) {
        return false;
    }
    Signature signature_value;
    return signature(signature_value, *order.parent()) &&
           signature_value.r1() == 0 && signature_value.r2() == 1 &&
           order.discriminant(flint::FmpzRef(discriminant)) &&
           flint::fmpz_sgn(flint::FmpzConstRef(discriminant)) < 0 &&
           flint::fmpz_fits_si(flint::FmpzConstRef(discriminant));
}

}  // namespace silex::detail
