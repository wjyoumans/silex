#pragma once

#include <silex/diagnostics.hpp>
#include <silex/order.hpp>

#include <atomic>
#include <vector>

#include "../zeta/zeta_internal.hpp"

namespace silex::detail {

struct PrimeDecompositionCache;

class TestHookAccess;

struct RelationFactorBasePlan {
    flint::Fmpz working_bound;
    ZetaBfResidueDegreeCache residue_degrees;
    Order order;
    bool valid = false;
    // Set by specialize_maximal_imaginary_quadratic_factor_base_plan when
    // the base up to the generation bound would exceed the relation module
    // size limit: the working bound then stays compact, and the `proven`
    // class group is certified by its structure certificate instead of the
    // generation bound (ClassGroupGenerationBasis::structure_certificate).
    bool imaginary_quadratic_structure_certificate = false;
    // Set by specialize_maximal_imaginary_quadratic_factor_base_plan on
    // success: the plan is the maximal imaginary quadratic form backend's.
    // On a field whose backend kind is not quadratic the form backend runs
    // only under such a plan (maximal_imaginary_quadratic_form_order).
    bool maximal_imaginary_quadratic_form_route = false;
    // Set with maximal_imaginary_quadratic_form_route when the plan was
    // built for a `grh` class/unit transaction: its generation bound is the
    // GRH bound min(BDF, Bach) of the transaction's policy
    // (ClassUnitExecutionPolicy::grh_generation_bound), not
    // factor_base_class_group_bound, and the working bound reaches it.
    bool imaginary_quadratic_grh_generation = false;
};

// The order-based test of the maximal imaginary quadratic form backend, its
// factor-base plan and the class/unit transaction: degree 2, maximal,
// signature (0, 1), D = disc(O_K) < 0 (Order::discriminant) fitting an
// slong.  A field of quadratic backend kind (x^2 - d, d squarefree) also
// keeps today's conductor test; a field of another backend kind (any other
// quadratic polynomial) passes unless the test-only override
// ImaginaryQuadraticFormRouteTestSeams::force_generic is set.  Writes D to
// `discriminant` when it returns true.
bool maximal_imaginary_quadratic_form_order(flint::Fmpz& discriminant,
                                            const Order& order) noexcept;

ZetaBfResidueDegreeCache* relation_factor_base_plan_residue_degrees(
        RelationFactorBasePlan& plan,
        const Order& order) noexcept;

const ZetaBfResidueDegreeCache* relation_factor_base_plan_residue_degrees(
        const RelationFactorBasePlan& plan,
        const Order& order) noexcept;

namespace relation_search {

bool build_relation_factor_base_plan(
        RelationFactorBasePlan& out,
        const Order& order,
        const DiagnosticsContext* diagnostics = nullptr) noexcept;

// The maximal imaginary quadratic form backend's plan.  Returns false when
// the plan cannot be built, or when it declines the form route because the
// field keeps the generic relation-base plan instead (its compact base stops
// short of the generation bound on a field of generic backend kind, or on a
// radicand field with |D| >= 2^kImaginaryQuadraticFormLiftMaxBits, where the
// base up to the generation bound fits the relation module limit); in the
// second case `*declined`, when given, is set to true.
//
// With `grh_generation_bound` (a `grh` transaction's GRH bound min(BDF,
// Bach)) the plan takes that bound as its generation bound in place of
// factor_base_class_group_bound: the working bound is lifted to it when
// the compact base stops short, the plan never declines and never plans
// the structure certificate, and imaginary_quadratic_grh_generation is set.
bool build_maximal_imaginary_quadratic_factor_base_plan(
        RelationFactorBasePlan& out,
        const Order& order,
        const DiagnosticsContext* diagnostics = nullptr,
        bool* declined = nullptr,
        const flint::Fmpz* grh_generation_bound = nullptr) noexcept;

bool specialize_maximal_imaginary_quadratic_factor_base_plan(
        RelationFactorBasePlan& plan,
        const Order& order,
        const DiagnosticsContext* diagnostics = nullptr,
        bool* declined = nullptr,
        const flint::Fmpz* grh_generation_bound = nullptr) noexcept;

// A radicand field (quadratic backend kind) whose compact base stops short
// of the generation bound has its proven form-route base lifted to that
// bound only while |D| < 2^kImaginaryQuadraticFormLiftMaxBits.  Above it the
// witness step over the lifted base (one witness per Hermite row) costs more
// than the generic route with its compact base and honesty check: measured
// crossover between |D| = 7e4 and 1.4e5 (x^2 + d against x^2 - x + (d+1)/4,
// the same field), and 9 s against 5 ms at |D| = 1e8.  A Silex cost
// parameter with no upstream source.
inline constexpr slong kImaginaryQuadraticFormLiftMaxBits = 17;

bool relation_factor_base_restart_limit(
        flint::Fmpz& out,
        const Order& order) noexcept;

bool next_relation_factor_base_bound_to_limit(
        flint::Fmpz& out,
        flint::FmpzConstRef current,
        flint::FmpzConstRef limit) noexcept;

bool next_relation_factor_base_bound(
        flint::Fmpz& out,
        flint::FmpzConstRef current,
        flint::FmpzConstRef limit) noexcept;

bool quadratic_prime_is_bad(flint::FmpzConstRef discriminant,
                            flint::FmpzConstRef rational_prime) noexcept;

bool quadratic_nth_suitable_ideal_bound(
        flint::Fmpz& out,
        flint::FmpzConstRef discriminant,
        slong count) noexcept;

bool quadratic_working_bound_floor(slong& out,
                                   flint::FmpzConstRef discriminant) noexcept;

// The reference's nthideal(N) for `order` of degree N (buch2.c
// 2.17.3:603-637), with its grouped in-place update, which is not in
// general the norm of the N-th smallest non-inert prime ideal; 1 when
// N = 1.  The proven factor-base plan uses the same computation.  `seed`,
// when given, is a decomposition cache of `order` (PrimeDecompositionCache)
// whose decomposed primes are read instead of factored again; the bound is
// the same with or without it.
bool nth_ideal_bound(flint::Fmpz& out,
                     const Order& order,
                     const DiagnosticsContext* diagnostics = nullptr,
                     const PrimeDecompositionCache* seed = nullptr) noexcept;

// The index [O_K : Z[theta]] of the equation order of a maximal `order`
// whose field has a monic integral defining polynomial f, from
// disc(f) = [O_K : Z[theta]]^2 disc(O_K) (Cohen, GTM 138, Proposition
// 4.4.4).  False, with `out` unchanged, when `order` is not maximal, f is
// not monic integral, disc(O_K) is unavailable or zero, or the quotient
// disc(f) / disc(O_K) is not a positive exact square
// (equation_order_index_from_discriminant_values).
bool equation_order_index_from_discriminants(flint::Fmpz& out,
                                             const Order& order) noexcept;

// The square root of polynomial_discriminant / field_discriminant when that
// quotient is exact, positive and a perfect square; false, with `out`
// unchanged, otherwise (including a zero field_discriminant).
bool equation_order_index_from_discriminant_values(
        flint::Fmpz& out,
        flint::FmpzConstRef polynomial_discriminant,
        flint::FmpzConstRef field_discriminant) noexcept;

// The equation-order index the prime-degree cache of nth_ideal_bound and
// the proven factor-base plan uses: equation_order_index_from_discriminants
// when it applies (checked against order_index by a debug assertion),
// otherwise order_index of Order::equation_order in `order`.  False when
// neither is available; the cache then decomposes every prime.
bool equation_order_index_for_prime_degrees(flint::Fmpz& out,
                                            const Order& order) noexcept;

// Route of nonindex_prime_residue_degrees: `automatic` is the production
// choice (word_size when p fits a word, otherwise generic); `word_size`
// is FLINT nmod_poly square-free and distinct-degree factorization (false
// when p does not fit a word); `generic` is fmpz_mod_poly_factor.
enum class NonindexResidueDegreeRoute { automatic, word_size, generic };

// The residue degrees, ascending with multiplicity, of the prime ideals
// above a prime p not dividing `equation_order_index` in a maximal `order`
// with a monic integral defining polynomial f, from the factorization of
// f modulo p (Dedekind-Kummer, Cohen, GTM 138, Theorem 4.8.13).  False,
// with `out` empty, when the route does not apply.  For tests comparing
// the routes.
bool nonindex_prime_residue_degrees(
        std::vector<slong>& out,
        const Order& order,
        flint::FmpzConstRef rational_prime,
        flint::FmpzConstRef equation_order_index,
        NonindexResidueDegreeRoute route) noexcept;

}  // namespace relation_search

// Test-only override for the structure-certificate switch of
// specialize_maximal_imaginary_quadratic_factor_base_plan: a positive value
// replaces kRelationModuleMaxColumns as the number of prime ideals up to the
// generation bound past which a `proven` imaginary quadratic plan keeps its
// compact base, so a test can take that route on a small field; zero means
// off.  Only detail::TestHookAccess (test/test_hook_access.hpp) can set it;
// production code only reads it.  Relaxed atomic so a reader on another
// thread never races with a test setting it.
class QuadraticStructureCertificateTestSeams {
public:
    static slong column_limit() noexcept {
        return column_limit_.load(std::memory_order_relaxed);
    }

private:
    friend class TestHookAccess;
    inline static std::atomic<slong> column_limit_{0};
};

// Test-only switches of the imaginary quadratic form route on fields whose
// backend kind is not quadratic (by_polynomial(x^2 + b x + c) other than
// x^2 - d with d squarefree).  force_generic makes
// maximal_imaginary_quadratic_form_order decline such a field, so it keeps
// the generic route (the route override of the field-family differential
// tests).  fail_at_run_time makes the form backend fail such a field after
// its eligibility test, so a test can observe the from-scratch fallback of
// compute_class_unit_transaction; fallbacks() counts those fallbacks.  Only
// detail::TestHookAccess sets or reads them; production code reads the
// switches and increments the counter with relaxed atomics, and no decision
// reads the counter.  A field of quadratic backend kind ignores them.
class ImaginaryQuadraticFormRouteTestSeams {
public:
    static bool force_generic() noexcept {
        return force_generic_.load(std::memory_order_relaxed);
    }
    static bool fail_at_run_time() noexcept {
        return fail_at_run_time_.load(std::memory_order_relaxed);
    }
    static void count_fallback() noexcept {
        fallbacks_.fetch_add(1, std::memory_order_relaxed);
    }

private:
    friend class TestHookAccess;
    inline static std::atomic<bool> force_generic_{false};
    inline static std::atomic<bool> fail_at_run_time_{false};
    inline static std::atomic<slong> fallbacks_{0};
};

// Test-only counters of the analytic-bound searches that stop doubling at the
// cap floor(4 log(|D|)^2) (the early return of compute_analytic_bound and
// compute_quadratic_analytic_bound), so a test can observe that the early
// return is taken.  Only detail::TestHookAccess reads or resets them;
// production code increments them with relaxed atomics and no decision
// reads them.
class AnalyticBoundCapSeams {
public:
    static void record(bool quadratic) noexcept {
        counts_[quadratic ? 1 : 0].fetch_add(1, std::memory_order_relaxed);
    }

private:
    friend class TestHookAccess;
    inline static std::atomic<slong> counts_[2]{};
};

}  // namespace silex::detail
