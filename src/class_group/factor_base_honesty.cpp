#include "factor_base_honesty_internal.hpp"

#include <silex/ideal_factorization.hpp>
#include <silex/lat.hpp>
#include <silex/order_element.hpp>
#include <silex/prime_ideal.hpp>

#include "class_group_internal.hpp"
#include "cyclotomic_galois_images_internal.hpp"
#include "factor_base_proof_targets_internal.hpp"
#include "ideal_lattice_reduction_internal.hpp"
#include "ideal_t2_enumeration_internal.hpp"
#include "relation_candidate_internal.hpp"
#include "relation_search_internal.hpp"
#include "../ideal/hnf_membership_internal.hpp"
#include "../ideal_factorization/ideal_factorization_internal.hpp"
#include "../prime_ideal/prime_ideal_internal.hpp"
#include "../zeta/zeta_internal.hpp"

#include <cstdio>
#include <utility>
#include <vector>

namespace silex::detail::relation_search {

// Stage-0 witness search effort.  The 50 random tries follow the reference
// buch2.c:be_honest (maxtry_HONEST); the T2 caps are the shared per-ideal
// enumeration caps of ideal_t2_enumeration_internal.hpp.
constexpr slong kFactorBaseHonestySearchRadius = 8;
constexpr slong kFactorBaseHonestyMaxTwists = 16;
constexpr slong kFactorBaseHonestyMaxRandomTries = 50;

namespace {

struct FactorBaseWitnessSearchEffort {
    slong stage = 0;
    slong radius = kFactorBaseHonestySearchRadius;
    slong max_twists = kFactorBaseHonestyMaxTwists;
    slong random_tries = kFactorBaseHonestyMaxRandomTries;
    slong factor_attempts = kMaxFactorAttempts;
    slong element_steps = kMaxElementSteps;
};

// Each escalation stage doubles every cap.  The element-step limit doubles
// with the factor-attempt cap rather than following kMaxElementSteps =
// 4 * kMaxFactorAttempts^2, which would quadruple it per stage; this keeps
// the growth of every cap linear in the stage multiplier and is deliberate.
FactorBaseWitnessSearchEffort factor_base_witness_search_effort(
        slong stage) noexcept {
    FactorBaseWitnessSearchEffort effort;
    effort.stage = stage;
    if (const slong cap = FactorBaseHonestyStepCapSeams::limit(); cap > 0) {
        effort.element_steps = cap;
    }
    for (slong i = 0; i < stage; ++i) {
        effort.radius *= 2;
        effort.max_twists *= 2;
        effort.random_tries *= 2;
        effort.factor_attempts *= 2;
        effort.element_steps *= 2;
    }
    return effort;
}

// Which per-ideal T2 cap stopped an exhausted direct witness search.
struct RequiredPrimeWitnessExhaustion {
    slong ideals = 0;
    slong factor_attempt_cap_hits = 0;
    slong element_step_cap_hits = 0;
};

bool full_factorization_has_principal_witness(
        const FactorBase& base,
        const PrimeIdeal& prime,
        const Ideal& principal) noexcept {
    const Order* order = base.parent();
    if (order == nullptr || !same_order_parent(prime.parent(), order) ||
        !same_order_parent(principal.parent(), order) ||
        base.contains(prime)) {
        return false;
    }

    IdealFactorization factorization(*order);
    PrimeIdeal factor(*order);
    if (!factorization.is_defined() || !factor.is_defined() ||
        !factorization.factor(principal)) {
        return false;
    }

    flint::Fmpz required_p;
    flint::Fmpz factor_p;
    if (!prime.rational_prime(flint::FmpzRef(required_p))) {
        return false;
    }
    slong prime_exponent = 0;
    for (slong i = 0; i < factorization.length(); ++i) {
        slong exponent = 0;
        if (!factorization.prime(factor, i) ||
            !factorization.exponent(exponent, i)) {
            return false;
        }
        // Matched as ideals, as base.contains matches below: the
        // factorization may record residue data other than the required
        // prime's for the same prime, which PrimeIdeal::equal tells apart.
        if (detail::PrimeIdealAccess::same_prime_ideal(factor,
                                                              prime)) {
            prime_exponent += exponent;
            continue;
        }
        if (base.contains(factor)) {
            continue;
        }
        // The one e = 1 ideal above a rational prime other than the
        // required prime's, lacking from the base, is discharged by the
        // principal ideal it divides (factor_base_proof_targets.cpp).
        bool admissible = false;
        if (exponent <= 0 ||
            !factor.rational_prime(flint::FmpzRef(factor_p)) ||
            !detail::required_prime_witness_admits_lacking_prime(
                    admissible, base, flint::FmpzConstRef(factor_p),
                    flint::FmpzConstRef(required_p)) ||
            !admissible) {
            return false;
        }
    }

    return prime_exponent == 1;
}

enum class RequiredPrimeWitnessSearchResult {
    found,
    exhausted,
    failed,
};

bool multiply_back_multiplier(
        Element& back_multiplier,
        const Element& factor) noexcept {
    const NumberField* field = back_multiplier.parent();
    if (field == nullptr || !factor.has_parent(*field)) {
        return false;
    }

    Element product(*field);
    if (!product.is_defined() ||
        !product.multiply(back_multiplier, factor)) {
        return false;
    }
    back_multiplier.swap(product);
    return true;
}

}  // namespace

bool factor_base_principal_witness(
        const FactorBase& base,
        const PrimeIdeal& prime,
        const OrderElement& generator,
        FactorBaseWitnessPredicate predicate,
        const DiagnosticsContext* diagnostics,
        FactorBaseWitnessAudit* audit) noexcept {
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                        "class_group.honesty_principal_witness");
    SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::class_group,
                        "class_group.honesty_principal_witness.entered");
    if (audit != nullptr) *audit = FactorBaseWitnessAudit{};
    const Order* order = base.parent();
    if (order == nullptr || !same_order_parent(generator.parent(), order) ||
        !same_order_parent(prime.parent(), order) || !prime.has_prime_data() ||
        base.contains(prime) || generator.equal_si(0)) return false;
    if (predicate == FactorBaseWitnessPredicate::selected) {
        predicate = FactorBaseWitnessPredicate::order_element_direct;
    }
    if (predicate == FactorBaseWitnessPredicate::order_element_direct) {
        // Source: buch2.c:divide_p_elt/can_factor account for the complete
        // norm using residue-degree-weighted prime valuations. Only evaluation
        // failure falls back; a completed negative classification is final.
        bool matches = false;
        if (detail::order_element_factor_over_base_with_required_prime(
                    matches, generator, base, prime, diagnostics)) {
            SILEX_PROFILE_EVENT(
                    diagnostics, DiagnosticsModule::class_group,
                    matches ? "class_group.honesty_principal_witness.direct_match"
                            : "class_group.honesty_principal_witness.direct_reject");
            return matches;
        }
    } else if (predicate != FactorBaseWitnessPredicate::full_factorization) {
        return false;
    }
    SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::class_group,
                        "class_group.honesty_principal_witness.reference_fallback");
    if (audit != nullptr) audit->used_reference = true;
    Ideal principal(*order);
    return principal.is_defined() && principal.set_principal(generator) &&
           full_factorization_has_principal_witness(base, prime, principal);
}

bool factor_base_scalar_witness(
        const FactorBase& base,
        const PrimeIdeal& prime,
        flint::FmpzConstRef scalar,
        FactorBaseWitnessPredicate predicate,
        const DiagnosticsContext* diagnostics,
        FactorBaseWitnessAudit* audit) noexcept {
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                        "class_group.honesty_scalar_witness");
    if (audit != nullptr) *audit = FactorBaseWitnessAudit{};
    const Order* order = base.parent();
    if (order == nullptr || order->parent() == nullptr ||
        !same_order_parent(prime.parent(), order) ||
        !prime.has_prime_data() || base.contains(prime) ||
        flint::fmpz_is_zero(scalar)) return false;

    if (predicate == FactorBaseWitnessPredicate::selected) {
        bool matches = false;
        if (detail::scalar_factor_over_base_with_required_prime(
                    matches, scalar, base, prime, diagnostics)) {
            if (audit != nullptr) audit->used_scalar_direct = true;
            return matches;
        }
        // A completed negative is final; only failed evaluations fall back.
        predicate = FactorBaseWitnessPredicate::order_element_direct;
    }
    // Keep the general representation boundary for reference and fallback.
    Element alpha(*order->parent());
    OrderElement generator(*order);
    return alpha.is_defined() && generator.is_defined() &&
           alpha.set_fmpz(scalar) && generator.set_element(alpha) &&
           factor_base_principal_witness(
                   base, prime, generator, predicate, diagnostics, audit);
}

bool factor_base_honesty_primitive_part(
        Ideal& ideal,
        Element& back_multiplier) noexcept {
    const Order* order = ideal.parent();
    const NumberField* field = order == nullptr ? nullptr : order->parent();
    const slong degree = order == nullptr ? 0 : order->degree();
    if (field == nullptr || degree <= 0 || !ideal.has_hnf() ||
        !back_multiplier.has_parent(*field)) {
        return false;
    }

    flint::FmpzMat hnf(degree, degree);
    if (!ideal.get_hnf(flint::FmpzMatRef(hnf))) {
        return false;
    }
    // The source column-HNF final diagonal maps to (0,0) under Silex's
    // row-HNF convention.
    if (flint::fmpz_is_one(flint::fmpz_mat_entry(
                flint::FmpzMatConstRef(hnf), 0, 0))) {
        return true;
    }

    flint::Fmpz content;
    flint::fmpz_zero(flint::FmpzRef(content));
    for (slong row = 0; row < degree; ++row) {
        for (slong column = 0; column < degree; ++column) {
            flint::fmpz_gcd(
                    flint::FmpzRef(content),
                    flint::FmpzConstRef(content),
                    flint::fmpz_mat_entry(
                            flint::FmpzMatConstRef(hnf), row, column));
        }
    }
    if (flint::fmpz_is_zero(flint::FmpzConstRef(content))) {
        return false;
    }
    if (flint::fmpz_is_one(flint::FmpzConstRef(content))) {
        return true;
    }

    ::fmpz_mat_scalar_divexact_fmpz(hnf.raw(), hnf.raw(), content.raw());
    Ideal primitive(*order);
    Element scalar(*field);
    if (!primitive.is_defined() || !scalar.is_defined() ||
        !primitive.set_hnf(flint::FmpzMatConstRef(hnf)) ||
        !scalar.set_fmpz(flint::FmpzConstRef(content)) ||
        !multiply_back_multiplier(back_multiplier, scalar)) {
        return false;
    }
    ideal.swap(primitive);
    return true;
}

bool factor_base_honesty_reduce_large_ideal(
        Ideal& ideal,
        Element& back_multiplier,
        slong precision,
        const DiagnosticsContext* diagnostics) noexcept {
    const Order* order = ideal.parent();
    const NumberField* field = order == nullptr ? nullptr : order->parent();
    const slong degree = order == nullptr ? 0 : order->degree();
    if (field == nullptr || degree <= 0 || precision <= 0 ||
        !ideal.has_hnf() || !back_multiplier.has_parent(*field)) {
        return false;
    }

    flint::FmpzMat hnf(degree, degree);
    if (!ideal.get_hnf(flint::FmpzMatRef(hnf))) {
        return false;
    }
    // The source column-HNF first diagonal maps to the final diagonal
    // entry under Silex's row-HNF convention.
    const flint::FmpzConstRef source_first_diagonal =
            flint::fmpz_mat_entry(flint::FmpzMatConstRef(hnf), degree - 1,
                                  degree - 1);
    if (::fmpz_bits(source_first_diagonal.raw()) <= 101) {
        return true;
    }

    Ideal reduced(*order);
    Element reduction_multiplier(*field);
    Element inverse_multiplier(*field);
    if (!reduced.is_defined() || !reduction_multiplier.is_defined() ||
        !inverse_multiplier.is_defined() ||
        !silex::detail::reduce_ideal_lattice(
                reduced, reduction_multiplier, ideal, precision,
                diagnostics) ||
        !inverse_multiplier.invert(reduction_multiplier) ||
        !multiply_back_multiplier(
                back_multiplier, inverse_multiplier)) {
        return false;
    }
    ideal.swap(reduced);
    return true;
}

bool required_prime_witness_prefilter_init_base(
        RequiredPrimeWitnessPrefilter& prefilter,
        const FactorBase& base,
        FactorBaseWitnessPredicate predicate) noexcept {
    prefilter.norm.ready = false;
    prefilter.norm.base_ready = false;
    prefilter.back_is_one = true;
    // As init_honesty_norm_prefilter: only where
    // factor_base_principal_witness takes the direct order-element test.
    if ((predicate != FactorBaseWitnessPredicate::selected &&
         predicate != FactorBaseWitnessPredicate::order_element_direct) ||
        !detail::required_prime_norm_prefilter_init_base(prefilter.norm,
                                                         base)) {
        return false;
    }
    const Order* order = base.parent();
    OrderElement one(*order);
    flint::FmpzMat coordinates(1, order->degree());
    if (!one.is_defined() || !one.one() ||
        !one.get_coordinates(flint::FmpzMatRef(coordinates))) {
        prefilter.norm.base_ready = false;
        return false;
    }
    prefilter.one_coordinates = std::move(coordinates);
    flint::fmpq_one(flint::FmpqRef(prefilter.back_norm));
    return true;
}

bool required_prime_witness_prefilter_set_required_prime(
        RequiredPrimeWitnessPrefilter& prefilter,
        const FactorBase& base,
        const PrimeIdeal& required_prime) noexcept {
    return detail::required_prime_norm_prefilter_set_required_prime(
            prefilter.norm, base, required_prime);
}

bool required_prime_witness_prefilter_set_back_multiplier(
        RequiredPrimeWitnessPrefilter& prefilter,
        const Element& back_multiplier) noexcept {
    prefilter.back_is_one = back_multiplier.equal_si(1);
    if (prefilter.back_is_one) {
        flint::fmpq_one(flint::FmpqRef(prefilter.back_norm));
        return true;
    }
    if (!back_multiplier.norm(flint::FmpqRef(prefilter.back_norm))) {
        // A zero norm makes rejects decline, so no stale norm is used.
        flint::fmpq_zero(flint::FmpqRef(prefilter.back_norm));
        return false;
    }
    return true;
}

bool required_prime_witness_prefilter_is_scalar(
        bool& scalar,
        RequiredPrimeWitnessPrefilter& prefilter,
        flint::FmpzMatConstRef coordinates) noexcept {
    scalar = false;
    const slong n = prefilter.norm.degree;
    const fmpz_mat_struct* a = coordinates.raw();
    const fmpz_mat_struct* c = prefilter.one_coordinates.raw();
    if (!prefilter.norm.base_ready || n <= 0 || ::fmpz_mat_nrows(a) != 1 ||
        ::fmpz_mat_ncols(a) != n || ::fmpz_mat_nrows(c) != 1 ||
        ::fmpz_mat_ncols(c) != n) {
        return false;
    }
    // The order basis is a Q-basis of the field and c, the coordinates of
    // 1, is nonzero, so x = sum a_i w_i lies in Q = Q * 1 exactly when a is
    // a rational multiple of c: a_i c_k = a_k c_i for every i, at one k with
    // c_k != 0 (then a = (a_k / c_k) c).  The zero row counts as scalar, as
    // element_is_scalar_rational counts the zero element.
    slong k = 0;
    while (k < n && ::fmpz_is_zero(fmpz_mat_entry(c, 0, k)) != 0) {
        ++k;
    }
    if (k == n) {
        return false;
    }
    const fmpz* a_k = fmpz_mat_entry(a, 0, k);
    const fmpz* c_k = fmpz_mat_entry(c, 0, k);
    fmpz* minor = prefilter.scratch.raw();
    for (slong i = 0; i < n; ++i) {
        if (i == k) {
            continue;
        }
        ::fmpz_mul(minor, fmpz_mat_entry(a, 0, i), c_k);
        ::fmpz_submul(minor, a_k, fmpz_mat_entry(c, 0, i));
        if (::fmpz_is_zero(minor) == 0) {
            return true;
        }
    }
    scalar = true;
    return true;
}

bool required_prime_witness_prefilter_rejects(
        bool& rejected,
        RequiredPrimeWitnessPrefilter& prefilter,
        flint::FmpzMatConstRef coordinates) noexcept {
    rejected = false;
    if (!prefilter.norm.ready) {
        return false;
    }
    if (prefilter.back_is_one) {
        return detail::required_prime_norm_prefilter_rejects(
                rejected, prefilter.norm, coordinates);
    }
    const fmpz* numerator = fmpq_numref(prefilter.back_norm.raw());
    const fmpz* denominator = fmpq_denref(prefilter.back_norm.raw());
    fmpz* norm = prefilter.candidate_norm.raw();
    if (::fmpz_is_zero(numerator) != 0 ||
        !detail::required_prime_norm_prefilter_norm(
                flint::FmpzRef(prefilter.candidate_norm), prefilter.norm,
                coordinates)) {
        return false;
    }
    // N(back_multiplier * x) = N(back_multiplier) N(x); an integral
    // candidate has an integer norm, and any other is left to the unchanged
    // path.
    ::fmpz_mul(norm, norm, numerator);
    if (::fmpz_divisible(norm, denominator) == 0) {
        return false;
    }
    ::fmpz_divexact(norm, norm, denominator);
    return detail::required_prime_norm_prefilter_rejects_norm(
            rejected, prefilter.norm,
            flint::FmpzConstRef(prefilter.candidate_norm));
}

namespace {

// Galois-conjugate reuse of the reduced T2 basis in the honesty scan.
//
// On a field defined by exactly Phi_n or psi_n (abelian over Q), the
// automorphisms sigma_k come with their exact integral image matrices M_k on
// the order basis (prepare_cyclotomic_galois_images; the sources and checks
// are recorded in cyclotomic_galois_images_internal.hpp).  Gal(K/Q) permutes
// the primes above p transitively (Neukirch, Algebraic Number Theory,
// Proposition I.9.1), so the scan's targets above one p are, apart from the
// first, images sigma_k(P) of the first target P.  T2 is invariant under
// every automorphism: T2(sigma(x)) = sum over the embeddings tau of
// |tau(sigma(x))|^2, and tau o sigma runs over the embeddings as tau does
// (the weighted Minkowski rows give T2 as the sum over all n embeddings).
// So when the rows of B are a reduced basis of P in order coordinates, the
// rows of B * M_k are a basis of sigma_k(P) with the same exact T2 Gram
// matrix, hence the same LLL bounds and the same quadratic-form data, and
// the enumeration of the stored data over B * M_k visits sigma_k of the
// candidates of P in the same order.  A target Q = sigma_k(P) is enumerated from that image instead of
// its own T2 setup (HNF embedding rows, rounding, certified LLL).
//
// Which k: a separator beta is a row of B lying in no other prime above p.
// sigma_k permutes the primes above p, so sigma_k(beta) lies in Q exactly
// when Q = sigma_k(P); the first k whose image of beta passes the exact HNF
// membership test of Q is used.  When no row of B is a separator, or no k
// is found, the target takes its own setup.
//
// Every candidate is still classified exactly by factor_base_principal_
// witness, as on the target's own setup, so the reuse changes only the
// candidate order, never what certifies a witness; exhaustion is never a
// claim.  When the image enumeration finds no witness, the target's own
// setup runs as before, with the counts, the prefilter rejections and the
// step-cap seam recording only the later enumerations (the pattern of the
// double-row and exact-quadratic retries below).  So every target that the
// own setup witnesses is still witnessed.  The reuse runs only at stage 0 of
// the direct T2 route, for the target's own ideal (no twist), with the
// T2DoubleRowsTestSeams off, and not on degree-2 orders (no images there).
// Silex's own choice; the source honesty check (buch2.c:be_honest) builds
// every target's reduction itself.
struct ConjugateT2Basis {
    detail::CyclotomicGaloisImages images;
    bool images_prepared = false;
    // The rational prime's source: the first T2 setup of the first target's
    // own ideal, its index in the decomposition, and a separator (1 x n).
    bool has_source = false;
    slong source_index = -1;
    slong factor_attempts = 0;
    FiniteIdealT2EnumerationData source;
    flint::FmpzMat separator{0, 0};
    std::vector<flint::FmpzMat> separator_images;
    std::vector<char> separator_image_ready;
    // Set by the caller for the current target: request a capture of its
    // first setup (no source yet), or the automorphism index whose image of
    // the source it is (-1: none).
    bool capture = false;
    bool captured = false;
    slong image_index = -1;
    // Outcome of the current target's image enumeration.
    bool reused = false;
    bool fell_back = false;

    void reset_prime() noexcept {
        has_source = false;
        source_index = -1;
        factor_attempts = 0;
        source = FiniteIdealT2EnumerationData{};
        separator = flint::FmpzMat(0, 0);
        separator_images.clear();
        separator_image_ready.clear();
        reset_target();
    }
    void reset_target() noexcept {
        capture = false;
        captured = false;
        image_index = -1;
        reused = false;
        fell_back = false;
    }
};

// Reads the HNF of `prime` into `hnf` and checks the upper triangular
// full-rank shape the membership test needs; false leaves the reuse off.
bool conjugate_t2_prime_hnf(flint::FmpzMat& hnf,
                            const PrimeIdeal& prime,
                            slong degree) noexcept {
    const Ideal& ideal = detail::PrimeIdealAccess::ideal(prime);
    if (!ideal.has_hnf()) {
        return false;
    }
    hnf = flint::FmpzMat(degree, degree);
    return ideal.get_hnf(flint::FmpzMatRef(hnf)) &&
           detail::is_full_rank_upper_triangular(hnf.raw());
}

// After the capture of the source's T2 setup: picks a separator, a row of
// the reduced basis in no other prime of `primes` (it lies in the source
// prime, whose lattice the basis spans).  Leaves has_source false when the
// HNF of some prime is unavailable or no row separates.
void conjugate_t2_finish_source(ConjugateT2Basis& conjugate,
                                const PrimeIdealList& primes,
                                slong source_index,
                                slong degree) noexcept {
    conjugate.has_source = false;
    const flint::FmpzMat& basis = conjugate.source.basis;
    if (fmpz_mat_nrows(basis.raw()) != degree ||
        fmpz_mat_ncols(basis.raw()) != degree) {
        return;
    }
    std::vector<flint::FmpzMat> others;
    for (slong index = 0; index < primes.size(); ++index) {
        if (index == source_index) {
            continue;
        }
        const PrimeIdeal* other = primes.at(index);
        flint::FmpzMat hnf(0, 0);
        if (other == nullptr ||
            !conjugate_t2_prime_hnf(hnf, *other, degree)) {
            return;
        }
        others.push_back(std::move(hnf));
    }
    for (slong row = 0; row < degree; ++row) {
        const fmpz* coordinates = fmpz_mat_row(basis.raw(), row);
        bool separates = true;
        for (const flint::FmpzMat& hnf : others) {
            if (detail::triangular_basis_contains_row(hnf.raw(),
                                                      coordinates)) {
                separates = false;
                break;
            }
        }
        if (!separates) {
            continue;
        }
        conjugate.separator = flint::FmpzMat(1, degree);
        for (slong column = 0; column < degree; ++column) {
            fmpz_set(fmpz_mat_entry(conjugate.separator.raw(), 0, column),
                     coordinates + column);
        }
        const std::size_t count = conjugate.images.image_matrices.size();
        conjugate.separator_images.clear();
        for (std::size_t slot = 0; slot < count; ++slot) {
            conjugate.separator_images.push_back(flint::FmpzMat(0, 0));
        }
        conjugate.separator_image_ready.assign(count, 0);
        conjugate.source_index = source_index;
        conjugate.has_source = true;
        return;
    }
}

// Sets `index` to the first automorphism sigma_k with sigma_k(source) =
// `target` (see ConjugateT2Basis), or to -1 when none is found.
bool conjugate_t2_image_index(slong& index,
                              ConjugateT2Basis& conjugate,
                              const PrimeIdeal& target,
                              slong degree) noexcept {
    index = -1;
    flint::FmpzMat hnf(0, 0);
    if (!conjugate.has_source ||
        !conjugate_t2_prime_hnf(hnf, target, degree)) {
        return true;
    }
    const slong count =
            static_cast<slong>(conjugate.images.image_matrices.size());
    for (slong k = 0; k < count; ++k) {
        const std::size_t slot = static_cast<std::size_t>(k);
        if (conjugate.separator_image_ready[slot] == 0) {
            if (!detail::cyclotomic_galois_image_coordinates(
                        conjugate.separator_images[slot], conjugate.images, k,
                        flint::FmpzMatConstRef(conjugate.separator))) {
                return false;
            }
            conjugate.separator_image_ready[slot] = 1;
        }
        if (detail::triangular_basis_contains_row(
                    hnf.raw(),
                    fmpz_mat_row(conjugate.separator_images[slot].raw(), 0))) {
            index = k;
            return true;
        }
    }
    return true;
}

#if defined(SILEX_ENABLE_DEBUG_CHECKS) && SILEX_ENABLE_DEBUG_CHECKS
// Every row of the image basis lies in the target ideal (with the equal
// norms of conjugate primes, the image lattice is the target's).
bool conjugate_t2_basis_in_ideal(flint::FmpzMatConstRef basis,
                                 const Ideal& ideal) noexcept {
    const slong degree = fmpz_mat_nrows(basis.raw());
    flint::FmpzMat hnf(degree, degree);
    if (!ideal.get_hnf(flint::FmpzMatRef(hnf)) ||
        !detail::is_full_rank_upper_triangular(hnf.raw())) {
        return false;
    }
    for (slong row = 0; row < degree; ++row) {
        if (!detail::triangular_basis_contains_row(
                    hnf.raw(), fmpz_mat_row(basis.raw(), row))) {
            return false;
        }
    }
    return true;
}
#endif

#if defined(SILEX_ENABLE_DEBUG_CHECKS) && SILEX_ENABLE_DEBUG_CHECKS
// The direct classification of a T2 candidate the prefilter rejected: a
// completed non-match by the norm cofactor.
bool t2_prefilter_reject_agrees_with_direct(
        const FactorBase& base,
        const PrimeIdeal& required_prime,
        flint::FmpzMatConstRef coordinates,
        const Element& back_multiplier) noexcept {
    const Order* order = base.parent();
    OrderElement current(*order);
    OrderElement candidate(*order);
    Element element(*order->parent());
    Element product(*order->parent());
    bool matches = true;
    detail::RequiredPrimeDirectAudit audit;
    return current.is_defined() && candidate.is_defined() &&
           element.is_defined() && product.is_defined() &&
           current.set_coordinates(coordinates) &&
           current.get_element(element) &&
           product.multiply(back_multiplier, element) &&
           candidate.set_element(product) &&
           detail::order_element_factor_over_base_with_required_prime(
                   matches, candidate, base, required_prime, nullptr,
                   &audit) &&
           !matches && audit.rejected_by_cofactor;
}
#endif

// Enumerates the candidates of one ideal from its T2 setup.  Counts into
// `exhaustion` and the prefilter's rejected_count; the caller decides which
// enumeration's counts stand.
RequiredPrimeWitnessSearchResult enumerate_required_prime_witness_candidates(
        const FactorBase& base,
        const PrimeIdeal& required_prime,
        const Element& back_multiplier,
        const FiniteIdealT2EnumerationData& t2_context,
        const FactorBaseWitnessSearchEffort& effort,
        RequiredPrimeWitnessExhaustion& exhaustion,
        FactorBaseWitnessPredicate predicate,
        RequiredPrimeWitnessPrefilter* prefilter,
        const DiagnosticsContext* diagnostics) noexcept {
    const Order* order = base.parent();
    const NumberField* field = order->parent();
    FiniteQuadraticFormEnumerationContext enumeration;
    bool skip_first_scalar = false;
    if (!enumeration.reset(t2_context.quadratic_form_data, order->degree()) ||
        !reduced_basis_first_row_is_scalar_rational(
                skip_first_scalar, *order,
                flint::FmpzMatConstRef(t2_context.basis)) ||
        !enumeration.start(t2_context.initial_bound_value,
                           effort.element_steps, skip_first_scalar)) {
        return RequiredPrimeWitnessSearchResult::failed;
    }

    flint::FmpzMat coefficients(1, order->degree());
    flint::FmpzMat coordinates(1, order->degree());
    OrderElement order_element(*order);
    Element current_element(*field);
    Element original_element(*field);
    if (!order_element.is_defined() || !current_element.is_defined() ||
        !original_element.is_defined()) {
        return RequiredPrimeWitnessSearchResult::failed;
    }

    // Ready only for the direct predicates and a readable back multiplier;
    // see RequiredPrimeWitnessPrefilter for why its decisions are the
    // unchanged path's.
    const bool use_prefilter =
            prefilter != nullptr && prefilter->norm.ready &&
            required_prime_witness_prefilter_set_back_multiplier(
                    *prefilter, back_multiplier);

    ++exhaustion.ideals;
    slong factor_attempts = 0;
    while (enumeration.next()) {
        SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                            "class_group.honesty_enumerate_candidate");
        if (!enumeration.current_row(flint::FmpzMatRef(coefficients))) {
            return RequiredPrimeWitnessSearchResult::failed;
        }
        if (!fmpz_mat_single_row_is_primitive(
                    flint::FmpzMatConstRef(coefficients))) {
            continue;
        }

        coordinates_from_lattice_combination(
                coordinates, flint::FmpzMatConstRef(coefficients),
                flint::FmpzMatConstRef(t2_context.basis));
        bool scalar = false;
        bool built = false;
        if (!use_prefilter ||
            !required_prime_witness_prefilter_is_scalar(
                    scalar, *prefilter, flint::FmpzMatConstRef(coordinates))) {
            if (!order_element.set_coordinates(
                        flint::FmpzMatConstRef(coordinates)) ||
                !order_element.get_element(current_element) ||
                !element_is_scalar_rational(scalar, current_element)) {
                return RequiredPrimeWitnessSearchResult::failed;
            }
            built = true;
        }
        if (scalar) {
            continue;
        }
        if (factor_attempts >= effort.factor_attempts) {
            ++exhaustion.factor_attempt_cap_hits;
            return RequiredPrimeWitnessSearchResult::exhausted;
        }
        ++factor_attempts;

        // The direct test would reject this candidate by its norm cofactor:
        // a counted attempt and no witness, decided before building it.
        bool rejected = false;
        if (use_prefilter &&
            required_prime_witness_prefilter_rejects(
                    rejected, *prefilter,
                    flint::FmpzMatConstRef(coordinates)) &&
            rejected) {
            ++prefilter->rejected_count;
            SILEX_PROFILE_EVENT(
                    diagnostics, DiagnosticsModule::class_group,
                    "class_group.honesty_enumerate_witness.norm_prefilter_reject");
            SILEX_DEBUG_CHECK(
                    diagnostics, DiagnosticsModule::class_group,
                    DebugLevel::expensive,
                    "T2 honesty norm prefilter rejection matches the direct test",
                    t2_prefilter_reject_agrees_with_direct(
                            base, required_prime,
                            flint::FmpzMatConstRef(coordinates),
                            back_multiplier));
            continue;
        }
        if (!built &&
            (!order_element.set_coordinates(
                     flint::FmpzMatConstRef(coordinates)) ||
             !order_element.get_element(current_element))) {
            return RequiredPrimeWitnessSearchResult::failed;
        }

        if (!original_element.multiply(back_multiplier, current_element) ||
            !order_element.set_element(original_element)) {
            return RequiredPrimeWitnessSearchResult::failed;
        }
        SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                            "class_group.honesty_factor_over_base_required_prime");
        // Classify the candidate as the scalar/lattice search does: a direct
        // evaluation error falls back to the full factorization, and a
        // failed classification is no witness, not a failed search.
        if (factor_base_principal_witness(base, required_prime, order_element,
                                          predicate, diagnostics)) {
            // The reference classification of every accepted witness,
            // whichever T2 setup ordered the candidates.
            SILEX_DEBUG_CHECK(
                    diagnostics, DiagnosticsModule::class_group,
                    DebugLevel::expensive,
                    "T2 honesty witness passes the full-factorization test",
                    factor_base_principal_witness(
                            base, required_prime, order_element,
                            FactorBaseWitnessPredicate::full_factorization,
                            nullptr));
            return RequiredPrimeWitnessSearchResult::found;
        }
    }

    if (enumeration.element_step_limit_reached()) {
        ++exhaustion.element_step_cap_hits;
    }
    return RequiredPrimeWitnessSearchResult::exhausted;
}

RequiredPrimeWitnessSearchResult enumerate_required_prime_witness(
        const FactorBase& base,
        const PrimeIdeal& required_prime,
        const Ideal& ideal,
        const Element& back_multiplier,
        const FactorBaseWitnessSearchEffort& effort,
        RequiredPrimeWitnessExhaustion& exhaustion,
        detail::OrderMinkowskiEmbeddingCache* embedding_cache,
        FactorBaseWitnessPredicate predicate,
        RequiredPrimeWitnessPrefilter* prefilter,
        ConjugateT2Basis* conjugate,
        const DiagnosticsContext* diagnostics) noexcept {
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                        "class_group.honesty_enumerate_witness");
    const Order* order = base.parent();
    const NumberField* field = order == nullptr ? nullptr : order->parent();
    if (field == nullptr || !same_order_parent(required_prime.parent(), order) ||
        !same_order_parent(ideal.parent(), order) || !ideal.has_hnf() ||
        !back_multiplier.has_parent(*field) || base.contains(required_prime)) {
        return RequiredPrimeWitnessSearchResult::failed;
    }

    // On a degree-2 order the setup first forms the exact Gauss-reduced T2
    // form (T2EnumerationGram::exact_quadratic).  When the enumeration of
    // that data finds no witness, the ideal is enumerated again from the
    // setup below, so every ideal for which that setup gives a witness still
    // gives one; the counts and the step-cap seam then record only the later
    // enumerations, as if the exact one had not run.
    //
    // The setup forms the reduced rows and Gram in double
    // (T2EnumerationGram::double_rows), with its own fallback to the Arb
    // setup.  When the enumeration of double-row data finds no witness, the
    // ideal is enumerated again from the Arb setup, so every ideal for which
    // the Arb setup gives a witness still gives one.  The counts, the
    // rounding-scale hint and the step-cap seam then record the Arb
    // enumeration only, as if the double-row one had not run.  Exhaustion is
    // never a claim: every witness is verified exactly.
    const T2DoubleRowsTestSeams::Mode seam_mode = T2DoubleRowsTestSeams::mode();
    const bool arb_only = seam_mode == T2DoubleRowsTestSeams::Mode::arb_only;
    const bool exact_quadratic =
            order->degree() == 2 &&
            (seam_mode == T2DoubleRowsTestSeams::Mode::off ||
             seam_mode ==
                     T2DoubleRowsTestSeams::Mode::exact_quadratic_exhausted);
    const bool hint_order_cached =
            embedding_cache != nullptr && embedding_cache->has_order &&
            embedding_cache->order.has_same_data(*order);
    const slong hint_before =
            embedding_cache != nullptr ? embedding_cache->t2_rounding_scale_hint
                                       : 0;
    const RequiredPrimeWitnessExhaustion exhaustion_before = exhaustion;
    const slong rejected_before =
            prefilter != nullptr ? prefilter->rejected_count : 0;

    // The Galois image of a conjugate target's reduced basis (see
    // ConjugateT2Basis).  When it finds no witness, the counts are reset and
    // the target's own setup below runs as if the image had not.
    const bool conjugate_ready =
            conjugate != nullptr &&
            seam_mode == T2DoubleRowsTestSeams::Mode::off &&
            order->degree() > 2;
    if (conjugate_ready && conjugate->has_source &&
        conjugate->image_index >= 0 &&
        conjugate->factor_attempts == effort.factor_attempts) {
        FiniteIdealT2EnumerationData image;
        {
            SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                                "class_group.honesty_conjugate_t2_basis");
            if (!detail::cyclotomic_galois_image_coordinates(
                        image.basis, conjugate->images,
                        conjugate->image_index,
                        flint::FmpzMatConstRef(conjugate->source.basis))) {
                return RequiredPrimeWitnessSearchResult::failed;
            }
        }
        SILEX_DEBUG_CHECK(
                diagnostics, DiagnosticsModule::class_group,
                DebugLevel::expensive,
                "Galois image of the conjugate T2 basis lies in the target",
                conjugate_t2_basis_in_ideal(
                        flint::FmpzMatConstRef(image.basis), ideal));
        image.quadratic_form_data = conjugate->source.quadratic_form_data;
        image.initial_bound_value = conjugate->source.initial_bound_value;
        image.rounding_scale = conjugate->source.rounding_scale;
        const RequiredPrimeWitnessSearchResult image_result =
                enumerate_required_prime_witness_candidates(
                        base, required_prime, back_multiplier, image, effort,
                        exhaustion, predicate, prefilter, diagnostics);
        if (image_result == RequiredPrimeWitnessSearchResult::failed) {
            return image_result;
        }
        if (image_result == RequiredPrimeWitnessSearchResult::found) {
            conjugate->reused = true;
            if (exhaustion.element_step_cap_hits >
                exhaustion_before.element_step_cap_hits) {
                FactorBaseHonestyStepCapSeams::record_hit();
            }
            return image_result;
        }
        SILEX_PROFILE_EVENT(
                diagnostics, DiagnosticsModule::class_group,
                "class_group.honesty_enumerate_witness.conjugate_t2_fallback");
        conjugate->fell_back = true;
        exhaustion = exhaustion_before;
        if (prefilter != nullptr) {
            prefilter->rejected_count = rejected_before;
        }
    }

    FiniteIdealT2EnumerationData t2_context;
    {
        SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                            "class_group.honesty_t2_enumeration_data");
        // The proof route starts at the source's class-group proof
        // precision (kT2EnumerationProofInitialPrecision); relation search
        // keeps its own start.  It also requires the accepted basis to
        // reproduce d (T2BasisAcceptance::lll_bounds_and_determinant), so a
        // coarse rounding that meets only the loose LLL bounds is reduced
        // again from a finer scale; relation search keeps lll_bounds.
        if (!build_finite_ideal_t2_enumeration_data_with_retry(
                    t2_context, ideal, diagnostics, embedding_cache,
                    effort.factor_attempts,
                    kT2EnumerationProofInitialPrecision,
                    exact_quadratic ? T2EnumerationGram::exact_quadratic
                    : arb_only      ? T2EnumerationGram::arb
                                    : T2EnumerationGram::double_rows,
                    T2BasisAcceptance::lll_bounds_and_determinant)) {
            return RequiredPrimeWitnessSearchResult::failed;
        }
    }
    if (conjugate_ready && conjugate->capture && !conjugate->has_source &&
        !t2_context.exact_quadratic) {
        conjugate->source.basis =
                flint::FmpzMat(fmpz_mat_nrows(t2_context.basis.raw()),
                               fmpz_mat_ncols(t2_context.basis.raw()));
        flint::fmpz_mat_set(flint::FmpzMatRef(conjugate->source.basis),
                            flint::FmpzMatConstRef(t2_context.basis));
        conjugate->source.quadratic_form_data =
                t2_context.quadratic_form_data;
        conjugate->source.initial_bound_value = t2_context.initial_bound_value;
        conjugate->source.rounding_scale = t2_context.rounding_scale;
        conjugate->factor_attempts = effort.factor_attempts;
        conjugate->captured = true;
    }
    RequiredPrimeWitnessSearchResult result =
            enumerate_required_prime_witness_candidates(
                    base, required_prime, back_multiplier, t2_context, effort,
                    exhaustion, predicate, prefilter, diagnostics);
    if (t2_context.exact_quadratic &&
        (result != RequiredPrimeWitnessSearchResult::found ||
         seam_mode == T2DoubleRowsTestSeams::Mode::exact_quadratic_exhausted)) {
        // The exact setup does not read or set the rounding-scale hint.
        SILEX_PROFILE_EVENT(
                diagnostics, DiagnosticsModule::class_group,
                "class_group.honesty_enumerate_witness.exact_quadratic_retry");
        exhaustion = exhaustion_before;
        if (prefilter != nullptr) {
            prefilter->rejected_count = rejected_before;
        }
        {
            SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                                "class_group.honesty_t2_enumeration_data");
            if (!build_finite_ideal_t2_enumeration_data_with_retry(
                        t2_context, ideal, diagnostics, embedding_cache,
                        effort.factor_attempts,
                        kT2EnumerationProofInitialPrecision,
                        T2EnumerationGram::double_rows,
                        T2BasisAcceptance::lll_bounds_and_determinant)) {
                return RequiredPrimeWitnessSearchResult::failed;
            }
        }
        result = enumerate_required_prime_witness_candidates(
                base, required_prime, back_multiplier, t2_context, effort,
                exhaustion, predicate, prefilter, diagnostics);
    }
    if (t2_context.double_rows &&
        (result != RequiredPrimeWitnessSearchResult::found ||
         T2DoubleRowsTestSeams::mode() ==
                 T2DoubleRowsTestSeams::Mode::exhausted)) {
        SILEX_PROFILE_EVENT(
                diagnostics, DiagnosticsModule::class_group,
                "class_group.honesty_enumerate_witness.double_rows_arb_retry");
        exhaustion = exhaustion_before;
        if (prefilter != nullptr) {
            prefilter->rejected_count = rejected_before;
        }
        if (embedding_cache != nullptr) {
            embedding_cache->t2_rounding_scale_hint =
                    hint_order_cached ? hint_before : 0;
        }
        {
            SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                                "class_group.honesty_t2_enumeration_data");
            if (!build_finite_ideal_t2_enumeration_data_with_retry(
                        t2_context, ideal, diagnostics, embedding_cache,
                        effort.factor_attempts,
                        kT2EnumerationProofInitialPrecision,
                        T2EnumerationGram::arb,
                        T2BasisAcceptance::lll_bounds_and_determinant)) {
                return RequiredPrimeWitnessSearchResult::failed;
            }
        }
        result = enumerate_required_prime_witness_candidates(
                base, required_prime, back_multiplier, t2_context, effort,
                exhaustion, predicate, prefilter, diagnostics);
    }
    if (exhaustion.element_step_cap_hits >
        exhaustion_before.element_step_cap_hits) {
        FactorBaseHonestyStepCapSeams::record_hit();
    }
    return result;
}

RequiredPrimeWitnessSearchResult find_required_prime_witness(
        const FactorBase& base,
        const PrimeIdeal& required_prime,
        const SubfactorBaseSchedule* subfactor_base_schedule,
        ulong& random_state,
        slong ideal_reduction_precision,
        const FactorBaseWitnessSearchEffort& effort,
        RequiredPrimeWitnessExhaustion& exhaustion,
        detail::OrderMinkowskiEmbeddingCache* embedding_cache,
        FactorBaseWitnessPredicate predicate,
        RequiredPrimeWitnessPrefilter* prefilter,
        ConjugateT2Basis* conjugate,
        const DiagnosticsContext* diagnostics) noexcept {
    const Order* order = base.parent();
    const NumberField* field = order == nullptr ? nullptr : order->parent();
    if (field == nullptr || ideal_reduction_precision <= 0 ||
        !same_order_parent(required_prime.parent(), order) ||
        base.contains(required_prime)) {
        return RequiredPrimeWitnessSearchResult::failed;
    }

    Ideal required_ideal(*order);
    Ideal current(*order);
    Ideal twist_ideal(*order);
    Ideal product(*order);
    PrimeIdeal twist_prime(*order);
    Element back_multiplier(*field);
    if (!required_ideal.is_defined() || !current.is_defined() ||
        !twist_ideal.is_defined() || !product.is_defined() ||
        !twist_prime.is_defined() || !back_multiplier.is_defined() ||
        !required_prime.get_ideal(required_ideal) ||
        !current.set(required_ideal) || !back_multiplier.one()) {
        return RequiredPrimeWitnessSearchResult::failed;
    }

    // Only the required prime's own ideal (no twist) may reuse or provide a
    // conjugate T2 basis.
    RequiredPrimeWitnessSearchResult result = enumerate_required_prime_witness(
            base, required_prime, current, back_multiplier, effort,
            exhaustion, embedding_cache, predicate, prefilter, conjugate,
            diagnostics);
    if (result != RequiredPrimeWitnessSearchResult::exhausted ||
        subfactor_base_schedule == nullptr) {
        return result;
    }

    // Reset to the required prime before each bounded random
    // subfactor-base twist.
    for (slong trial = 0; trial < effort.random_tries; ++trial) {
        SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                            "class_group.honesty_random_twist");
        if (!current.set(required_ideal) || !back_multiplier.one()) {
            return RequiredPrimeWitnessSearchResult::failed;
        }

        for (slong index : subfactor_base_schedule->subfactor_base) {
            // As in the scalar/lattice random search, a schedule entry
            // outside the base ends the twists without a witness.
            if (subfactor_base_index_is_excluded(
                        *subfactor_base_schedule, index) ||
                index >= base.length()) {
                return RequiredPrimeWitnessSearchResult::exhausted;
            }
            const slong exponent = static_cast<slong>(
                    next_relation_random_exponent(random_state));
            if (exponent == 0) {
                continue;
            }
            if (!base.prime(twist_prime, index) ||
                !twist_prime.get_ideal(twist_ideal)) {
                return RequiredPrimeWitnessSearchResult::failed;
            }
            for (slong power = 0; power < exponent; ++power) {
                if (!product.multiply(current, twist_ideal)) {
                    return RequiredPrimeWitnessSearchResult::failed;
                }
                current.swap(product);
            }
        }

        if (!factor_base_honesty_primitive_part(current, back_multiplier) ||
            !factor_base_honesty_reduce_large_ideal(
                    current, back_multiplier, ideal_reduction_precision,
                    diagnostics)) {
            return RequiredPrimeWitnessSearchResult::failed;
        }
        result = enumerate_required_prime_witness(
                base, required_prime, current, back_multiplier, effort,
                exhaustion, embedding_cache, predicate, prefilter, nullptr,
                diagnostics);
        if (result != RequiredPrimeWitnessSearchResult::exhausted) {
            return result;
        }
    }

    return RequiredPrimeWitnessSearchResult::exhausted;
}

struct PrimeReductionVisitContext {
    const FactorBase* base = nullptr;
    const PrimeIdeal* prime = nullptr;
    const Order* order = nullptr;
    flint::FmpzMat* basis = nullptr;
    // Per-search scratch reused by every candidate: the 1 x n coordinate row
    // and the order element. Each candidate overwrites both completely
    // (coordinates_from_lattice_combination zeroes the row and
    // OrderElement::set_coordinates replaces value and coordinates), so no
    // state carries from one candidate to the next.
    flint::FmpzMat* coordinates = nullptr;
    OrderElement* order_element = nullptr;
    const DiagnosticsContext* diagnostics = nullptr;
    FactorBaseWitnessPredicate predicate = FactorBaseWitnessPredicate::selected;
    // Ready only for the direct predicate; see visit_prime_reduction_candidate.
    detail::RequiredPrimeNormPrefilter* norm_prefilter = nullptr;
    bool found = false;
    bool failed = false;
};

#if defined(SILEX_ENABLE_DEBUG_CHECKS) && SILEX_ENABLE_DEBUG_CHECKS
// The direct classification of a candidate the norm prefilter rejected:
// a completed non-match by the norm cofactor.
bool norm_prefilter_reject_agrees_with_direct(
        const PrimeReductionVisitContext& visit,
        flint::FmpzMatConstRef coordinates) noexcept {
    OrderElement element(*visit.order);
    bool matches = true;
    detail::RequiredPrimeDirectAudit audit;
    return element.is_defined() && element.set_coordinates(coordinates) &&
           detail::order_element_factor_over_base_with_required_prime(
                   matches, element, *visit.base, *visit.prime, nullptr,
                   &audit) &&
           !matches && audit.rejected_by_cofactor;
}
#endif

int visit_prime_reduction_candidate(const fmpz_mat_t coefficients, void* user) {
    PrimeReductionVisitContext* visit =
            static_cast<PrimeReductionVisitContext*>(user);
    if (visit == nullptr || visit->base == nullptr ||
        visit->prime == nullptr || visit->order == nullptr ||
        visit->basis == nullptr || visit->coordinates == nullptr ||
        visit->order_element == nullptr || visit->found || visit->failed) {
        return 0;
    }

    flint::FmpzMat& coordinates = *visit->coordinates;
    coordinates_from_lattice_combination(
            coordinates, flint::FmpzMatConstRef(coefficients),
            flint::FmpzMatConstRef(*visit->basis));

    // The direct predicate rejects an element whose norm is not smooth over
    // the factor-base and required rational primes (buch2.c:can_factor).
    // Decide that from the coordinates before building the element; every
    // other candidate takes the unchanged path below.
    if (visit->norm_prefilter != nullptr && visit->norm_prefilter->ready) {
        bool rejected = false;
        if (detail::required_prime_norm_prefilter_rejects(
                    rejected, *visit->norm_prefilter,
                    flint::FmpzMatConstRef(coordinates)) &&
            rejected) {
            SILEX_PROFILE_EVENT(
                    visit->diagnostics, DiagnosticsModule::class_group,
                    "class_group.honesty_principal_witness.norm_prefilter_reject");
            SILEX_DEBUG_CHECK(
                    visit->diagnostics, DiagnosticsModule::class_group,
                    DebugLevel::expensive,
                    "honesty norm prefilter rejection matches the direct test",
                    norm_prefilter_reject_agrees_with_direct(
                            *visit, flint::FmpzMatConstRef(coordinates)));
            return 1;
        }
    }

    OrderElement& order_element = *visit->order_element;
    if (!order_element.is_defined() ||
        !order_element.set_coordinates(flint::FmpzMatConstRef(coordinates))) {
        visit->failed = true;
        return 0;
    }

    const bool found = factor_base_principal_witness(
            *visit->base, *visit->prime, order_element, visit->predicate,
            visit->diagnostics);

    if (found) {
        visit->found = true;
        return 0;
    }
    return 1;
}

// Prepares the norm prefilter for the lattice-search candidates of one
// required prime. It applies only where factor_base_principal_witness takes
// the direct order-element test.
void init_honesty_norm_prefilter(
        detail::RequiredPrimeNormPrefilter& norm_prefilter,
        const FactorBase& base,
        const PrimeIdeal& prime,
        FactorBaseWitnessPredicate predicate) noexcept {
    norm_prefilter.ready = false;
    if (predicate == FactorBaseWitnessPredicate::selected ||
        predicate == FactorBaseWitnessPredicate::order_element_direct) {
        (void) detail::required_prime_norm_prefilter_init(
                norm_prefilter, base, prime);
    }
}

bool factor_base_reduces_prime_by_ideal_lattice_search(
        const FactorBase& base,
        const PrimeIdeal& prime,
        const Ideal& ideal,
        slong radius,
        FactorBaseWitnessPredicate predicate,
        detail::RequiredPrimeNormPrefilter& norm_prefilter,
        const DiagnosticsContext* diagnostics) noexcept {
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                        "class_group.honesty_reduces_prime_by_ideal_lattice_search");
    const Order* order = base.parent();
    if (order == nullptr || order->parent() == nullptr ||
        radius <= 0 || !same_order_parent(prime.parent(), order) ||
        !same_order_parent(ideal.parent(), order) || base.contains(prime) ||
        !ideal.has_hnf()) {
        return false;
    }

    flint::FmpzMat hnf(order->degree(), order->degree());
    lat::Lat lattice(order->degree());
    lat::Lat reduced(order->degree());
    if (!ideal.get_hnf(flint::FmpzMatRef(hnf)) ||
        !lattice.set_basis(flint::FmpzMatConstRef(hnf)) ||
        !lattice.lll_reduce(reduced) || reduced.nrows() <= 0) {
        return false;
    }

    flint::FmpzMat basis(reduced.nrows(), order->degree());
    flint::Fmpz max_diag;
    flint::Fmpz gram_ii;
    flint::Arb bound_sq;
    if (!reduced.get_basis(flint::FmpzMatRef(basis))) {
        return false;
    }

    flint::fmpz_zero(flint::FmpzRef(max_diag));
    for (slong i = 0; i < flint::fmpz_mat_nrows(basis); ++i) {
        flint::fmpz_zero(flint::FmpzRef(gram_ii));
        for (slong k = 0; k < flint::fmpz_mat_ncols(basis); ++k) {
            flint::FmpzConstRef entry =
                    flint::fmpz_mat_entry(flint::FmpzMatConstRef(basis), i, k);
            flint::fmpz_addmul(flint::FmpzRef(gram_ii), entry, entry);
        }
        if (flint::fmpz_cmp(flint::FmpzConstRef(gram_ii),
                            flint::FmpzConstRef(max_diag)) > 0) {
            flint::fmpz_set(flint::FmpzRef(max_diag),
                            flint::FmpzConstRef(gram_ii));
        }
    }
    flint::fmpz_mul_ui(flint::FmpzRef(max_diag),
                       flint::FmpzConstRef(max_diag),
                       static_cast<ulong>(reduced.nrows()));

    flint::FmpzMat coordinates(1, order->degree());
    OrderElement order_element(*order);
    PrimeReductionVisitContext visit;
    visit.base = &base;
    visit.prime = &prime;
    visit.order = order;
    visit.basis = &basis;
    visit.coordinates = &coordinates;
    visit.order_element = &order_element;
    visit.diagnostics = diagnostics;
    visit.predicate = predicate;
    visit.norm_prefilter = &norm_prefilter;
    for (slong tries = 0; tries < 4 && !visit.found && !visit.failed;
         ++tries) {
        flint::arb_set_fmpz(bound_sq, max_diag);
        bool enum_ok = reduced.enum_short_vectors_arb(
                flint::ArbConstRef(bound_sq), radius, 64,
                visit_prime_reduction_candidate, &visit);
        if (!enum_ok && !visit.found && !visit.failed) {
            (void) reduced.enum_short_vectors_arb(
                    flint::ArbConstRef(bound_sq), radius, 256,
                    visit_prime_reduction_candidate, &visit);
        }
        flint::fmpz_mul_ui(flint::FmpzRef(max_diag),
                           flint::FmpzConstRef(max_diag), UWORD(2));
    }

    return visit.found;
}

bool factor_base_reduces_prime_by_lattice_search(const FactorBase& base,
                                                 const PrimeIdeal& prime,
                                                 slong radius,
                                                 FactorBaseWitnessPredicate predicate,
                                                 const DiagnosticsContext*
                                                         diagnostics)
        noexcept {
    const Order* order = base.parent();
    if (order == nullptr || !same_order_parent(prime.parent(), order)) {
        return false;
    }

    Ideal ideal(*order);
    detail::RequiredPrimeNormPrefilter norm_prefilter;
    init_honesty_norm_prefilter(norm_prefilter, base, prime, predicate);
    return ideal.is_defined() && prime.get_ideal(ideal) &&
           factor_base_reduces_prime_by_ideal_lattice_search(
                   base, prime, ideal, radius,
                   predicate, norm_prefilter, diagnostics);
}

bool factor_base_reduces_prime_by_twisted_lattice_search(
        const FactorBase& base,
        const PrimeIdeal& prime,
        slong radius,
        slong twist_cap,
        FactorBaseWitnessPredicate predicate,
        const DiagnosticsContext* diagnostics) noexcept {
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                        "class_group.honesty_reduces_prime_by_twisted_lattice_search");
    const Order* order = base.parent();
    if (order == nullptr || !same_order_parent(prime.parent(), order) ||
        base.contains(prime) || radius <= 0) {
        return false;
    }

    const slong max_twists =
            base.length() < twist_cap ? base.length() : twist_cap;
    PrimeIdeal twist_prime(*order);
    Ideal prime_ideal(*order);
    Ideal twist_ideal(*order);
    Ideal product(*order);
    if (!twist_prime.is_defined() || !prime_ideal.is_defined() ||
        !twist_ideal.is_defined() || !product.is_defined() ||
        !prime.get_ideal(prime_ideal)) {
        return false;
    }

    detail::RequiredPrimeNormPrefilter norm_prefilter;
    init_honesty_norm_prefilter(norm_prefilter, base, prime, predicate);
    for (slong i = 0; i < max_twists; ++i) {
        if (!base.prime(twist_prime, i) ||
            !twist_prime.get_ideal(twist_ideal) ||
            !product.multiply(prime_ideal, twist_ideal)) {
            return false;
        }
        if (factor_base_reduces_prime_by_ideal_lattice_search(
                    base, prime, product, radius,
                    predicate, norm_prefilter, diagnostics)) {
            return true;
        }
    }
    return false;
}

bool factor_base_reduces_prime_by_principal_search(
        const FactorBase& base,
        const PrimeIdeal& prime,
        slong radius,
        slong twist_cap,
        FactorBaseWitnessPredicate predicate,
        const DiagnosticsContext* diagnostics) noexcept {
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                        "class_group.honesty_reduces_prime_by_principal_search");
    const Order* order = base.parent();
    if (order == nullptr || order->parent() == nullptr ||
        !same_order_parent(prime.parent(), order) || base.contains(prime)) {
        return false;
    }
    if (radius < 0) {
        radius = 0;
    }

    flint::Fmpz scalar;
    flint::Fmpz rational_prime;
    if (!prime.rational_prime(flint::FmpzRef(rational_prime))) {
        return false;
    }

    if (flint::fmpz_fits_si(flint::FmpzConstRef(rational_prime)) &&
        factor_base_scalar_witness(
                base, prime, flint::FmpzConstRef(rational_prime), predicate,
                diagnostics)) {
        return true;
    }

    const slong rational_prime_si =
            flint::fmpz_fits_si(flint::FmpzConstRef(rational_prime))
                    ? flint::fmpz_get_si(
                              flint::FmpzConstRef(rational_prime))
                    : 0;
    for (slong k = -radius; k <= radius; ++k) {
        if (k == -1 || k == 0 || k == 1 ||
            (flint::fmpz_fits_si(flint::FmpzConstRef(rational_prime)) &&
             k == rational_prime_si)) {
            continue;
        }
        flint::fmpz_set_si(scalar, k);
        if (factor_base_scalar_witness(
                    base, prime, flint::FmpzConstRef(scalar),
                    predicate, diagnostics)) {
            return true;
        }
    }

    return factor_base_reduces_prime_by_lattice_search(
                   base, prime, radius,
                   predicate, diagnostics) ||
           factor_base_reduces_prime_by_twisted_lattice_search(
                   base, prime, radius, twist_cap,
                   predicate, diagnostics);
}

bool factor_base_reduces_prime_by_random_subfactor_base_search(
        const FactorBase& base,
        const PrimeIdeal& prime,
        const SubfactorBaseSchedule* subfactor_base_schedule,
        slong radius,
        slong random_tries,
        ulong& random_state,
        FactorBaseWitnessPredicate predicate,
        const DiagnosticsContext* diagnostics) noexcept {
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                        "class_group.honesty_reduces_prime_by_random_subsearch");
    const Order* order = base.parent();
    if (order == nullptr || !same_order_parent(prime.parent(), order) ||
        subfactor_base_schedule == nullptr ||
        subfactor_base_schedule->subfactor_base.empty() ||
        radius <= 0) {
        return false;
    }

    PrimeIdeal twist_prime(*order);
    Ideal prime_ideal(*order);
    Ideal current(*order);
    Ideal twist_ideal(*order);
    Ideal product(*order);
    if (!twist_prime.is_defined() || !prime_ideal.is_defined() ||
        !current.is_defined() || !twist_ideal.is_defined() ||
        !product.is_defined() || !prime.get_ideal(prime_ideal)) {
        return false;
    }

    detail::RequiredPrimeNormPrefilter norm_prefilter;
    init_honesty_norm_prefilter(norm_prefilter, base, prime, predicate);
    for (slong trial = 0; trial < random_tries; ++trial) {
        if (!current.set(prime_ideal)) {
            return false;
        }

        for (slong index : subfactor_base_schedule->subfactor_base) {
            if (subfactor_base_index_is_excluded(
                        *subfactor_base_schedule, index) ||
                index >= base.length()) {
                return false;
            }

            const slong exponent = static_cast<slong>(
                    next_relation_random_exponent(random_state));
            if (exponent == 0) {
                continue;
            }

            if (!base.prime(twist_prime, index) ||
                !twist_prime.get_ideal(twist_ideal)) {
                return false;
            }
            for (slong k = 0; k < exponent; ++k) {
                if (!product.multiply(current, twist_ideal)) {
                    return false;
                }
                current.swap(product);
            }
        }

        if (factor_base_reduces_prime_by_ideal_lattice_search(
                    base, prime, current, radius,
                    predicate, norm_prefilter, diagnostics)) {
            return true;
        }
    }
    return false;
}

void log_unwitnessed_required_prime(
        const DiagnosticsContext* diagnostics,
        flint::FmpzConstRef p,
        const PrimeIdeal& prime,
        bool direct_witness_search,
        slong max_stage,
        const FactorBaseWitnessSearchEffort& effort,
        const RequiredPrimeWitnessExhaustion& exhaustion) noexcept {
#if defined(SILEX_ENABLE_LOGGING) && SILEX_ENABLE_LOGGING
    if (!log_enabled(diagnostics, DiagnosticsModule::class_group,
                     LogLevel::detail)) {
        return;
    }
    const long p_value = flint::fmpz_fits_si(p)
            ? static_cast<long>(flint::fmpz_get_si(p))
            : -1L;
    char detail[320];
    if (direct_witness_search) {
        std::snprintf(detail, sizeof(detail),
                      "p=%ld residue_degree=%ld stage=%ld/%ld "
                      "search=t2 random_tries=%ld factor_attempts=%ld "
                      "element_steps=%ld ideals=%ld "
                      "factor_attempt_cap_hits=%ld "
                      "element_step_cap_hits=%ld",
                      p_value, static_cast<long>(prime.residue_degree()),
                      static_cast<long>(effort.stage),
                      static_cast<long>(max_stage),
                      static_cast<long>(effort.random_tries),
                      static_cast<long>(effort.factor_attempts),
                      static_cast<long>(effort.element_steps),
                      static_cast<long>(exhaustion.ideals),
                      static_cast<long>(exhaustion.factor_attempt_cap_hits),
                      static_cast<long>(exhaustion.element_step_cap_hits));
    } else {
        std::snprintf(detail, sizeof(detail),
                      "p=%ld residue_degree=%ld stage=%ld/%ld "
                      "search=lattice radius=%ld twists=%ld "
                      "random_tries=%ld",
                      p_value, static_cast<long>(prime.residue_degree()),
                      static_cast<long>(effort.stage),
                      static_cast<long>(max_stage),
                      static_cast<long>(effort.radius),
                      static_cast<long>(effort.max_twists),
                      static_cast<long>(effort.random_tries));
    }
    log_emit(diagnostics, DiagnosticsModule::class_group, LogLevel::detail,
             __func__, "be_honest witness search exhausted at final caps",
             detail);
#else
    (void) diagnostics;
    (void) p;
    (void) prime;
    (void) direct_witness_search;
    (void) max_stage;
    (void) effort;
    (void) exhaustion;
#endif
}

// True when no prime ideal above the rational prime p has norm at most
// `bound`, read from the residue degrees of the defining-polynomial route
// (DefiningPolynomialResidueDegrees: Dedekind-Kummer for a p dividing
// neither the order discriminant nor the equation-order index, or the
// closed form for Phi_n and psi_n) without decomposing p: every residue
// degree f has p^f > bound.  select_factor_base_proof_targets then selects
// no target from the decomposition, so p needs no witness.  The factor-base
// build skips such primes the same way
// (smallest_residue_degree_without_decomposition, factor_base.cpp).  The
// route is asked only when p^n exceeds `bound`; otherwise, or when the
// route does not apply to p or returns degrees that are not positive with
// sum n, it is false and p is decomposed.  Each route query is counted in
// the audit's residue_degree_queries.
bool rational_prime_has_no_ideal_at_most_bound(
        detail::DefiningPolynomialResidueDegrees& route,
        std::vector<slong>& residue_degrees,
        const Order& order,
        flint::FmpzConstRef p,
        flint::FmpzConstRef bound,
        FactorBaseHonestyScanAudit* audit) noexcept {
    const slong degree = order.degree();
    if (degree <= 0 || !flint::fmpz_abs_fits_ui(p)) {
        return false;
    }
    flint::Fmpz norm;
    flint::fmpz_pow_ui(flint::FmpzRef(norm), p, static_cast<ulong>(degree));
    if (flint::fmpz_cmp(flint::FmpzConstRef(norm), bound) <= 0) {
        return false;
    }
    if (audit != nullptr) ++audit->residue_degree_queries;
    if (!route.residue_degrees(residue_degrees, order, flint::fmpz_get_ui(p)) ||
        residue_degrees.empty()) {
        return false;
    }
    slong smallest = 0;
    slong total = 0;
    for (const slong residue_degree : residue_degrees) {
        if (residue_degree <= 0) {
            return false;
        }
        total += residue_degree;
        if (smallest == 0 || residue_degree < smallest) {
            smallest = residue_degree;
        }
    }
    if (total != degree) {
        return false;
    }
    flint::fmpz_pow_ui(flint::FmpzRef(norm), p, static_cast<ulong>(smallest));
    return flint::fmpz_cmp(flint::FmpzConstRef(norm), bound) > 0;
}

bool factor_base_honest_for_rational_prime(bool& honest,
                                           const FactorBase& base,
                                           flint::FmpzConstRef p,
                                           flint::FmpzConstRef bound,
                                           const SubfactorBaseSchedule*
                                                   subfactor_base_schedule,
                                           ulong& random_state,
                                           bool use_direct_required_prime_witness,
                                           slong ideal_reduction_precision,
                                           FactorBaseWitnessEscalation
                                                   escalation,
                                           detail::OrderMinkowskiEmbeddingCache*
                                                   embedding_cache,
                                           const DiagnosticsContext*
                                                   diagnostics,
                                           FactorBaseWitnessPredicate predicate,
                                           FactorBaseHonestyScanAudit* audit,
                                           const flint::Fmpz*
                                                   quadratic_discriminant,
                                           RequiredPrimeWitnessPrefilter*
                                                   witness_prefilter,
                                           detail::DefiningPolynomialResidueDegrees*
                                                   residue_degree_route,
                                           std::vector<slong>&
                                                   residue_degrees,
                                           ConjugateT2Basis*
                                                   conjugate) noexcept {
    honest = false;
    const Order* order = base.parent();
    if (order == nullptr || !flint::fmpz_is_prime(p) ||
        flint::fmpz_sgn(bound) < 0) {
        return false;
    }

    PrimeIdealList primes;
    // An inert p decomposes as the single prime pO_K (e = 1, f = 2),
    // for which select_factor_base_proof_targets selects nothing, so
    // the decomposition is not needed (see
    // factor_base_honesty_quadratic_discriminant).
    if (quadratic_discriminant != nullptr &&
        flint::fmpz_kronecker(
                flint::FmpzConstRef(*quadratic_discriminant), p) < 0) {
        honest = true;
        return true;
    }
    if (residue_degree_route != nullptr &&
        rational_prime_has_no_ideal_at_most_bound(
                *residue_degree_route, residue_degrees, *order, p, bound,
                audit)) {
        SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::class_group,
                            "class_group.honesty_decomposition_skipped");
        if (audit != nullptr) ++audit->decomposition_skips;
        honest = true;
        return true;
    }
    {
        SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                            "class_group.honesty_decompose_prime");
        if (!decompose_prime(primes, *order, p)) {
            return false;
        }
    }

    std::vector<slong> proof_targets;
    if (!detail::select_factor_base_proof_targets(
                proof_targets, primes, p, bound)) {
        return false;
    }

    // The targets outside the base, in selection order.
    std::vector<slong> open_targets;
    for (slong index : proof_targets) {
        const PrimeIdeal* prime = primes.at(index);
        if (prime == nullptr) {
            return false;
        }
        if (!base.contains(*prime)) {
            open_targets.push_back(index);
        }
    }

    // Two or more targets above p can share one reduced T2 basis through
    // the automorphisms (ConjugateT2Basis); the images are prepared on the
    // first such p of the scan.
    const slong degree = order->degree();
    ConjugateT2Basis* prime_conjugate = nullptr;
    if (conjugate != nullptr && use_direct_required_prime_witness &&
        degree > 2 && open_targets.size() >= 2 &&
        !FactorBaseHonestyConjugateReuseSeams::disabled()) {
        if (!conjugate->images_prepared) {
            conjugate->images_prepared = true;
            // A failed preparation only leaves the reuse off.
            if (!detail::prepare_cyclotomic_galois_images(conjugate->images,
                                                          *order)) {
                conjugate->images.clear();
            }
        }
        if (conjugate->images.available &&
            conjugate->images.order.has_same_data(*order) &&
            !conjugate->images.image_matrices.empty()) {
            conjugate->reset_prime();
            prime_conjugate = conjugate;
        }
    }
    bool source_tried = false;

    for (slong index : open_targets) {
        const PrimeIdeal* prime = primes.at(index);
        if (audit != nullptr) ++audit->witness_targets;
        const slong max_stage =
                escalation == FactorBaseWitnessEscalation::bounded
                        ? kFactorBaseHonestyEscalationStages
                        : 0;
        bool witnessed = false;
        FactorBaseWitnessSearchEffort effort;
        RequiredPrimeWitnessExhaustion exhaustion;
        // Not ready for this prime when a precondition fails; the
        // enumeration then builds every candidate.
        if (use_direct_required_prime_witness && witness_prefilter != nullptr &&
            witness_prefilter->norm.base_ready) {
            (void) required_prime_witness_prefilter_set_required_prime(
                    *witness_prefilter, base, *prime);
        }
        for (slong stage = 0;
             stage <= max_stage && !witnessed;
             ++stage) {
            effort = factor_base_witness_search_effort(stage);
            SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                                "class_group.honesty_witness_stage");
            if (use_direct_required_prime_witness) {
                exhaustion = RequiredPrimeWitnessExhaustion{};
                // Stage 0 only: the first target provides the source, later
                // ones enumerate its image when they are one.
                ConjugateT2Basis* stage_conjugate =
                        stage == 0 ? prime_conjugate : nullptr;
                if (stage_conjugate != nullptr) {
                    stage_conjugate->reset_target();
                    if (stage_conjugate->has_source) {
                        if (!conjugate_t2_image_index(
                                    stage_conjugate->image_index,
                                    *stage_conjugate, *prime, degree)) {
                            return false;
                        }
                    } else if (!source_tried) {
                        source_tried = true;
                        stage_conjugate->capture = true;
                    }
                }
                const RequiredPrimeWitnessSearchResult result =
                        find_required_prime_witness(
                                base, *prime, subfactor_base_schedule,
                                random_state, ideal_reduction_precision,
                                effort, exhaustion, embedding_cache,
                                predicate, witness_prefilter,
                                stage_conjugate, diagnostics);
                if (result == RequiredPrimeWitnessSearchResult::failed) {
                    return false;
                }
                if (stage_conjugate != nullptr) {
                    if (stage_conjugate->captured) {
                        conjugate_t2_finish_source(*stage_conjugate, primes,
                                                   index, degree);
                    }
                    if (audit != nullptr) {
                        if (stage_conjugate->reused) {
                            ++audit->conjugate_t2_reuses;
                        }
                        if (stage_conjugate->fell_back) {
                            ++audit->conjugate_t2_fallbacks;
                        }
                    }
                }
                witnessed =
                        result == RequiredPrimeWitnessSearchResult::found;
            } else {
                // Test/reference-only scalar/lattice search; no production
                // caller selects it (factor_base_honesty_internal.hpp).
                witnessed =
                        factor_base_reduces_prime_by_principal_search(
                                base, *prime, effort.radius,
                                effort.max_twists, predicate,
                                diagnostics) ||
                        factor_base_reduces_prime_by_random_subfactor_base_search(
                                base, *prime, subfactor_base_schedule,
                                effort.radius, effort.random_tries,
                                random_state, predicate, diagnostics);
            }
            if (witnessed &&
                stage < FactorBaseHonestyForcedMissSeams::stages()) {
                FactorBaseHonestyForcedMissSeams::record_miss();
                witnessed = false;
            }
        }
        if (audit != nullptr && effort.stage > audit->max_search_stage) {
            audit->max_search_stage = effort.stage;
        }
        if (witnessed) {
            if (audit != nullptr) {
                ++audit->witnessed_targets;
                if (effort.stage > 0) ++audit->escalated_witnessed_targets;
            }
            continue;
        }
        // After a forced miss (test seam above) the search actually succeeded,
        // so the `exhaustion` logged and audited below is not a real
        // exhaustion; tests must not read those fields as meaningful.
        log_unwitnessed_required_prime(
                diagnostics, p, *prime, use_direct_required_prime_witness,
                max_stage, effort, exhaustion);
        if (audit != nullptr) {
            FactorBaseHonestyFailure& failure = audit->unwitnessed;
            failure.recorded = true;
            flint::fmpz_set(flint::FmpzRef(failure.p), p);
            failure.residue_degree = prime->residue_degree();
            failure.direct_witness_search = use_direct_required_prime_witness;
            failure.stage = effort.stage;
            failure.max_stage = max_stage;
            failure.radius = effort.radius;
            failure.max_twists = effort.max_twists;
            failure.random_tries = effort.random_tries;
            failure.factor_attempts = effort.factor_attempts;
            failure.element_steps = effort.element_steps;
        }
        return true;
    }

    honest = true;
    return true;
}

}  // namespace

bool factor_base_honesty_quadratic_discriminant(
        flint::FmpzRef out,
        const Order& order) noexcept {
    // Maximality is only ever computed (Order::is_maximal), so the order
    // discriminant is the field discriminant.  The remaining conditions are
    // the p-independent preconditions decompose_prime checks first, so the
    // skip never hides a decompose_prime precondition failure.
    const NumberField* field = order.parent();
    if (field == nullptr || order.degree() != 2 || !order.has_basis() ||
        !order.is_maximal()) {
        return false;
    }
    const nf_struct* raw = field->raw_flint_field();
    if (raw == nullptr) {
        return false;
    }
    const slong length = fmpq_poly_length(raw->pol);
    if (length < 2 || fmpz_is_one(fmpq_poly_denref(raw->pol)) == 0 ||
        fmpz_is_one(fmpq_poly_numref(raw->pol) + length - 1) == 0) {
        return false;
    }
    return order.discriminant(out);
}

bool factor_base_honesty_check(bool& honest,
                               const FactorBase& base,
                               flint::FmpzConstRef active_bound,
                               flint::FmpzConstRef required_bound,
                               const SubfactorBaseSchedule*
                                       subfactor_base_schedule,
                               ulong random_seed,
                               bool use_direct_required_prime_witness,
                               slong ideal_reduction_precision,
                               FactorBaseWitnessEscalation escalation,
                               const DiagnosticsContext* diagnostics,
                               FactorBaseHonestyScanAudit* audit,
                               FactorBaseWitnessPredicate predicate)
        noexcept {
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                        "class_group.factor_base_honesty_check");
    honest = false;
    FactorBaseHonestyCallCounts::record(use_direct_required_prime_witness,
                                        escalation);
    if (audit != nullptr) {
        *audit = FactorBaseHonestyScanAudit{};
        audit->final_random_state = random_seed;
    }
    if (base.parent() == nullptr || flint::fmpz_sgn(active_bound) < 0 ||
        flint::fmpz_sgn(required_bound) < 0) {
        return false;
    }

    ulong random_state = random_seed;
    // Retain one precision-keyed order embedding copy for the scan; every
    // ideal-specific setup stays local.
    detail::OrderMinkowskiEmbeddingCache embedding_cache;
    // One norm-prefilter base part for the scan's T2 witness searches.
    RequiredPrimeWitnessPrefilter witness_prefilter;
    if (use_direct_required_prime_witness) {
        (void) required_prime_witness_prefilter_init_base(
                witness_prefilter, base, predicate);
    }
    flint::Fmpz quadratic_discriminant;
    const bool has_quadratic_discriminant =
            factor_base_honesty_quadratic_discriminant(
                    flint::FmpzRef(quadratic_discriminant), *base.parent());
    // The residue-degree route for the scan's primes; unused (null) when it
    // is unavailable for the order, and every prime is then decomposed.  It
    // is also left unused for a maximal quadratic order: the route accepts p
    // only when every residue degree f has p^f > bound, and a scan prime has
    // p <= bound, so every f is 2 and p is inert, which the Kronecker test
    // that runs before the route in factor_base_honest_for_rational_prime
    // has already accepted.  The route would only factor the defining
    // polynomial mod each split or ramified p > sqrt(bound) and accept none
    // of them.
    detail::DefiningPolynomialResidueDegrees residue_degree_route;
    const bool has_residue_degree_route =
            !has_quadratic_discriminant &&
            residue_degree_route.init(*base.parent());
    std::vector<slong> residue_degrees;
    // The Galois-conjugate T2 basis reuse of the scan (ConjugateT2Basis).
    ConjugateT2Basis conjugate;
    flint::Fmpz p;
    // The compact relation base can omit higher-residue-degree ideals whose
    // norms still lie below the required bound.  Check the complete rational-
    // prime interval and let base.contains() skip ideals already retained.
    flint::fmpz_set_ui(flint::FmpzRef(p), 2);
    while (flint::fmpz_cmp(flint::FmpzConstRef(p), required_bound) <= 0) {
        if (audit != nullptr) {
            ++audit->rational_prime_checks;
            if (flint::fmpz_cmp(flint::FmpzConstRef(p), active_bound) <= 0) {
                ++audit->checks_at_or_below_active_bound;
            }
        }
        bool prime_honest = false;
        const bool checked = factor_base_honest_for_rational_prime(
                    prime_honest, base, flint::FmpzConstRef(p),
                    required_bound, subfactor_base_schedule, random_state,
                    use_direct_required_prime_witness,
                    ideal_reduction_precision, escalation, &embedding_cache,
                    diagnostics, predicate, audit,
                    has_quadratic_discriminant ? &quadratic_discriminant
                                               : nullptr,
                    &witness_prefilter,
                    has_residue_degree_route ? &residue_degree_route
                                             : nullptr,
                    residue_degrees, &conjugate);
        if (audit != nullptr) {
            audit->final_random_state = random_state;
            audit->t2_norm_prefilter_rejections =
                    witness_prefilter.rejected_count;
        }
        if (!checked) {
            return false;
        }
        if (!prime_honest) {
            return true;
        }
        flint::fmpz_nextprime(flint::FmpzRef(p), flint::FmpzConstRef(p),
                              true);
    }

    honest = true;
    return true;
}

}  // namespace silex::detail::relation_search
