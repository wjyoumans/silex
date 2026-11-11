#pragma once

// Prime forms, the sub-factor-base and form factorization shared by the
// binary-form relation backends of maximal quadratic orders: the imaginary
// backend (maximal_imaginary_quadratic_relation_backend.cpp) and the real
// quadratic form route (maximal_real_quadratic_relation_route.cpp).  The
// helpers read omega, its trace and its norm from a QuadraticOmegaBasis and
// the discriminant passed in, never from the field's radicand, and hold for
// either sign of D (docs/specs/real-quadratic-forms.md Section 8).

#include <silex/diagnostics.hpp>
#include <silex/element.hpp>
#include <silex/factor_base.hpp>
#include <silex/flint/fmpz.hpp>
#include <silex/flint/fmpz_mat.hpp>
#include <silex/flint/qfb.hpp>
#include <silex/ideal.hpp>
#include <silex/order.hpp>

#include <vector>

namespace silex::detail {

// Random exponents of the sub-factor-base primes are 0..15 (reference
// buch1.c: random_bits(RANDOM_BITS) with RANDOM_BITS 4).
constexpr slong kQuadraticRandomExponentMax = 15;

struct QuadraticFormPrime {
    flint::Fmpz rational_prime;
    flint::Qfb form;
    Ideal conjugate_ideal;
    std::vector<flint::Qfb> powers;
    // Root r of the minimal polynomial x^2 - t x + n of omega modulo p cached
    // by the factor-base prime at oriented_factor_base_index, which is then
    // p Z + (omega - r) Z; its conjugate is p Z + (omega - (t - r)) Z.
    flint::Fmpz oriented_root;
    // True when identify_quadratic_form_primes has checked that the prime at
    // oriented_factor_base_index is p Z + (omega - r) Z and, when present,
    // the prime at conjugate_factor_base_index is p Z + (omega - (t - r)) Z.
    // quadratic_factor_base_row_hnf declines a row that needs r otherwise.
    bool roots_match_columns = false;
    slong oriented_factor_base_index = -1;
    slong conjugate_factor_base_index = -1;
    slong factor_base_orientation = 1;
    bool ramified = false;
};

struct QuadraticFormFactor {
    slong form_prime_index = -1;
    slong exponent = 0;
};

struct QuadraticFormFactorization {
    std::vector<QuadraticFormFactor> factors;
    ulong residual = 0;
    bool smooth_or_partial = false;
};

struct QuadraticOmegaBasis {
    Element omega;
    flint::FmpzMat to_order{2, 2};
    flint::FmpzMat from_order{2, 2};
    bool identity = true;
};
// Sets the change of basis of `out` between (1, out.omega) and the order's
// Z-basis; out.omega must already be set to an integral generator of O_K =
// Z + omega Z.  Returns false when the two bases are not related by a
// unimodular change.
bool quadratic_omega_basis_set_order_change(QuadraticOmegaBasis& out,
                                            const Order& order) noexcept;

// Identifies every rational prime block of `base` with its prime form of
// discriminant D (flint::qfb_prime_form) and the factor-base columns of the
// primes above it, in the basis (1, basis.omega).  An inert block makes the
// call fail unless `inert_columns` is non-null; then its column is appended
// there and it gets no form entry.
bool identify_quadratic_form_primes(
        std::vector<QuadraticFormPrime>& out,
        const Order& order,
        const QuadraticOmegaBasis& basis,
        const FactorBase& base,
        flint::FmpzConstRef discriminant,
        const DiagnosticsContext* diagnostics,
        std::vector<slong>* inert_columns = nullptr) noexcept;

// The sub-factor-base of reference buch1.c:subFBquad: the leading
// unramified form primes, at least 3 of them when D has more than 16 bits
// and 2 otherwise (Buchquad_i, minSFB), until their product exceeds
// `reduction_bound`.  Returns false when there are too few.
bool select_quadratic_subfactor_base(
        std::vector<slong>& subfactor_base,
        const std::vector<QuadraticFormPrime>& form_primes,
        flint::FmpzConstRef discriminant,
        double reduction_bound) noexcept;

// The fewest unramified form primes select_quadratic_subfactor_base
// accepts: 3 when D has more than 16 bits and 2 otherwise (Buchquad_i,
// minSFB).
slong quadratic_subfactor_base_minimum(
        flint::FmpzConstRef discriminant) noexcept;

// True only when select_quadratic_subfactor_base is certain to decline on
// the form primes of a factor base holding every prime ideal of norm at
// most `factor_base_bound` of the maximal order of discriminant D: such a
// base's unramified form primes are the rational primes p <= bound with
// Kronecker symbol (D/p) = 1, and fewer than
// quadratic_subfactor_base_minimum(D) of them exist.  False when the count
// reaches that minimum, and whenever the bound is not positive or does not
// fit a word.
bool quadratic_subfactor_base_declines_at_bound(
        flint::FmpzConstRef discriminant,
        flint::FmpzConstRef factor_base_bound) noexcept;

// Factors |form.a| over the rational primes of `form_primes`; a cofactor
// at most `large_prime_limit` is reported as a partial.
bool factor_quadratic_form(
        QuadraticFormFactorization& out,
        const flint::Qfb& form,
        const std::vector<QuadraticFormPrime>& form_primes,
        flint::FmpzConstRef large_prime_limit) noexcept;

// The signed exponent of the prime above p in the ideal of `form`, whose
// p-part has valuation `exponent`: `exponent` when form.b modulo 2p is at
// most p and -exponent otherwise.  Times prime.factor_base_orientation it
// is positive for the prime at prime.oriented_factor_base_index and
// negative for its conjugate.  Returns 0 when 2p does not fit a ulong.
slong oriented_factor_exponent(const flint::Qfb& form,
                               const QuadraticFormPrime& prime,
                               slong exponent) noexcept;

// Adds multiplier times the exponent row of the ideal of `form` (the prime
// above p chosen by form.b modulo 2p) to `row`.
void add_form_factorization_row(
        flint::FmpzMat& row,
        const flint::Qfb& form,
        const QuadraticFormFactorization& factorization,
        const std::vector<QuadraticFormPrime>& form_primes,
        slong multiplier) noexcept;

}  // namespace silex::detail
