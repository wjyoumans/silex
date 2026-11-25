#pragma once

#include "class_group_storage_internal.hpp"
#include "relation_candidate_split_prime_memo_internal.hpp"
#include <silex/flint/arb.hpp>
#include <silex/flint/arb_mat.hpp>
#include <silex/flint/arf.hpp>
#include <silex/flint/fmpq_mat.hpp>
#include <silex/flint/fmpq_poly.hpp>
#include <silex/flint/nmod_poly.hpp>

#include <vector>

namespace silex::detail::relation_search {

struct OrderCoordinateElementConversion {
    const Order* order = nullptr;
    flint::FmpqMat basis{0, 0};
    flint::FmpqMat power_row{0, 0};
    flint::FmpqPoly polynomial;
    // Coordinates (1 x degree) of 1 in the order basis, set by reset on an
    // order other than the equation order; 0 x 0 on the equation order or
    // when they could not be computed.
    flint::FmpzMat one_coordinates{0, 0};
    flint::Fmpz scalar_scratch;

    bool reset(const Order& next_order) noexcept;
    bool set(Element& out,
             flint::FmpzMatConstRef coordinates,
             flint::FmpzConstRef den) noexcept;
    // Sets `scalar` to whether the order element with these coordinates
    // (1 x degree), over any positive denominator, is a rational scalar, as
    // element_is_scalar_rational decides on the element set would build.
    // Reads only the coordinates.  Returns false, with `scalar` false, when
    // one_coordinates is not set or the shape does not match.
    bool coordinates_are_scalar(bool& scalar,
                                flint::FmpzMatConstRef coordinates) noexcept;
};

// Exact Res(f, a) for one fixed monic integral f of degree n and integral
// a of degree < n, computed multimodularly.  Modulo a prime p at which f
// splits into n distinct linear factors x - r_i, Res(f, a) = prod_i a(r_i)
// (mod p) because f is monic, so each residue costs n dot products of
// length n against the stored powers r_i^j.  The integer is recovered by
// symmetric CRT once the product of the primes used exceeds twice the
// Hadamard bound |Res(f, a)| <= ||f||_2^deg(a) ||a||_2^n, the bound FLINT's
// _fmpz_poly_resultant_modular uses (FLINT src/fmpz_poly/resultant_modular.c,
// citing Theorem 7 of doi:10.1016/j.laa.2009.08.012).  When it is smaller,
// the bound used is instead the T2 bound
// |Res(f, a)|^2 = prod_i |a(r_i)|^2 <= (T2(a) / n)^n <= (lambda ||a||_2^2 / n)^n,
// the inequality of arithmetic and geometric means on the n values
// |a(r_i)|^2, with T2(a) = sum_i |a(r_i)|^2 the quadratic form that Cohen
// calls "size" (GTM 138, Section 4.4.2, Definition 4.4.10 and the form
// size(M_x), p. 169), followed by the
// Rayleigh-quotient bound x^T G x <= lambda_max(G) x^T x for the real
// symmetric T2 Gram matrix G of the power basis (Horn and Johnson, Matrix
// Analysis, Theorem 4.2.2), where lambda >= lambda_max(G) is certified once
// per f: lambda I - G is certainly positive definite by FLINT arb_mat_cho
// on ball enclosures of G built from arb_fmpz_poly_complex_roots, or else
// lambda = trace(G), its upper end, since G is positive semidefinite.  It
// is not computed when the exact power sums p_k of f show
// lambda_max(G) >= max |p_(2j)| >= n ||f||_2^2, where the real-valued T2
// bound is never below the real-valued Hadamard bound.  The rounded bit
// counts the CRT compares can differ by a few bits, so the skip may pass
// up a slightly smaller modulus; that affects speed only.  The bound is
// evaluated with mag_t upper-bound arithmetic, so every rounding is
// outward.  Split primes are searched lazily;
// when they do not cover a candidate's bound, the caller computes
// fmpz_poly_resultant instead, so the value is always the exact resultant.
struct SplitPrimeResultant {
    enum class T2BoundState { not_computed, available, unavailable };

    flint::FmpzPoly field_polynomial;
    slong degree = 0;
    flint_bitcnt_t field_norm_squared_bits = 0;
    ulong last_tested_prime = 0;
    slong tested_primes = 0;
    // Test-only diagnostic: split primes used by the last handled call.
    // A call that is not handled leaves it unchanged.
    slong last_prime_count = 0;
    bool enabled = false;
    bool search_exhausted = false;
    // Borrowed memo of the fields whose search ended with no split prime
    // (see SplitPrimeSearchMemo), or nullptr for none; it must outlive the
    // evaluator's searches.  The search consults it before testing the
    // first prime after a reset with a new f and records f in it when the
    // search ends at its budget with no split prime.
    SplitPrimeSearchMemo* search_memo = nullptr;
    // Certified upper bound for lambda_max(G) / n, computed on the first
    // call after a reset with a new f.
    T2BoundState t2_bound_state = T2BoundState::not_computed;
    flint::Arf t2_ratio_bound;
    std::vector<nmod_t> moduli;
    std::vector<ulong> root_powers;
    std::vector<ulong> residues;
    flint::Fmpz coordinate_norm_squared;
    flint::Fmpz crt_scratch;
    // CRT tables for the split primes m_k = moduli[k].n, extended as a
    // call first reaches prime k (see split_prime_crt_row):
    // crt_prefix_moduli[k] = m_0 ... m_(k - 1) (crt_prefix_moduli[0] = 1),
    // row k of crt_weights, at offset k (k - 1) / 2, holds
    // m_0 ... m_(j - 1) mod m_k for j < k, and
    // crt_inverses[k] = (m_0 ... m_(k - 1))^(-1) mod m_k.
    std::vector<flint::Fmpz> crt_prefix_moduli;
    std::vector<ulong> crt_weights;
    std::vector<ulong> crt_inverses;
    // Scratch: one call's residues and their mixed-radix digits.
    std::vector<ulong> crt_residues;
    std::vector<ulong> crt_digits;
    // disc(f), computed when the split-prime search first runs after a
    // reset with a new f; it screens the primes tested (see
    // add_next_split_prime).
    flint::Fmpz discriminant;
    bool discriminant_computed = false;

    // Closed form of the split test for a cyclotomic f, recognized when the
    // split-prime search first runs after a reset with a new f (see
    // add_next_split_prime): f = Phi_n splits into distinct linear factors
    // modulo a prime p not dividing n exactly when p = 1 mod n, and the
    // real-subfield polynomial psi_n (the minimal polynomial of
    // 2 cos(2 pi / n)) exactly when p = +-1 mod n.
    enum class SplitClosedForm {
        not_checked,
        none,
        cyclotomic,
        real_cyclotomic
    };
    SplitClosedForm split_closed_form = SplitClosedForm::not_checked;
    ulong split_closed_form_index = 0;
    // Test-only diagnostic: split primes whose roots came from the closed
    // form since the last reset with a new f.
    slong closed_form_split_primes = 0;
    // Scratch: the coefficients of f modulo the current split prime.
    std::vector<ulong> reduced_coefficients;

    // Row-combination evaluation.  Every small-LLL candidate is a row
    // b_l, or b_l + b_r or b_l - b_r, of one reduced ideal basis whose
    // rows are coordinate polynomials.  Evaluation at a root is linear, so
    // a(r_i) = b_l(r_i) +- b_r(r_i) (mod p), and the per-row values
    // b(r_i) mod p, filled lazily for each (row, split prime) pair the
    // candidates reach, replace the per-candidate reduction and evaluation.
    // The product over the roots, the bound and the CRT are unchanged, so
    // the value is the one the direct evaluation gives.  The basis is
    // borrowed and must outlive the binding (see bind_row_basis).
    const fmpz_mat_struct* row_basis = nullptr;
    // row_values[row] holds deg(f) values per split prime, for the primes
    // moduli[0], ..., in order; its size / deg(f) primes are filled.
    std::vector<std::vector<ulong>> row_values;
    flint::Fmpz row_scratch;
    bool row_candidate_set = false;
    slong row_candidate_left = -1;
    slong row_candidate_right = -1;
    slong row_candidate_sign = 0;
    // Test-only diagnostics: (row, prime) value fills since the last
    // bind_row_basis, and whether the last call was handled with row
    // values (false after an unhandled call).
    slong row_value_fills = 0;
    bool last_used_row_values = false;

    // Enables the evaluator for f when deg(f) is large enough for the
    // search to pay off; otherwise leaves it disabled.  A reset with the
    // same f while enabled keeps the split primes found so far.
    void reset(const fmpz_poly_struct* monic_field_polynomial) noexcept;

    // Sets out = Res(f, a) and handled = true when the split primes cover
    // the bound for a; handled = false leaves out unspecified.
    void resultant(bool& handled,
                   fmpz_t out,
                   const fmpz_poly_struct* coordinate_polynomial) noexcept;

    // Binds the row basis of the next candidates (nullptr unbinds) and
    // drops the row values of the previous basis.
    void bind_row_basis(const fmpz_mat_struct* basis) noexcept;

    // Describes the next resultant call's coordinate polynomial as row
    // left of the bound basis (right < 0), or as row left plus sign
    // (+1 or -1) times row right.  The description is used by that call
    // only.  A call whose polynomial does not match it, or with no basis
    // bound, evaluates directly, so the value never depends on it.
    void set_row_combination(slong left, slong right, slong sign) noexcept;
    void clear_row_combination() noexcept;

private:
    bool add_next_split_prime() noexcept;
    bool add_closed_form_roots(nmod_t mod) noexcept;
    bool row_combination_matches(
            const fmpz_poly_struct* coordinate_polynomial) noexcept;
    const ulong* row_values_at(slong row, std::size_t prime_index) noexcept;
};

// Mixed-radix CRT over distinct odd primes m_k = moduli[k].n below 2^28:
// a variant of Garner's mixed-radix conversion (Garner 1959; Knuth, TAOCP
// Vol. 2, 3rd ed., Section 4.3.2).  That conversion uses the pairwise
// inverses m_i^(-1) mod m_j in a nested recurrence; this one stores a
// single inverse (m_0 ... m_(k - 1))^(-1) mod m_k per modulus and forms
// the prefix as a dot product with the weights, giving the same digits.
// Sets
// weights[j] = m_0 ... m_(j - 1) mod m_index for j < index (index words)
// and returns (m_0 ... m_(index - 1))^(-1) mod m_index (1 for index 0).
ulong split_prime_crt_row(ulong* weights,
                          const nmod_t* moduli,
                          std::size_t index) noexcept;

// Sets out to the integer x with x = residues[k] mod m_k for k < count
// (count >= 1, residues reduced) and -M/2 < x < M/2, where M is modulus,
// the product of the m_k: the value the fmpz_CRT_ui(..., sign = 1)
// accumulation gives, since M is odd and that representative is unique.
// The mixed-radix digits d_k, 0 <= d_k < m_k, with
// x = d_0 + d_1 m_0 + ... + d_(count - 1) m_0 ... m_(count - 2) (mod M),
// are d_k = (residues[k] - (d_0 + ... + d_(k - 1) m_0 ... m_(k - 2)))
// inverses[k] mod m_k; weights holds the rows k < count, at offset
// k (k - 1) / 2, and inverses the values split_prime_crt_row gives.  The
// digits are stored in digits (count words).  count must be at most 64.
// out must not alias modulus or scratch.
void split_prime_crt(fmpz_t out,
                     fmpz_t scratch,
                     ulong* digits,
                     const ulong* residues,
                     const nmod_t* moduli,
                     const ulong* weights,
                     const ulong* inverses,
                     std::size_t count,
                     const fmpz_t modulus) noexcept;

// Sets out = Res(f, g), the value fmpz_poly_resultant(out, f, g) returns,
// and handled = true when deg f = 2 and g has length at most 2; otherwise
// handled = false and out is unchanged.  out must not alias a coefficient
// of f or g.  The value is the determinant of the 3 x 3 Sylvester matrix
// of f = f2 x^2 + f1 x + f0 and g = g1 x + g0, which defines the
// resultant: f2 g0^2 - f1 g0 g1 + f0 g1^2; a constant g gives g0^2 (the
// 2 x 2 Sylvester matrix g0 I).  For monic f this is the norm of g(theta),
// theta a root of f (Cohen, GTM 138, Proposition 4.3.4).
void degree_two_resultant(bool& handled,
                          fmpz_t out,
                          const fmpz_poly_struct* f,
                          const fmpz_poly_struct* g) noexcept;

// Sets out = Res(f, g), the value fmpz_poly_resultant(out, f, g) returns,
// and handled = true when f is monic of degree 3 and g has length at most
// 3; otherwise handled = false and out is unchanged.  out must not alias a
// coefficient of f or g.  FLINT defines the resultant of nonzero f and g
// as a_m^n b_n^m prod (x - y) over the roots x of f and y of g, and as 0
// when g is zero (FLINT 3.6.0 doc/source/fmpz_poly.rst, lines 1424-1437,
// fmpz_poly_resultant).  For monic f this is prod_i g(alpha_i) over the
// roots alpha_i of f, the norm of g(theta) (Cohen, GTM 138, Proposition
// 4.3.4).  The value is the determinant of the matrix of multiplication by
// g(x) on Q[x]/(f) in the basis 1, x, x^2: that matrix is g(C), C the
// companion matrix of f, whose eigenvalues are the alpha_i with
// multiplicity, so the eigenvalues of g(C) are the g(alpha_i).
void degree_three_resultant(bool& handled,
                            fmpz_t out,
                            const fmpz_poly_struct* f,
                            const fmpz_poly_struct* g) noexcept;

// Scratch and row copy of the certified Arb norm route of the prefilter
// (norm_prefilter_arb_coordinate_norm).  rows holds the order's cached
// weighted Minkowski rows rounded to kArbCoordinateNormRowPrecision bits;
// source and source_precision identify the cache it was rounded from.
struct ArbCoordinateNorm {
    flint::ArbMat rows{0, 0};
    const flint::ArbMat* source = nullptr;
    slong source_precision = 0;
    flint::ArbMat coordinates{0, 0};
    flint::Arb real_part;
    flint::Arb imaginary_part;
    flint::Arb product;
};

struct NormPrefilter {
    flint::Fmpz rational_prime_product;
    flint::Fmpz large_prime_norm_bound;
    flint::Fmpq norm_scratch;
    flint::Fmpz norm_resultant_scratch;
    flint::Fmpz norm_remainder;
    flint::Fmpz norm_gcd;
    flint::FmpzPoly field_polynomial;
    flint::FmpzPoly coordinate_polynomial;
    SplitPrimeResultant split_prime_resultant;
    ArbCoordinateNorm arb_norm;
    slong rejected_count = 0;
    bool valid = false;
    bool allow_large_prime = false;
    bool has_equation_order_norm_polynomial = false;
    // Order-basis coordinate norm (norm_prefilter_order_basis_norm), set by
    // norm_prefilter_enable_order_basis_norm: row i of
    // order_basis_numerators / order_basis_denominator is basis element i
    // of the order in the power basis, order_basis_norm_denominator is
    // order_basis_denominator^n, and order_basis_element_polynomial is the
    // scratch of element_from_order_basis_polynomial.
    flint::FmpzMat order_basis_numerators{0, 0};
    flint::Fmpz order_basis_denominator;
    flint::Fmpz order_basis_norm_denominator;
    flint::FmpqPoly order_basis_element_polynomial;
    bool has_order_basis_norm_polynomial = false;
    // Set by build_norm_prefilter from the order alone
    // (norm_prefilter_prefers_arb_norm), so it is fixed before the search.
    bool use_arb_coordinate_norm = false;
};

// Precisions of the certified Arb norm route.  Measured, not from a source,
// and revisable: rows rounded to 128 bits left about half the enclosures on
// the degree 10 grh corpus row ambiguous, 256 bits none.  Either way the
// route accepts a norm only when its enclosure holds a unique integer, so the
// precisions change cost, never the norm.
inline constexpr slong kArbCoordinateNormRowPrecision = 256;
inline constexpr slong kArbCoordinateNormPrecision = 128;

// Whether build_norm_prefilter turns the certified Arb norm route on for
// `order`: degree at least 8 and a defining-polynomial coefficient of at
// least 8 bits.  A measured cost crossover, not from a source, and
// revisable: on the grh corpus the exact norm costs more than the Arb dot
// products only on such fields (on sparse or small-coefficient polynomials
// the exact norm is several times cheaper).  The route gives the exact norm
// either way, so the rule changes cost, never the norm.
bool norm_prefilter_prefers_arb_norm(const Order& order) noexcept;

// Sets unique = true and out = N(alpha) for the algebraic integer alpha with
// coordinates `coordinates` (one row of length n) in the basis whose
// weighted Minkowski rows are `rows` (n x n, real places first, then for
// each of the r2 complex places sqrt(2) times the real and the imaginary
// part), when the Arb enclosure of the norm holds exactly one integer;
// otherwise unique = false and out is unchanged.  The norm is the product of
// the conjugates, prod_(real) sigma(alpha) * prod_(complex) |sigma(alpha)|^2
// (Cohen, GTM 138, Proposition 4.3.4: for monic T, Res(T, A) is the product
// of A over the roots of T), and each weighted pair gives
// x^2 + y^2 = 2 |sigma(alpha)|^2.  An algebraic integer has an integral
// norm, so the unique integer of an enclosure is that norm.  That alpha is
// an algebraic integer is the caller's precondition: this helper takes raw
// rows and coordinates, and the guarantee comes from the caller using an
// Order's integer coordinates, since Order::set_basis accepts only a basis
// whose lattice contains 1 and is closed under multiplication.
void weighted_rows_unique_integral_norm(
        bool& unique,
        flint::FmpzRef out,
        ArbCoordinateNorm& scratch,
        flint::ArbMatConstRef rows,
        slong r1,
        slong r2,
        flint::FmpzMatConstRef coordinates,
        slong precision) noexcept;

// Certified Arb norm of the candidate with order coordinates
// `coordinates` / den.  When prefilter.use_arb_coordinate_norm is set,
// den = 1, the order has cached Minkowski rows of the right shape, and the
// enclosure holds a unique integer, sets prefilter.norm_scratch to the norm
// (the value Element::norm gives) and handled = true.  Otherwise handled =
// false and the caller computes the exact norm.  Never builds Minkowski
// rows.
void norm_prefilter_arb_coordinate_norm(
        bool& handled,
        NormPrefilter& prefilter,
        const Order& order,
        flint::FmpzMatConstRef coordinates,
        flint::FmpzConstRef den,
        const DiagnosticsContext* diagnostics) noexcept;

// Turns the order-basis coordinate norm on for `order` (not the equation
// order) when its field has a monic integral defining polynomial f: sets
// prefilter.field_polynomial = f, the order_basis_* data, and
// has_order_basis_norm_polynomial = true; returns that flag.  Otherwise
// the flag is false and the caller computes the norm another way.
// build_norm_prefilter calls it for orders that are not the equation order
// and do not take the Arb route.
bool norm_prefilter_enable_order_basis_norm(NormPrefilter& prefilter,
                                            const Order& order) noexcept;

// Exact norm of the candidate with integral order coordinates
// `coordinates` (den = 1) when prefilter.has_order_basis_norm_polynomial:
// sets prefilter.coordinate_polynomial to a = coordinates *
// order_basis_numerators, so the candidate is a(theta) / D with D =
// order_basis_denominator, prefilter.norm_scratch to Res(f, a) / D^n (the
// value Element::norm gives), and handled = true.  Otherwise handled =
// false and nothing is changed.
void norm_prefilter_order_basis_norm(
        bool& handled,
        NormPrefilter& prefilter,
        flint::FmpzMatConstRef coordinates,
        flint::FmpzConstRef den,
        const DiagnosticsContext* diagnostics) noexcept;

// Sets out to a(theta) / D, a = prefilter.coordinate_polynomial and D =
// order_basis_denominator as left by a handled
// norm_prefilter_order_basis_norm: the element with those order
// coordinates, as element_from_order_coordinates_den gives it.
bool element_from_order_basis_polynomial(Element& out,
                                         NormPrefilter& prefilter) noexcept;

void coordinates_from_lattice_combination(
        flint::FmpzMat& out,
        flint::FmpzMatConstRef coefficients,
        flint::FmpzMatConstRef basis) noexcept;

// `split_prime_search_memo` is the memo of the class-group context the
// prefilter serves (or nullptr for none); see SplitPrimeSearchMemo.
bool build_norm_prefilter(NormPrefilter& out,
                          const FactorBase& base,
                          flint::FmpzConstRef factor_base_bound,
                          bool allow_large_prime,
                          SplitPrimeSearchMemo* split_prime_search_memo =
                                  nullptr) noexcept;

// Smoothness screen on the norm held in prefilter.norm_scratch: accepts
// unless the norm is a nonzero integer with a prime factor outside the
// factor base (one large prime is allowed when allow_large_prime is set).
bool norm_prefilter_accepts_current_norm(
        bool& accepts,
        NormPrefilter& prefilter,
        const DiagnosticsContext* diagnostics) noexcept;

// The factor-base strip loop of the screen, on a remainder n >= 1: divide n
// by g = gcd(product, n), then repeatedly by g = gcd(g, n), until g = 1.
// The fmpz form updates remainder in place (gcd is scratch) and finishes
// on words once remainder is a small fmpz; the word form reduces product
// mod n first, since gcd(product, n) = gcd(product mod n, n), and returns
// the final remainder.  On words each round divides by gcd, gcd^2, gcd^4,
// ... while they divide and then by the same powers descending, which
// removes the same primes.  Both leave the value of the loop above: n with
// every prime of product removed.
void strip_factor_base_primes(flint::FmpzRef remainder,
                              flint::FmpzRef gcd,
                              flint::FmpzConstRef product) noexcept;
ulong strip_factor_base_primes_word(ulong remainder,
                                    flint::FmpzConstRef product) noexcept;

bool reduced_basis_first_row_is_scalar_rational(
        bool& scalar,
        const Order& order,
        flint::FmpzMatConstRef basis) noexcept;

bool element_is_scalar_rational(bool& scalar,
                                const Element& element) noexcept;

// `galois_image` marks a candidate that is a cyclotomic Galois image of a
// stored relation (relation_candidate.cpp, the Galois-image step): it gets
// no images of its own, and on the generator path it runs no goal
// publication, which the step does once for the whole batch.
bool try_coordinate_candidate_den(
        ClassGroupContext& context,
        const Order& order,
        flint::FmpzMat& coordinates,
        flint::FmpzConstRef den,
        NormPrefilter* norm_prefilter,
        ClassGroupRelationSource source,
        slong target_relation_kernel_units,
        slong max_candidates,
        slong max_relations,
        slong& candidates_tried,
        slong& accepted_relations,
        CertificationMode requested_certification,
        bool& goal_reached,
        bool& partial_throttle_exit,
        detail::RelationAdmissionCache* admission_cache = nullptr,
        bool random_relation = false,
        slong* factor_attempts = nullptr,
        slong max_factor_attempts = 0,
        bool* factor_attempt_limit_reached = nullptr,
        Relation* admission_scratch = nullptr,
        OrderCoordinateElementConversion* coordinate_conversion = nullptr,
        bool admission_scratch_base_verified = false,
        bool galois_image = false) noexcept;

bool try_coordinate_candidate(
        ClassGroupContext& context,
        const Order& order,
        flint::FmpzMat& coordinates,
        NormPrefilter* norm_prefilter,
        ClassGroupRelationSource source,
        slong target_relation_kernel_units,
        slong max_candidates,
        slong max_relations,
        slong& candidates_tried,
        slong& accepted_relations,
        CertificationMode requested_certification,
        bool& goal_reached,
        bool& partial_throttle_exit,
        OrderCoordinateElementConversion* coordinate_conversion = nullptr)
        noexcept;

}  // namespace silex::detail::relation_search
