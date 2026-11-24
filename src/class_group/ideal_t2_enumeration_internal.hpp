#pragma once

#include <silex/class_group.hpp>
#include <silex/flint/arb_mat.hpp>

#include <atomic>
#include <vector>

namespace silex::detail {

struct OrderMinkowskiEmbeddingCache;
class TestHookAccess;

}  // namespace silex::detail

namespace silex::detail::relation_search {

// Per-ideal T2 enumeration effort: the enumeration bound targets about
// 4 * kMaxFactorAttempts lattice points.  The factor-base honesty witness
// search may raise both caps in bounded stages (factor_base_honesty.cpp);
// relation search uses them unchanged.
inline constexpr slong kMaxFactorAttempts = 500;
inline constexpr slong kMaxElementSteps =
        4 * kMaxFactorAttempts * kMaxFactorAttempts;

// Starting working precisions (bits) of one T2 enumeration setup, retried at
// ceil(1.2 * precision) up to kT2EnumerationMaxPrecision.  The source starts
// its relation search at 200 bits and its unconditional class-group proof at
// 100, each with that retry (see "Class groups and order units" in
// docs/reference/algorithms_and_sources.rst).  The factor-base honesty witness
// search uses the proof value; every witness it finds is verified exactly, so
// the precision only orders the candidates.
inline constexpr slong kT2EnumerationRelationSearchInitialPrecision = 200;
inline constexpr slong kT2EnumerationProofInitialPrecision = 100;
inline constexpr slong kT2EnumerationMaxPrecision = 1000;

// How the T2 setup forms the reduced rows and their Gram matrix.  `arb`
// forms both in Arb (the relation-search route).  `double_rows` forms them in
// double from the exact reduced basis (order coordinates) and the order's
// Minkowski rows, and falls back to the whole `arb` setup at the same
// precision when the double data is not finite, a basis entry does not fit
// a double exactly, the double Gram-Schmidt pivot test fails, the product of
// the double Gram-Schmidt pivots differs from the exact d = |disc| N(I)^2 by
// more than 2^-20 in log2 (cancellation in the double rows), or no rounding
// scale passes the LLL-bound test.  It is taken at the start precision only;
// precision retries use `arb`.  The factor-base honesty witness search uses
// it: only Gram midpoints in double are read downstream and every witness is
// verified exactly, so the route only orders the candidates.
//
// `exact_quadratic` (degree 2 only; any other degree takes `double_rows`)
// forms the T2 Gram matrix of the ideal's HNF basis exactly from the order's
// trace form and Gauss-reduces it in exact integer arithmetic
// (t2_exact_quadratic_setup below).  When the exact data does not fit the
// double enumeration it takes `double_rows`; when an exact check fails the
// setup fails.  The factor-base honesty witness search uses it and, when the
// enumeration of the exact data finds no witness, enumerates the ideal again
// from the `double_rows` setup.
enum class T2EnumerationGram {
    arb,
    double_rows,
    exact_quadratic,
};

// Which reduced bases the rounding-scale loop of the Arb setup accepts.
// `lll_bounds` (the relation-search route) accepts the first one that meets
// the LLL bounds of the reference ideal LLL.  `lll_bounds_and_determinant`
// (the factor-base honesty witness search) also requires that the product of
// the double Gram-Schmidt pivots of its quadratic-form data reproduce the
// exact d = |disc| N(I)^2 within 2^-20 in log2, the test the double_rows
// route applies to its own data.  A basis reduced from a coarse rounding of a
// badly conditioned order basis can meet the LLL bounds (their slack is
// 2^(n (n - 1) / 2) on the diagonal product) and still be so far from
// reduced in the T2 form that the double Gram-Schmidt of its Gram midpoints
// does not reproduce d; such a basis is then reduced again from the next
// finer full-rank scale, as on a failed bound test.  Both tests only select
// the reduced basis: every witness is verified exactly.
enum class T2BasisAcceptance {
    lll_bounds,
    lll_bounds_and_determinant,
};

struct FiniteIdealT2EnumerationData {
    flint::FmpzMat basis{0, 0};
    std::vector<double> quadratic_form_data;
    double initial_bound_value = 0.0;
    // Rounding scale of the accepted reduced basis; 0 when the basis is the
    // first one with quadratic-form data (no scale was accepted).
    slong rounding_scale = 0;
    // Whether the double_rows route built this data (false after its
    // fallback to the Arb setup).
    bool double_rows = false;
    // Whether the exact_quadratic route built this data.
    bool exact_quadratic = false;
};

// Test-only seam for the T2 double-row setup and its fallbacks.  `arb_only`
// makes the honesty witness search request the Arb setup; `nonfinite_rows`
// makes every double-row setup see a non-finite reduced row, so it falls
// back to the Arb setup; `exhausted` makes the honesty witness search treat
// every enumeration of double-row data as exhausted, so it re-enumerates the
// ideal from the Arb setup.  Every mode other than `off` and
// `exact_quadratic_exhausted` also keeps the honesty witness search off the
// degree-2 exact_quadratic setup, so these seams reach the double-row
// fallbacks on quadratic fields too; `exact_quadratic_off` does only that (the
// honesty search's setup before the exact route).  `exact_quadratic_exhausted`
// makes the honesty witness search treat every enumeration of
// exact_quadratic data as exhausted, so it enumerates the ideal again from
// the double_rows setup.  Only detail::TestHookAccess sets it; production
// code reads it with a relaxed atomic load.
class T2DoubleRowsTestSeams {
public:
    enum class Mode : int {
        off = 0,
        arb_only = 1,
        nonfinite_rows = 2,
        exhausted = 3,
        exact_quadratic_off = 4,
        exact_quadratic_exhausted = 5,
    };
    static Mode mode() noexcept {
        return static_cast<Mode>(mode_.load(std::memory_order_relaxed));
    }

private:
    friend class detail::TestHookAccess;
    inline static std::atomic<int> mode_{0};
};

class FiniteQuadraticFormEnumerationContext {
public:
    bool reset(const std::vector<double>& quadratic_form_data, slong dimension) noexcept;
    bool start(double bound, slong max_element_steps,
               bool skip_first_scalar) noexcept;
    bool next() noexcept;
    bool current_row(flint::FmpzMatRef out) const noexcept;
    slong element_steps() const noexcept;
    bool element_step_limit_reached() const noexcept;

private:
    void clear() noexcept;
    double q(slong row, slong column) const noexcept;
    double v(slong index) const noexcept;
    bool step(slong index) noexcept;

    slong dimension_ = 0;
    std::vector<double> quadratic_form_data_;
    std::vector<slong> coefficients_;
    std::vector<slong> increments_;
    std::vector<double> lengths_;
    std::vector<double> tails_;
    slong level_ = 0;
    slong max_element_steps_ = 0;
    slong skip_first_ = 0;
    slong element_steps_ = 0;
    double bound_ = 0.0;
    bool started_ = false;
    bool exhausted_ = true;
    bool need_outer_step_ = false;
    bool element_step_limit_reached_ = false;
};

bool fmpz_mat_single_row_is_primitive(flint::FmpzMatConstRef row) noexcept;

bool build_finite_ideal_t2_enumeration_data_with_retry(
        FiniteIdealT2EnumerationData& out, const Ideal& ideal,
        const DiagnosticsContext* diagnostics,
        detail::OrderMinkowskiEmbeddingCache* embedding_cache,
        slong target_factor_attempts = kMaxFactorAttempts,
        slong initial_precision =
                kT2EnumerationRelationSearchInitialPrecision,
        T2EnumerationGram gram = T2EnumerationGram::arb,
        T2BasisAcceptance acceptance = T2BasisAcceptance::lll_bounds) noexcept;

double arb_midpoint_double(flint::ArbConstRef value) noexcept;

// value / 2^shift rounded to the nearest integer, ties to even (the rounding
// of arf_get_fmpz with ARF_RND_NEAR), in place; shift >= 1.  It rounds the
// integer LLL input of the T2 double_rows route.
void fmpz_shift_round_nearest_even(flint::FmpzRef value, slong shift) noexcept;

// The midpoints of `rows` as doubles, row-major; false when one is not
// finite.
bool arb_mat_midpoints_double(std::vector<double>& out,
                              const flint::ArbMat& rows) noexcept;

// The T2 Gram matrix, row-major, of the rows reduced_basis * order_rows,
// formed in double: reduced_basis is the exact degree x degree basis in order
// coordinates and order_rows the row-major double Minkowski rows of the order
// basis.  False when a basis entry exceeds 2^53 in absolute value (so it is
// not exactly a double) or a row or Gram value is not finite.
bool reduced_basis_t2_gram_double(std::vector<double>& gram,
                                  flint::FmpzMatConstRef reduced_basis,
                                  const std::vector<double>& order_rows) noexcept;

// One rounding scale of the T2EnumerationGram::double_rows setup on the
// reduced basis `basis` (order coordinates): the double Gram
// (reduced_basis_t2_gram_double), its Gram-Schmidt quadratic-form data in
// quadratic_form_data, the check of the pivot product against
// log2_determinant = log2 d, and the LLL-bound test of the reference ideal
// LLL on the Gram diagonal |b_i|^2.  The first failing step is returned;
// quadratic_form_data is meaningful only for `accepted` and
// `outside_lll_bounds`.
enum class T2DoubleRowsBasis {
    accepted,
    unavailable,
    pivot_failed,
    determinant_mismatch,
    outside_lll_bounds,
};

T2DoubleRowsBasis t2_double_rows_basis_data(
        std::vector<double>& quadratic_form_data,
        flint::FmpzMatConstRef basis,
        const std::vector<double>& order_rows,
        double log2_determinant) noexcept;

// The exact T2 Gram matrix, gram_ij = Tr(b_i tau(b_j)), of the rows b_i of
// `basis` (order coordinates) in a degree-2 order, with tau the identity when
// disc(O) > 0 and complex conjugation when disc(O) < 0, so that
// gram_ii = T2(b_i).  It is formed from the order's trace matrix: in the
// imaginary case Tr(x tau(y)) = Tr(x) Tr(y) - Tr(xy).  False when the order
// is not of degree 2, `basis` has not two columns, or the trace data cannot
// be read.
bool quadratic_t2_gram_exact(flint::FmpzMat& gram, const Order& order,
                             flint::FmpzMatConstRef basis) noexcept;

// The exact_quadratic T2 setup of a degree-2 ideal (see T2EnumerationGram):
// G = H F H^T for the HNF basis H and the trace form F of
// quadratic_t2_gram_exact, Gauss reduction of G = [[a, b], [b, c]] with an
// exact unimodular transform U, and the returned basis U H (order
// coordinates).  `failed` unless det G = |disc(O)| N(I)^2, a > 0,
// a c - b^2 > 0, |det U| = 1, the reduced Gram satisfies |2b| <= a <= c and
// equals the exact Gram of U H.  `unavailable` when a, b or c is above
// 2^53 in absolute value (not exactly a double), the enumeration bound
// cannot be formed, or the reduction reaches its step cap: the caller then
// takes the double_rows setup.  On
// `accepted` the quadratic-form data is (a, b/a, 0, (ac - b^2)/a) and the
// bound is the one the other routes apply to their quadratic-form data.
enum class T2ExactQuadraticSetup {
    accepted,
    unavailable,
    failed,
};

T2ExactQuadraticSetup t2_exact_quadratic_setup(
        FiniteIdealT2EnumerationData& out, const Ideal& ideal,
        slong target_factor_attempts,
        const DiagnosticsContext* diagnostics) noexcept;

// log2 d, d = |disc(O)| N(I)^2 = det(Gram) of the T2 Gram matrix of any basis
// of `ideal`, as the LLL-bound test takes it; NaN when it cannot be read.
double t2_lattice_log2_determinant(const Ideal& ideal) noexcept;

}  // namespace silex::detail::relation_search
