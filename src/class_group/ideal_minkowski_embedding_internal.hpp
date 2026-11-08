#pragma once

#include <silex/flint/arb_mat.hpp>
#include <silex/flint/fmpz_mat.hpp>
#include <silex/order.hpp>

#include <utility>
#include <vector>

namespace silex::detail {

struct OrderMinkowskiEmbeddingCache {
    Order order;
    slong embedding_precision = 0;
    flint::ArbMat order_embedding_rows{0, 0};
    bool has_order = false;
    bool has_order_embedding_rows = false;
    // Smallest rounding scale at which a T2 enumeration basis of an ideal of
    // `order` was accepted (ideal_t2_enumeration.cpp), or 0 when none was.
    // The next ideal's scale loop starts there.  It lowers only when the rerun
    // from scale 4 accepts a coarser scale.  Cleared when `order` changes.
    slong t2_rounding_scale_hint = 0;
    // Data derived from order_embedding_rows, valid while
    // has_order_embedding_rows holds and dropped whenever those rows are
    // rebuilt: the row midpoints as doubles, row-major (the order rows of the
    // T2 double_rows route in ideal_t2_enumeration.cpp, filled there), and
    // the midpoints rounded to integers at 2^exponent, by exponent
    // (order_embedding_integer_rows).
    std::vector<double> order_row_midpoints;
    bool has_order_row_midpoints = false;
    std::vector<std::pair<slong, flint::FmpzMat>> order_integer_rows;
};

// The Minkowski rows of `order` at `precision`: the cached rows when `cache`
// holds them for this order and precision, else rows computed into the cache
// (which drops the data derived from the previous rows).  nullptr when the
// rows cannot be computed.  The pointer stays valid until the cache's rows
// are rebuilt.
const flint::ArbMat* cached_order_minkowski_embedding_rows(
        OrderMinkowskiEmbeddingCache& cache,
        const Order& order,
        slong precision,
        const DiagnosticsContext* diagnostics = nullptr) noexcept;

// The midpoints of the cached order rows (cache.order_embedding_rows, which
// must be present) times 2^exponent, each rounded to the nearest integer
// (ties to even), cached by exponent.  nullptr when a midpoint is not finite
// or exponent is negative.  The pointer stays valid until the next call or
// until the cache's rows are rebuilt.
const flint::FmpzMat* order_embedding_integer_rows(
        OrderMinkowskiEmbeddingCache& cache, slong exponent) noexcept;

bool multiply_integer_arb_matrices(flint::ArbMat& out,
                                   flint::FmpzMatConstRef left,
                                   const flint::ArbMat& right,
                                   slong precision) noexcept;

bool build_ideal_minkowski_embedding_rows(
        flint::ArbMat& out,
        flint::FmpzMatConstRef basis,
        const Order& order,
        slong precision,
        OrderMinkowskiEmbeddingCache* cache = nullptr,
        const DiagnosticsContext* diagnostics = nullptr) noexcept;

}  // namespace silex::detail
