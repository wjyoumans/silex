#pragma once

#include <silex/flint/fmpz_poly.hpp>

#include <flint/fmpz_poly.h>

#include <vector>

namespace silex::detail::relation_search {

// The monic integral field polynomials f whose split-prime search
// (SplitPrimeResultant::add_next_split_prime) ended at its budget with no
// split prime found.  One memo belongs to one class-group context (its
// private storage, cleared with it), so it lives for one class-group
// computation and is shared by the NormPrefilter objects that the relation
// passes of that computation build one after another; a later prefilter
// whose f is equal (fmpz_poly_equal) starts with the search exhausted
// instead of testing the same primes again.  That gives the same result
// because the search is deterministic in f; see add_next_split_prime.
struct SplitPrimeSearchMemo {
    std::vector<flint::FmpzPoly> exhausted_without_split_prime;

    bool contains(const fmpz_poly_struct* f) const noexcept {
        for (const flint::FmpzPoly& entry : exhausted_without_split_prime) {
            if (fmpz_poly_equal(entry.raw(), f) != 0) {
                return true;
            }
        }
        return false;
    }

    void record(const fmpz_poly_struct* f) noexcept {
        if (contains(f)) {
            return;
        }
        exhausted_without_split_prime.emplace_back();
        fmpz_poly_set(exhausted_without_split_prime.back().raw(), f);
    }

    void clear() noexcept { exhausted_without_split_prime.clear(); }
};

}  // namespace silex::detail::relation_search
