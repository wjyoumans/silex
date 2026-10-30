#include <benchmark/benchmark.h>

#include <flint/arb.h>

#include <silex/flint/arb.hpp>
#include <silex/flint/fmpz.hpp>

#include "benchmark_contract.hpp"
#include "zeta/zeta_internal.hpp"

// Times quadratic_dirichlet_l1 (the approximate functional equation for
// L(1, chi_D) with stepped incomplete-gamma blocks) on fundamental
// discriminants of about 1e8 at 64 bits.  Each row checks that the
// enclosure is positive and tight before timing.

namespace {
namespace sflint = silex::flint;

void run(benchmark::State& state, slong discriminant) {
    silex::bench_contract::initialize(state);
    sflint::Fmpz d;
    sflint::fmpz_set_si(sflint::FmpzRef(d), discriminant);
    sflint::Arb value;
    if (!silex::detail::quadratic_dirichlet_l1(
                sflint::ArbRef(value), sflint::FmpzConstRef(d), 64) ||
        !sflint::arb_is_positive(value) ||
        arb_rel_accuracy_bits(value.raw()) < 48) {
        silex::bench_contract::fail(
                state, "enclosure differs from the reference",
                silex::bench_contract::FailureReason::reference_mismatch);
        return;
    }
    for (auto _ : state) {
        bool ok = silex::detail::quadratic_dirichlet_l1(
                sflint::ArbRef(value), sflint::FmpzConstRef(d), 64);
        benchmark::DoNotOptimize(ok);
        if (!ok) {
            silex::bench_contract::fail(
                    state, "evaluation failed during timing",
                    silex::bench_contract::FailureReason::invariant);
            return;
        }
        benchmark::ClobberMemory();
    }
    state.counters["discriminant"] = static_cast<double>(discriminant);
    silex::bench_contract::succeed(state);
}

void BM_quadratic_dirichlet_l1_real_d99999989(benchmark::State& state) {
    run(state, 99999989);
}

void BM_quadratic_dirichlet_l1_imaginary_d99999971(benchmark::State& state) {
    run(state, -99999971);
}

BENCHMARK(BM_quadratic_dirichlet_l1_real_d99999989);
BENCHMARK(BM_quadratic_dirichlet_l1_imaginary_d99999971);

}  // namespace

BENCHMARK_MAIN();
