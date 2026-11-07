#include <benchmark/benchmark.h>

#include <silex/cyclotomic_field.hpp>
#include <silex/element.hpp>
#include <silex/embedding.hpp>
#include <silex/flint/acb.hpp>
#include <silex/flint/fmpz.hpp>
#include <silex/flint/fmpz_mat.hpp>
#include <silex/hom.hpp>
#include <silex/order.hpp>

#include "class_group/cyclotomic_galois_images_internal.hpp"

#include "../benchmark_contract.hpp"

#include <flint/acb.h>
#include <flint/fmpz_mat.h>
#include <flint/ulong_extras.h>

#include <cstddef>
#include <vector>

// Cyclotomic element-layer rows on Q(zeta_41) (degree 40), the largest
// cyclotomic class-unit corpus field: the Galois image matrices the
// class-group Galois-image step prepares, by the family route and by the
// generic FieldHom/OrderHom route on the same order, and the certified
// roots an EmbeddingContext computes (first refine, then a refinement).
namespace {
namespace contract = silex::bench_contract;

constexpr ulong kCyclotomicIndex = 41;
constexpr std::size_t kAutomorphismCount = 39;  // phi(41) - 1

bool maximal_order(silex::Order& out, const silex::NumberField& field) {
    silex::Order equation = silex::Order::equation_order(field);
    silex::Order maximal(field);
    if (!equation.is_defined() || !maximal.maximal_order(equation) ||
        !maximal.has_basis()) {
        return false;
    }
    out = maximal;
    return true;
}

void BM_cyclotomic_galois_images_41(benchmark::State& state) {
    contract::initialize(state);
    silex::CyclotomicField cyclotomic =
            silex::CyclotomicField::by_order(kCyclotomicIndex);
    silex::Order order;
    if (!cyclotomic.is_defined() || !maximal_order(order, cyclotomic.field())) {
        contract::fail(state, "cyclotomic field setup failed",
                       contract::FailureReason::setup);
        return;
    }
    bool all_ok = true;
    std::size_t count = 0;
    for (auto _ : state) {
        silex::detail::CyclotomicGaloisImages images;
        const bool ok =
                silex::detail::prepare_cyclotomic_galois_images(images, order);
        all_ok = all_ok && ok && images.available;
        count = images.image_matrices.size();
        benchmark::DoNotOptimize(images.image_matrices.data());
    }
    benchmark::ClobberMemory();
    if (!all_ok) {
        contract::fail(state, "cyclotomic Galois image preparation failed",
                       contract::FailureReason::operation);
        return;
    }
    state.counters["automorphisms"] = static_cast<double>(count);
    if (count != kAutomorphismCount) {
        contract::fail(state, "wrong automorphism count",
                       contract::FailureReason::invariant);
        return;
    }
    contract::succeed(state);
}

// The same matrices through the public generic route: FieldHom with
// generator image x^k (checked Phi_41(x^k) = 0) and OrderHom::image_matrix.
void BM_cyclotomic_galois_images_41_generic(benchmark::State& state) {
    contract::initialize(state);
    silex::CyclotomicField cyclotomic =
            silex::CyclotomicField::by_order(kCyclotomicIndex);
    silex::Order order;
    if (!cyclotomic.is_defined() || !maximal_order(order, cyclotomic.field())) {
        contract::fail(state, "cyclotomic field setup failed",
                       contract::FailureReason::setup);
        return;
    }
    const silex::NumberField& field = cyclotomic.field();
    silex::Element generator(field);
    if (!generator.gen()) {
        contract::fail(state, "generator setup failed",
                       contract::FailureReason::setup);
        return;
    }
    bool all_ok = true;
    std::size_t count = 0;
    for (auto _ : state) {
        std::vector<silex::flint::FmpzMat> matrices;
        for (ulong k = 2; k < kCyclotomicIndex; ++k) {
            if (n_gcd(k, kCyclotomicIndex) != 1) {
                continue;
            }
            silex::Element image(field);
            silex::flint::Fmpz exponent;
            fmpz_set_ui(exponent.raw(), k);
            silex::FieldHom hom(field, field);
            silex::OrderHom order_hom(order, order);
            silex::flint::FmpzMat matrix(0, 0);
            const bool ok =
                    image.pow_fmpz(generator,
                                   silex::flint::FmpzConstRef(exponent)) &&
                    hom.set_generator_image(image) &&
                    order_hom.set_field_homomorphism(hom) &&
                    order_hom.image_matrix(matrix);
            all_ok = all_ok && ok;
            matrices.emplace_back(std::move(matrix));
        }
        count = matrices.size();
        benchmark::DoNotOptimize(matrices.data());
    }
    benchmark::ClobberMemory();
    if (!all_ok) {
        contract::fail(state, "generic Galois image matrix failed",
                       contract::FailureReason::operation);
        return;
    }
    state.counters["automorphisms"] = static_cast<double>(count);
    if (count != kAutomorphismCount) {
        contract::fail(state, "wrong automorphism count",
                       contract::FailureReason::invariant);
        return;
    }
    contract::succeed(state);
}

// A fresh EmbeddingContext refined to 128 bits, then to 512: the first
// roots and one refinement that keeps each root at its index.
void BM_cyclotomic_embedding_roots_41(benchmark::State& state) {
    contract::initialize(state);
    silex::CyclotomicField cyclotomic =
            silex::CyclotomicField::by_order(kCyclotomicIndex);
    if (!cyclotomic.is_defined()) {
        contract::fail(state, "cyclotomic field setup failed",
                       contract::FailureReason::setup);
        return;
    }
    bool all_ok = true;
    for (auto _ : state) {
        silex::EmbeddingContext embeddings(cyclotomic.field());
        const bool ok = embeddings.refine(128) && embeddings.refine(512);
        all_ok = all_ok && ok;
        benchmark::DoNotOptimize(&embeddings);
    }
    benchmark::ClobberMemory();
    if (!all_ok) {
        contract::fail(state, "cyclotomic root refinement failed",
                       contract::FailureReason::operation);
        return;
    }
    silex::EmbeddingContext embeddings(cyclotomic.field());
    if (!embeddings.refine(512) || embeddings.degree() != 40 ||
        embeddings.signature().r1() != 0) {
        contract::fail(state, "cyclotomic root check setup failed",
                       contract::FailureReason::operation);
        return;
    }
    for (slong i = 0; i < embeddings.degree(); ++i) {
        silex::flint::Acb root;
        if (!embeddings.get_root(silex::flint::AcbRef(root), i) ||
            acb_rel_accuracy_bits(root.raw()) < 512) {
            contract::fail(state, "cyclotomic root accuracy failed",
                           contract::FailureReason::invariant);
            return;
        }
    }
    contract::succeed(state);
}

}  // namespace

BENCHMARK(BM_cyclotomic_galois_images_41);
BENCHMARK(BM_cyclotomic_galois_images_41_generic);
BENCHMARK(BM_cyclotomic_embedding_roots_41);

BENCHMARK_MAIN();
