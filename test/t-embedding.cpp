#include <silex/archimedean.hpp>
#include <silex/cyclotomic_field.hpp>
#include <silex/diagnostics.hpp>
#include <silex/element.hpp>
#include <silex/embedding.hpp>
#include <silex/flint/acb.hpp>
#include <silex/flint/arb.hpp>
#include <silex/flint/arb_vec.hpp>
#include <silex/flint/fmpq.hpp>
#include <silex/flint/fmpq_poly.hpp>
#include <silex/number_field.hpp>

#include "embedding/embedding_internal.hpp"
#include "factored_element/factor_screen_hash_internal.hpp"
#include "test_hook_access.hpp"
#include "test_support.hpp"

#include <flint/acb.h>
#include <flint/arb.h>
#include <flint/arb_fmpz_poly.h>
#include <flint/fmpq.h>
#include <flint/fmpq_poly.h>
#include <flint/ulong_extras.h>

#include <cassert>
#include <cstdint>
#include <cstring>
#include <utility>
#include <vector>

namespace sflint = silex::flint;

namespace {

void poly_x(sflint::FmpqPoly& polynomial) noexcept {
    sflint::fmpq_poly_zero(polynomial);
    sflint::fmpq_poly_set_coeff_si(polynomial, 1, 1);
}

void poly_x2_minus(sflint::FmpqPoly& polynomial, slong a) noexcept {
    sflint::fmpq_poly_zero(polynomial);
    sflint::fmpq_poly_set_coeff_si(polynomial, 2, 1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 0, -a);
}

void poly_x3_minus(sflint::FmpqPoly& polynomial, slong a) noexcept {
    sflint::fmpq_poly_zero(polynomial);
    sflint::fmpq_poly_set_coeff_si(polynomial, 3, 1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 0, -a);
}

silex::NumberField field_by_polynomial(sflint::FmpqPoly& polynomial) noexcept {
    return silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(polynomial));
}

bool contains_si(const acb_t value, slong expected) noexcept {
    return sflint::arb_contains_si(sflint::acb_realref_ptr(value), expected) &&
           sflint::arb_contains_zero(sflint::acb_imagref_ptr(value));
}

bool contains_si(const sflint::Acb& value, slong expected) noexcept {
    return sflint::arb_contains_si(
                   sflint::acb_realref_ptr(value), expected) &&
           sflint::arb_contains_zero(sflint::acb_imagref_ptr(value));
}

bool satisfies_x2_minus(const acb_t root, slong a, slong precision) noexcept {
    sflint::Acb value;
    sflint::acb_mul(value, root, root, precision);
    sflint::acb_sub_si(value, value, a, precision);
    return sflint::acb_contains_zero(value);
}

bool satisfies_x2_minus(
        const sflint::Acb& root, slong a, slong precision) noexcept {
    sflint::Acb value;
    sflint::acb_mul(
            value, sflint::AcbConstRef(root), sflint::AcbConstRef(root), precision);
    sflint::acb_sub_si(value, value, a, precision);
    return sflint::acb_contains_zero(value);
}

bool satisfies_x3_minus(const acb_t root, slong a, slong precision) noexcept {
    sflint::Acb value;
    sflint::acb_pow_ui(value, root, 3, precision);
    sflint::acb_sub_si(value, value, a, precision);
    return sflint::acb_contains_zero(value);
}

bool satisfies_x3_minus(
        const sflint::Acb& root, slong a, slong precision) noexcept {
    sflint::Acb value;
    sflint::acb_pow_ui(value, sflint::AcbConstRef(root), 3, precision);
    sflint::acb_sub_si(value, value, a, precision);
    return sflint::acb_contains_zero(value);
}

// x^2 - 2x + 1 - 3 * 2^-1000, with two real roots 1 +/- sqrt(3) 2^-500.
// Rounding the constant coefficient to fewer than about 1000 bits merges the
// roots, so refining to 128 bits from previous approximations cannot isolate
// them until the working precision reaches 2048 bits (checked with
// acb_poly_find_roots on FLINT 3.6.0).  That is beyond the 8x refine cap.
void close_real_roots_polynomial(sflint::FmpqPoly& polynomial) noexcept {
    sflint::fmpq_poly_zero(polynomial);
    sflint::fmpq_poly_set_coeff_si(polynomial, 2, 1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 1, -2);

    fmpq_t constant;
    fmpq_init(constant);
    fmpz_one(fmpq_denref(constant));
    fmpz_mul_2exp(fmpq_denref(constant), fmpq_denref(constant), 1000);
    fmpz_sub_ui(fmpq_numref(constant), fmpq_denref(constant), 3);
    ::fmpq_poly_set_coeff_fmpq(polynomial.raw(), 0, constant);
    fmpq_clear(constant);
}

silex::NumberField close_real_roots_field() noexcept {
    sflint::FmpqPoly polynomial;
    close_real_roots_polynomial(polynomial);
    return field_by_polynomial(polynomial);
}

struct RefineProfileCounters {
    slong find_roots = 0;
    slong full_roots_fallback = 0;
    slong initial_roots = 0;
    slong initial_roots_fallback = 0;
    slong full_roots = 0;
    slong no_signature = 0;
    slong events = 0;
    slong root_powers_hit = 0;
    slong cyclotomic_roots = 0;
    slong cyclotomic_roots_fallback = 0;
};

void refine_profile_callback(void* user,
                             silex::DiagnosticsModule,
                             silex::ProfileEvent event,
                             const char*,
                             const char* label) noexcept {
    RefineProfileCounters* counters =
            static_cast<RefineProfileCounters*>(user);
    ++counters->events;
    if (label == nullptr) {
        return;
    }
    if (event == silex::ProfileEvent::event &&
        std::strcmp(label,
                    "element.embedding.evaluate_all_root_powers_hit") == 0) {
        ++counters->root_powers_hit;
    }
    if (event == silex::ProfileEvent::begin_scope &&
        std::strcmp(label,
                    "element.embedding.refine_from_initial.find_roots") == 0) {
        ++counters->find_roots;
    }
    if (event == silex::ProfileEvent::event &&
        std::strcmp(label, "element.embedding.refine.full_roots_fallback") ==
                0) {
        ++counters->full_roots_fallback;
    }
    if (event == silex::ProfileEvent::begin_scope &&
        std::strcmp(label, "element.embedding.refine.initial_roots") == 0) {
        ++counters->initial_roots;
    }
    if (event == silex::ProfileEvent::event &&
        std::strcmp(label,
                    "element.embedding.refine.initial_roots_fallback") == 0) {
        ++counters->initial_roots_fallback;
    }
    if (event == silex::ProfileEvent::begin_scope &&
        std::strcmp(label, "element.embedding.refine.full_roots") == 0) {
        ++counters->full_roots;
    }
    if (event == silex::ProfileEvent::event &&
        std::strcmp(label, "element.embedding.refine.no_signature") == 0) {
        ++counters->no_signature;
    }
    if (event == silex::ProfileEvent::event &&
        std::strcmp(label, "element.embedding.refine.cyclotomic_roots") == 0) {
        ++counters->cyclotomic_roots;
    }
    if (event == silex::ProfileEvent::event &&
        std::strcmp(label,
                    "element.embedding.refine.cyclotomic_roots_fallback") ==
                0) {
        ++counters->cyclotomic_roots_fallback;
    }
}

int test_degree_one() {
    sflint::FmpqPoly polynomial;
    poly_x(polynomial);

    silex::NumberField field = field_by_polynomial(polynomial);

    silex::EmbeddingContext embeddings(field);
    assert(embeddings.is_defined());
    assert(embeddings.degree() == 1);
    assert(embeddings.refine(64));
    assert(embeddings.is_set());
    assert(embeddings.precision() == 64);
    assert(embeddings.refine(32));
    assert(embeddings.precision() == 64);

    silex::Element value(field);
    assert(value.set_si(7));

    sflint::Acb out;
    assert(embeddings.evaluate(sflint::AcbRef(out), value, 0, 64));
    assert(contains_si(out, 7));

    sflint::acb_set_si(out, -123);
    assert(!embeddings.evaluate(sflint::AcbRef(out), value, 1, 64));
    assert(sflint::acb_equal_si(out, -123));
    assert(!embeddings.evaluate(sflint::AcbRef(out), value, -1, 64));
    assert(sflint::acb_equal_si(out, -123));
    assert(!embeddings.evaluate(sflint::AcbRef(out), value, 0, 0));
    assert(sflint::acb_equal_si(out, -123));

    sflint::AcbVec all(1);
    assert(embeddings.evaluate_all(sflint::AcbVecRef(all), value, 64));
    assert(contains_si(all.data() + 0, 7));
    return 0;
}

int test_quadratic_real() {
    sflint::FmpqPoly polynomial;
    poly_x2_minus(polynomial, 2);

    silex::NumberField field = field_by_polynomial(polynomial);

    silex::EmbeddingContext embeddings(field);
    assert(embeddings.refine(128));
    assert(embeddings.signature().r1() == 2);
    assert(embeddings.signature().r2() == 0);

    silex::Element theta(field);
    assert(theta.gen());

    sflint::AcbVec values(2);
    assert(embeddings.evaluate_all(sflint::AcbVecRef(values), theta, 128));
    assert(satisfies_x2_minus(values.data() + 0, 2, 128));
    assert(satisfies_x2_minus(values.data() + 1, 2, 128));
    assert(sflint::arb_contains_zero(acb_imagref(values.data() + 0)));
    assert(sflint::arb_contains_zero(acb_imagref(values.data() + 1)));
    return 0;
}

int test_quadratic_complex() {
    sflint::FmpqPoly polynomial;
    poly_x2_minus(polynomial, -1);

    silex::NumberField field = field_by_polynomial(polynomial);

    silex::EmbeddingContext embeddings(field);
    assert(embeddings.refine(128));
    assert(embeddings.signature().r1() == 0);
    assert(embeddings.signature().r2() == 1);

    sflint::Acb root0;
    sflint::Acb root1;
    assert(embeddings.get_root(sflint::AcbRef(root0), 0));
    assert(embeddings.get_root(sflint::AcbRef(root1), 1));
    assert(satisfies_x2_minus(root0, -1, 128));
    assert(satisfies_x2_minus(root1, -1, 128));
    assert(sflint::arb_contains_zero(sflint::acb_realref_ptr(root0)));
    assert(sflint::arb_contains_zero(sflint::acb_realref_ptr(root1)));
    assert(sflint::arb_is_positive(sflint::acb_imagref_ptr(root0)));
    assert(sflint::arb_is_negative(sflint::acb_imagref_ptr(root1)));
    return 0;
}

int test_cubic_trace_norm() {
    sflint::FmpqPoly polynomial;
    poly_x3_minus(polynomial, 2);

    silex::NumberField field = field_by_polynomial(polynomial);

    silex::Element theta(field);
    assert(theta.gen());

    silex::EmbeddingContext embeddings(field);
    assert(embeddings.refine(160));
    assert(embeddings.signature().r1() == 1);
    assert(embeddings.signature().r2() == 1);

    sflint::AcbVec values(3);
    assert(embeddings.evaluate_all(sflint::AcbVecRef(values), theta, 160));
    for (slong i = 0; i < 3; ++i) {
        assert(satisfies_x3_minus(values.data() + i, 2, 160));
    }
    assert(sflint::arb_contains_zero(
            sflint::acb_imagref_ptr(values.data() + 0)));
    assert(sflint::arb_is_positive(
            sflint::acb_imagref_ptr(values.data() + 1)));
    assert(sflint::arb_is_negative(
            sflint::acb_imagref_ptr(values.data() + 2)));

    sflint::Acb sum;
    sflint::acb_add(sum, values.data() + 0, values.data() + 1, 160);
    sflint::acb_add(sum, sum, values.data() + 2, 160);

    sflint::Fmpq trace;
    assert(theta.trace(sflint::FmpqRef(trace)));
    assert(sflint::acb_contains_fmpq(sum, trace));

    sflint::Acb product;
    sflint::acb_mul(product, values.data() + 0, values.data() + 1, 160);
    sflint::acb_mul(product, product, values.data() + 2, 160);

    sflint::Fmpq norm;
    assert(theta.norm(sflint::FmpqRef(norm)));
    assert(sflint::acb_contains_fmpq(product, norm));

    silex::Element theta_plus_one(field);
    silex::Element one(field);
    assert(one.set_si(1));
    assert(theta_plus_one.add(theta, one));
    assert(embeddings.evaluate_all(
            sflint::AcbVecRef(values), theta_plus_one, 160));
    for (slong i = 0; i < 3; ++i) {
        sflint::Acb shifted;
        ::acb_sub_si(shifted.raw(), values.data() + i, 1, 160);
        assert(satisfies_x3_minus(shifted, 2, 160));
    }

    assert(embeddings.evaluate_all(
            sflint::AcbVecRef(values), theta_plus_one, 256));
    for (slong i = 0; i < 3; ++i) {
        sflint::Acb shifted;
        ::acb_sub_si(shifted.raw(), values.data() + i, 1, 256);
        assert(satisfies_x3_minus(shifted, 2, 256));
    }
    return 0;
}

int test_undefined_field_failure() {
    silex::test::check_square_rejected();

    silex::NumberField undefined;
    silex::EmbeddingContext embeddings(undefined);
    assert(!embeddings.is_defined());
    assert(!embeddings.refine(64));
    assert(!embeddings.is_set());

    silex::Element theta(undefined);
    assert(!theta.gen());

    sflint::Acb out;
    sflint::acb_set_si(out, -123);
    assert(!embeddings.evaluate(sflint::AcbRef(out), theta, 0, 64));
    assert(sflint::acb_equal_si(out, -123));

    sflint::AcbVec values(2);
    sflint::acb_set_si(values.data() + 0, -55);
    sflint::acb_set_si(values.data() + 1, -66);
    assert(!embeddings.evaluate_all(sflint::AcbVecRef(values), theta, 64));
    assert(sflint::acb_equal_si(values.data() + 0, -55));
    assert(sflint::acb_equal_si(values.data() + 1, -66));

    assert(!embeddings.get_root(sflint::AcbRef(out), 0));
    assert(sflint::acb_equal_si(out, -123));
    return 0;
}

int test_failure_preserves_output() {
    silex::NumberField field = silex::test::nonsquarefree_field();

    silex::EmbeddingContext embeddings(field);

    // A field whose defining polynomial is not squarefree has no signature
    // (define() cannot isolate its roots into r1 real and r2 complex-pair
    // places), so refine() fails closed at the `sig_.degree() != degree_`
    // check and reports it as `element.embedding.refine.no_signature`
    // (T-022) rather than falling through to root isolation.
    silex::DiagnosticsContext diagnostics;
    silex::diagnostics_context_init(diagnostics);
    RefineProfileCounters counters;
    silex::diagnostics_set_profiling(
            diagnostics, true,
            silex::diagnostics_module_bit(silex::DiagnosticsModule::element),
            refine_profile_callback, &counters);

    assert(!embeddings.refine(64, &diagnostics));
    assert(!embeddings.is_set());
#if defined(SILEX_ENABLE_PROFILING) && SILEX_ENABLE_PROFILING
    assert(counters.no_signature == 1);
    assert(counters.find_roots == 0);
    assert(counters.full_roots_fallback == 0);
#else
    assert(counters.events == 0);
#endif

    silex::Element theta(field);
    assert(theta.gen());

    sflint::Acb out;
    sflint::acb_set_si(out, -123);
    assert(!embeddings.evaluate(sflint::AcbRef(out), theta, 0, 64));
    assert(sflint::acb_equal_si(out, -123));

    sflint::AcbVec values(2);
    sflint::acb_set_si(values.data() + 0, -55);
    sflint::acb_set_si(values.data() + 1, -66);
    assert(!embeddings.evaluate_all(sflint::AcbVecRef(values), theta, 64));
    assert(sflint::acb_equal_si(values.data() + 0, -55));
    assert(sflint::acb_equal_si(values.data() + 1, -66));

    assert(!embeddings.get_root(sflint::AcbRef(out), 0));
    assert(sflint::acb_equal_si(out, -123));
    return 0;
}

int test_move_swap_and_clear() {
    sflint::FmpqPoly quadratic_polynomial;
    poly_x2_minus(quadratic_polynomial, 2);

    silex::NumberField quadratic = field_by_polynomial(quadratic_polynomial);

    silex::EmbeddingContext quadratic_embeddings(quadratic);
    assert(quadratic_embeddings.refine(128));

    silex::EmbeddingContext moved(std::move(quadratic_embeddings));
    assert(moved.is_defined());
    assert(moved.parent() != nullptr &&
           moved.parent()->has_same_data(quadratic));
    assert(moved.degree() == 2);
    assert(moved.is_set());
    assert(moved.precision() == 128);
    assert(!quadratic_embeddings.is_defined());

    sflint::Acb root;
    assert(moved.get_root(sflint::AcbRef(root), 0));
    assert(satisfies_x2_minus(root, 2, 128));

    sflint::FmpqPoly cubic_polynomial;
    poly_x3_minus(cubic_polynomial, 2);

    silex::NumberField cubic = field_by_polynomial(cubic_polynomial);

    silex::EmbeddingContext cubic_embeddings(cubic);
    assert(cubic_embeddings.refine(160));

    swap(moved, cubic_embeddings);
    assert(moved.parent() != nullptr &&
           moved.parent()->has_same_data(cubic));
    assert(moved.degree() == 3);
    assert(moved.precision() == 160);
    assert(cubic_embeddings.parent() != nullptr &&
           cubic_embeddings.parent()->has_same_data(quadratic));
    assert(cubic_embeddings.degree() == 2);
    assert(cubic_embeddings.precision() == 128);

    assert(moved.get_root(sflint::AcbRef(root), 0));
    assert(satisfies_x3_minus(root, 2, 160));
    assert(cubic_embeddings.get_root(sflint::AcbRef(root), 0));
    assert(satisfies_x2_minus(root, 2, 128));

    silex::EmbeddingContext assigned;
    assigned = std::move(moved);
    assert(assigned.parent() != nullptr &&
           assigned.parent()->has_same_data(cubic));
    assert(assigned.degree() == 3);
    assert(assigned.is_set());
    assert(!moved.is_defined());

    assigned.clear();
    assert(!assigned.is_defined());
    assert(assigned.parent() == nullptr);
    assert(assigned.degree() == 0);
    assert(!assigned.is_set());
    assert(assigned.precision() == 0);
    assert(assigned.signature().degree() == 0);
    return 0;
}

int test_define_failure_preserves_context() {
    sflint::FmpqPoly polynomial;
    poly_x2_minus(polynomial, -1);

    silex::NumberField field = field_by_polynomial(polynomial);

    silex::EmbeddingContext embeddings(field);
    assert(embeddings.refine(96));

    silex::NumberField undefined;
    assert(!embeddings.define(undefined));
    assert(embeddings.parent() != nullptr &&
           embeddings.parent()->has_same_data(field));
    assert(embeddings.degree() == 2);
    assert(embeddings.is_set());
    assert(embeddings.precision() == 96);

    sflint::Acb root;
    assert(embeddings.get_root(sflint::AcbRef(root), 0));
    assert(satisfies_x2_minus(root, -1, 96));
    return 0;
}

int test_signature_before_refine() {
    sflint::FmpqPoly polynomial;
    poly_x3_minus(polynomial, 2);
    silex::NumberField cubic = field_by_polynomial(polynomial);

    silex::EmbeddingContext embeddings(cubic);
    assert(embeddings.is_defined());
    assert(!embeddings.is_set());
    assert(embeddings.signature().r1() == 1);
    assert(embeddings.signature().r2() == 1);
    assert(embeddings.refine(64));
    assert(embeddings.signature().r1() == 1);
    assert(embeddings.signature().r2() == 1);

    silex::EmbeddingContext quartic(silex::test::close_imaginary_pairs_field());
    assert(!quartic.is_set());
    assert(quartic.signature().r1() == 0);
    assert(quartic.signature().r2() == 2);

    silex::EmbeddingContext deferred;
    assert(deferred.signature().degree() == 0);
    assert(deferred.define(cubic));
    assert(!deferred.is_set());
    assert(deferred.signature().r1() == 1);
    assert(deferred.signature().r2() == 1);

    // The signature is recomputed for the new parent on redefinition.
    poly_x2_minus(polynomial, -1);
    assert(deferred.define(field_by_polynomial(polynomial)));
    assert(deferred.signature().r1() == 0);
    assert(deferred.signature().r2() == 1);

    silex::EmbeddingContext undefined;
    assert(undefined.signature().degree() == 0);
    return 0;
}

int test_place_order_stable_across_refine() {
    silex::NumberField field = silex::test::close_imaginary_pairs_field();
    silex::EmbeddingContext embeddings(field);
    assert(embeddings.refine(64));

    sflint::AcbVec low(4);
    for (slong i = 0; i < 4; ++i) {
        assert(embeddings.get_root(sflint::AcbRef(low.data() + i), i));
    }

    assert(embeddings.refine(512));
    assert(embeddings.precision() == 512);
    assert(embeddings.signature().r1() == 0);
    assert(embeddings.signature().r2() == 2);

    sflint::AcbVec high(4);
    for (slong i = 0; i < 4; ++i) {
        assert(embeddings.get_root(sflint::AcbRef(high.data() + i), i));
        assert(::acb_rel_accuracy_bits(high.data() + i) >= 512);
        // Place i still refers to the same complex root.
        assert(::acb_overlaps(high.data() + i, low.data() + i) != 0);
        for (slong j = 0; j < 4; ++j) {
            if (j != i) {
                assert(::acb_overlaps(high.data() + i, low.data() + j) == 0);
            }
        }
    }
    // Complex places keep the positive-imaginary root first and its conjugate
    // second.
    for (slong pair = 0; pair < 2; ++pair) {
        acb_srcptr positive = high.data() + 2 * pair;
        acb_srcptr negative = high.data() + 2 * pair + 1;
        assert(::arb_is_positive(acb_imagref(positive)) != 0);
        sflint::Acb conjugate;
        ::acb_conj(conjugate.raw(), positive);
        assert(::acb_equal(conjugate.raw(), negative) != 0);
    }

    // The input really is adversarial for the naive comparator: sorting the
    // 64-bit and 512-bit root vectors with _acb_vec_sort_pretty puts
    // different conjugate pairs first.
    sflint::AcbVec low_sorted(4);
    sflint::AcbVec high_sorted(4);
    ::_acb_vec_set(low_sorted.data(), low.data(), 4);
    ::_acb_vec_set(high_sorted.data(), high.data(), 4);
    ::_acb_vec_sort_pretty(low_sorted.data(), 4);
    ::_acb_vec_sort_pretty(high_sorted.data(), 4);
    assert(::arb_is_negative(acb_realref(low_sorted.data() + 0)) != 0);
    assert(::arb_is_positive(acb_realref(high_sorted.data() + 0)) != 0);

    // A further refine keeps the order as well.
    assert(embeddings.refine(2048));
    for (slong i = 0; i < 4; ++i) {
        sflint::Acb root;
        assert(embeddings.get_root(sflint::AcbRef(root), i));
        assert(::acb_overlaps(root.raw(), low.data() + i) != 0);
    }
    return 0;
}

slong min_root_accuracy(const silex::EmbeddingContext& embeddings,
                        slong degree) noexcept {
    slong accuracy = WORD_MAX;
    for (slong i = 0; i < degree; ++i) {
        sflint::Acb root;
        assert(embeddings.get_root(sflint::AcbRef(root), i));
        accuracy = FLINT_MIN(accuracy, ::acb_rel_accuracy_bits(root.raw()));
    }
    return accuracy;
}

// A request at or below the accuracy the stored roots already have is met by
// those roots: the refine keeps them unchanged and runs no root finding.
// FLINT 3.6.0 acb_poly_find_roots does not stop early when every initial root
// is already more accurate than the working precision, so refining such
// roots ran all of its iterations.
int test_refine_keeps_accurate_roots() {
    silex::NumberField field = silex::test::close_imaginary_pairs_field();
    silex::EmbeddingContext embeddings(field);
    assert(embeddings.refine(64));
    assert(embeddings.refine(128));

    const slong accuracy = min_root_accuracy(embeddings, 4);
    // The refined roots are more accurate than requested.
    assert(accuracy > 128);

    sflint::AcbVec before(4);
    for (slong i = 0; i < 4; ++i) {
        assert(embeddings.get_root(sflint::AcbRef(before.data() + i), i));
    }

    silex::DiagnosticsContext diagnostics;
    silex::diagnostics_context_init(diagnostics);
    RefineProfileCounters counters;
    silex::diagnostics_set_profiling(
            diagnostics, true,
            silex::diagnostics_module_bit(silex::DiagnosticsModule::element),
            refine_profile_callback, &counters);

    assert(embeddings.refine(accuracy, &diagnostics));
    assert(embeddings.precision() == accuracy);
    for (slong i = 0; i < 4; ++i) {
        sflint::Acb root;
        assert(embeddings.get_root(sflint::AcbRef(root), i));
        assert(::acb_equal(root.raw(), before.data() + i) != 0);
    }
    assert(counters.find_roots == 0);
    assert(counters.full_roots_fallback == 0);

    // Evaluation at the new precision uses the kept roots.
    silex::Element theta(field);
    assert(theta.gen());
    sflint::AcbVec values(4);
    assert(embeddings.evaluate_all(sflint::AcbVecRef(values), theta,
                                   accuracy));
    for (slong i = 0; i < 4; ++i) {
        assert(::acb_overlaps(values.data() + i, before.data() + i) != 0);
    }

    // A request beyond the stored accuracy still refines.
    assert(embeddings.refine(accuracy + 1));
    assert(min_root_accuracy(embeddings, 4) >= accuracy + 1);
    return 0;
}

// Refinement from the previous roots starts a few guard bits above the
// requested precision, so a refine that succeeds from the previous roots
// needs one root-finding call rather than a retry at double precision.
int test_refine_from_previous_roots_single_attempt() {
    silex::NumberField field = silex::test::close_imaginary_pairs_field();
    silex::EmbeddingContext embeddings(field);
    assert(embeddings.refine(64));

    silex::DiagnosticsContext diagnostics;
    silex::diagnostics_context_init(diagnostics);
    RefineProfileCounters counters;
    silex::diagnostics_set_profiling(
            diagnostics, true,
            silex::diagnostics_module_bit(silex::DiagnosticsModule::element),
            refine_profile_callback, &counters);

    for (slong precision = 256; precision <= 4096; precision *= 2) {
        assert(embeddings.refine(precision, &diagnostics));
        assert(embeddings.precision() == precision);
        assert(min_root_accuracy(embeddings, 4) >= precision);
    }
#if defined(SILEX_ENABLE_PROFILING) && SILEX_ENABLE_PROFILING
    // One attempt per refine with FLINT 3.6.0.
    assert(counters.find_roots == 5);
    assert(counters.full_roots_fallback == 0);
#else
    assert(counters.events == 0);
#endif
    return 0;
}

int test_refine_precision_cap() {
    silex::NumberField field = close_real_roots_field();
    silex::EmbeddingContext embeddings(field);
    assert(embeddings.signature().r1() == 2);
    assert(embeddings.refine(64));

    sflint::AcbVec low(2);
    for (slong i = 0; i < 2; ++i) {
        assert(embeddings.get_root(sflint::AcbRef(low.data() + i), i));
    }
    assert(::acb_overlaps(low.data() + 0, low.data() + 1) == 0);
    // Isolating the close roots already made them far more accurate than
    // 128 bits, so a public refine to 128 bits keeps them; the cap is
    // exercised on the refinement from the previous roots directly.
    assert(min_root_accuracy(embeddings, 2) >= 128);

    silex::DiagnosticsContext diagnostics;
    silex::diagnostics_context_init(diagnostics);
    RefineProfileCounters counters;
    silex::diagnostics_set_profiling(
            diagnostics, true,
            silex::diagnostics_module_bit(silex::DiagnosticsModule::element),
            refine_profile_callback, &counters);

    sflint::FmpqPoly polynomial;
    close_real_roots_polynomial(polynomial);
    sflint::AcbVec roots(2);
    ::_acb_vec_set(roots.data(), low.data(), 2);
    const silex::detail::RootRefinementStatus status =
            silex::detail::refine_roots_from_initial(
                    roots.data(), low.data(), polynomial.raw(), 2, 2, 128,
                    &diagnostics);

    // At most the working precisions 160 = 128 + 32 guard bits, 320, 640
    // and 1280 = 8 * 160 are tried from the previous roots.  With FLINT
    // 3.6.0 all four fail to isolate the roots (the uncapped loop would go on
    // to 2048 bits) and the refinement stops at the cap.
    assert(status == silex::detail::RootRefinementStatus::precision_cap);
#if defined(SILEX_ENABLE_PROFILING) && SILEX_ENABLE_PROFILING
    assert(counters.events > 0);
    assert(counters.find_roots == 4);
#else
    assert(counters.events == 0);
#endif

    // The public refine still returns roots at the requested accuracy in the
    // published place order.
    assert(embeddings.refine(128));
    assert(embeddings.precision() == 128);
    for (slong i = 0; i < 2; ++i) {
        sflint::Acb root;
        assert(embeddings.get_root(sflint::AcbRef(root), i));
        assert(::acb_rel_accuracy_bits(root.raw()) >= 128);
        assert(::arb_is_zero(acb_imagref(root.raw())) != 0);
        assert(::acb_overlaps(root.raw(), low.data() + i) != 0);
        assert(::acb_overlaps(root.raw(), low.data() + (1 - i)) == 0);
    }
    return 0;
}

// The roots of `field`'s defining polynomial isolated by FLINT
// arb_fmpz_poly_complex_roots at `precision`, the first isolation before the
// low-precision start.
void full_isolation_roots(sflint::AcbVec& roots,
                          const silex::NumberField& field,
                          slong precision) noexcept {
    sflint::FmpzPoly numerator;
    ::fmpq_poly_get_numerator(numerator.raw(),
                              field.raw_flint_field()->pol);
    ::arb_fmpz_poly_complex_roots(roots.data(), numerator.raw(), 0,
                                  precision);
}

// x^n - x - 1.
silex::NumberField trinomial_field(slong n) noexcept {
    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_set_coeff_si(polynomial, n, 1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 1, -1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 0, -1);
    return field_by_polynomial(polynomial);
}

// x^n + 1.
silex::NumberField binomial_plus_one_field(slong n) noexcept {
    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_set_coeff_si(polynomial, n, 1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 0, 1);
    return field_by_polynomial(polynomial);
}

// x^6 + x^5 + x^4 + x^3 + x^2 + x + 1, the seventh cyclotomic polynomial.
silex::NumberField cyclotomic_7_field() noexcept {
    sflint::FmpqPoly polynomial;
    for (slong i = 0; i <= 6; ++i) {
        sflint::fmpq_poly_set_coeff_si(polynomial, i, 1);
    }
    return field_by_polynomial(polynomial);
}

enum class InitialRoute { same_order, matched_only, full_isolation };

// The first refine above 32 bits isolates the roots at 32 bits and refines
// them from there.  The refined roots must be what full isolation at the
// requested precision gives up to the balls: the same roots, each accurate to
// the request and apart from every other root's ball, and in the same place
// order whenever FLINT's sort decides every comparison at that accuracy.
//
// close_imaginary_pairs_field is the exception (matched_only): its roots near
// -1 + i and 4 + i have imaginary parts about 2^-300 apart.  Balls accurate
// to 264 bits cannot order them by |Im|, so FLINT's sort falls back to the
// real part, while full isolation works at 512 bits, orders them by |Im|,
// and puts the pairs the other way round.  Both are orders FLINT documents
// (complex pairs in arbitrary order); only the matching is checked there.
//
// A polynomial in x^k for k > 1, such as x^8 + 1, keeps full isolation, which
// FLINT does on the deflated polynomial.
int test_initial_isolation_matches_full_isolation() {
    // Phi_7 and x^8 + 1 = Phi_16 take the cyclotomic roots by default; this
    // test is about the generic route, so it forces that route on them.
    silex::detail::TestHookAccess::set_generic_cyclotomic_roots(true);
    const slong precision = 264;
    struct Case {
        silex::NumberField field;
        InitialRoute route;
    };
    Case cases[] = {
            {trinomial_field(19), InitialRoute::same_order},
            {trinomial_field(16), InitialRoute::same_order},
            {cyclotomic_7_field(), InitialRoute::same_order},
            {silex::test::close_imaginary_pairs_field(),
             InitialRoute::matched_only},
            {binomial_plus_one_field(8), InitialRoute::full_isolation}};
    for (const Case& c : cases) {
        const silex::NumberField& field = c.field;
        silex::EmbeddingContext embeddings(field);
        const slong degree = embeddings.degree();
        const slong num_real = embeddings.signature().r1();
        const bool refined = c.route != InitialRoute::full_isolation;

        silex::DiagnosticsContext diagnostics;
        silex::diagnostics_context_init(diagnostics);
        RefineProfileCounters counters;
        silex::diagnostics_set_profiling(
                diagnostics, true,
                silex::diagnostics_module_bit(
                        silex::DiagnosticsModule::element),
                refine_profile_callback, &counters);
        assert(embeddings.refine(precision, &diagnostics));
#if defined(SILEX_ENABLE_PROFILING) && SILEX_ENABLE_PROFILING
        // The refined route, not the fallback, with FLINT 3.6.0.
        assert(counters.initial_roots == (refined ? 1 : 0));
        assert((counters.find_roots >= 1) == refined);
        assert(counters.initial_roots_fallback == 0);
        assert(counters.full_roots == (refined ? 0 : 1));
#else
        assert(counters.events == 0);
#endif

        sflint::AcbVec full(degree);
        full_isolation_roots(full, field, precision);
        for (slong i = 0; i < degree; ++i) {
            sflint::Acb root;
            assert(embeddings.get_root(sflint::AcbRef(root), i));
            assert(::acb_rel_accuracy_bits(root.raw()) >= precision);
            assert((i < num_real) ==
                   (::arb_is_zero(acb_imagref(root.raw())) != 0));
            // Each complex place is its upper root followed by the exact
            // conjugate.
            if (i >= num_real && (i - num_real) % 2 == 0) {
                assert(::arb_is_positive(acb_imagref(root.raw())) != 0);
                sflint::Acb next;
                assert(embeddings.get_root(sflint::AcbRef(next), i + 1));
                sflint::Acb conjugate;
                ::acb_conj(conjugate.raw(), root.raw());
                assert(::acb_equal(next.raw(), conjugate.raw()) != 0);
            }
            if (!refined) {
                assert(::acb_equal(root.raw(), full.data() + i) != 0);
            }
            slong matches = 0;
            for (slong j = 0; j < degree; ++j) {
                const bool overlaps =
                        ::acb_overlaps(root.raw(), full.data() + j) != 0;
                matches += overlaps ? 1 : 0;
                if (c.route != InitialRoute::matched_only) {
                    assert(overlaps == (i == j));
                }
            }
            assert(matches == 1);
        }
    }
    silex::detail::TestHookAccess::set_generic_cyclotomic_roots(false);
    return 0;
}

// Each root at index i is an upper root with certified positive imaginary
// part followed by its exact conjugate (no real places), accurate to
// `precision`.
void assert_cyclotomic_root_layout(const silex::EmbeddingContext& embeddings,
                                   slong precision) {
    const slong degree = embeddings.degree();
    assert(embeddings.signature().r1() == 0);
    for (slong i = 0; i < degree; i += 2) {
        sflint::Acb upper;
        sflint::Acb lower;
        sflint::Acb conjugate;
        assert(embeddings.get_root(sflint::AcbRef(upper), i));
        assert(embeddings.get_root(sflint::AcbRef(lower), i + 1));
        assert(::arb_is_positive(acb_imagref(upper.raw())) != 0);
        ::acb_conj(conjugate.raw(), upper.raw());
        assert(::acb_equal(lower.raw(), conjugate.raw()) != 0);
        assert(::acb_rel_accuracy_bits(upper.raw()) >= precision);
    }
}

// On Q(zeta_n), n with degree above two, refine() takes the roots from
// certified values of zeta_n^k.  Against the generic route on the same field
// (forced through the test seam), every root and every element embedding
// overlaps the generic ball at the same index, at the first refine and after
// a refinement to a higher precision; the refinement keeps each root at its
// index; each ball holds the exact root zeta_n^k it overlaps; and the
// layout is upper root then exact conjugate.  The indices cover prime,
// prime-power, composite and n = 2 mod 4 orders, and polynomials in x^k
// (Phi_8, Phi_9, Phi_12, ...) that the generic route isolates in full.
int test_cyclotomic_roots_match_generic() {
    const ulong indices[] = {5,  7,  8,  9,  10, 12, 14, 15, 16, 18, 20,
                             21, 24, 25, 27, 30, 32, 36, 37, 41, 64, 84};
    const slong precisions[] = {20, 64, 300};
    for (ulong n : indices) {
        silex::NumberField field =
                silex::CyclotomicField::by_order(n).field();
        silex::EmbeddingContext family(field);
        silex::EmbeddingContext generic(field);
        const slong degree = family.degree();
        assert(degree == static_cast<slong>(n_euler_phi(n)));

        // Elements: the generator and 1 + 2x - 3x^2 + x^(d-1) / 5.
        silex::Element generator(field);
        assert(generator.gen());
        silex::Element mixed(field);
        {
            sflint::FmpqPoly polynomial;
            sflint::fmpq_poly_set_coeff_si(polynomial, 0, 1);
            sflint::fmpq_poly_set_coeff_si(polynomial, 1, 2);
            sflint::fmpq_poly_set_coeff_si(polynomial, 2, -3);
            sflint::Fmpq fifth;
            ::fmpq_set_si(fifth.raw(), 1, 5);
            ::fmpq_poly_set_coeff_fmpq(polynomial.raw(), degree - 1,
                                       fifth.raw());
            assert(mixed.set_fmpq_poly(sflint::FmpqPolyConstRef(polynomial)));
        }

        sflint::AcbVec previous(degree);
        for (std::size_t step = 0;
             step < sizeof(precisions) / sizeof(precisions[0]); ++step) {
            const slong precision = precisions[step];
            silex::DiagnosticsContext diagnostics;
            silex::diagnostics_context_init(diagnostics);
            RefineProfileCounters counters;
            silex::diagnostics_set_profiling(
                    diagnostics, true,
                    silex::diagnostics_module_bit(
                            silex::DiagnosticsModule::element),
                    refine_profile_callback, &counters);
            assert(family.refine(precision, &diagnostics));
#if defined(SILEX_ENABLE_PROFILING) && SILEX_ENABLE_PROFILING
            assert(counters.cyclotomic_roots == 1);
            assert(counters.cyclotomic_roots_fallback == 0);
            assert(counters.find_roots == 0 && counters.full_roots == 0 &&
                   counters.initial_roots == 0);
#endif
            silex::detail::TestHookAccess::set_generic_cyclotomic_roots(true);
            assert(generic.refine(precision));
            silex::detail::TestHookAccess::set_generic_cyclotomic_roots(false);

            assert_cyclotomic_root_layout(family, precision);
            for (slong i = 0; i < degree; ++i) {
                sflint::Acb root;
                sflint::Acb generic_root;
                assert(family.get_root(sflint::AcbRef(root), i));
                assert(generic.get_root(sflint::AcbRef(generic_root), i));
                assert(::acb_overlaps(root.raw(), generic_root.raw()) != 0);
                if (step > 0) {
                    assert(::acb_overlaps(root.raw(), previous.data() + i) !=
                           0);
                }
                ::acb_set(previous.data() + i, root.raw());
                // The ball holds the root zeta_n^k it overlaps: some k
                // coprime to n has exp(2 pi i k / n) inside it.
                slong containing = 0;
                for (ulong k = 1; k < n; ++k) {
                    if (n_gcd(k, n) != 1) {
                        continue;
                    }
                    sflint::Acb exact;
                    sflint::Fmpq angle;
                    ::fmpq_set_si(angle.raw(), static_cast<slong>(2 * k), n);
                    ::arb_sin_cos_pi_fmpq(acb_imagref(exact.raw()),
                                          acb_realref(exact.raw()),
                                          angle.raw(), 2 * precision + 64);
                    if (::acb_overlaps(root.raw(), exact.raw()) != 0) {
                        ++containing;
                    }
                }
                assert(containing == 1);
            }
            for (const silex::Element* element : {&generator, &mixed}) {
                sflint::AcbVec values(degree);
                sflint::AcbVec generic_values(degree);
                assert(family.evaluate_all(sflint::AcbVecRef(values),
                                           *element, precision));
                assert(generic.evaluate_all(
                        sflint::AcbVecRef(generic_values), *element,
                        precision));
                for (slong i = 0; i < degree; ++i) {
                    assert(::acb_overlaps(values.data() + i,
                                          generic_values.data() + i) != 0);
                }
            }
        }
    }

    // Phi_3, Phi_4 and Phi_6 define quadratic fields, which keep the
    // generic route.
    for (ulong n : {3UL, 4UL, 6UL}) {
        silex::NumberField field =
                silex::CyclotomicField::by_order(n).field();
        silex::EmbeddingContext embeddings(field);
        silex::DiagnosticsContext diagnostics;
        silex::diagnostics_context_init(diagnostics);
        RefineProfileCounters counters;
        silex::diagnostics_set_profiling(
                diagnostics, true,
                silex::diagnostics_module_bit(
                        silex::DiagnosticsModule::element),
                refine_profile_callback, &counters);
        assert(embeddings.refine(64, &diagnostics));
        assert(counters.cyclotomic_roots == 0 &&
               counters.cyclotomic_roots_fallback == 0);
    }
    return 0;
}

// When the refinement from the 32-bit roots cannot certify, the first refine
// falls back to full isolation at the requested precision.  The two real
// roots of close_real_roots_field are 2^-499 apart, so the polynomial rounded
// to the refinement's working precisions (96 up to 768 bits for a request of
// 64) merges them, and the refinement stops at its precision cap.
int test_initial_isolation_fallback() {
    const slong precision = 64;
    silex::NumberField field = close_real_roots_field();
    silex::EmbeddingContext embeddings(field);

    silex::DiagnosticsContext diagnostics;
    silex::diagnostics_context_init(diagnostics);
    RefineProfileCounters counters;
    silex::diagnostics_set_profiling(
            diagnostics, true,
            silex::diagnostics_module_bit(silex::DiagnosticsModule::element),
            refine_profile_callback, &counters);
    assert(embeddings.refine(precision, &diagnostics));
    assert(embeddings.precision() == precision);
#if defined(SILEX_ENABLE_PROFILING) && SILEX_ENABLE_PROFILING
    assert(counters.initial_roots == 1);
    assert(counters.initial_roots_fallback == 1);
    assert(counters.full_roots == 1);
#else
    assert(counters.events == 0);
#endif

    // The fallback is exactly full isolation at the requested precision.
    sflint::AcbVec full(2);
    full_isolation_roots(full, field, precision);
    for (slong i = 0; i < 2; ++i) {
        sflint::Acb root;
        assert(embeddings.get_root(sflint::AcbRef(root), i));
        assert(::acb_equal(root.raw(), full.data() + i) != 0);
    }
    return 0;
}

// White-box test of the re-sort after the refined first isolation.  A
// well-separated vector is re-sorted into FLINT's order (real root, then the
// pairs by increasing |Im|).  In the second vector the upper root
// 1/2 + i [1 + 2^-50 +/- 1] has a positive imaginary part, but FLINT's
// comparator, at 30 bits, cannot tell its |Im| from the real root's 0 and
// falls back to the real parts, so the sort puts the pair before the real
// root 10.  The re-sort must then keep the input order, not pair the balls.
int test_initial_isolation_sort_guard() {
    const slong precision = 128;
    sflint::AcbVec roots(5);
    sflint::AcbVec scratch(5);
    ::acb_set_ui(roots.data() + 0, 1);
    ::arb_set_ui(acb_imagref(roots.data() + 1), 2);
    ::acb_conj(roots.data() + 2, roots.data() + 1);
    ::arb_set_ui(acb_imagref(roots.data() + 3), 1);
    ::acb_conj(roots.data() + 4, roots.data() + 3);
    assert(silex::detail::sort_roots_as_full_isolation(
            roots.data(), scratch.data(), 5, 1));
    const slong expected_imag[] = {0, 1, -1, 2, -2};
    for (slong i = 0; i < 5; ++i) {
        assert((::arb_is_zero(acb_realref(roots.data() + i)) != 0) == (i > 0));
        assert(::arf_equal_si(arb_midref(acb_imagref(roots.data() + i)),
                              expected_imag[i]) != 0);
    }

    sflint::AcbVec near(3);
    ::acb_set_ui(near.data() + 0, 10);
    sflint::Arb tiny;
    ::arb_one(tiny.raw());
    ::arb_mul_2exp_si(tiny.raw(), tiny.raw(), -50);
    ::arb_set_d(acb_realref(near.data() + 1), 0.5);
    ::arb_add_ui(acb_imagref(near.data() + 1), tiny.raw(), 1, precision);
    ::mag_one(arb_radref(acb_imagref(near.data() + 1)));
    assert(::arb_is_positive(acb_imagref(near.data() + 1)) != 0);
    ::acb_conj(near.data() + 2, near.data() + 1);
    sflint::AcbVec input(3);
    ::_acb_vec_set(input.data(), near.data(), 3);
    assert(!silex::detail::sort_roots_as_full_isolation(
            near.data(), scratch.data(), 3, 1));
    for (slong i = 0; i < 3; ++i) {
        assert(::acb_equal(near.data() + i, input.data() + i) != 0);
    }
    return 0;
}

// White-box test of the full-isolation fallback retry.  The previous roots of
// x^2 - 2 are replaced by disjoint balls that nearly touch:
//
//     B0 = [m +/- 3/2], m <= sqrt(2) - eps - 3/2
//                                           contains -sqrt(2), ends at or
//                                           below sqrt(2) - eps,
//     B1 = [sqrt(2) +/- eps/4]              contains sqrt(2),
//
// with eps = 2^-400.  A 64-bit isolation of sqrt(2) has radius far above eps,
// so it overlaps both B0 and B1 and the first match is not unique.  The
// fallback must retry at higher precision instead of failing, and must return
// the roots in the order of B0, B1.
int test_full_isolation_retries_ambiguous_match() {
    const slong eps_exp = -400;
    const slong wide_precision = 1024;
    sflint::AcbVec previous(2);

    sflint::Arb sqrt2;
    ::arb_sqrt_ui(sqrt2.raw(), 2, wide_precision);

    sflint::Arb eps;
    ::arb_one(eps.raw());
    ::arb_mul_2exp_si(eps.raw(), eps.raw(), eps_exp);

    // B0: radius 3/2 (exact) and midpoint a lower bound for
    // sqrt(2) - eps - 3/2, so B0 ends at or below sqrt(2) - eps and still
    // reaches below -sqrt(2).
    arb_ptr b0 = acb_realref(previous.data() + 0);
    sflint::Arb b0_mid;
    ::arb_sub(b0_mid.raw(), sqrt2.raw(), eps.raw(), wide_precision);
    ::arb_sub_ui(b0_mid.raw(), b0_mid.raw(), 1, wide_precision);
    sflint::Arb half;
    ::arb_set_d(half.raw(), 0.5);
    ::arb_sub(b0_mid.raw(), b0_mid.raw(), half.raw(), wide_precision);
    ::arb_get_lbound_arf(arb_midref(b0), b0_mid.raw(), wide_precision);
    ::mag_set_ui_2exp_si(arb_radref(b0), 3, -1);
    ::arb_zero(acb_imagref(previous.data() + 0));

    // B1: sqrt(2) with radius eps/4.
    arb_ptr b1 = acb_realref(previous.data() + 1);
    ::arb_set(b1, sqrt2.raw());
    ::mag_one(arb_radref(b1));
    ::mag_mul_2exp_si(arb_radref(b1), arb_radref(b1), eps_exp - 2);
    ::arb_zero(acb_imagref(previous.data() + 1));

    // Preconditions: disjoint, each contains its root.
    sflint::Arb minus_sqrt2;
    ::arb_neg(minus_sqrt2.raw(), sqrt2.raw());
    assert(::arb_overlaps(b0, b1) == 0);
    assert(::arb_contains(b0, minus_sqrt2.raw()) != 0);
    assert(::arb_contains(b1, sqrt2.raw()) != 0);

    sflint::FmpzPoly numerator;
    ::fmpz_poly_set_coeff_si(numerator.raw(), 2, 1);
    ::fmpz_poly_set_coeff_si(numerator.raw(), 0, -2);

    // The first isolation alone overlaps both previous balls.
    sflint::AcbVec first(2);
    ::arb_fmpz_poly_complex_roots(first.data(), numerator.raw(), 0, 64);
    assert(::acb_overlaps(first.data() + 1, previous.data() + 0) != 0);
    assert(::acb_overlaps(first.data() + 1, previous.data() + 1) != 0);

    sflint::AcbVec roots(2);
    slong attempts = 0;
    assert(silex::detail::isolate_roots_in_previous_order(
            roots.data(), previous.data(), numerator.raw(), 2, 2, 64,
            nullptr, &attempts));
    assert(attempts > 1);
    assert(::arb_contains(acb_realref(roots.data() + 0),
                          minus_sqrt2.raw()) != 0);
    assert(::arb_contains(acb_realref(roots.data() + 1), sqrt2.raw()) != 0);
    assert(::acb_overlaps(roots.data() + 0, previous.data() + 1) == 0);
    assert(::acb_overlaps(roots.data() + 1, previous.data() + 0) == 0);
    return 0;
}

}  // namespace

// Every root ball of `embeddings` encloses a root of x^5 - x - 1: the
// polynomial evaluated on the ball contains zero, and the ball overlaps the
// root a separate fresh isolation at `precision` puts at the same place.
void assert_quintic_roots_certified(const silex::EmbeddingContext& embeddings,
                                    const sflint::AcbVec& fresh,
                                    slong precision) noexcept {
    for (slong i = 0; i < 5; ++i) {
        sflint::Acb root;
        assert(embeddings.get_root(sflint::AcbRef(root), i));
        sflint::Acb value;
        ::acb_pow_ui(value.raw(), root.raw(), 5, precision);
        ::acb_sub(value.raw(), value.raw(), root.raw(), precision);
        ::acb_sub_ui(value.raw(), value.raw(), 1, precision);
        assert(::acb_contains_zero(value.raw()) != 0);
        assert(::acb_overlaps(root.raw(), fresh.data() + i) != 0);
    }
}

// A context seeded with another context's roots (EmbeddingContextAccess::
// seed_roots) starts at the source's roots, place order and precision.  A
// request at or below that precision keeps the copied balls; a request
// above it refines them to the requested accuracy.  Both return certified
// enclosures in the source's place order, which here agrees with a fresh
// context's.  Seeding is refused,
// leaving the target unchanged, when the target already has roots, the
// source has none, the fields differ, or the target is undefined.
int test_seed_roots_from_another_context() {
    const slong seeded_precision = 264;
    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_zero(polynomial);
    sflint::fmpq_poly_set_coeff_si(polynomial, 5, 1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 1, -1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 0, -1);
    silex::NumberField field = field_by_polynomial(polynomial);

    silex::EmbeddingContext source(field);
    assert(source.refine(seeded_precision));
    sflint::AcbVec source_roots(5);
    for (slong i = 0; i < 5; ++i) {
        assert(source.get_root(sflint::AcbRef(source_roots.data() + i), i));
    }

    silex::EmbeddingContext seeded(field);
    assert(silex::detail::EmbeddingContextAccess::seed_roots(seeded, source));
    assert(seeded.is_set());
    assert(seeded.precision() == seeded_precision);
    assert(seeded.signature().r1() == 1);
    assert(seeded.signature().r2() == 2);
    for (slong i = 0; i < 5; ++i) {
        sflint::Acb root;
        assert(seeded.get_root(sflint::AcbRef(root), i));
        assert(::acb_equal(root.raw(), source_roots.data() + i) != 0);
    }

    // Below the seeded precision: the copied roots serve the request.
    const slong low_precision = 128;
    silex::EmbeddingContext fresh_low(field);
    assert(fresh_low.refine(low_precision));
    sflint::AcbVec fresh_low_roots(5);
    for (slong i = 0; i < 5; ++i) {
        assert(fresh_low.get_root(
                sflint::AcbRef(fresh_low_roots.data() + i), i));
    }
    assert(seeded.refine(low_precision));
    assert(seeded.precision() == seeded_precision);
    for (slong i = 0; i < 5; ++i) {
        sflint::Acb root;
        assert(seeded.get_root(sflint::AcbRef(root), i));
        assert(::acb_equal(root.raw(), source_roots.data() + i) != 0);
    }
    assert_quintic_roots_certified(seeded, fresh_low_roots, low_precision);

    silex::Element theta(field);
    assert(theta.gen());
    sflint::AcbVec seeded_values(5);
    sflint::AcbVec fresh_values(5);
    assert(seeded.evaluate_all(sflint::AcbVecRef(seeded_values), theta,
                               low_precision));
    assert(fresh_low.evaluate_all(sflint::AcbVecRef(fresh_values), theta,
                                  low_precision));
    for (slong i = 0; i < 5; ++i) {
        assert(::acb_overlaps(seeded_values.data() + i,
                              fresh_values.data() + i) != 0);
    }
    // The source is untouched by the seeded context's work.
    assert(source.precision() == seeded_precision);

    // Above the seeded precision: the copied roots are refined.
    const slong high_precision = 1024;
    assert(seeded.refine(high_precision));
    assert(seeded.precision() == high_precision);
    assert(min_root_accuracy(seeded, 5) >= high_precision);
    silex::EmbeddingContext fresh_high(field);
    assert(fresh_high.refine(high_precision));
    sflint::AcbVec fresh_high_roots(5);
    for (slong i = 0; i < 5; ++i) {
        assert(fresh_high.get_root(
                sflint::AcbRef(fresh_high_roots.data() + i), i));
        sflint::Acb root;
        assert(seeded.get_root(sflint::AcbRef(root), i));
        assert(::acb_overlaps(root.raw(), source_roots.data() + i) != 0);
    }
    assert_quintic_roots_certified(seeded, fresh_high_roots, high_precision);
    assert(seeded.evaluate_all(sflint::AcbVecRef(seeded_values), theta,
                               high_precision));
    assert(fresh_high.evaluate_all(sflint::AcbVecRef(fresh_values), theta,
                                   high_precision));
    for (slong i = 0; i < 5; ++i) {
        assert(::acb_overlaps(seeded_values.data() + i,
                              fresh_values.data() + i) != 0);
    }

    // A context with roots is not reseeded.
    assert(!silex::detail::EmbeddingContextAccess::seed_roots(seeded,
                                                              source));
    assert(seeded.precision() == high_precision);

    // A source without roots seeds nothing.
    silex::EmbeddingContext unset_source(field);
    silex::EmbeddingContext target(field);
    assert(!silex::detail::EmbeddingContextAccess::seed_roots(target,
                                                              unset_source));
    assert(!target.is_set());

    // Another field, even of the same degree, is refused.
    sflint::FmpqPoly other_polynomial;
    sflint::fmpq_poly_zero(other_polynomial);
    sflint::fmpq_poly_set_coeff_si(other_polynomial, 5, 1);
    sflint::fmpq_poly_set_coeff_si(other_polynomial, 0, -2);
    silex::NumberField other_field = field_by_polynomial(other_polynomial);
    silex::EmbeddingContext other(other_field);
    assert(!silex::detail::EmbeddingContextAccess::seed_roots(other, source));
    assert(!other.is_set());

    // An undefined target is refused.
    silex::EmbeddingContext undefined;
    assert(!silex::detail::EmbeddingContextAccess::seed_roots(undefined,
                                                              source));
    assert(!undefined.is_defined());
    return 0;
}

// evaluate_all through the root-power table agrees with FLINT's product-tree
// multipoint evaluation at the same roots, encloses the exact trace and norm,
// and is exactly real at real places.  A request below the precision of an
// existing table reuses it (checked under profiling).  Degree 64 is the
// largest degree with a table; the degree-65 field takes the product tree.
// The elements include zero and a rational constant.
int test_evaluate_all_root_powers_match_product_tree() {
    const slong quadratic[] = {-2, 0, 1};
    const slong cubic[] = {-2, 0, 0, 1};
    const slong quintic[] = {-1, -1, 0, 0, 0, 1};
    const slong cyclotomic_7[] = {1, 1, 1, 1, 1, 1, 1};
    const slong real_64[] = {2, 0, -64, 0, 336, 0, -672, 0, 660,
                             0, -352, 0, 104, 0, -16, 0, 1};
    struct Case {
        const slong* coefficients;
        slong degree;
    };
    // coefficients == nullptr: x^degree - x - 1.
    const Case cases[] = {{quadratic, 2}, {cubic, 3}, {quintic, 5},
                          {cyclotomic_7, 6}, {real_64, 16}, {nullptr, 64},
                          {nullptr, 65}};
    for (const Case& field_case : cases) {
        sflint::FmpqPoly polynomial;
        sflint::fmpq_poly_zero(polynomial);
        if (field_case.coefficients != nullptr) {
            for (slong j = 0; j <= field_case.degree; ++j) {
                sflint::fmpq_poly_set_coeff_si(
                        polynomial, j, field_case.coefficients[j]);
            }
        } else {
            sflint::fmpq_poly_set_coeff_si(polynomial, field_case.degree, 1);
            sflint::fmpq_poly_set_coeff_si(polynomial, 1, -1);
            sflint::fmpq_poly_set_coeff_si(polynomial, 0, -1);
        }
        silex::NumberField field = field_by_polynomial(polynomial);
        const slong degree = field_case.degree;
        silex::EmbeddingContext embeddings(field);
        const slong r1 = embeddings.signature().r1();

        // (sum_j (3j - 5) theta^j) / 7, and the integral element with
        // numerator coefficients 2^40 + j.
        sflint::FmpqPoly rational;
        sflint::FmpqPoly integral;
        sflint::fmpq_poly_zero(rational);
        sflint::fmpq_poly_zero(integral);
        for (slong j = 0; j < degree; ++j) {
            sflint::fmpq_poly_set_coeff_si(rational, j, 3 * j - 5);
            sflint::fmpq_poly_set_coeff_si(integral, j,
                                           (slong(1) << 40) + j);
        }
        ::fmpq_poly_scalar_div_si(rational.raw(), rational.raw(), 7);
        sflint::FmpqPoly constant;
        sflint::fmpq_poly_set_coeff_si(constant, 0, 3);
        ::fmpq_poly_scalar_div_si(constant.raw(), constant.raw(), 7);
        silex::Element elements[4] = {silex::Element(field),
                                      silex::Element(field),
                                      silex::Element(field),
                                      silex::Element(field)};
        assert(elements[0].set_fmpq_poly(sflint::FmpqPolyConstRef(rational)));
        assert(elements[1].set_fmpq_poly(sflint::FmpqPolyConstRef(integral)));
        assert(elements[2].set_fmpq_poly(sflint::FmpqPolyConstRef(constant)));
        assert(elements[3].zero());

        silex::DiagnosticsContext diagnostics;
        silex::diagnostics_context_init(diagnostics);
        RefineProfileCounters counters;
        silex::diagnostics_set_profiling(
                diagnostics, true,
                silex::diagnostics_module_bit(
                        silex::DiagnosticsModule::element),
                refine_profile_callback, &counters);
        bool first_call = true;

        const slong precisions[] = {256, 64, 128};
        for (const slong precision : precisions) {
            for (const silex::Element& element : elements) {
                sflint::AcbVec values(degree);
                const slong hits_before = counters.root_powers_hit;
                assert(embeddings.evaluate_all(sflint::AcbVecRef(values),
                                               element, precision,
                                               &diagnostics));
#if defined(SILEX_ENABLE_PROFILING) && SILEX_ENABLE_PROFILING
                // Only the first call builds the table; every later call,
                // including those at lower precision, reuses it.
                assert(counters.root_powers_hit - hits_before ==
                       ((degree <= 64 && !first_call) ? 1 : 0));
#else
                (void)hits_before;
                (void)first_call;
#endif
                first_call = false;

                sflint::AcbVec roots(degree);
                for (slong i = 0; i < degree; ++i) {
                    assert(embeddings.get_root(
                            sflint::AcbRef(roots.data() + i), i));
                }
                sflint::FmpqPoly coefficients;
                assert(element.get_fmpq_poly(
                        sflint::FmpqPolyRef(coefficients)));
                sflint::AcbPoly complex_coefficients;
                ::acb_poly_set_fmpq_poly(complex_coefficients.raw(),
                                         coefficients.raw(), precision);
                sflint::AcbPolyEvaluationTree tree;
                sflint::AcbVec tree_values(degree);
                assert(tree.build(roots.data(), degree, precision));
                assert(tree.evaluate(
                        tree_values.data(),
                        sflint::AcbPolyConstRef(complex_coefficients),
                        precision));

                sflint::Acb sum;
                sflint::Acb product;
                ::acb_one(product.raw());
                for (slong i = 0; i < degree; ++i) {
                    assert(::acb_is_finite(values.data() + i));
                    assert(::acb_overlaps(values.data() + i,
                                          tree_values.data() + i));
                    if (degree <= 64 && i < r1) {
                        assert(::arb_is_zero(acb_imagref(values.data() + i)));
                    }
                    ::acb_add(sum.raw(), sum.raw(), values.data() + i,
                              precision);
                    ::acb_mul(product.raw(), product.raw(), values.data() + i,
                              precision);
                }
                sflint::Fmpq trace;
                sflint::Fmpq norm;
                assert(element.trace(sflint::FmpqRef(trace)));
                assert(element.norm(sflint::FmpqRef(norm)));
                assert(sflint::acb_contains_fmpq(sum, trace));
                assert(sflint::acb_contains_fmpq(product, norm));
            }
        }
    }
    return 0;
}

// The log embedding cache finds an entry through the element's screen hash
// and confirms it with Element::equal.  Distinct elements with one hash keep
// their own entries, an equal element built another way finds its entry,
// and the mode still separates entries.  A hit is visible because a lookup
// at a lower precision returns the stored higher-precision values.
int test_log_embedding_cache_hash_collisions() {
    sflint::FmpqPoly polynomial;
    poly_x3_minus(polynomial, 2);
    silex::NumberField field = field_by_polynomial(polynomial);
    assert(field.is_defined());
    const nf_struct* flint_field = field.raw_flint_field();
    silex::EmbeddingContext embeddings(field);
    silex::Element theta(field);
    assert(theta.gen());

    // The screen hash reduces each coefficient mod p = 4294967291, so
    // theta + 1 + j p all hash alike.
    const slong p = 4294967291;
    const slong count = 5;
    const slong high = 256;
    const slong low = 64;
    std::vector<silex::Element> colliding;
    std::vector<sflint::ArbVec> stored;
    for (slong j = 0; j < count; ++j) {
        silex::Element value(field);
        assert(value.add_si(theta, 1 + j * p));
        sflint::ArbVec logs(2);
        assert(silex::logarithmic_embedding(sflint::ArbVecRef(logs),
                                            embeddings, value,
                                            silex::LogEmbeddingMode::plain,
                                            high));
        colliding.push_back(std::move(value));
        stored.push_back(std::move(logs));
    }
    const std::uint64_t hash =
            silex::detail::factor_screen_hash(colliding[0], flint_field);
    for (slong j = 1; j < count; ++j) {
        assert(silex::detail::factor_screen_hash(colliding[j], flint_field) ==
               hash);
        assert(!colliding[j].equal(colliding[0]));
        assert(!arb_equal(stored[j].data() + 0, stored[0].data() + 0));
    }

    // A fresh computation at the low precision differs from the stored
    // values, so equality below shows a cache hit.
    {
        silex::EmbeddingContext fresh(field);
        sflint::ArbVec logs(2);
        assert(silex::logarithmic_embedding(sflint::ArbVecRef(logs), fresh,
                                            colliding[0],
                                            silex::LogEmbeddingMode::plain,
                                            low));
        assert(!arb_equal(logs.data() + 0, stored[0].data() + 0));
    }

    // Look the elements up in reverse order, each rebuilt as theta plus a
    // separately built constant.
    for (slong j = count - 1; j >= 0; --j) {
        silex::Element constant(field);
        assert(constant.set_si(1 + j * p));
        silex::Element rebuilt(field);
        assert(rebuilt.add(theta, constant));
        assert(rebuilt.equal(colliding[j]));
        sflint::ArbVec logs(2);
        assert(silex::logarithmic_embedding(sflint::ArbVecRef(logs),
                                            embeddings, rebuilt,
                                            silex::LogEmbeddingMode::plain,
                                            low));
        for (slong i = 0; i < 2; ++i) {
            assert(arb_equal(logs.data() + i, stored[j].data() + i));
        }

        // Product mode has no entry yet: it is computed at the low
        // precision, and the complex place doubles.
        assert(silex::logarithmic_embedding(sflint::ArbVecRef(logs),
                                            embeddings, rebuilt,
                                            silex::LogEmbeddingMode::product,
                                            low));
        assert(!arb_equal(logs.data() + 1, stored[j].data() + 1));
        sflint::Arb doubled;
        arb_mul_2exp_si(doubled.raw(), stored[j].data() + 1, 1);
        assert(arb_overlaps(logs.data() + 1, doubled.raw()));
    }
    return 0;
}

int main() {
    assert(test_degree_one() == 0);
    assert(test_quadratic_real() == 0);
    assert(test_quadratic_complex() == 0);
    assert(test_cubic_trace_norm() == 0);
    assert(test_undefined_field_failure() == 0);
    assert(test_failure_preserves_output() == 0);
    assert(test_move_swap_and_clear() == 0);
    assert(test_define_failure_preserves_context() == 0);
    assert(test_signature_before_refine() == 0);
    assert(test_place_order_stable_across_refine() == 0);
    assert(test_refine_keeps_accurate_roots() == 0);
    assert(test_refine_from_previous_roots_single_attempt() == 0);
    assert(test_refine_precision_cap() == 0);
    assert(test_initial_isolation_matches_full_isolation() == 0);
    assert(test_cyclotomic_roots_match_generic() == 0);
    assert(test_initial_isolation_fallback() == 0);
    assert(test_initial_isolation_sort_guard() == 0);
    assert(test_full_isolation_retries_ambiguous_match() == 0);
    assert(test_seed_roots_from_another_context() == 0);
    assert(test_evaluate_all_root_powers_match_product_tree() == 0);
    assert(test_log_embedding_cache_hash_collisions() == 0);
    return 0;
}
