#include "class_group/class_group_internal.hpp"
#include "order_unit/order_unit_internal.hpp"
#include "test_hook_access.hpp"
#include "zeta/zeta_internal.hpp"

#include <silex/class_group.hpp>
#include <silex/number_field.hpp>
#include <silex/order.hpp>
#include <silex/order_unit.hpp>
#include <silex/flint/acb.hpp>
#include <silex/flint/arb.hpp>
#include <silex/flint/arb_vec.hpp>
#include <silex/flint/dirichlet.hpp>
#include <silex/flint/fmpq.hpp>
#include <silex/flint/fmpz.hpp>

#include <cassert>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <initializer_list>

#include <flint/acb_dirichlet.h>
#include <flint/arb.h>
#include <flint/arb_hypgeom.h>
#include <flint/arb_poly.h>
#include <flint/mag.h>
#include <flint/ulong_extras.h>

namespace {
namespace sflint = silex::flint;

bool radius_lt_2exp_si(const sflint::Arb& value, slong exponent) noexcept {
    sflint::Arb radius;
    sflint::Arb target;
    sflint::arb_get_rad_arb(radius, value);
    sflint::arb_one(target);
    sflint::arb_mul_2exp_si(target, target, exponent);
    return sflint::arb_lt(radius, target);
}

// An owned mag_t.
struct MagGuard {
    MagGuard() noexcept {
        mag_init(value);
    }
    ~MagGuard() noexcept {
        mag_clear(value);
    }
    MagGuard(const MagGuard&) = delete;
    MagGuard& operator=(const MagGuard&) = delete;

    mag_t value;
};

int kronecker(const sflint::Fmpz& discriminant, ulong n) noexcept {
    sflint::Fmpz zn;
    sflint::fmpz_set_ui(sflint::FmpzRef(zn), n);
    return sflint::fmpz_kronecker(sflint::FmpzConstRef(discriminant),
                                  sflint::FmpzConstRef(zn));
}

// Value of the FLINT Dirichlet character as -1, 0, or 1 when it is real.
int dirichlet_real_value(const sflint::DirichletGroup& group,
                         const sflint::DirichletChar& character,
                         ulong n) noexcept {
    const ulong got = sflint::dirichlet_chi(group, character, n);
    if (got == DIRICHLET_CHI_NULL) {
        return 0;
    }
    if (got == 0) {
        return 1;
    }
    return group.exponent() % 2 == 0 && got == group.exponent() / 2 ? -1
                                                                    : 2;
}

// For a fundamental discriminant D, the Kronecker character used by the
// quadratic L(1, chi) route is the real primitive FLINT Dirichlet character
// modulo |D| on every residue, and its L(1, chi) enclosure overlaps FLINT's
// `acb_dirichlet_l_fmpq`.
void check_against_flint_dirichlet(slong d, slong precision) {
    sflint::Fmpz discriminant;
    sflint::fmpz_set_si(sflint::FmpzRef(discriminant), d);
    const ulong q = static_cast<ulong>(d < 0 ? -d : d);

    sflint::DirichletGroup group(q);
    assert(group.is_initialized());
    sflint::DirichletChar candidate(group);
    sflint::DirichletChar character(group);
    bool found = false;
    for (ulong j = 0; j < group.character_count() && !found; ++j) {
        sflint::dirichlet_char_index(candidate, group, j);
        if (!sflint::dirichlet_char_is_real(group, candidate) ||
            !sflint::dirichlet_char_is_primitive(group, candidate)) {
            continue;
        }
        bool ok = true;
        for (ulong n = 1; n <= q && ok; ++n) {
            ok = dirichlet_real_value(group, candidate, n) ==
                 silex::detail::quadratic_character(
                         sflint::FmpzConstRef(discriminant), n);
        }
        if (ok) {
            sflint::dirichlet_char_set(character, group, candidate);
            found = true;
        }
    }
    assert(found);

    sflint::Arb value;
    assert(silex::detail::quadratic_dirichlet_l1(
            sflint::ArbRef(value), sflint::FmpzConstRef(discriminant),
            precision));
    assert(sflint::arb_is_positive(value));
    assert(radius_lt_2exp_si(value, -(precision - 16)));

    sflint::Fmpq one;
    sflint::Acb reference;
    sflint::fmpq_one(one);
    sflint::acb_dirichlet_l_fmpq(reference, sflint::FmpqConstRef(one),
                                 group.raw(), character.raw(), precision);
    assert(::arb_overlaps(value.raw(), acb_realref(reference.raw())) != 0);
}

// Wrapper check: `quadratic_character` returns the Kronecker symbol (D/n) on
// sampled n for a large D, and that symbol is periodic modulo |D| and
// completely multiplicative there.  This checks the wrapper only; that (D/.)
// is the primitive character of the L-function is established by the
// small-D comparison with FLINT's Dirichlet characters above and by the
// class-number and regulator checks below.
void check_large_character(const sflint::Fmpz& discriminant, ulong q) {
    const auto chi = [&discriminant](ulong n) noexcept {
        return silex::detail::quadratic_character(
                sflint::FmpzConstRef(discriminant), n);
    };
    ulong n = 1;
    for (ulong i = 0; i < 2000; ++i) {
        assert(chi(n) == kronecker(discriminant, n));
        assert(chi(n + q) == chi(n));
        const ulong m = 2 * i + 3;
        const ulong k = n % 1000003;
        assert(chi(m * k) == chi(m) * chi(k));
        n = (n * 6364136223846793005UL + 1442695040888963407UL) % (4 * q) + 1;
    }
    assert(chi(q) == 0);
}

// The sieved table of chi(n) = (D / n) shared by the two AFE sums returns
// fmpz_kronecker(D, n) at every n = 1, ..., last read in order (n sharing
// factors with D included), and calls the symbol only at n = 1, at the
// primes it holds, and at each n read past `max_entries`.
void check_character_table(const sflint::Fmpz& discriminant, ulong last,
                           ulong max_entries, ulong segment_length) {
    silex::detail::QuadraticCharacterTable table(
            sflint::FmpzConstRef(discriminant), max_entries, segment_length);
    for (ulong n = 1; n <= last; ++n) {
        assert(table.value(n) == kronecker(discriminant, n));
    }
    assert(table.filled() <= max_entries);
    assert(table.allocated_bytes() <= max_entries / 4 + 1);
    assert(table.filled() >= (last < max_entries ? last : max_entries));
    ulong expected_calls = 1;
    for (ulong n = 2; n <= table.filled(); ++n) {
        expected_calls += n_is_prime(n) != 0 ? 1 : 0;
    }
    if (last > max_entries) {
        expected_calls += last - max_entries;
    }
    assert(table.symbol_calls() == expected_calls);
}

// The largest index either AFE sum of `quadratic_dirichlet_l1` reads.
ulong afe_range(const sflint::Fmpz& discriminant, slong precision) {
    silex::detail::QuadraticAfeStepAudit audit;
    sflint::Arb value;
    assert(silex::detail::quadratic_dirichlet_l1(
            sflint::ArbRef(value), sflint::FmpzConstRef(discriminant),
            precision, &audit));
    ulong range = 0;
    for (const ulong stop : audit.stop_index) {
        range = stop > range ? stop : range;
    }
    assert(range > 0);
    return range;
}

void check_character_tables() {
    // Small segments of odd length and a small cap, so that segment
    // boundaries, segments past the first prime squares and the fallback
    // past the cap are all read; D = 1 and D = 0 mod 4 of both signs.
    for (const slong d : {5L, 8L, 12L, 13L, -3L, -4L, -7L, -8L, -23L, -56L,
                          1009L, -1019L, 4012L, -2008L, -100000031L}) {
        sflint::Fmpz discriminant;
        sflint::fmpz_set_si(sflint::FmpzRef(discriminant), d);
        check_character_table(discriminant, 1500, 1000, 97);
        check_character_table(discriminant, 300, 1000, 1);
    }
    // Default segments and cap over the whole range the AFE sums read.
    for (const slong d : {-100000031L, -10000000799L, -10000000004L,
                          1000000021L, 4000000012L}) {
        sflint::Fmpz discriminant;
        sflint::fmpz_set_si(sflint::FmpzRef(discriminant), d);
        const ulong range = afe_range(discriminant, 64);
        check_character_table(
                discriminant, range,
                silex::detail::QuadraticCharacterTable::default_max_entries,
                silex::detail::QuadraticCharacterTable::default_segment_length);
    }
    // Reads out of order: a jump ahead fills every value below it.
    {
        sflint::Fmpz discriminant;
        sflint::fmpz_set_si(sflint::FmpzRef(discriminant), -100000000000319L);
        silex::detail::QuadraticCharacterTable table{
                sflint::FmpzConstRef(discriminant)};
        assert(table.value(200003) == kronecker(discriminant, 200003));
        assert(table.filled() >= 200003);
        for (ulong n = 1; n <= table.filled(); n += 7) {
            assert(table.value(n) == kronecker(discriminant, n));
        }
    }
    // n = 0, read first and after a fill: (D / 0) is 1 for D = 1 and -1
    // and 0 otherwise.
    for (const slong d : {1L, -1L, -7L, 12L}) {
        sflint::Fmpz discriminant;
        sflint::fmpz_set_si(sflint::FmpzRef(discriminant), d);
        silex::detail::QuadraticCharacterTable table{
                sflint::FmpzConstRef(discriminant)};
        assert(table.value(0) == kronecker(discriminant, 0));
        assert(table.value(10) == kronecker(discriminant, 10));
        assert(table.value(0) == kronecker(discriminant, 0));
    }
}

// Slow case: default segments and cap over the whole AFE range of
// D = -1000000000039.
void check_character_table_large() {
    sflint::Fmpz discriminant;
    sflint::fmpz_set_si(sflint::FmpzRef(discriminant), -1000000000039L);
    check_character_table(
            discriminant, afe_range(discriminant, 64),
            silex::detail::QuadraticCharacterTable::default_max_entries,
            silex::detail::QuadraticCharacterTable::default_segment_length);
}

// Both sums of the evaluation for D used Taylor stepping of their
// incomplete gamma values Gamma(a, z): a = 1 and a = 1/2 for imaginary D,
// a = 1/2 and a = 0 for real D (counters indexed by shift = 2a).
void assert_stepping_used(const silex::detail::QuadraticAfeStepAudit& audit,
                          slong d) {
    const ulong unused = d < 0 ? 0 : 2;
    for (ulong shift = 0; shift < 3; ++shift) {
        if (shift == unused) {
            assert(audit.blocks[shift] == 0);
            assert(audit.stepped_values[shift] == 0);
        } else {
            assert(audit.blocks[shift] > 0);
            assert(audit.stepped_values[shift] > audit.blocks[shift]);
        }
    }
}

// 64-bit L(1, chi_D) enclosure for a large fundamental discriminant D, with
// the elapsed time printed.  Both sums use stepping at these sizes.
void large_l1(sflint::Arb& value, const sflint::Fmpz& discriminant, slong d) {
    const auto start = std::chrono::steady_clock::now();
    silex::detail::QuadraticAfeStepAudit audit;
    assert(silex::detail::quadratic_dirichlet_l1(
            sflint::ArbRef(value), sflint::FmpzConstRef(discriminant), 64,
            &audit));
    assert_stepping_used(audit, d);
    const double seconds = std::chrono::duration<double>(
                                   std::chrono::steady_clock::now() - start)
                                   .count();
    std::printf("L(1, chi_D) for D = %ld: %.2f s\n", d, seconds);
    assert(sflint::arb_is_positive(value));
    assert(radius_lt_2exp_si(value, -48));
}

// Imaginary D < -4: the L(1, chi) enclosure gives
// h(D) = sqrt(|D|) L(1, chi) / pi = class_number, taken from an independent
// class-number computation.  The enclosure is returned in value.
void check_large_imaginary_discriminant(sflint::Arb& value, slong d,
                                        slong class_number) {
    const ulong q = static_cast<ulong>(-d);
    sflint::Fmpz discriminant;
    sflint::fmpz_set_si(sflint::FmpzRef(discriminant), d);
    check_large_character(discriminant, q);

    large_l1(value, discriminant, d);

    sflint::Arb h;
    sflint::Arb t;
    sflint::arb_sqrt_ui(t, q, 128);
    sflint::arb_mul(h, value, t, 128);
    sflint::arb_const_pi(t, 128);
    sflint::arb_div(h, h, t, 128);
    assert(sflint::arb_contains_si(h, class_number));
    assert(radius_lt_2exp_si(h, -2));
}

// The same imaginary D at a higher precision: the enclosure has the
// precision's radius, still gives h(D) = class_number, and overlaps the
// 64-bit enclosure low.  This is an agreement test for the
// precision-dependent stepping parameters, not a check of the truncation
// bound.
void check_large_imaginary_discriminant_at(const sflint::Arb& low, slong d,
                                           slong class_number,
                                           slong precision) {
    const ulong q = static_cast<ulong>(-d);
    sflint::Fmpz discriminant;
    sflint::fmpz_set_si(sflint::FmpzRef(discriminant), d);

    sflint::Arb value;
    assert(silex::detail::quadratic_dirichlet_l1(
            sflint::ArbRef(value), sflint::FmpzConstRef(discriminant),
            precision));
    assert(sflint::arb_is_positive(value));
    assert(radius_lt_2exp_si(value, -(precision - 16)));
    assert(::arb_overlaps(value.raw(), low.raw()) != 0);

    sflint::Arb h;
    sflint::Arb t;
    sflint::arb_sqrt_ui(t, q, precision);
    sflint::arb_mul(h, value, t, precision);
    sflint::arb_const_pi(t, precision);
    sflint::arb_div(h, h, t, precision);
    assert(sflint::arb_contains_si(h, class_number));
    assert(radius_lt_2exp_si(h, -2));
}

// Real D > 0 with class number one: the L(1, chi) enclosure contains
// 2 R / sqrt(D), with h = 1 and the regulator R (a decimal ball) taken from
// an independent class-group and regulator computation.
void check_large_real_discriminant(slong d, const char* regulator) {
    const ulong q = static_cast<ulong>(d);
    sflint::Fmpz discriminant;
    sflint::fmpz_set_si(sflint::FmpzRef(discriminant), d);
    check_large_character(discriminant, q);

    sflint::Arb value;
    large_l1(value, discriminant, d);

    sflint::Arb expected;
    sflint::Arb t;
    assert(::arb_set_str(expected.raw(), regulator, 128) == 0);
    sflint::arb_mul_2exp_si(expected, expected, 1);
    sflint::arb_sqrt_ui(t, q, 128);
    sflint::arb_div(expected, expected, t, 128);
    assert(::arb_overlaps(value.raw(), expected.raw()) != 0);
}

// Public route: D = -100000020 (radicand -25000005), h(D) = 5056, taken
// from an independent class-number computation.  The previous L(1, chi)
// route searched the Dirichlet group modulo |D| for the Kronecker
// character, O(|D|) work that takes about a minute here and grows linearly;
// the approximate functional equation takes a fraction of a second.  The
// proven paired computation uses the exact imaginary-quadratic class number
// and records no analytic check;
// try_certify_class_unit_with_zeta then evaluates hR through the quadratic
// L(1, chi) route and records an unconditional (`proven`) analytic check.
void check_public_class_unit_with_zeta() {
    sflint::Fmpz radicand;
    sflint::fmpz_set_si(sflint::FmpzRef(radicand), -25000005);
    silex::NumberField field =
            silex::NumberField::quadratic(sflint::FmpzConstRef(radicand));
    silex::Order order = silex::Order::equation_order(field);
    assert(field.is_defined() && order.is_defined() && order.is_maximal());
    sflint::Fmpz discriminant;
    assert(order.discriminant(sflint::FmpzRef(discriminant)));
    assert(sflint::fmpz_equal_si(discriminant, -100000020));

    sflint::Fmpz factor_base_bound;
    sflint::fmpz_set_si(sflint::FmpzRef(factor_base_bound), 2);
    silex::ClassGroupComputeOptions options;
    options.requested_certification = silex::CertificationMode::proven;
    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    assert(units.compute_with_class_group(
            class_group, order, sflint::FmpzConstRef(factor_base_bound),
            options, 128));
    assert(class_group.certification_status() ==
           silex::CertificationMode::proven);
    assert(class_group.analytic_class_regulator_certification() ==
           silex::CertificationMode::unknown);
    sflint::Fmpz class_order;
    assert(class_group.order(sflint::FmpzRef(class_order)));
    assert(sflint::fmpz_equal_si(class_order, 5056));

    const auto start = std::chrono::steady_clock::now();
    assert(class_group.try_certify_class_unit_with_zeta(units, 128));
    const double seconds = std::chrono::duration<double>(
                                   std::chrono::steady_clock::now() - start)
                                   .count();
    std::printf("try_certify_class_unit_with_zeta for D = -100000020: "
                "%.2f s\n",
                seconds);
    assert(class_group.analytic_class_regulator_status() ==
           silex::ProofState::verified);
    assert(class_group.analytic_class_regulator_certification() ==
           silex::CertificationMode::proven);
    assert(class_group.certification_status() ==
           silex::CertificationMode::proven);
    assert(units.certification_status() == silex::CertificationMode::proven);
}

// Maximal order of Q(sqrt(radicand)) for a squarefree radicand, checked to
// have discriminant `expected`.
silex::Order quadratic_maximal_order(silex::NumberField& field,
                                     const char* radicand,
                                     const char* expected) {
    sflint::Fmpz r;
    assert(::fmpz_set_str(r.raw(), radicand, 10) == 0);
    field = silex::NumberField::quadratic(sflint::FmpzConstRef(r));
    sflint::Fmpz one;
    sflint::fmpz_one(sflint::FmpzRef(one));
    silex::Order order =
            silex::Order::quadratic_order(field, sflint::FmpzConstRef(one));
    assert(field.is_defined() && order.is_defined() && order.is_maximal());
    sflint::Fmpz discriminant;
    sflint::Fmpz want;
    assert(order.discriminant(sflint::FmpzRef(discriminant)));
    assert(::fmpz_set_str(want.raw(), expected, 10) == 0);
    assert(sflint::fmpz_equal(sflint::FmpzConstRef(discriminant),
                              sflint::FmpzConstRef(want)));
    return order;
}

// h R for a real quadratic field with fundamental unit
// (a + b sqrt(r)) / c, at 256 bits.
void real_quadratic_hR(sflint::Arb& out, ulong h, ulong a, ulong b, ulong r,
                       ulong c) {
    sflint::Arb t;
    sflint::arb_sqrt_ui(t, r, 256);
    sflint::arb_mul_ui(t, t, b, 256);
    sflint::arb_add_ui(t, t, a, 256);
    sflint::arb_div_ui(t, t, c, 256);
    sflint::arb_log(out, t, 256);
    sflint::arb_mul_ui(out, out, h, 256);
}

// A quotient ball containing 1, with upper endpoint 2 - 2^-20 (sign -1) or
// 2 + 2^-20 (sign +1), times `hR`: in units of 2^-22, the radius is
// 2^21 + 1 or 2^21 + 4 and the midpoint the upper endpoint minus that, so
// the lower endpoint is below 1.
void candidate_near_two(sflint::Arb& out, const sflint::Arb& hR, int sign) {
    const slong radius = (WORD(1) << 21) + (sign < 0 ? 1 : 4);
    const slong upper = (WORD(1) << 23) + (sign < 0 ? -4 : 4);
    sflint::Arb q;
    sflint::arb_set_si(q, upper - radius);
    sflint::arb_mul_2exp_si(q, q, -22);
    sflint::Arf r;
    ::arf_set_si(r.raw(), radius);
    ::arf_mul_2exp_si(r.raw(), r.raw(), -22);
    ::arb_add_error_arf(q.raw(), r.raw());
    assert(sflint::arb_contains_si(q, 1));
    sflint::arb_mul(out, q, hR, 256);
}

bool index_one(const sflint::Arb& candidate, const sflint::Arb& analytic) {
    return silex::detail::class_regulator_index_is_one_from_candidate_product(
            sflint::ArbConstRef(candidate), sflint::ArbConstRef(analytic),
            128, nullptr);
}

// The analytic hR ladder of the real quadratic index-one test
// (real_quadratic_class_regulator_product_for_index_test): L(1, chi_D) at
// the 16 bits sized for the test, then at the default precision and at
// twice it.  Fields of small D, where L(1, chi_D) is largest relative to
// the number of terms and the per-sum precisions sit at their floor of 32
// bits, and a field with D about 1e11: the first step decides index one
// against the true h R, with a relative radius below 2^-12, and its ball
// overlaps the default one.  A first step forced to 1 bit, which does not
// decide, falls back to the default precision.  Near quotient 2: a
// candidate ball whose quotient by h R reaches 2 - 2^-20 is undecided at 16
// bits and decided at the default precision, which is returned; one
// reaching 2 + 2^-20 stays undecided and takes the doubled step; and twice
// h R, which excludes 1, stops at the default precision.  The units are
// standard (h and the fundamental unit of each field are classical; for
// D = 100000000057 they are those of check_large_real_discriminant).
void check_real_quadratic_index_test_ladder() {
    struct Case {
        const char* radicand;
        const char* discriminant;
        ulong h;
        ulong a;
        ulong b;
        ulong c;
    };
    const Case cases[] = {
            {"5", "5", 1, 1, 1, 2},       {"2", "8", 1, 1, 1, 1},
            {"3", "12", 1, 2, 1, 1},      {"13", "13", 1, 3, 1, 2},
            {"10", "40", 2, 3, 1, 1},     {"15", "60", 2, 4, 1, 1},
            {"34", "136", 2, 35, 6, 1},   {"229", "229", 3, 15, 1, 2},
            {"79", "316", 3, 80, 9, 1},
    };
    for (const Case& c : cases) {
        silex::NumberField field;
        const silex::Order order =
                quadratic_maximal_order(field, c.radicand, c.discriminant);
        sflint::Arb hR;
        const ulong r = std::strtoul(c.radicand, nullptr, 10);
        real_quadratic_hR(hR, c.h, c.a, c.b, r, c.c);

        // The default precision: the evaluation made before the ladder.
        sflint::Arb standard;
        bool unconditional = false;
        assert(silex::detail::zeta_class_regulator_product_with_diagnostics(
                sflint::ArbRef(standard), order, 128, nullptr, nullptr,
                nullptr, &unconditional));
        assert(unconditional);
        assert(radius_lt_2exp_si(standard, -100));
        assert(index_one(hR, standard));

        silex::detail::RealQuadraticIndexTestAudit audit;
        sflint::Arb value;
        assert(silex::detail::
                       real_quadratic_class_regulator_product_for_index_test(
                               sflint::ArbRef(value), order, &hR, 128,
                               nullptr, &audit));
        assert(audit.step == 0);
        assert(::arb_overlaps(value.raw(), standard.raw()) != 0);
        sflint::Arb relative;
        sflint::arb_get_rad_arb(relative, value);
        sflint::arb_div(relative, relative, hR, 128);
        {
            sflint::Arb bound;
            sflint::arb_one(bound);
            sflint::arb_mul_2exp_si(bound, bound, -12);
            assert(sflint::arb_lt(relative, bound));
        }
        assert(index_one(hR, value));

        // The ball of the first step, at the 16 bits sized for the test.
        sflint::Arb sized;
        assert(silex::detail::zeta_class_regulator_product_with_diagnostics(
                sflint::ArbRef(sized), order, 128, nullptr, nullptr,
                nullptr, &unconditional, nullptr, false, 16));
        assert(unconditional);
        assert(::arb_equal(sized.raw(), value.raw()) != 0);

        // A first step at 1 bit does not decide (its evaluation fails or its
        // ball is too wide); the ladder falls back to the default precision.
        sflint::Arb coarse;
        assert(!(silex::detail::zeta_class_regulator_product_with_diagnostics(
                         sflint::ArbRef(coarse), order, 128, nullptr,
                         nullptr, nullptr, &unconditional, nullptr, false,
                         1) &&
                 unconditional && index_one(hR, coarse)));
        silex::detail::RealQuadraticIndexTestAudit forced;
        forced.override_first_afe_precision = true;
        forced.first_afe_precision = 1;
        assert(silex::detail::
                       real_quadratic_class_regulator_product_for_index_test(
                               sflint::ArbRef(value), order, &hR, 128,
                               nullptr, &forced));
        assert(forced.step == 1);
        assert(::arb_equal(value.raw(), standard.raw()) != 0);
        assert(index_one(hR, value));

        // Near quotient 2, decided only at the default precision.
        sflint::Arb candidate;
        candidate_near_two(candidate, hR, -1);
        assert(!index_one(candidate, sized));
        assert(index_one(candidate, standard));
        silex::detail::RealQuadraticIndexTestAudit near_two;
        assert(silex::detail::
                       real_quadratic_class_regulator_product_for_index_test(
                               sflint::ArbRef(value), order, &candidate, 128,
                               nullptr, &near_two));
        assert(near_two.step == 1);
        assert(index_one(candidate, value));

        // Undecided at the default precision: the doubled step is taken.
        candidate_near_two(candidate, hR, 1);
        assert(!index_one(candidate, standard));
        silex::detail::RealQuadraticIndexTestAudit undecided;
        assert(silex::detail::
                       real_quadratic_class_regulator_product_for_index_test(
                               sflint::ArbRef(value), order, &candidate, 128,
                               nullptr, &undecided));
        assert(undecided.step == 2);
        assert(::arb_overlaps(value.raw(), standard.raw()) != 0);
        assert(!index_one(candidate, value));

        // Index two excludes 1 at every precision: decided at the default.
        sflint::arb_mul_ui(candidate, hR, 2, 256);
        silex::detail::RealQuadraticIndexTestAudit index_two;
        assert(silex::detail::
                       real_quadratic_class_regulator_product_for_index_test(
                               sflint::ArbRef(value), order, &candidate, 128,
                               nullptr, &index_two));
        assert(index_two.step == 1);
        assert(!index_one(candidate, value));

        // No candidate: the default precision alone.
        silex::detail::RealQuadraticIndexTestAudit no_candidate;
        assert(silex::detail::
                       real_quadratic_class_regulator_product_for_index_test(
                               sflint::ArbRef(value), order, nullptr, 128,
                               nullptr, &no_candidate));
        assert(no_candidate.step == 1);
        assert(::arb_equal(value.raw(), standard.raw()) != 0);
    }

    // An imaginary quadratic order takes the default precision alone.
    {
        silex::NumberField field;
        const silex::Order order = quadratic_maximal_order(field, "-5", "-20");
        sflint::Arb candidate;
        sflint::arb_set_ui(candidate, 2);
        silex::detail::RealQuadraticIndexTestAudit audit;
        sflint::Arb value;
        assert(silex::detail::
                       real_quadratic_class_regulator_product_for_index_test(
                               sflint::ArbRef(value), order, &candidate, 128,
                               nullptr, &audit));
        assert(audit.step == 1);
    }
}

// The first step of the ladder above at D = 100000000057 (h = 1,
// R = 468981.557709373150346..., see main), where L(1, chi_D) is about
// 2^-14: it decides index one with a relative radius below 2^-12.
void check_real_quadratic_index_test_large() {
    silex::NumberField field;
    const silex::Order order =
            quadratic_maximal_order(field, "100000000057", "100000000057");
    sflint::Arb hR;
    assert(::arb_set_str(hR.raw(), "468981.557709373150346155393 +/- 1e-21",
                         128) == 0);
    silex::detail::RealQuadraticIndexTestAudit audit;
    sflint::Arb value;
    assert(silex::detail::real_quadratic_class_regulator_product_for_index_test(
            sflint::ArbRef(value), order, &hR, 128, nullptr, &audit));
    assert(audit.step == 0);
    assert(::arb_overlaps(value.raw(), hR.raw()) != 0);
    sflint::Arb relative;
    sflint::Arb bound;
    sflint::arb_get_rad_arb(relative, value);
    sflint::arb_div(relative, relative, hR, 128);
    sflint::arb_one(bound);
    sflint::arb_mul_2exp_si(bound, bound, -12);
    assert(sflint::arb_lt(relative, bound));
    assert(index_one(hR, value));
}

// The quadratic L(1, chi) route takes only |D| < 2^44 = 17592186044416;
// larger fields fall back to Belabas-Friedman.  The route predicate is
// checked on both sides of the cap and at |D| about 1e12 (the fields of the
// slow tests below), without evaluating an L-value.
void check_route_size_cap() {
    struct Case {
        const char* radicand;
        const char* discriminant;
        bool quadratic_route;
    };
    const Case cases[] = {
            {"-4398046511105", "-17592186044420", false},  // -(2^44 + 4)
            {"17592186044417", "17592186044417", false},   // 2^44 + 1
            {"-4398046511102", "-17592186044408", true},   // -(2^44 - 8)
            {"17592186044413", "17592186044413", true},    // 2^44 - 3
            {"-1000000000039", "-1000000000039", true},
            {"1000000000061", "1000000000061", true},
    };
    for (const Case& c : cases) {
        silex::NumberField field;
        const silex::Order order =
                quadratic_maximal_order(field, c.radicand, c.discriminant);
        assert(silex::detail::zeta_unconditional_route_available(order) ==
               c.quadratic_route);
    }

    // Above the cap the residue comes from the GRH-conditional
    // Belabas-Friedman fallback.
    silex::NumberField field;
    const silex::Order order = quadratic_maximal_order(
            field, "-4398046511105", "-17592186044420");
    sflint::Arb product;
    bool unconditional = true;
    assert(silex::detail::zeta_class_regulator_product_with_diagnostics(
            sflint::ArbRef(product), order, 64, nullptr, nullptr, nullptr,
            &unconditional));
    assert(!unconditional);
    assert(sflint::arb_is_positive(product));
}

bool slow_tests_enabled() noexcept {
    const char* value = std::getenv("SILEX_TEST_SLOW");
    return value != nullptr && value[0] != '\0' &&
           !(value[0] == '0' && value[1] == '\0');
}

// Invalid input fails closed and leaves `out` untouched.
void check_fails_closed(const sflint::Fmpz& discriminant, slong precision) {
    sflint::Arb out;
    ::arb_set_si(out.raw(), 7);
    assert(!silex::detail::quadratic_dirichlet_l1(
            sflint::ArbRef(out), sflint::FmpzConstRef(discriminant),
            precision));
    sflint::Arb expected;
    ::arb_set_si(expected.raw(), 7);
    assert(::arb_equal(out.raw(), expected.raw()) != 0);
}

void check_failure_paths() {
    sflint::Fmpz d;
    // D = 0, and |D| = 1, 2 (modulus q < 3).
    for (const slong value : {0L, 1L, -1L, 2L, -2L}) {
        sflint::fmpz_set_si(sflint::FmpzRef(d), value);
        check_fails_closed(d, 128);
    }
    // |D| = 2^64 + 3 does not fit a ulong.
    sflint::fmpz_set_ui(sflint::FmpzRef(d), 1);
    sflint::fmpz_mul_2exp(sflint::FmpzRef(d), sflint::FmpzConstRef(d), 64);
    sflint::fmpz_add_ui(sflint::FmpzRef(d), sflint::FmpzConstRef(d), 3);
    sflint::fmpz_neg(sflint::FmpzRef(d), sflint::FmpzConstRef(d));
    check_fails_closed(d, 128);
    // Non-positive precision with a valid discriminant.
    sflint::fmpz_set_si(sflint::FmpzRef(d), -23);
    check_fails_closed(d, 0);
    check_fails_closed(d, -5);
}

// Whether D < 0 is a fundamental discriminant: D = 1 mod 4 squarefree, or
// D = 4m with m = 2, 3 mod 4 squarefree.
bool negative_fundamental_discriminant(ulong n) noexcept {
    if (n % 4 == 3) {
        return n_is_squarefree(n) != 0;
    }
    if (n % 4 != 0) {
        return false;
    }
    const ulong m = n / 4;
    return (m % 4 == 1 || m % 4 == 2) && n_is_squarefree(m) != 0;
}

// h(D) from imaginary_quadratic_class_number_analytic, which must take it
// from the first step, the L(1, chi_D) tolerance sized for h(D).
ulong analytic_class_number(slong d) {
    sflint::Fmpz discriminant;
    sflint::fmpz_set_si(sflint::FmpzRef(discriminant), d);
    sflint::Fmpz h;
    silex::detail::ImaginaryQuadraticClassNumberAudit audit;
    assert(silex::detail::imaginary_quadratic_class_number_analytic(
            sflint::FmpzRef(h), sflint::FmpzConstRef(discriminant), &audit));
    assert(audit.step == 0);
    return sflint::fmpz_get_ui(sflint::FmpzConstRef(h));
}

// The L(1, chi_D) enclosure sized by an absolute tolerance overlaps the
// enclosure of FLINT's precision mapping, for both parities, and narrows as
// the tolerance does.  Invalid input fails closed and leaves `out`
// untouched.
void check_l1_with_tolerance() {
    for (const slong d : {5L, 13L, -7L, -23L, 1009L, -1019L, -100003L,
                          100049L}) {
        sflint::Fmpz discriminant;
        sflint::fmpz_set_si(sflint::FmpzRef(discriminant), d);
        sflint::Arb reference;
        assert(silex::detail::quadratic_dirichlet_l1(
                sflint::ArbRef(reference),
                sflint::FmpzConstRef(discriminant), 128));
        for (const slong log2_tolerance : {-20L, -40L}) {
            sflint::Arb value;
            assert(silex::detail::quadratic_dirichlet_l1_with_tolerance(
                    sflint::ArbRef(value), sflint::FmpzConstRef(discriminant),
                    log2_tolerance, -log2_tolerance + 24));
            assert(::arb_overlaps(value.raw(), reference.raw()) != 0);
            assert(radius_lt_2exp_si(value, log2_tolerance + 16));
        }
    }

    // A positive tolerance, a non-positive precision, |D| < 3, and |D|
    // beyond a ulong.
    struct FailCase {
        slong d;
        slong log2_tolerance;
        slong precision;
    };
    for (const FailCase c : {FailCase{-23, 1, 64}, FailCase{-23, -20, 0},
                             FailCase{-23, -20, -5}, FailCase{-1, -20, 64},
                             FailCase{0, -20, 64}}) {
        sflint::Fmpz discriminant;
        sflint::fmpz_set_si(sflint::FmpzRef(discriminant), c.d);
        sflint::Arb out;
        ::arb_set_si(out.raw(), 7);
        assert(!silex::detail::quadratic_dirichlet_l1_with_tolerance(
                sflint::ArbRef(out), sflint::FmpzConstRef(discriminant),
                c.log2_tolerance, c.precision));
        assert(::arb_equal_si(out.raw(), 7) != 0);
    }
    sflint::Fmpz big;
    sflint::fmpz_set_ui(sflint::FmpzRef(big), 1);
    sflint::fmpz_mul_2exp(sflint::FmpzRef(big), sflint::FmpzConstRef(big), 64);
    sflint::fmpz_add_ui(sflint::FmpzRef(big), sflint::FmpzConstRef(big), 3);
    sflint::fmpz_neg(sflint::FmpzRef(big), sflint::FmpzConstRef(big));
    sflint::Arb out;
    ::arb_set_si(out.raw(), 7);
    assert(!silex::detail::quadratic_dirichlet_l1_with_tolerance(
            sflint::ArbRef(out), sflint::FmpzConstRef(big), -20, 64));
    assert(::arb_equal_si(out.raw(), 7) != 0);
}

// The analytic class number ladder falls back to FLINT's precision mapping
// at the bit length of |D| plus 32 when the first step fails to isolate
// h(D), and gives the same h(D).  The first tolerance is forced to 2^0, which
// leaves an L(1, chi_D) ball containing zero, and to 2^-6, which leaves a
// positive ball for L(1, chi_D) whose ball for h(D) holds several integers.
void check_analytic_class_number_ladder() {
    struct LadderCase {
        slong d;
        ulong class_number;
    };
    for (const LadderCase c : {LadderCase{-1000003, 105},
                               LadderCase{-10000019, 1275}}) {
        sflint::Fmpz discriminant;
        sflint::fmpz_set_si(sflint::FmpzRef(discriminant), c.d);
        const ulong q = static_cast<ulong>(-c.d);

        sflint::Arb wide;
        assert(silex::detail::quadratic_dirichlet_l1_with_tolerance(
                sflint::ArbRef(wide), sflint::FmpzConstRef(discriminant), 0,
                64));
        assert(!sflint::arb_is_positive(wide));
        sflint::Arb coarse;
        assert(silex::detail::quadratic_dirichlet_l1_with_tolerance(
                sflint::ArbRef(coarse), sflint::FmpzConstRef(discriminant),
                -6, 64));
        assert(sflint::arb_is_positive(coarse));
        sflint::Arb h;
        sflint::Arb t;
        sflint::arb_sqrt_ui(t, q, 64);
        sflint::arb_mul(h, coarse, t, 64);
        sflint::arb_const_pi(t, 64);
        sflint::arb_div(h, h, t, 64);
        assert(!radius_lt_2exp_si(h, 0));

        for (const slong forced : {0L, -6L}) {
            silex::detail::ImaginaryQuadraticClassNumberAudit audit;
            audit.override_first_log2_tolerance = true;
            audit.first_log2_tolerance = forced;
            sflint::Fmpz got;
            assert(silex::detail::imaginary_quadratic_class_number_analytic(
                    sflint::FmpzRef(got), sflint::FmpzConstRef(discriminant),
                    &audit));
            assert(audit.step == 1);
            assert(::fmpz_equal_ui(got.raw(), c.class_number) != 0);
        }
    }
}

// h(D) from Dirichlet's class number formula with the L(1, chi_D)
// enclosure equals the count of reduced forms for every fundamental
// discriminant -1000 <= D < -4, and the class numbers of larger D taken
// from an independent class-number computation.  D >= -4 and D >= 0 fail
// closed.
void check_analytic_class_number() {
    slong compared = 0;
    for (ulong n = 5; n <= 1000; ++n) {
        if (!negative_fundamental_discriminant(n)) {
            continue;
        }
        const slong d = -static_cast<slong>(n);
        sflint::Fmpz discriminant;
        sflint::fmpz_set_si(sflint::FmpzRef(discriminant), d);
        sflint::Fmpz listed;
        assert(silex::detail::imaginary_quadratic_class_number(
                sflint::FmpzRef(listed), sflint::FmpzConstRef(discriminant)));
        assert(::fmpz_equal_ui(listed.raw(), analytic_class_number(d)) != 0);
        ++compared;
    }
    assert(compared == 303);
    assert(analytic_class_number(-10000019) == 1275);
    assert(analytic_class_number(-1000000007) == 26629);
    assert(analytic_class_number(-10000000019) == 39809);

    for (const slong d : {-4L, -3L, 0L, 5L, 1009L}) {
        sflint::Fmpz discriminant;
        sflint::fmpz_set_si(sflint::FmpzRef(discriminant), d);
        sflint::Fmpz h;
        sflint::fmpz_set_si(sflint::FmpzRef(h), 7);
        assert(!silex::detail::imaginary_quadratic_class_number_analytic(
                sflint::FmpzRef(h), sflint::FmpzConstRef(discriminant)));
    }
}

// h(D) through the shipped switch (imaginary_quadratic_class_number) and
// from the class number formula directly, both equal to `expected`, and the
// time of each.
void check_class_number_routes_agree(slong d, ulong expected) {
    sflint::Fmpz discriminant;
    sflint::fmpz_set_si(sflint::FmpzRef(discriminant), d);
    const auto start = std::chrono::steady_clock::now();
    sflint::Fmpz switched;
    assert(silex::detail::imaginary_quadratic_class_number(
            sflint::FmpzRef(switched), sflint::FmpzConstRef(discriminant)));
    const auto middle = std::chrono::steady_clock::now();
    sflint::Fmpz analytic;
    assert(silex::detail::imaginary_quadratic_class_number_analytic(
            sflint::FmpzRef(analytic), sflint::FmpzConstRef(discriminant)));
    const auto end = std::chrono::steady_clock::now();
    assert(::fmpz_equal_ui(switched.raw(), expected) != 0);
    assert(::fmpz_equal(switched.raw(), analytic.raw()) != 0);
    std::printf("h(D) for D = %ld: switch %.2f s, formula %.2f s\n",
                static_cast<long>(d),
                std::chrono::duration<double>(middle - start).count(),
                std::chrono::duration<double>(end - middle).count());
    std::fflush(stdout);
}

// Between the listing cutoff 2^44 and the count cutoff 2^54 the switch
// counts the reduced forms of a fundamental D, and the class number formula
// gives the same h(D).  D = -(2^44 + 3) = -7 * 37 * 937 * 72490393 has
// h(D) = 1148064, and D = -(2^50 + 3) = -7 * 3435997 * 46811113 has
// h(D) = 3622540, both taken from an independent class-number computation.
//
// D = -(2^44 + 23) = -3^2 * 59 * 4457 * 7433317 is not fundamental (the
// discriminant of the order of conductor 3 in Q(sqrt(-1954687338271)), which
// is not a maximal order, so no class/unit computation asks for it).  The
// count refuses it and the listing stops at 2^44, and the switch refuses it
// rather than evaluate the formula, whose L(1, chi_D) enclosure holds only
// for a fundamental D.
void check_class_number_above_listing_cutoff() {
    check_class_number_routes_agree(-17592186044419L, 1148064);
    check_class_number_routes_agree(-1125899906842627L, 3622540);

    sflint::Fmpz discriminant;
    sflint::fmpz_set_si(sflint::FmpzRef(discriminant), -17592186044439L);
    sflint::Fmpz h;
    assert(!silex::detail::imaginary_quadratic_class_number(
            sflint::FmpzRef(h), sflint::FmpzConstRef(discriminant)));
}


// Gamma(shift / 2, pi n^2 / q) from the stepper of the quadratic L(1, chi)
// sums, against FLINT's `arb_hypgeom_gamma_upper` at 256 bits, over several
// chained blocks of the default length and over blocks forced to the
// minimum length 4.
struct GammaStepCase {
    ulong shift;
    ulong q;
    ulong first;
    slong count;
    ulong max_block;
    // A lower bound on the number of blocks started.
    ulong min_blocks;
};

void check_gamma_stepping_against_hypgeom() {
    const double target = -70.0;
    const slong prec = 80;
    const slong guard = 12;
    const GammaStepCase cases[] = {
            // a = 1 with z about 3e-4, where R < z keeps every step below
            // z: default blocks of about 80 indices.
            {2, UWORD(10000000000), 1000, 4000, 0, 10},
            {2, UWORD(10000000000), 1000, 41, 4, 10},
            // a = 1/2 and a = 0 with z about 3.1: one default block covers
            // all 4000 indices.
            {1, UWORD(100000000000000), 10000000, 4000, 0, 1},
            {1, UWORD(100000000000000), 10000000, 41, 4, 10},
            {0, UWORD(100000000000000), 10000000, 4000, 0, 1},
            {0, UWORD(100000000000000), 10000000, 41, 4, 10},
            // a = 1/2 and a = 0 with z about 0.13: one default block covers
            // all 100 indices.
            {1, UWORD(10000000000), 20000, 100, 0, 1},
            {0, UWORD(10000000000), 20000, 100, 0, 1},
            // a = 1/2 and a = 0 at q = 31333 with z from about 4 to 20,
            // where the earlier bound allowed no block.
            {1, 31333, 200, 250, 0, 2},
            {0, 31333, 200, 250, 0, 2},
    };
    sflint::Arb z;
    sflint::Arb a;
    sflint::Arb reference;
    for (const GammaStepCase& c : cases) {
        sflint::ArbVec values(c.count);
        silex::detail::QuadraticAfeGammaStepCount count;
        assert(silex::detail::TestHookAccess::quadratic_afe_gamma_stepped(
                values, count, c.shift, c.q, c.first, c.max_block, target,
                prec, guard));
        // Every value after the first, direct anchor comes from a block.
        assert(count.stepped_values == static_cast<ulong>(c.count - 1));
        assert(count.blocks >= c.min_blocks);
        if (c.max_block != 0) {
            assert(count.blocks >=
                   static_cast<ulong>(c.count - 1) / c.max_block);
        }

        ::arb_set_ui(a.raw(), c.shift);
        ::arb_mul_2exp_si(a.raw(), a.raw(), -1);
        for (slong i = 0; i < c.count; ++i) {
            const ulong n = c.first + static_cast<ulong>(i);
            ::arb_const_pi(z.raw(), 256);
            ::arb_mul_ui(z.raw(), z.raw(), n, 256);
            ::arb_mul_ui(z.raw(), z.raw(), n, 256);
            ::arb_div_ui(z.raw(), z.raw(), c.q, 256);
            ::arb_hypgeom_gamma_upper(reference.raw(), a.raw(), z.raw(), 0,
                                      256);
            assert(radius_lt_2exp_si(reference, -200));
            sflint::Arb value;
            ::arb_set(value.raw(), values.data() + i);
            assert(::arb_overlaps(value.raw(), reference.raw()) != 0);
            assert(radius_lt_2exp_si(value, static_cast<slong>(target)));
        }
    }
}

// Truncation bound of one stepper block (Johansson 2021, Lemma 5, eq. 27)
// against the true tail of the Taylor series it truncates: at the largest
// step v_max of the block, Gamma(a, z + v_max) minus the first M + 1 Taylor
// coefficients c_0, ..., c_M at z (FLINT `arb_hypgeom_gamma_upper_series`)
// times v_max^n, all at 1024 bits.  The bound must contain that tail and
// meet the anchor tolerance 2^target.
//
// The block's coefficients K p_m / (m + 1), computed by recurrence, must
// each contain (-1)^(m+1) c_(m+1) at 1024 bits, both FLINT's and the one
// from the direct sum p_m = sum_(j <= m) |binom(a - 1, j)| z^-j / (m - j)!,
// and keep a relative radius within 2^(16 - prec).
struct StepBoundCase {
    ulong shift;
    ulong q;
    ulong n;
    double target;
    slong prec;
};

void check_step_coefficients(const sflint::ArbVec& coefficients,
                             const arb_poly_t series,
                             ulong shift,
                             const sflint::Arb& z,
                             slong prec,
                             slong hp) {
    // K = e^-z z^(a-1), |binom(a - 1, j)| and 1 / i! at hp bits.
    sflint::Arb k;
    sflint::Arb inv_z;
    sflint::Arb t;
    ::arb_neg(t.raw(), z.raw());
    ::arb_exp(k.raw(), t.raw(), hp);
    ::arb_inv(inv_z.raw(), z.raw(), hp);
    if (shift == 1) {
        ::arb_rsqrt(t.raw(), z.raw(), hp);
        ::arb_mul(k.raw(), k.raw(), t.raw(), hp);
    } else if (shift == 0) {
        ::arb_mul(k.raw(), k.raw(), inv_z.raw(), hp);
    }
    const slong terms = coefficients.length();
    sflint::ArbVec weight(terms);
    sflint::ArbVec inverse_factorial(terms);
    ::arb_one(weight.data());
    ::arb_one(inverse_factorial.data());
    for (slong j = 1; j < terms; ++j) {
        const ulong uj = static_cast<ulong>(j);
        ::arb_div_ui(inverse_factorial.data() + j,
                     inverse_factorial.data() + j - 1, uj, hp);
        // |binom(a - 1, j)| z^-j: z^-j for a = 0, binom(2j, j) / 4^j z^-j
        // for a = 1/2, 0 for a = 1.
        ::arb_mul(weight.data() + j, weight.data() + j - 1, inv_z.raw(), hp);
        if (shift == 1) {
            ::arb_mul_ui(weight.data() + j, weight.data() + j, 2 * uj - 1, hp);
            ::arb_div_ui(weight.data() + j, weight.data() + j, 2 * uj, hp);
        } else if (shift == 2) {
            ::arb_zero(weight.data() + j);
        }
    }

    sflint::Arb direct;
    sflint::Arb flint_coefficient;
    MagGuard relative;
    for (slong m = 0; m < terms; ++m) {
        const arb_srcptr stepped = coefficients.data() + m;
        ::arb_dot(direct.raw(), nullptr, 0, weight.data(), 1,
                  inverse_factorial.data() + m, -1, m + 1, hp);
        ::arb_mul(direct.raw(), direct.raw(), k.raw(), hp);
        ::arb_div_ui(direct.raw(), direct.raw(), static_cast<ulong>(m + 1), hp);
        assert(radius_lt_2exp_si(direct, -400));
        assert(::arb_contains(stepped, direct.raw()) != 0);

        arb_poly_get_coeff_arb(flint_coefficient.raw(), series, m + 1);
        if (m % 2 == 0) {
            ::arb_neg(flint_coefficient.raw(), flint_coefficient.raw());
        }
        assert(::arb_contains(stepped, flint_coefficient.raw()) != 0);

        // Relative radius at most 2^(16 - prec).
        ::arb_get_mag_lower(relative.value, direct.raw());
        mag_mul_2exp_si(relative.value, relative.value, 16 - prec);
        assert(mag_cmp(arb_radref(stepped), relative.value) <= 0);
    }
}

void check_step_truncation_bound(const StepBoundCase& c) {
    const slong hp = 1024;
    silex::detail::QuadraticAfeGammaStepBlock block;
    MagGuard bound;
    assert(silex::detail::TestHookAccess::quadratic_afe_gamma_step_block(
            block, bound.value, c.shift, c.q, c.n, c.target, c.prec));
    assert(block.block >= 4);
    assert(block.terms >= 1);
    assert(mag_cmp_2exp_si(bound.value, static_cast<slong>(c.target)) <= 0);

    sflint::ArbVec coefficients(0);
    MagGuard ignored;
    silex::detail::QuadraticAfeGammaStepBlock same;
    assert(silex::detail::TestHookAccess::quadratic_afe_gamma_step_block(
            same, ignored.value, c.shift, c.q, c.n, c.target, c.prec,
            &coefficients));
    assert(same.terms == block.terms && same.block == block.block);
    assert(coefficients.length() == block.terms);

    sflint::Arb a;
    sflint::Arb z;
    sflint::Arb v;
    sflint::Arb value;
    sflint::Arb tail;
    ::arb_set_ui(a.raw(), c.shift);
    ::arb_mul_2exp_si(a.raw(), a.raw(), -1);
    ::arb_const_pi(z.raw(), hp);
    ::arb_div_ui(z.raw(), z.raw(), c.q, hp);
    ::arb_mul_ui(v.raw(), z.raw(), block.block, hp);
    ::arb_mul_ui(v.raw(), v.raw(), 2 * c.n + block.block, hp);
    ::arb_mul_ui(z.raw(), z.raw(), c.n, hp);
    ::arb_mul_ui(z.raw(), z.raw(), c.n, hp);

    // Taylor coefficients of Gamma(a, z + x) in x, evaluated at v_max.
    arb_poly_t h;
    arb_poly_t g;
    arb_poly_init(h);
    arb_poly_init(g);
    arb_poly_set_coeff_arb(h, 0, z.raw());
    arb_poly_set_coeff_si(h, 1, 1);
    arb_hypgeom_gamma_upper_series(g, a.raw(), h, 0, block.terms + 1, hp);
    arb_poly_evaluate(value.raw(), g, v.raw(), hp);
    check_step_coefficients(coefficients, g, c.shift, z, c.prec, hp);
    arb_poly_clear(h);
    arb_poly_clear(g);

    ::arb_add(z.raw(), z.raw(), v.raw(), hp);
    ::arb_hypgeom_gamma_upper(tail.raw(), a.raw(), z.raw(), 0, hp);
    ::arb_sub(tail.raw(), tail.raw(), value.raw(), hp);
    assert(::arb_is_finite(tail.raw()) != 0);
    MagGuard tail_upper;
    ::arb_get_mag(tail_upper.value, tail.raw());
    // The tail ball is tight: its radius is far below the bound.
    assert(mag_cmp_2exp_si(arb_radref(tail.raw()),
                           static_cast<slong>(c.target) - 400) < 0);
    assert(mag_cmp(tail_upper.value, bound.value) <= 0);
}

void check_step_truncation_bounds() {
    const StepBoundCase cases[] = {
            // Small q: q = 31333 with z about 1.3, 5, 9 and 27, at the
            // anchor tolerances of 64-bit and of proven-mode (about 200-bit)
            // evaluations.
            {1, 31333, 115, -82.0, 92},
            {0, 31333, 115, -82.0, 92},
            {1, 31333, 220, -82.0, 92},
            {0, 31333, 220, -82.0, 92},
            {1, 31333, 520, -210.0, 220},
            {0, 31333, 520, -210.0, 220},
            {2, 31333, 300, -210.0, 220},
            {1, 31333, 300, -82.0, 92},
            // Large q: z about 3e-4 (a = 1), 0.13 and 3.1, and about 9.8 at
            // 512 bits.
            {2, UWORD(10000000000), 1000, -82.0, 92},
            {1, UWORD(10000000000), 20000, -82.0, 92},
            {0, UWORD(10000000000), 20000, -82.0, 92},
            {1, UWORD(100000000000000), 10000000, -210.0, 220},
            {0, UWORD(100000000000000), 10000000, -210.0, 220},
            {2, UWORD(100000000000000), 10000000, -210.0, 220},
            {1, UWORD(10000000000), 177000, -530.0, 540},
            {0, UWORD(10000000000), 177000, -530.0, 540},
    };
    for (const StepBoundCase& c : cases) {
        check_step_truncation_bound(c);
    }
}

// The fail-closed paths of a block start, which planning never reaches: a
// fault forced on every planned block (R = 2^r at least z_n, R at most the
// largest step v_max, or an infinite truncation bound) must make the start
// reject it at that check, and every value must then be a direct
// evaluation that agrees with FLINT's `arb_hypgeom_gamma_upper` at 256 bits
// and with the values of the same run without the fault.
void check_step_start_fails_closed() {
    using silex::detail::QuadraticAfeStepFault;
    const double target = -70.0;
    const slong prec = 80;
    const slong guard = 12;
    struct Case {
        ulong shift;
        ulong q;
        ulong first;
    };
    // Blocks start at these indices without a fault (z about 3e-4 for
    // a = 1, about 4 for a = 1/2 and a = 0).
    const Case cases[] = {
            {2, UWORD(10000000000), 1000},
            {1, 31333, 200},
            {0, 31333, 200},
    };
    const QuadraticAfeStepFault faults[] = {
            QuadraticAfeStepFault::radius_above_z,
            QuadraticAfeStepFault::radius_below_step,
            QuadraticAfeStepFault::infinite_truncation,
    };
    const slong count = 24;
    sflint::Arb z;
    sflint::Arb a;
    sflint::Arb reference;
    for (const Case& c : cases) {
        sflint::ArbVec stepped(count);
        silex::detail::QuadraticAfeGammaStepCount stepped_count;
        assert(silex::detail::TestHookAccess::quadratic_afe_gamma_stepped(
                stepped, stepped_count, c.shift, c.q, c.first, 0, target,
                prec, guard));
        assert(stepped_count.blocks >= 1);
        assert(stepped_count.stepped_values == static_cast<ulong>(count - 1));
        assert(stepped_count.rejected_radius == 0);
        assert(stepped_count.rejected_step == 0);
        assert(stepped_count.rejected_truncation == 0);
        for (const QuadraticAfeStepFault fault : faults) {
            sflint::ArbVec values(count);
            silex::detail::QuadraticAfeGammaStepCount fault_count;
            assert(silex::detail::TestHookAccess::quadratic_afe_gamma_stepped(
                    values, fault_count, c.shift, c.q, c.first, 0, target,
                    prec, guard, fault));
            // Every index plans a block and every start is rejected at the
            // forced check, so no value comes from a block.
            assert(fault_count.blocks == 0);
            assert(fault_count.stepped_values == 0);
            const ulong rejected =
                    fault == QuadraticAfeStepFault::radius_above_z
                            ? fault_count.rejected_radius
                    : fault == QuadraticAfeStepFault::radius_below_step
                            ? fault_count.rejected_step
                            : fault_count.rejected_truncation;
            assert(rejected == static_cast<ulong>(count));
            assert(fault_count.rejected_radius + fault_count.rejected_step +
                           fault_count.rejected_truncation ==
                   rejected);

            ::arb_set_ui(a.raw(), c.shift);
            ::arb_mul_2exp_si(a.raw(), a.raw(), -1);
            for (slong i = 0; i < count; ++i) {
                const ulong n = c.first + static_cast<ulong>(i);
                ::arb_const_pi(z.raw(), 256);
                ::arb_mul_ui(z.raw(), z.raw(), n, 256);
                ::arb_mul_ui(z.raw(), z.raw(), n, 256);
                ::arb_div_ui(z.raw(), z.raw(), c.q, 256);
                ::arb_hypgeom_gamma_upper(reference.raw(), a.raw(), z.raw(),
                                          0, 256);
                assert(radius_lt_2exp_si(reference, -200));
                sflint::Arb value;
                ::arb_set(value.raw(), values.data() + i);
                assert(::arb_contains(value.raw(), reference.raw()) != 0);
                assert(::arb_overlaps(value.raw(), stepped.data() + i) != 0);
                assert(radius_lt_2exp_si(value, static_cast<slong>(target)));
            }
        }
    }
}

// The fail-closed paths of a block start in the sums of
// `quadratic_dirichlet_l1` itself.  A fault forced on every planned block,
// or on every block after the first of each sum (then the start planned at
// the anchor ending the first block is rejected), must make every such start
// reject its block at the forced check; the values are then evaluated
// directly, and the enclosure must contain the one computed without
// stepping at 64 more bits and overlap the one computed without the fault.
void check_l1_start_fails_closed() {
    using silex::detail::QuadraticAfeStepFault;
    struct Case {
        slong discriminant;
        slong precision;
    };
    // Both sums step at these sizes (see check_stepping_before_after).
    const Case cases[] = {{-99999971, 64}, {100049, 192}};
    const QuadraticAfeStepFault faults[] = {
            QuadraticAfeStepFault::radius_above_z,
            QuadraticAfeStepFault::radius_below_step,
            QuadraticAfeStepFault::infinite_truncation,
    };
    for (const Case& c : cases) {
        sflint::Fmpz d;
        sflint::fmpz_set_si(sflint::FmpzRef(d), c.discriminant);
        sflint::Arb reference;
        silex::detail::QuadraticAfeStepAudit direct;
        direct.stepping = false;
        assert(silex::detail::quadratic_dirichlet_l1(
                sflint::ArbRef(reference), sflint::FmpzConstRef(d),
                c.precision + 64, &direct));
        assert(radius_lt_2exp_si(reference, -(c.precision + 32)));
        sflint::Arb plain;
        silex::detail::QuadraticAfeStepAudit plain_audit;
        assert(silex::detail::quadratic_dirichlet_l1(
                sflint::ArbRef(plain), sflint::FmpzConstRef(d), c.precision,
                &plain_audit));
        assert_stepping_used(plain_audit, c.discriminant);
        const ulong unused = c.discriminant < 0 ? 0 : 2;
        for (ulong shift = 0; shift < 3; ++shift) {
            assert(plain_audit.rejected_radius[shift] == 0);
            assert(plain_audit.rejected_step[shift] == 0);
            assert(plain_audit.rejected_truncation[shift] == 0);
            if (shift != unused) {
                assert(plain_audit.blocks[shift] >= 2);
            }
        }
        for (const QuadraticAfeStepFault fault : faults) {
            for (const ulong after : {UWORD(0), UWORD(1)}) {
                silex::detail::QuadraticAfeStepAudit audit;
                audit.fault = fault;
                audit.fault_after = after;
                sflint::Arb value;
                assert(silex::detail::quadratic_dirichlet_l1(
                        sflint::ArbRef(value), sflint::FmpzConstRef(d),
                        c.precision, &audit));
                for (ulong shift = 0; shift < 3; ++shift) {
                    const ulong rejected =
                            audit.rejected_radius[shift] +
                            audit.rejected_step[shift] +
                            audit.rejected_truncation[shift];
                    if (shift == unused) {
                        assert(audit.blocks[shift] == 0);
                        assert(audit.stepped_values[shift] == 0);
                        assert(rejected == 0);
                        continue;
                    }
                    const ulong forced =
                            fault == QuadraticAfeStepFault::radius_above_z
                                    ? audit.rejected_radius[shift]
                            : fault == QuadraticAfeStepFault::radius_below_step
                                    ? audit.rejected_step[shift]
                                    : audit.rejected_truncation[shift];
                    assert(audit.blocks[shift] == after);
                    assert(forced >= 1);
                    assert(forced == rejected);
                    assert((audit.stepped_values[shift] == 0) ==
                           (after == 0));
                }
                assert(::arb_contains(value.raw(), reference.raw()) != 0);
                assert(::arb_overlaps(value.raw(), plain.raw()) != 0);
                assert(radius_lt_2exp_si(value, -(c.precision - 16)));
            }
        }
    }
}

// The block length of the earlier Silex bound |K| e v (rho v)^M /
// (1 - rho v), rho = max(1, 1 / z), which planned the longest block B with
// rho v_max <= 2^-10, and a block only if B >= 4.
ulong earlier_block_length(ulong shift, ulong q, ulong n) {
    const double pi = 3.1415926535897932385;
    const double nd = static_cast<double>(n);
    const double z = pi * nd * nd / static_cast<double>(q);
    const double rho = shift == 2 ? 1.0 : (z < 1.0 ? 1.0 / z : 1.0);
    const double y = std::ldexp(static_cast<double>(q) / (pi * rho), -10);
    return static_cast<ulong>(std::floor(y / (std::sqrt(nd * nd + y) + nd)));
}

// The number of Taylor terms the earlier bound needs for a block of length
// B anchored at n, with anchor tolerance 2^target (none when rho v_max >= 1,
// where that bound does not apply).
double earlier_terms(ulong shift, ulong q, ulong n, ulong b, double target) {
    const double pi = 3.1415926535897932385;
    const double nd = static_cast<double>(n);
    const double bd = static_cast<double>(b);
    const double z = pi * nd * nd / static_cast<double>(q);
    const double a = 0.5 * static_cast<double>(shift);
    const double rho = shift == 2 ? 1.0 : (z < 1.0 ? 1.0 / z : 1.0);
    const double v = pi / static_cast<double>(q) * bd * (2.0 * nd + bd);
    if (!(rho * v < 1.0)) {
        return HUGE_VAL;
    }
    const double log2_k = (-z + (a - 1.0) * std::log(z)) / std::log(2.0);
    const double need = log2_k + std::log2(std::exp(1.0)) + std::log2(v) -
                        std::log2(1.0 - rho * v) - target;
    return std::fmax(1.0, std::ceil(need / -std::log2(rho * v)));
}

// For a = 1/2 and a = 0 (real D) a planned block needs no more Taylor terms
// than the earlier bound needs for the same block, and at q = 31333 it
// covers more than 4 indices where that bound allowed no block at all.  The
// plan chooses B and M by estimated cost, so B itself may be shorter than
// the earlier rule's.  (For a = 1 at z below about 1e-3, R < z makes the
// blocks shorter than the earlier bound's, which used that Gamma(1, .) is
// entire.)
void check_step_blocks_need_fewer_terms() {
    const StepBoundCase cases[] = {
            {1, 31333, 1000, -210.0, 220},
            {0, 31333, 1000, -210.0, 220},
            {1, 31333, 300, -82.0, 92},
            {0, 31333, 300, -82.0, 92},
            {1, UWORD(10000000000), 20000, -82.0, 92},
            {0, UWORD(10000000000), 20000, -82.0, 92},
            {1, UWORD(100000000000000), 10000000, -82.0, 92},
            {0, UWORD(100000000000000), 10000000, -82.0, 92},
            {1, UWORD(100000000000000), 10000000, -210.0, 220},
            {0, UWORD(100000000000000), 10000000, -210.0, 220},
    };
    for (const StepBoundCase& c : cases) {
        silex::detail::QuadraticAfeGammaStepBlock block;
        MagGuard bound;
        assert(silex::detail::TestHookAccess::quadratic_afe_gamma_step_block(
                block, bound.value, c.shift, c.q, c.n, c.target, c.prec));
        assert(static_cast<double>(block.terms) <=
               earlier_terms(c.shift, c.q, c.n, block.block, c.target));
        if (c.q == 31333) {
            assert(block.block > 4);
            assert(earlier_block_length(c.shift, c.q, c.n) < 4);
            assert(earlier_terms(c.shift, c.q, c.n, block.block, c.target) >
                   2.0 * static_cast<double>(block.terms));
        }
    }
}

// L(1, chi_D) with stepping against the evaluation with stepping turned off
// (every gamma value evaluated directly, as before stepping was added).  In
// every case below the two enclosures have the same midpoint and radii that
// agree to a relative 2^-10: the stepped values carry their own rounding and
// truncation radii, so the summed radii can differ in the last bits.
struct StepComparisonCase {
    slong discriminant;
    slong precision;
    // How many of the two sums use stepping: the plan steps only where it
    // estimates stepping to be cheaper than direct evaluation, which for
    // small |D| excludes Gamma(1, z) = e^-z.
    int stepped_sums;
};

void check_stepping_matches_direct(const StepComparisonCase& c) {
    sflint::Fmpz d;
    sflint::fmpz_set_si(sflint::FmpzRef(d), c.discriminant);
    sflint::Arb stepped;
    sflint::Arb direct;
    silex::detail::QuadraticAfeStepAudit on;
    silex::detail::QuadraticAfeStepAudit off;
    off.stepping = false;
    assert(silex::detail::quadratic_dirichlet_l1(
            sflint::ArbRef(stepped), sflint::FmpzConstRef(d), c.precision,
            &on));
    assert(silex::detail::quadratic_dirichlet_l1(
            sflint::ArbRef(direct), sflint::FmpzConstRef(d), c.precision,
            &off));
    assert(::arf_equal(arb_midref(stepped.raw()),
                       arb_midref(direct.raw())) != 0);
    MagGuard bound;
    mag_mul_2exp_si(bound.value, arb_radref(direct.raw()), -10);
    mag_add(bound.value, bound.value, arb_radref(direct.raw()));
    assert(mag_cmp(arb_radref(stepped.raw()), bound.value) <= 0);
    mag_mul_2exp_si(bound.value, arb_radref(stepped.raw()), -10);
    mag_add(bound.value, bound.value, arb_radref(stepped.raw()));
    assert(mag_cmp(arb_radref(direct.raw()), bound.value) <= 0);
    for (ulong shift = 0; shift < 3; ++shift) {
        assert(off.blocks[shift] == 0);
        assert(off.stepped_values[shift] == 0);
    }
    if (c.stepped_sums == 2) {
        assert_stepping_used(on, c.discriminant);
    } else {
        int stepped = 0;
        for (ulong shift = 0; shift < 3; ++shift) {
            stepped += on.blocks[shift] > 0 ? 1 : 0;
        }
        assert(stepped == c.stepped_sums);
    }
}

// Bit-identity lock for a many-chi=0 row: the midpoint of the 64-bit
// enclosure of L(1, chi_D), D = -38798760, as odd mantissa * 2^exponent.  The
// reference was taken from the output of main at the time of writing (a
// regression lock, not an independent oracle; the independent check is
// h(D) = 2048 above).  It catches a later side effect in plan() before the
// retry index, which the stepped-vs-direct comparison would tolerate within
// its radius bounds.
void check_midpoint_lock() {
    sflint::Fmpz d;
    sflint::fmpz_set_si(sflint::FmpzRef(d), -38798760);
    sflint::Arb value;
    assert(silex::detail::quadratic_dirichlet_l1(
            sflint::ArbRef(value), sflint::FmpzConstRef(d), 64));
    sflint::Fmpz mantissa;
    sflint::Fmpz exponent;
    arf_get_fmpz_2exp(mantissa.raw(), exponent.raw(), arb_midref(value.raw()));
    assert(sflint::fmpz_equal_si(mantissa, 4763548959542362515L));
    assert(sflint::fmpz_equal_si(exponent, -62));
}

// Sixteen fundamental discriminants from -1019 to about 1e12 at 64 to 192
// bits.  The cases that take more than about a second are the slow cases
// below, kSlowStepCases (see main).
void check_stepping_before_after() {
    // D = -4 * 2 * 3 * 5 * ... * 19 = -38798760 and D = 4 * 3 * 5 * ... * 23
    // = 446185740 have chi(n) = 0 at about 83% of the indices n, so blocks
    // are expected to start at, and carry their anchors to, indices with
    // chi(n) = 0, which the sums otherwise skip.  No assertion checks this.
    const std::initializer_list<StepComparisonCase> fast_cases = {
            {-1019, 64, 1},      {-100003, 128, 1}, {100049, 192, 2},
            {-99999971, 64, 2},  {-111546435, 64, 2},
            {-38798760, 64, 2},  {446185740, 64, 2},
    };
    for (const StepComparisonCase& c : fast_cases) {
        check_stepping_matches_direct(c);
    }
    check_midpoint_lock();
    // h(-38798760) = 2048, taken from an independent, certified
    // class-group computation.
    sflint::Arb value;
    check_large_imaginary_discriminant(value, -38798760, 2048);
}

const StepComparisonCase kSlowStepCases[] = {
        {99999989, 64, 2},         {48612265, 128, 2},
        {-10000000019, 64, 2},     {-10000000019, 128, 2},
        {-10000000019, 192, 2},    {100000000057, 64, 2},
        {-100000000003, 64, 2},    {-1000000000039, 64, 2},
        {1000000000061, 64, 2},
};

}  // namespace

// The tail-bound skip leaves both sums unchanged: with it (the default) and
// with the tail bound evaluated at every index, each sum stops at the same
// index and the enclosures are equal, midpoint and radius.  With the skip,
// only the few indices next to the stop evaluate the tail bound.
void check_tail_skip_matches_every_index(slong d, slong log2_tolerance) {
    sflint::Fmpz discriminant;
    sflint::fmpz_set_si(sflint::FmpzRef(discriminant), d);
    sflint::Arb skipped;
    sflint::Arb every;
    silex::detail::QuadraticAfeStepAudit on;
    silex::detail::QuadraticAfeStepAudit off;
    off.tail_skip = false;
    if (log2_tolerance == 0) {
        assert(silex::detail::quadratic_dirichlet_l1(
                sflint::ArbRef(skipped), sflint::FmpzConstRef(discriminant),
                128, &on));
        assert(silex::detail::quadratic_dirichlet_l1(
                sflint::ArbRef(every), sflint::FmpzConstRef(discriminant),
                128, &off));
    } else {
        const slong precision = -log2_tolerance + 24;
        assert(silex::detail::quadratic_dirichlet_l1_with_tolerance(
                sflint::ArbRef(skipped), sflint::FmpzConstRef(discriminant),
                log2_tolerance, precision, &on));
        assert(silex::detail::quadratic_dirichlet_l1_with_tolerance(
                sflint::ArbRef(every), sflint::FmpzConstRef(discriminant),
                log2_tolerance, precision, &off));
    }
    assert(::arb_equal(skipped.raw(), every.raw()) != 0);
    const ulong unused = d < 0 ? 0 : 2;
    for (ulong shift = 0; shift < 3; ++shift) {
        assert(on.stop_index[shift] == off.stop_index[shift]);
        if (shift == unused) {
            assert(off.stop_index[shift] == 0);
            assert(on.tail_bounds[shift] == 0);
            assert(off.tail_bounds[shift] == 0);
            continue;
        }
        assert(off.stop_index[shift] >= 1);
        assert(off.tail_bounds[shift] == off.stop_index[shift]);
        assert(on.tail_bounds[shift] >= 1);
        assert(on.tail_bounds[shift] <= 8);
        assert(off.skip_evals[shift] == 0);
        assert(off.skip_index[shift] == 0);
        // Doubling plus bisection: about 2 log2(stop index) evaluations.
        assert(on.skip_evals[shift] >= 1);
        assert(on.skip_evals[shift] <= 24);
        if (d == -99999971L) {
            assert(on.skip_index[shift] > 0);
            assert(on.skip_index[shift] + 1 == off.stop_index[shift]);
            assert(on.skip_evals[shift] >= 2);
        }
    }
}

void check_tail_skip() {
    for (const slong d : {-3L, -4L, 5L, 8L, -23L, 1009L, -1019L, -100003L,
                          100049L, -99999971L}) {
        check_tail_skip_matches_every_index(d, 0);
        for (const slong log2_tolerance : {-2L, -20L, -49L}) {
            check_tail_skip_matches_every_index(d, log2_tolerance);
        }
    }
}

// The slow cases run one at a time, by name, and only with SILEX_TEST_SLOW
// set (to anything but 0): `t-silex-zeta-quadratic-l1 <name>`, where <name>
// is `character-table-large`, `step-<D>-<precision>` for each of
// kSlowStepCases, `l1-imaginary-large`, `l1-real-large` or
// `class-number-above-listing-cutoff`.  CMake registers one ctest entry per
// name, labelled `slow`, with a timeout that fits the case; run them with
//
//     SILEX_TEST_SLOW=1 ctest --preset default -L slow
//
// Without SILEX_TEST_SLOW a named case exits with 77, which ctest reports as
// skipped, so the default ctest run does not run them.  Without a name the
// binary runs only the default cases, with or without SILEX_TEST_SLOW.
int run_slow_case(const char* name) {
    if (name == nullptr) {
        std::fprintf(stderr, "usage: t-silex-zeta-quadratic-l1 [slow case]\n");
        return 2;
    }
    if (!slow_tests_enabled()) {
        std::printf("slow case %s skipped: SILEX_TEST_SLOW is not set\n",
                    name);
        return 77;
    }
    if (std::strcmp(name, "character-table-large") == 0) {
        check_character_table_large();
        return 0;
    }
    for (const StepComparisonCase& c : kSlowStepCases) {
        char step_name[64];
        std::snprintf(step_name, sizeof(step_name), "step-%ld-%ld",
                      static_cast<long>(c.discriminant),
                      static_cast<long>(c.precision));
        if (std::strcmp(name, step_name) == 0) {
            check_stepping_matches_direct(c);
            return 0;
        }
    }
    // |D| about 1e12.
    if (std::strcmp(name, "l1-imaginary-large") == 0) {
        sflint::Arb imaginary_l1;
        check_large_imaginary_discriminant(imaginary_l1, -1000000000039,
                                           1113261);
        return 0;
    }
    if (std::strcmp(name, "l1-real-large") == 0) {
        // h = 1 and R = 236155.816169219892016..., taken from an independent
        // class-group and regulator computation.
        check_large_real_discriminant(1000000000061,
                                      "236155.816169219892016 +/- 1e-15");
        return 0;
    }
    if (std::strcmp(name, "class-number-above-listing-cutoff") == 0) {
        check_class_number_above_listing_cutoff();
        return 0;
    }
    std::fprintf(stderr, "unknown slow case %s\n", name);
    return 2;
}

int main(int argc, char** argv) {
    if (argc > 1) {
        return run_slow_case(argc == 2 ? argv[1] : nullptr);
    }

    if (slow_tests_enabled()) {
        std::fprintf(stderr,
                     "SILEX_TEST_SLOW is set but no case name was given; "
                     "run the slow cases with `ctest -L slow`\n");
    }

    for (const slong d : {5L, 8L, 12L, 13L, -3L, -4L, -7L, -8L, -23L, -47L,
                          1009L, -1019L, 4012L, -2008L}) {
        check_against_flint_dirichlet(d, 128);
    }
    check_against_flint_dirichlet(-100003, 128);
    check_against_flint_dirichlet(100049, 192);

    check_character_tables();
    check_failure_paths();
    check_route_size_cap();
    check_gamma_stepping_against_hypgeom();
    check_step_truncation_bounds();
    check_step_start_fails_closed();
    check_l1_start_fails_closed();
    check_step_blocks_need_fewer_terms();
    check_stepping_before_after();
    check_tail_skip();

    sflint::Arb imaginary_l1;
    check_large_imaginary_discriminant(imaginary_l1, -10000000019, 39809);
    check_large_imaginary_discriminant_at(imaginary_l1, -10000000019, 39809,
                                          128);
    check_public_class_unit_with_zeta();
    check_l1_with_tolerance();
    check_analytic_class_number();
    check_analytic_class_number_ladder();

    // |D| about 1e11 runs Taylor stepping of the incomplete gamma values over
    // most of both sums, including Gamma(0, z) = E_1(z), which only real D
    // use (D = -10000000019 above covers Gamma(1, z) and Gamma(1/2, z)).
    // h = 1 and R = 468981.557709373150346..., taken from an independent
    // class-group and regulator computation with an unconditional
    // class-group certificate.
    check_large_real_discriminant(100000000057,
                                  "468981.557709373150346155393 +/- 1e-21");
    check_real_quadratic_index_test_ladder();
    check_real_quadratic_index_test_large();
    return 0;
}
