#include "cyclotomic_relative_class_number_internal.hpp"

#include "../order/order_internal.hpp"

#include <silex/class_group.hpp>
#include <silex/flint/dirichlet.hpp>
#include <silex/flint/fmpq.hpp>
#include <silex/flint/fmpz_poly.hpp>
#include <silex/order.hpp>

#include <flint/dirichlet.h>
#include <flint/fmpq.h>
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <flint/ulong_extras.h>

#include <cstddef>
#include <vector>

// Exact h^-(Q(zeta_n)) as an internal diagnostic; see
// cyclotomic_relative_class_number_internal.hpp for the formula and its
// sources, and docs/reference/algorithms_and_sources.rst, "Class groups and
// order units".

namespace silex::detail {
namespace {

bool is_prime_power(ulong q) noexcept {
    if (q < 2) {
        return false;
    }
    n_factor_t factors;
    n_factor_init(&factors);
    n_factor(&factors, q, 1);
    return factors.num == 1;
}

// Multiplies `product` by N_{Q(zeta_d)/Q}(-B_{1,chi}/2) for the primitive
// character `primitive` mod its conductor c (the group `group`) of order d.
// With chi(a) = zeta_d^{e(a)}, B_{1,chi} = S(zeta_d) / c for
// S(x) = sum_{1 <= a < c, gcd(a, c) = 1} a x^{e(a)} (the term a = c vanishes,
// c > 1 for an odd character), so the norm of -B_{1,chi}/2 is
// Res(Phi_d, S) * (-1/(2c))^{phi(d)}: Phi_d is monic, so Res(Phi_d, S) is
// the product of S over the roots of Phi_d.
void multiply_orbit_norm(flint::Fmpq& product,
                         const flint::DirichletGroup& group,
                         const flint::DirichletChar& primitive,
                         ulong d) noexcept {
    const ulong c = group.modulus();
    std::vector<ulong> exponents(static_cast<std::size_t>(c));
    dirichlet_chi_vec_order(exponents.data(), group.raw(), primitive.raw(), d,
                            static_cast<slong>(c));

    flint::FmpzPoly sum;
    for (ulong a = 1; a < c; ++a) {
        const ulong e = exponents[static_cast<std::size_t>(a)];
        if (e == DIRICHLET_CHI_NULL) {
            continue;
        }
        fmpz_t coefficient;
        fmpz_init(coefficient);
        fmpz_poly_get_coeff_fmpz(coefficient, sum.raw(),
                                 static_cast<slong>(e));
        fmpz_add_ui(coefficient, coefficient, a);
        fmpz_poly_set_coeff_fmpz(sum.raw(), static_cast<slong>(e),
                                 coefficient);
        fmpz_clear(coefficient);
    }

    flint::FmpzPoly cyclotomic;
    fmpz_poly_cyclotomic(cyclotomic.raw(), d);
    fmpz_t resultant;
    fmpz_init(resultant);
    fmpz_poly_resultant(resultant, cyclotomic.raw(), sum.raw());

    const ulong phi_d = n_euler_phi(d);
    flint::Fmpq factor;
    fmpz_set(fmpq_numref(factor.raw()), resultant);
    fmpz_set_ui(fmpq_denref(factor.raw()), 2 * c);
    fmpz_pow_ui(fmpq_denref(factor.raw()), fmpq_denref(factor.raw()), phi_d);
    if ((phi_d & 1) != 0) {
        fmpz_neg(fmpq_numref(factor.raw()), fmpq_numref(factor.raw()));
    }
    fmpq_canonicalise(factor.raw());
    fmpq_mul(product.raw(), product.raw(), factor.raw());
    fmpz_clear(resultant);
}

}  // namespace

bool cyclotomic_relative_class_number(flint::Fmpz& out,
                                      slong& unit_index,
                                      ulong n) noexcept {
    if (n == 0) {
        return false;
    }
    const ulong f = n % 4 == 2 ? n / 2 : n;
    if (f > kCyclotomicRelativeClassNumberMaxConductor) {
        return false;
    }
    if (f == 1) {
        fmpz_one(out.raw());
        unit_index = 1;
        return true;
    }

    flint::DirichletGroup group(f);
    if (!group.is_initialized()) {
        return false;
    }
    const ulong count = group.character_count();
    std::vector<bool> visited(static_cast<std::size_t>(count), false);
    flint::DirichletChar character(group);
    flint::DirichletChar power(group);
    flint::Fmpq product;
    fmpq_one(product.raw());

    for (ulong index = 0; index < count; ++index) {
        if (visited[static_cast<std::size_t>(index)]) {
            continue;
        }
        flint::dirichlet_char_index(character, group, index);
        const ulong d = dirichlet_order_char(group.raw(), character.raw());
        // The Galois orbit {chi^k : gcd(k, d) = 1}; every member has the
        // parity, order and conductor of chi.
        for (ulong k = 1; k <= d; ++k) {
            if (n_gcd(k, d) != 1) {
                continue;
            }
            dirichlet_char_pow(power.raw(), group.raw(), character.raw(), k);
            visited[static_cast<std::size_t>(
                    dirichlet_index_char(group.raw(), power.raw()))] = true;
        }
        if (dirichlet_parity_char(group.raw(), character.raw()) != 1) {
            continue;
        }
        const ulong conductor =
                dirichlet_conductor_char(group.raw(), character.raw());
        flint::DirichletGroup primitive_group(conductor);
        if (!primitive_group.is_initialized()) {
            return false;
        }
        flint::DirichletChar primitive(primitive_group);
        dirichlet_char_lower(primitive.raw(), primitive_group.raw(),
                             character.raw(), group.raw());
        multiply_orbit_norm(product, primitive_group, primitive, d);
    }

    // w = #mu(Q(zeta_f)): 2f for odd f, f for 4 | f.
    const ulong torsion = (f & 1) != 0 ? 2 * f : f;
    const slong q = is_prime_power(f) ? 1 : 2;
    fmpz_mul_ui(fmpq_numref(product.raw()), fmpq_numref(product.raw()),
                torsion * static_cast<ulong>(q));
    fmpq_canonicalise(product.raw());
    if (!fmpz_is_one(fmpq_denref(product.raw())) ||
        fmpz_sgn(fmpq_numref(product.raw())) <= 0) {
        return false;
    }
    fmpz_set(out.raw(), fmpq_numref(product.raw()));
    unit_index = q;
    return true;
}

bool cyclotomic_relative_class_number_divides(
        ulong n,
        flint::FmpzConstRef class_number) noexcept {
    const ulong f = n % 4 == 2 ? n / 2 : n;
    if (n == 0 || f > kCyclotomicRelativeClassNumberMaxConductor) {
        return true;
    }
    flint::Fmpz relative;
    slong unit_index = 0;
    if (!cyclotomic_relative_class_number(relative, unit_index, n)) {
        return false;
    }
    return fmpz_divisible(class_number.raw(), relative.raw()) != 0;
}

bool cyclotomic_class_number_diagnostic_holds(
        const ClassGroupContext& class_group,
        const Order& order) noexcept {
    const slong n = OrderAccess::cyclotomic_order_index(order);
    if (n <= 0) {
        return true;
    }
    flint::Fmpz class_number;
    if (!class_group.order(flint::FmpzRef(class_number))) {
        return true;
    }
    return cyclotomic_relative_class_number_divides(
            static_cast<ulong>(n), flint::FmpzConstRef(class_number));
}

}  // namespace silex::detail
