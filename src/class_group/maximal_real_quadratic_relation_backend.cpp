#include "maximal_real_quadratic_relation_backend_internal.hpp"

#include <silex/embedding.hpp>
#include <silex/flint/acb.hpp>
#include <silex/flint/fmpq.hpp>
#include <silex/flint/fmpq_poly.hpp>

#include <flint/arb.h>
#include <flint/fmpq.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz.h>
#include <flint/nf_elem.h>

#include <utility>

namespace silex::detail {
namespace {

// Lowest precision at which the sign of sigma_1(sqrt D) is decided; any
// precision decides it, since |sigma_1(sqrt D)| = sqrt D >= sqrt 5.
constexpr slong kSqrtDiscriminantSignPrecision = 64;

void set_form(IndefiniteQuadraticForm& out,
              const IndefiniteQuadraticForm& input) noexcept {
    ::fmpz_set(out.a.raw(), input.a.raw());
    ::fmpz_set(out.b.raw(), input.b.raw());
    ::fmpz_set(out.c.raw(), input.c.raw());
}

// Sets `out` to the exact rational square root of `value` and returns true
// when `value` is the square of a positive rational.
bool fmpq_positive_square_root(fmpq_t out, const fmpq_t value) noexcept {
    if (::fmpq_sgn(value) <= 0) {
        return false;
    }
    flint::Fmpz numerator_root;
    flint::Fmpz denominator_root;
    flint::Fmpz remainder;
    ::fmpz_sqrtrem(numerator_root.raw(), remainder.raw(),
                   fmpq_numref(value));
    if (!::fmpz_is_zero(remainder.raw())) {
        return false;
    }
    ::fmpz_sqrtrem(denominator_root.raw(), remainder.raw(),
                   fmpq_denref(value));
    if (!::fmpz_is_zero(remainder.raw())) {
        return false;
    }
    ::fmpq_set_fmpz_frac(out, numerator_root.raw(), denominator_root.raw());
    return true;
}

// Sets `out` to the element u + v theta of `field`.
bool set_linear_element(Element& out,
                        const NumberField& field,
                        const fmpq_t constant,
                        const fmpq_t linear) noexcept {
    flint::FmpqPoly polynomial;
    ::fmpq_poly_set_coeff_fmpq(polynomial.raw(), 0, constant);
    ::fmpq_poly_set_coeff_fmpq(polynomial.raw(), 1, linear);
    return out.define(field) &&
           out.set_fmpq_poly(flint::FmpqPolyConstRef(polynomial.raw()));
}

// The sign of sigma_1(value) at index 0 of a fresh EmbeddingContext: +1, -1,
// or 0 when undecided at `precision`.
int real_embedding_sign(const NumberField& field,
                        const Element& value,
                        slong precision) noexcept {
    EmbeddingContext embeddings(field);
    if (!embeddings.is_defined() || !embeddings.refine(precision)) {
        return 0;
    }
    flint::Acb image;
    if (!embeddings.evaluate(flint::AcbRef(image), value, 0, precision)) {
        return 0;
    }
    if (::arb_is_positive(acb_realref(image.raw())) != 0) {
        return 1;
    }
    if (::arb_is_negative(acb_realref(image.raw())) != 0) {
        return -1;
    }
    return 0;
}

}  // namespace

bool real_quadratic_form_context_define(RealQuadraticFormContext& out,
                                        const Order& order,
                                        slong precision) noexcept {
    if (precision <= 0 || !order.is_defined() || order.degree() != 2 ||
        order.parent() == nullptr || !order.maximality_known() ||
        !order.is_maximal()) {
        return false;
    }
    const NumberField& field = *order.parent();
    if (!field.is_defined() || field.degree() != 2 ||
        field.raw_flint_field() == nullptr) {
        return false;
    }

    flint::Fmpz discriminant;
    if (!order.discriminant(flint::FmpzRef(discriminant)) ||
        ::fmpz_sgn(discriminant.raw()) <= 0) {
        return false;
    }
    flint::Fmpz sqrt_floor;
    flint::Fmpz remainder;
    ::fmpz_sqrtrem(sqrt_floor.raw(), remainder.raw(), discriminant.raw());
    if (::fmpz_is_zero(remainder.raw())) {
        return false;
    }

    // Monic defining polynomial x^2 + b0 x + c0 with root theta:
    // (2 theta + b0)^2 = b0^2 - 4 c0 = s^2 D.
    const fmpq_poly_struct* defining = field.raw_flint_field()->pol;
    if (::fmpq_poly_degree(defining) != 2) {
        return false;
    }
    flint::Fmpq leading;
    flint::Fmpq b0;
    flint::Fmpq c0;
    flint::Fmpq ratio;
    flint::Fmpq scale;
    flint::Fmpq constant;
    flint::Fmpq linear;

    ::fmpq_poly_get_coeff_fmpq(leading.raw(), defining, 2);
    ::fmpq_poly_get_coeff_fmpq(b0.raw(), defining, 1);
    ::fmpq_poly_get_coeff_fmpq(c0.raw(), defining, 0);
    ::fmpq_div(b0.raw(), b0.raw(), leading.raw());
    ::fmpq_div(c0.raw(), c0.raw(), leading.raw());
    // ratio = (b0^2 - 4 c0) / D.
    ::fmpq_mul(ratio.raw(), b0.raw(), b0.raw());
    ::fmpq_mul_ui(constant.raw(), c0.raw(), 4);
    ::fmpq_sub(ratio.raw(), ratio.raw(), constant.raw());
    ::fmpq_div_fmpz(ratio.raw(), ratio.raw(), discriminant.raw());
    if (!fmpq_positive_square_root(scale.raw(), ratio.raw())) {
        return false;
    }
    // Candidate sqrt D = (2 theta + b0) / s.
    ::fmpq_div(constant.raw(), b0.raw(), scale.raw());
    ::fmpq_set_si(linear.raw(), 2, 1);
    ::fmpq_div(linear.raw(), linear.raw(), scale.raw());
    Element sqrt_discriminant;
    if (!set_linear_element(sqrt_discriminant, field, constant.raw(),
                            linear.raw())) {
        return false;
    }
    const int sign = real_embedding_sign(
            field, sqrt_discriminant,
            precision > kSqrtDiscriminantSignPrecision
                    ? precision
                    : kSqrtDiscriminantSignPrecision);
    if (sign == 0) {
        return false;
    }
    if (sign < 0) {
        Element negated;
        if (!negated.define(field) || !negated.negate(sqrt_discriminant)) {
            return false;
        }
        sqrt_discriminant = std::move(negated);
    }

    // Exact check that the element squares to D.
    Element square;
    Element expected;
    if (!square.define(field) || !expected.define(field) ||
        !square.multiply(sqrt_discriminant, sqrt_discriminant) ||
        !expected.set_fmpz(flint::FmpzConstRef(discriminant)) ||
        !square.equal(expected)) {
        return false;
    }

    // omega = (t + sqrt D) / 2, t = D mod 2.
    flint::Fmpz omega_trace;
    flint::Fmpz omega_norm;
    ::fmpz_set_ui(omega_trace.raw(), ::fmpz_fdiv_ui(discriminant.raw(), 2));
    ::fmpz_sub(omega_norm.raw(), omega_trace.raw(), discriminant.raw());
    ::fmpz_fdiv_q_2exp(omega_norm.raw(), omega_norm.raw(), 2);
    Element shifted;
    Element omega;
    if (!shifted.define(field) || !omega.define(field) ||
        !shifted.add_si(sqrt_discriminant,
                        ::fmpz_get_si(omega_trace.raw())) ||
        !omega.scalar_div_si(shifted, 2)) {
        return false;
    }

    out.field = field;
    ::fmpz_swap(out.discriminant.raw(), discriminant.raw());
    ::fmpz_swap(out.sqrt_floor.raw(), sqrt_floor.raw());
    out.sqrt_discriminant = std::move(sqrt_discriminant);
    out.omega = std::move(omega);
    ::fmpz_swap(out.omega_trace.raw(), omega_trace.raw());
    ::fmpz_swap(out.omega_norm.raw(), omega_norm.raw());
    ::arb_sqrt_fmpz(out.sqrt_discriminant_ball.raw(), out.discriminant.raw(),
                    precision);
    out.precision = precision;
    return true;
}

bool indefinite_form_has_discriminant(const RealQuadraticFormContext& context,
                                      const IndefiniteQuadraticForm& form)
        noexcept {
    flint::Fmpz value;
    ::fmpz_mul(value.raw(), form.b.raw(), form.b.raw());
    flint::Fmpz product;
    ::fmpz_mul(product.raw(), form.a.raw(), form.c.raw());
    ::fmpz_submul_ui(value.raw(), product.raw(), 4);
    return ::fmpz_equal(value.raw(), context.discriminant.raw()) != 0;
}

bool indefinite_form_is_reduced(const RealQuadraticFormContext& context,
                                const IndefiniteQuadraticForm& form) noexcept {
    if (!indefinite_form_has_discriminant(context, form)) {
        return false;
    }
    const fmpz* s = context.sqrt_floor.raw();
    // 0 < b < sqrt D, that is 0 < b <= s.
    if (::fmpz_sgn(form.b.raw()) <= 0 || ::fmpz_cmp(form.b.raw(), s) > 0) {
        return false;
    }
    flint::Fmpz twice_a;
    ::fmpz_abs(twice_a.raw(), form.a.raw());
    ::fmpz_mul_2exp(twice_a.raw(), twice_a.raw(), 1);
    // 2|a| - b < sqrt D, that is 2|a| - b <= s.
    flint::Fmpz bound;
    ::fmpz_sub(bound.raw(), twice_a.raw(), form.b.raw());
    if (::fmpz_cmp(bound.raw(), s) > 0) {
        return false;
    }
    // sqrt D < 2|a| + b, that is 2|a| + b > s.
    ::fmpz_add(bound.raw(), twice_a.raw(), form.b.raw());
    return ::fmpz_cmp(bound.raw(), s) > 0;
}

bool indefinite_form_rho(IndefiniteQuadraticForm& out,
                         const RealQuadraticFormContext& context,
                         const IndefiniteQuadraticForm& form) noexcept {
    if (!indefinite_form_has_discriminant(context, form) ||
        ::fmpz_is_zero(form.c.raw())) {
        return false;
    }
    flint::Fmpz abs_c;
    flint::Fmpz modulus;
    flint::Fmpz r;
    ::fmpz_abs(abs_c.raw(), form.c.raw());
    ::fmpz_mul_2exp(modulus.raw(), abs_c.raw(), 1);
    if (::fmpz_cmp(abs_c.raw(), context.sqrt_floor.raw()) > 0) {
        // |c| > sqrt D: r = -b mod 2|c| in (-|c|, |c|].
        ::fmpz_neg(r.raw(), form.b.raw());
        ::fmpz_fdiv_r(r.raw(), r.raw(), modulus.raw());
        if (::fmpz_cmp(r.raw(), abs_c.raw()) > 0) {
            ::fmpz_sub(r.raw(), r.raw(), modulus.raw());
        }
    } else {
        // |c| < sqrt D: r = -b mod 2|c| in (sqrt D - 2|c|, sqrt D), that is
        // in [s - 2|c| + 1, s]: r = s - ((s + b) mod 2|c|).
        ::fmpz_add(r.raw(), context.sqrt_floor.raw(), form.b.raw());
        ::fmpz_fdiv_r(r.raw(), r.raw(), modulus.raw());
        ::fmpz_sub(r.raw(), context.sqrt_floor.raw(), r.raw());
    }
    // c' = (r^2 - D) / (4c); exact because r = -b mod 2c and b^2 - D = 4ac.
    flint::Fmpz numerator;
    flint::Fmpz denominator;
    flint::Fmpz next_c;
    flint::Fmpz check;
    ::fmpz_mul(numerator.raw(), r.raw(), r.raw());
    ::fmpz_sub(numerator.raw(), numerator.raw(), context.discriminant.raw());
    ::fmpz_mul_2exp(denominator.raw(), form.c.raw(), 2);
    ::fmpz_fdiv_qr(next_c.raw(), check.raw(), numerator.raw(),
                   denominator.raw());
    if (!::fmpz_is_zero(check.raw())) {
        return false;
    }
    ::fmpz_set(out.a.raw(), form.c.raw());
    ::fmpz_swap(out.b.raw(), r.raw());
    ::fmpz_swap(out.c.raw(), next_c.raw());
    return true;
}

bool indefinite_form_rho_multiplier(Element& out,
                                    const RealQuadraticFormContext& context,
                                    const IndefiniteQuadraticForm& form)
        noexcept {
    if (!indefinite_form_has_discriminant(context, form)) {
        return false;
    }
    // psi = (b + sqrt D) / (2a); a != 0 since b^2 - 4ac = D is not a
    // square.
    Element result(context.field);
    if (!result.is_defined() ||
        !context.sqrt_discriminant.has_parent(context.field)) {
        return false;
    }
    const nf_struct* field = context.field.raw_flint_field();
    flint::Fmpz twice_a;
    ::fmpz_mul_2exp(twice_a.raw(), form.a.raw(), 1);
    ::nf_elem_add_fmpz(result.raw_flint_element(),
                       context.sqrt_discriminant.raw_flint_element(),
                       form.b.raw(), field);
    ::nf_elem_scalar_div_fmpz(result.raw_flint_element(),
                              result.raw_flint_element(), twice_a.raw(),
                              field);
    out = std::move(result);
    return true;
}

bool indefinite_form_rho_distance(flint::Arb& out,
                                  const RealQuadraticFormContext& context,
                                  const IndefiniteQuadraticForm& form)
        noexcept {
    if (!indefinite_form_has_discriminant(context, form) ||
        context.precision <= 0) {
        return false;
    }
    const slong precision = context.precision;
    flint::Fmpz abs_b;
    flint::Fmpz scalar;
    ::fmpz_abs(abs_b.raw(), form.b.raw());
    flint::Arb sum;
    flint::Arb log_sum;
    flint::Arb log_scalar;
    // sum = sqrt D + |b| > 0.
    ::arb_add_fmpz(sum.raw(), context.sqrt_discriminant_ball.raw(),
                   abs_b.raw(), precision);
    ::arb_log(log_sum.raw(), sum.raw(), precision);
    flint::Arb result;
    if (::fmpz_sgn(form.b.raw()) >= 0) {
        // |b + sqrt D| / |2a| = (sqrt D + |b|) / (2|a|).
        ::fmpz_abs(scalar.raw(), form.a.raw());
        ::fmpz_mul_2exp(scalar.raw(), scalar.raw(), 1);
        ::arb_log_fmpz(log_scalar.raw(), scalar.raw(), precision);
        ::arb_sub(result.raw(), log_sum.raw(), log_scalar.raw(), precision);
    } else {
        // |b + sqrt D| / |2a| = 4|ac| / ((sqrt D + |b|) 2|a|)
        //                     = 2|c| / (sqrt D + |b|).
        ::fmpz_abs(scalar.raw(), form.c.raw());
        ::fmpz_mul_2exp(scalar.raw(), scalar.raw(), 1);
        ::arb_log_fmpz(log_scalar.raw(), scalar.raw(), precision);
        ::arb_sub(result.raw(), log_scalar.raw(), log_sum.raw(), precision);
    }
    if (::arb_is_finite(result.raw()) == 0) {
        return false;
    }
    out.swap(result);
    return true;
}

bool indefinite_form_compose(IndefiniteQuadraticForm& out,
                             flint::Fmpz& content,
                             const RealQuadraticFormContext& context,
                             const IndefiniteQuadraticForm& first,
                             const IndefiniteQuadraticForm& second) noexcept {
    if (!indefinite_form_has_discriminant(context, first) ||
        !indefinite_form_has_discriminant(context, second)) {
        return false;
    }
    flint::Fmpz a1;
    flint::Fmpz a2;
    ::fmpz_abs(a1.raw(), first.a.raw());
    ::fmpz_abs(a2.raw(), second.a.raw());
    const fmpz* b1 = first.b.raw();
    const fmpz* b2 = second.b.raw();

    // s = (b1 + b2) / 2; b1 = b2 = D mod 2.
    flint::Fmpz s;
    ::fmpz_add(s.raw(), b1, b2);
    if (!::fmpz_is_even(s.raw())) {
        return false;
    }
    ::fmpz_fdiv_q_2exp(s.raw(), s.raw(), 1);

    // d = gcd(a1, a2, s) = u a1 + v a2 + w s.
    flint::Fmpz g;
    flint::Fmpz u1;
    flint::Fmpz v1;
    ::fmpz_xgcd(g.raw(), u1.raw(), v1.raw(), a1.raw(), a2.raw());
    flint::Fmpz d;
    flint::Fmpz u2;
    flint::Fmpz w;
    ::fmpz_xgcd(d.raw(), u2.raw(), w.raw(), g.raw(), s.raw());
    if (::fmpz_sgn(d.raw()) <= 0) {
        return false;
    }
    flint::Fmpz u;
    flint::Fmpz v;
    ::fmpz_mul(u.raw(), u2.raw(), u1.raw());
    ::fmpz_mul(v.raw(), u2.raw(), v1.raw());

    // a3 = a1 a2 / d^2.
    flint::Fmpz a3;
    flint::Fmpz d_square;
    flint::Fmpz remainder;
    ::fmpz_mul(d_square.raw(), d.raw(), d.raw());
    ::fmpz_mul(a3.raw(), a1.raw(), a2.raw());
    ::fmpz_fdiv_qr(a3.raw(), remainder.raw(), a3.raw(), d_square.raw());
    if (!::fmpz_is_zero(remainder.raw())) {
        return false;
    }

    // b3 = (u a1 b2 + v a2 b1 + w (b1 b2 + D) / 2) / d, derived from the
    // generators in the proof of Cohen GTM 138 Lemma 5.4.5 (with
    // beta_i = (-b_i + sqrt D) / 2,
    // u a1 beta2 + v a2 beta1 - w beta1 beta2 = d (-b3 + sqrt D) / 2); it is
    // congruent modulo 2 a3 to the B the lemma states, not that formula.
    flint::Fmpz b3;
    flint::Fmpz term;
    ::fmpz_mul(term.raw(), b1, b2);
    ::fmpz_add(term.raw(), term.raw(), context.discriminant.raw());
    if (!::fmpz_is_even(term.raw())) {
        return false;
    }
    ::fmpz_fdiv_q_2exp(term.raw(), term.raw(), 1);
    ::fmpz_mul(b3.raw(), w.raw(), term.raw());
    ::fmpz_mul(term.raw(), u.raw(), a1.raw());
    ::fmpz_addmul(b3.raw(), term.raw(), b2);
    ::fmpz_mul(term.raw(), v.raw(), a2.raw());
    ::fmpz_addmul(b3.raw(), term.raw(), b1);
    ::fmpz_fdiv_qr(b3.raw(), remainder.raw(), b3.raw(), d.raw());
    if (!::fmpz_is_zero(remainder.raw())) {
        return false;
    }
    // Representative in (-a3, a3].
    flint::Fmpz modulus;
    ::fmpz_mul_2exp(modulus.raw(), a3.raw(), 1);
    ::fmpz_fdiv_r(b3.raw(), b3.raw(), modulus.raw());
    if (::fmpz_cmp(b3.raw(), a3.raw()) > 0) {
        ::fmpz_sub(b3.raw(), b3.raw(), modulus.raw());
    }

    // Checks: b3 = b1 mod 2 a1 / d, b3 = b2 mod 2 a2 / d, 4 a3 | b3^2 - D.
    auto congruent = [&](const fmpz* b, const flint::Fmpz& a) noexcept {
        flint::Fmpz m;
        flint::Fmpz difference;
        ::fmpz_mul_2exp(m.raw(), a.raw(), 1);
        ::fmpz_divexact(m.raw(), m.raw(), d.raw());
        ::fmpz_sub(difference.raw(), b3.raw(), b);
        return ::fmpz_divisible(difference.raw(), m.raw()) != 0;
    };
    if (!congruent(b1, a1) || !congruent(b2, a2)) {
        return false;
    }
    flint::Fmpz c3;
    flint::Fmpz denominator;
    ::fmpz_mul(c3.raw(), b3.raw(), b3.raw());
    ::fmpz_sub(c3.raw(), c3.raw(), context.discriminant.raw());
    ::fmpz_mul_2exp(denominator.raw(), a3.raw(), 2);
    ::fmpz_fdiv_qr(c3.raw(), remainder.raw(), c3.raw(), denominator.raw());
    if (!::fmpz_is_zero(remainder.raw())) {
        return false;
    }

    ::fmpz_swap(out.a.raw(), a3.raw());
    ::fmpz_swap(out.b.raw(), b3.raw());
    ::fmpz_swap(out.c.raw(), c3.raw());
    ::fmpz_swap(content.raw(), d.raw());
    return true;
}

bool distanced_form_set(DistancedIndefiniteForm& out,
                        const RealQuadraticFormContext& context,
                        const IndefiniteQuadraticForm& form) noexcept {
    if (!indefinite_form_has_discriminant(context, form)) {
        return false;
    }
    Element multiplier(context.field);
    if (!multiplier.is_defined() || !multiplier.one()) {
        return false;
    }
    set_form(out.form, form);
    out.multiplier = std::move(multiplier);
    ::arb_zero(out.distance.raw());
    return true;
}

bool distanced_form_rho(DistancedIndefiniteForm& value,
                        const RealQuadraticFormContext& context) noexcept {
    IndefiniteQuadraticForm next;
    Element psi;
    Element product(context.field);
    flint::Arb step;
    if (!indefinite_form_rho(next, context, value.form) ||
        !indefinite_form_rho_multiplier(psi, context, value.form) ||
        !indefinite_form_rho_distance(step, context, value.form) ||
        !product.multiply(value.multiplier, psi)) {
        return false;
    }
    set_form(value.form, next);
    value.multiplier.swap(product);
    ::arb_add(value.distance.raw(), value.distance.raw(), step.raw(),
              context.precision);
    return true;
}

bool distanced_form_reduce(DistancedIndefiniteForm& value,
                           const RealQuadraticFormContext& context) noexcept {
    if (indefinite_form_is_reduced(context, value.form)) {
        return true;
    }
    DistancedIndefiniteForm work;
    set_form(work.form, value.form);
    if (!work.multiplier.define(context.field) ||
        !work.multiplier.set(value.multiplier)) {
        return false;
    }
    ::arb_set(work.distance.raw(), value.distance.raw());
    while (!indefinite_form_is_reduced(context, work.form)) {
        if (!distanced_form_rho(work, context)) {
            return false;
        }
    }
    set_form(value.form, work.form);
    value.multiplier = std::move(work.multiplier);
    value.distance.swap(work.distance);
    return true;
}

bool distanced_form_compose(DistancedIndefiniteForm& out,
                            const RealQuadraticFormContext& context,
                            const DistancedIndefiniteForm& first,
                            const DistancedIndefiniteForm& second) noexcept {
    DistancedIndefiniteForm work;
    flint::Fmpz content;
    if (!work.multiplier.define(context.field) ||
        !indefinite_form_compose(work.form, content, context, first.form,
                                 second.form) ||
        !work.multiplier.multiply(first.multiplier, second.multiplier)) {
        return false;
    }
    ::arb_add(work.distance.raw(), first.distance.raw(),
              second.distance.raw(), context.precision);
    if (!::fmpz_is_one(content.raw())) {
        flint::Arb log_content;
        ::nf_elem_scalar_div_fmpz(work.multiplier.raw_flint_element(),
                                  work.multiplier.raw_flint_element(),
                                  content.raw(),
                                  context.field.raw_flint_field());
        ::arb_log_fmpz(log_content.raw(), content.raw(), context.precision);
        ::arb_sub(work.distance.raw(), work.distance.raw(), log_content.raw(),
                  context.precision);
    }
    if (!distanced_form_reduce(work, context)) {
        return false;
    }
    set_form(out.form, work.form);
    out.multiplier = std::move(work.multiplier);
    out.distance.swap(work.distance);
    return true;
}

}  // namespace silex::detail
