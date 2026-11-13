#include "unit_galois_images_internal.hpp"

#include <silex/element.hpp>
#include <silex/flint/acb.hpp>
#include <silex/flint/fmpq_poly.hpp>
#include <silex/flint/fmpz.hpp>
#include <silex/flint/fmpz_mat.hpp>
#include <silex/flint/fmpz_poly.hpp>
#include <silex/number_field.hpp>

#include <flint/acb.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <flint/nf.h>

namespace silex::detail {

namespace {

// Sets `out` to the root sum s = r_1 r_0^2 + r_2 r_1^2 + r_0 r_2^2 of the
// header's construction, rounded to the unique integer of its ball, and
// `rounded` to whether there was one.  Refines `embeddings` by doubling
// while the ball holds more than one integer, up to
// kUnitGaloisImageMaxPrecision.
bool rounded_cyclic_root_sum(bool& rounded,
                             flint::Fmpz& out,
                             EmbeddingContext& embeddings) noexcept {
    rounded = false;
    if (!embeddings.is_set() &&
        !embeddings.refine(kUnitGaloisImageStartPrecision)) {
        return true;
    }
    flint::Acb roots[3];
    flint::Acb term;
    flint::Acb sum;
    for (;;) {
        const slong precision = embeddings.precision();
        for (slong i = 0; i < 3; ++i) {
            if (!embeddings.get_root(flint::AcbRef(roots[i]), i)) {
                return false;
            }
        }
        acb_zero(sum.raw());
        for (slong i = 0; i < 3; ++i) {
            const slong next = (i + 1) % 3;
            acb_sqr(term.raw(), roots[i].raw(), precision);
            acb_mul(term.raw(), term.raw(), roots[next].raw(), precision);
            acb_add(sum.raw(), sum.raw(), term.raw(), precision);
        }
        if (acb_get_unique_fmpz(out.raw(), sum.raw()) != 0) {
            rounded = true;
            return true;
        }
        if (precision >= kUnitGaloisImageMaxPrecision ||
            !embeddings.refine(2 * precision)) {
            return true;
        }
    }
}

}  // namespace

bool prepare_unit_galois_images(UnitGaloisImageState& state,
                                const Order& order,
                                EmbeddingContext& embeddings) noexcept {
    const NumberField* field = order.parent();
    if (!order.is_defined() || field == nullptr) {
        return false;
    }
    if (state.prepared && state.order.has_same_data(order)) {
        return true;
    }
    // The copy shares the order's data, so has_same_data recognises it.
    state.clear();
    state.prepared = true;
    state.order = order;

    // Cubic, monic integral, square discriminant, and roots from the same
    // field.
    const nf_struct* raw = field->raw_flint_field();
    if (raw == nullptr) {
        return false;
    }
    if (field->degree() != 3 || !fmpz_is_one(fmpq_poly_denref(raw->pol)) ||
        embeddings.parent() == nullptr ||
        !embeddings.parent()->has_same_data(*field)) {
        return true;
    }
    flint::FmpzPoly f;
    flint::fmpq_poly_get_numerator(flint::FmpzPolyRef(f),
                                   flint::FmpqPolyConstRef(raw->pol));
    if (fmpz_poly_degree(f.raw()) != 3 ||
        !fmpz_is_one(fmpz_poly_lead(f.raw()))) {
        return true;
    }
    flint::Fmpz discriminant;
    fmpz_poly_discriminant(discriminant.raw(), f.raw());
    if (fmpz_sgn(discriminant.raw()) <= 0 ||
        !fmpz_is_square(discriminant.raw())) {
        return true;
    }

    bool rounded = false;
    flint::Fmpz s;
    if (!rounded_cyclic_root_sum(rounded, s, embeddings)) {
        return false;
    }
    if (!rounded) {
        return true;
    }
    if (UnitGaloisImageTestSeams::perturb()) {
        fmpz_add_ui(s.raw(), s.raw(), 1);
    }

    // h = -a_2 x^2 + (a_1 - a_2^2) x + s and beta = h(theta) / f'(theta).
    flint::Fmpz c1;
    fmpz_mul(c1.raw(), f.raw()->coeffs + 2, f.raw()->coeffs + 2);
    fmpz_sub(c1.raw(), f.raw()->coeffs + 1, c1.raw());
    flint::FmpzPoly h;
    fmpz_poly_set_coeff_fmpz(h.raw(), 0, s.raw());
    fmpz_poly_set_coeff_fmpz(h.raw(), 1, c1.raw());
    flint::Fmpz c2;
    fmpz_neg(c2.raw(), f.raw()->coeffs + 2);
    fmpz_poly_set_coeff_fmpz(h.raw(), 2, c2.raw());
    flint::FmpzPoly derivative;
    fmpz_poly_derivative(derivative.raw(), f.raw());
    flint::FmpqPoly h_rational;
    flint::FmpqPoly derivative_rational;
    fmpq_poly_set_fmpz_poly(h_rational.raw(), h.raw());
    fmpq_poly_set_fmpz_poly(derivative_rational.raw(), derivative.raw());

    Element numerator(*field);
    Element denominator(*field);
    Element inverse(*field);
    Element beta(*field);
    Element generator(*field);
    if (!numerator.is_defined() || !denominator.is_defined() ||
        !inverse.is_defined() || !beta.is_defined() ||
        !generator.is_defined() ||
        !numerator.set_fmpq_poly(flint::FmpqPolyConstRef(h_rational)) ||
        !denominator.set_fmpq_poly(
                flint::FmpqPolyConstRef(derivative_rational)) ||
        !inverse.invert(denominator) ||
        !beta.multiply(numerator, inverse) || !generator.gen()) {
        return false;
    }
    if (beta.equal(generator)) {
        return true;
    }
    // Exact checks: f(beta) = 0 in K, and sigma maps the order into itself.
    FieldHom sigma(*field, *field);
    if (!sigma.is_defined()) {
        return false;
    }
    if (!sigma.set_generator_image(beta)) {
        return true;
    }
    OrderHom order_hom(order, order);
    flint::FmpzMat matrix(0, 0);
    if (!order_hom.is_defined() || !order_hom.set_field_homomorphism(sigma) ||
        !order_hom.image_matrix(matrix)) {
        return true;
    }
    state.sigma.swap(sigma);
    state.available = true;
    return true;
}

bool unit_galois_image(bool& has_image,
                       FactoredElement& out,
                       UnitGaloisImageState& state,
                       const Order& order,
                       EmbeddingContext& embeddings,
                       const FactoredElement& unit) noexcept {
    has_image = false;
    if (UnitGaloisImageTestSeams::disabled()) {
        return true;
    }
    const NumberField* field = order.parent();
    if (field == nullptr || field->degree() != 3) {
        return true;
    }
    if (!prepare_unit_galois_images(state, order, embeddings)) {
        return false;
    }
    if (!state.available || unit.parent() == nullptr ||
        !unit.parent()->has_same_data(*field)) {
        return true;
    }

    FactoredElement image(*field);
    Element mapped(*field);
    if (!image.is_defined() || !mapped.is_defined()) {
        return false;
    }
    const slong length = unit.length();
    for (slong i = 0; i < length; ++i) {
        const Element* factor = unit.factor(i);
        slong exponent = 0;
        if (factor == nullptr || !unit.exponent(exponent, i) ||
            !state.sigma.apply(mapped, *factor) ||
            !image.push(mapped, exponent)) {
            return false;
        }
    }
    out.swap(image);
    has_image = true;
    return true;
}

void note_unit_galois_image_added(UnitGaloisImageState& state) noexcept {
    ++state.images_added;
    UnitGaloisImageTestSeams::added_.fetch_add(1, std::memory_order_relaxed);
}

}  // namespace silex::detail
