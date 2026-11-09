#include <silex/residue_field.hpp>

#include "residue_field_internal.hpp"
#include "../prime_ideal/prime_ideal_internal.hpp"

#include <silex/flint/fmpz_factor.hpp>
#include <silex/flint/fmpz_mod_ctx.hpp>
#include <silex/flint/fmpz_mod_poly.hpp>

#include <flint/fmpz_factor.h>
#include <flint/fmpz_mod_poly.h>
#include <flint/fmpz_mod_poly_factor.h>
#include <flint/fmpz_poly.h>
#include <flint/nmod.h>
#include <flint/ulong_extras.h>

#include <atomic>
#include <cstdint>
#include <utility>

namespace silex {
namespace {

// Source of ResidueField content identities.  One counter for every field
// keeps an identity from being reused by a later, different field; zero is
// never issued.
std::atomic<std::uint64_t> next_residue_field_identity{1};

std::uint64_t fresh_residue_field_identity() noexcept {
    return next_residue_field_identity.fetch_add(1, std::memory_order_relaxed);
}

bool reduce_polynomial(flint::FmpzModPoly& out,
                       flint::FmpzPolyConstRef polynomial,
                       const flint::FmpzModCtx& ctx,
                       const flint::FmpzModPoly& modulus) noexcept {
    flint::FmpzModPoly input(ctx);
    fmpz_mod_poly_set_fmpz_poly(input.raw(), polynomial.raw(), ctx.raw());
    fmpz_mod_poly_rem(out.raw(), input.raw(), modulus.raw(), ctx.raw());
    return true;
}

// The residue image of an element in F_p[x]/(modulus), where x is the
// prime's residue variable. The caller checks the element's parent.
bool element_residue_image(flint::FmpzModPoly& out,
                           const PrimeIdeal& prime,
                           const flint::Fmpz& p,
                           const flint::FmpzModCtx& ctx,
                           const flint::FmpzModPoly& modulus,
                           const Element& element) noexcept {
    // Map the element to the stored residue polynomial's variable (alpha, or
    // omega on the direct maximal-quadratic path) through the order basis,
    // not by reading order coordinates as power-basis coefficients.
    flint::FmpzPoly scaled;
    flint::Fmpz denominator;
    flint::Fmpz denominator_inverse;

    if (!detail::residue_variable_numerator(scaled, denominator, prime,
                                            element) ||
        fmpz_divisible(denominator.raw(), p.raw()) != 0 ||
        fmpz_invmod(denominator_inverse.raw(), denominator.raw(),
                    p.raw()) == 0) {
        return false;
    }

    reduce_polynomial(out, flint::FmpzPolyConstRef(scaled), ctx, modulus);
    fmpz_mod_poly_scalar_mul_fmpz(out.raw(), out.raw(),
                                  denominator_inverse.raw(), ctx.raw());
    return true;
}

bool set_residue_field_element_from_index(
        ResidueFieldElement& out,
        const ResidueField& parent,
        flint::FmpzConstRef index) noexcept {
    if (!parent.is_defined() || !out.is_defined() ||
        out.parent() == nullptr || !out.parent()->equal(parent)) {
        return false;
    }

    flint::Fmpz p;
    flint::Fmpz t;
    flint::Fmpz quotient;
    flint::Fmpz remainder;
    flint::FmpzPoly polynomial;
    const slong degree = parent.degree();
    if (degree <= 0 || !parent.characteristic(flint::FmpzRef(p))) {
        return false;
    }

    fmpz_set(t.raw(), index.raw());
    fmpz_poly_zero(polynomial.raw());
    for (slong i = 0; i < degree; ++i) {
        fmpz_fdiv_qr(quotient.raw(), remainder.raw(), t.raw(), p.raw());
        fmpz_poly_set_coeff_fmpz(polynomial.raw(), i, remainder.raw());
        fmpz_swap(t.raw(), quotient.raw());
    }

    return out.set_polynomial(flint::FmpzPolyConstRef(polynomial));
}

bool quotient_log_mod_prime_apply_ui(flint::FmpzRef out,
                                     flint::FmpzConstRef value,
                                     flint::FmpzConstRef cofactor,
                                     flint::FmpzConstRef quotient_generator,
                                     flint::FmpzConstRef p,
                                     flint::FmpzConstRef ell) noexcept {
    if (!flint::fmpz_abs_fits_ui(value) ||
        !flint::fmpz_abs_fits_ui(cofactor) ||
        !flint::fmpz_abs_fits_ui(quotient_generator) ||
        !flint::fmpz_abs_fits_ui(p) ||
        !flint::fmpz_abs_fits_ui(ell)) {
        return false;
    }

    const ulong p_ui = flint::fmpz_get_ui(p);
    const ulong ell_ui = flint::fmpz_get_ui(ell);
    if (p_ui < 2 || ell_ui < 2) {
        return false;
    }

    const ulong value_ui = flint::fmpz_get_ui(value) % p_ui;
    const ulong quotient_generator_ui =
            flint::fmpz_get_ui(quotient_generator) % p_ui;
    if (value_ui == 0 || quotient_generator_ui == 0) {
        return false;
    }

    const ulong p_inverse = n_preinvert_limb(p_ui);
    const ulong image = n_powmod2_ui_preinv(
            value_ui, flint::fmpz_get_ui(cofactor), p_ui, p_inverse);
    nmod_t mod;
    nmod_init(&mod, p_ui);
    ulong current = 1 % p_ui;
    for (ulong i = 0; i < ell_ui; ++i) {
        if (current == image) {
            flint::fmpz_set_ui(out, i);
            return true;
        }
        current = nmod_mul(current, quotient_generator_ui, mod);
    }

    return false;
}

}  // namespace

ResidueField::ResidueField(flint::FmpzConstRef characteristic) noexcept
    : ctx_(characteristic.raw()),
      modulus_(ctx_) {
}

ResidueField::ResidueField(const PrimeIdeal& prime) noexcept {
    set_prime(prime);
}

ResidueField::~ResidueField() noexcept = default;

ResidueField::ResidueField(ResidueField&& other) noexcept {
    swap(other);
}

ResidueField& ResidueField::operator=(ResidueField&& other) noexcept {
    if (this != &other) {
        clear();
        swap(other);
    }
    return *this;
}

void ResidueField::swap(ResidueField& other) noexcept {
    prime_.swap(other.prime_);
    p_.swap(other.p_);
    ctx_.swap(other.ctx_);
    modulus_.swap(other.modulus_);
    std::swap(defined_, other.defined_);
    std::swap(identity_, other.identity_);
}

void ResidueField::clear() noexcept {
    ResidueField empty;
    swap(empty);
}

bool ResidueField::set(const ResidueField& other) noexcept {
    if (this == &other) {
        return true;
    }
    if (!other.is_defined()) {
        clear();
        return true;
    }

    // A defined field passed set_prime's checks (prime characteristic, monic
    // irreducible modulus of positive degree) and is only replaced as a whole,
    // so copy its validated state instead of re-running the primality and
    // irreducibility tests.
    ResidueField next{flint::FmpzConstRef(other.p_)};
    next.prime_ = PrimeIdeal(*other.prime_.parent());
    if (!next.prime_.is_defined() || !next.prime_.set(other.prime_)) {
        return false;
    }

    fmpz_set(next.p_.raw(), other.p_.raw());
    fmpz_mod_poly_set(next.modulus_.raw(), other.modulus_.raw(),
                      next.ctx_.raw());
    next.defined_ = true;
    // An unchanged copy keeps the source's identity.
    next.identity_ = other.identity_;
    swap(next);
    return true;
}

bool ResidueField::set_prime(const PrimeIdeal& prime) noexcept {
    if (!prime.has_prime_data() || prime.parent() == nullptr) {
        return false;
    }

    flint::Fmpz p;
    flint::FmpzPoly modulus_z;
    if (!prime.rational_prime(flint::FmpzRef(p)) ||
        !prime.residue_polynomial(flint::FmpzPolyRef(modulus_z)) ||
        fmpz_is_prime(p.raw()) == 0) {
        return false;
    }

    ResidueField next{flint::FmpzConstRef(p)};
    next.prime_ = PrimeIdeal(*prime.parent());
    if (!next.prime_.is_defined() || !next.prime_.set(prime)) {
        return false;
    }

    fmpz_set(next.p_.raw(), p.raw());
    fmpz_mod_poly_set_fmpz_poly(next.modulus_.raw(), modulus_z.raw(),
                                next.ctx_.raw());
    if (fmpz_mod_poly_degree(next.modulus_.raw(), next.ctx_.raw()) <= 0 ||
        fmpz_mod_poly_is_monic(next.modulus_.raw(), next.ctx_.raw()) == 0 ||
        fmpz_mod_poly_is_irreducible(next.modulus_.raw(),
                                     next.ctx_.raw()) == 0) {
        return false;
    }

    next.defined_ = true;
    next.identity_ = fresh_residue_field_identity();
    swap(next);
    return true;
}

bool ResidueField::is_defined() const noexcept {
    return defined_ && prime_.has_prime_data() && modulus_.is_initialized();
}

const Order* ResidueField::parent_order() const noexcept {
    return is_defined() ? prime_.parent() : nullptr;
}

const PrimeIdeal* ResidueField::prime() const noexcept {
    return is_defined() ? &prime_ : nullptr;
}

slong ResidueField::degree() const noexcept {
    return is_defined() ? fmpz_mod_poly_degree(modulus_.raw(), ctx_.raw()) : 0;
}

bool ResidueField::get_prime(PrimeIdeal& out) const noexcept {
    return is_defined() && same_order_parent(out.parent(), prime_.parent()) &&
           out.set(prime_);
}

bool ResidueField::characteristic(flint::FmpzRef out) const noexcept {
    if (!is_defined()) {
        return false;
    }
    fmpz_set(out.raw(), p_.raw());
    return true;
}

bool ResidueField::cardinality(flint::FmpzRef out) const noexcept {
    if (!is_defined()) {
        return false;
    }
    fmpz_pow_ui(out.raw(), p_.raw(), static_cast<ulong>(degree()));
    return true;
}

bool ResidueField::modulus(flint::FmpzPolyRef out) const noexcept {
    if (!is_defined()) {
        return false;
    }
    fmpz_mod_poly_get_fmpz_poly(out.raw(), modulus_.raw(), ctx_.raw());
    return true;
}

std::optional<flint::Fmpz> ResidueField::characteristic() const noexcept {
    flint::Fmpz out;
    if (!characteristic(flint::FmpzRef(out))) {
        return std::nullopt;
    }
    return out;
}

std::optional<flint::Fmpz> ResidueField::cardinality() const noexcept {
    flint::Fmpz out;
    if (!cardinality(flint::FmpzRef(out))) {
        return std::nullopt;
    }
    return out;
}

std::optional<flint::FmpzPoly> ResidueField::modulus() const noexcept {
    flint::FmpzPoly out;
    if (!modulus(flint::FmpzPolyRef(out))) {
        return std::nullopt;
    }
    return out;
}

bool ResidueField::equal(const ResidueField& other) const noexcept {
    if (!is_defined() || !other.is_defined()) {
        return false;
    }
    // The same object, or an unchanged copy of the same field (a shared
    // nonzero identity), holds the same prime; skip its HNF comparison.
    if (this == &other || identity_ == other.identity_) {
        return true;
    }
    return prime_.equal(other.prime_);
}

bool ResidueField::multiplicative_generator(
        ResidueFieldElement& out) const noexcept {
    if (!is_defined() ||
        (out.is_defined() &&
         (out.parent() == nullptr || !out.parent()->equal(*this)))) {
        return false;
    }

    ResidueFieldElement candidate(*this);
    flint::Fmpz q;
    flint::Fmpz target;
    flint::Fmpz order;
    flint::Fmpz k;

    cardinality(flint::FmpzRef(q));
    fmpz_sub_ui(target.raw(), q.raw(), 1);

    for (fmpz_one(k.raw()); fmpz_cmp(k.raw(), q.raw()) < 0;
         fmpz_add_ui(k.raw(), k.raw(), 1)) {
        if (set_residue_field_element_from_index(
                    candidate, *this, flint::FmpzConstRef(k)) &&
            candidate.multiplicative_order(flint::FmpzRef(order)) &&
            fmpz_equal(order.raw(), target.raw()) != 0) {
            if (!out.is_defined()) {
                out = ResidueFieldElement(*this);
                if (!out.is_defined()) {
                    return false;
                }
            }
            return out.set(candidate);
        }
    }

    return false;
}

ResidueFieldElement::ResidueFieldElement(const ResidueField& parent) noexcept {
    define(parent);
}

ResidueFieldElement::~ResidueFieldElement() noexcept = default;

ResidueFieldElement::ResidueFieldElement(ResidueFieldElement&& other) noexcept {
    swap(other);
}

ResidueFieldElement& ResidueFieldElement::operator=(
        ResidueFieldElement&& other) noexcept {
    if (this != &other) {
        clear();
        swap(other);
    }
    return *this;
}

void ResidueFieldElement::swap(ResidueFieldElement& other) noexcept {
    parent_.swap(other.parent_);
    rep_.swap(other.rep_);
}

void ResidueFieldElement::clear() noexcept {
    rep_ = flint::FmpzModPoly();
    parent_.clear();
}

bool ResidueFieldElement::define(const ResidueField& parent) noexcept {
    if (!parent.is_defined()) {
        return false;
    }

    ResidueFieldElement candidate;
    if (!candidate.parent_.set(parent)) {
        return false;
    }
    flint::FmpzModPoly next(candidate.parent_.ctx_);
    if (!next.is_initialized()) {
        return false;
    }
    candidate.rep_ = std::move(next);

    swap(candidate);
    return true;
}

bool ResidueFieldElement::set(const ResidueFieldElement& other) noexcept {
    if (this == &other) {
        return true;
    }
    if (!is_defined() || !other.is_defined() ||
        !parent_.equal(other.parent_)) {
        return false;
    }
    fmpz_mod_poly_set(rep_.raw(), other.rep_.raw(), parent_.ctx_.raw());
    return true;
}

bool ResidueFieldElement::is_defined() const noexcept {
    return parent_.is_defined() && rep_.is_initialized();
}

const ResidueField* ResidueFieldElement::parent() const noexcept {
    return is_defined() ? &parent_ : nullptr;
}

bool ResidueFieldElement::zero() noexcept {
    if (!is_defined()) {
        return false;
    }
    fmpz_mod_poly_zero(rep_.raw(), parent_.ctx_.raw());
    return true;
}

bool ResidueFieldElement::one() noexcept {
    if (!is_defined()) {
        return false;
    }
    fmpz_mod_poly_one(rep_.raw(), parent_.ctx_.raw());
    return true;
}

bool ResidueFieldElement::is_zero() const noexcept {
    return is_defined() &&
           fmpz_mod_poly_is_zero(rep_.raw(), parent_.ctx_.raw()) != 0;
}

bool ResidueFieldElement::set_polynomial(
        flint::FmpzPolyConstRef polynomial) noexcept {
    if (!is_defined()) {
        return false;
    }

    flint::FmpzModPoly reduced(parent_.ctx_);
    reduce_polynomial(reduced, polynomial, parent_.ctx_,
                      parent_.modulus_);
    fmpz_mod_poly_swap(rep_.raw(), reduced.raw(), parent_.ctx_.raw());
    return true;
}

bool ResidueFieldElement::set_order_element(
        const OrderElement& element) noexcept {
    if (!is_defined() ||
        !same_order_parent(element.parent(), parent_.parent_order())) {
        return false;
    }

    flint::FmpzPoly reduced;
    if (!parent_.prime_.reduce(flint::FmpzPolyRef(reduced), element)) {
        return false;
    }
    return set_polynomial(flint::FmpzPolyConstRef(reduced));
}

bool ResidueFieldElement::set_element(const Element& element) noexcept {
    if (!is_defined() || parent_.parent_order() == nullptr ||
        parent_.parent_order()->parent() == nullptr ||
        !element.has_parent(*parent_.parent_order()->parent())) {
        return false;
    }

    flint::FmpzModPoly reduced(parent_.ctx_);
    if (!element_residue_image(reduced, parent_.prime_, parent_.p_,
                               parent_.ctx_, parent_.modulus_, element)) {
        return false;
    }
    fmpz_mod_poly_swap(rep_.raw(), reduced.raw(), parent_.ctx_.raw());
    return true;
}

bool ResidueFieldElement::set_factored_element(
        const FactoredElement& element) noexcept {
    if (!is_defined() || !element.is_defined() ||
        parent_.parent_order() == nullptr ||
        parent_.parent_order()->parent() == nullptr ||
        element.parent() == nullptr ||
        !element.parent()->has_same_data(*parent_.parent_order()->parent())) {
        return false;
    }

    // prod_k red(b_k)^{e_k}, the same value as set_element, pow_fmpz and
    // multiply applied factor by factor, computed on bare polynomials in this
    // element's field: no per-factor residue-field copies or prime-ideal
    // comparisons. The negative-exponent factors are collected into one
    // product and inverted once; a factor that vanishes at the prime with a
    // negative exponent fails, as pow_fmpz does.
    const NumberField& field = *parent_.parent_order()->parent();
    const flint::FmpzModCtx& ctx = parent_.ctx_;
    const flint::FmpzModPoly& modulus = parent_.modulus_;
    flint::FmpzModPoly numerator(ctx);
    flint::FmpzModPoly denominator(ctx);
    flint::FmpzModPoly factor(ctx);
    flint::FmpzModPoly power(ctx);
    flint::Fmpz abs_exponent;
    bool has_negative = false;
    fmpz_mod_poly_one(numerator.raw(), ctx.raw());
    fmpz_mod_poly_one(denominator.raw(), ctx.raw());

    for (slong i = 0; i < element.length(); ++i) {
        const Element* factor_element = element.factor(i);
        slong exponent = 0;
        if (factor_element == nullptr ||
            !element.exponent(exponent, i) ||
            !factor_element->has_parent(field) ||
            !element_residue_image(factor, parent_.prime_, parent_.p_, ctx,
                                   modulus, *factor_element)) {
            return false;
        }
        const bool negative = exponent < 0;
        if (negative && fmpz_mod_poly_is_zero(factor.raw(), ctx.raw()) != 0) {
            return false;
        }
        fmpz_set_si(abs_exponent.raw(), exponent);
        fmpz_abs(abs_exponent.raw(), abs_exponent.raw());
        fmpz_mod_poly_powmod_fmpz_binexp(power.raw(), factor.raw(),
                                         abs_exponent.raw(), modulus.raw(),
                                         ctx.raw());
        flint::FmpzModPoly& target = negative ? denominator : numerator;
        fmpz_mod_poly_mulmod(target.raw(), target.raw(), power.raw(),
                             modulus.raw(), ctx.raw());
        has_negative = has_negative || negative;
    }

    if (has_negative) {
        if (fmpz_mod_poly_invmod(power.raw(), denominator.raw(),
                                 modulus.raw(), ctx.raw()) == 0) {
            return false;
        }
        fmpz_mod_poly_mulmod(numerator.raw(), numerator.raw(), power.raw(),
                             modulus.raw(), ctx.raw());
    }

    fmpz_mod_poly_swap(rep_.raw(), numerator.raw(), ctx.raw());
    return true;
}

bool ResidueFieldElement::get_polynomial(
        flint::FmpzPolyRef out) const noexcept {
    if (!is_defined()) {
        return false;
    }
    fmpz_mod_poly_get_fmpz_poly(out.raw(), rep_.raw(), parent_.ctx_.raw());
    return true;
}

std::optional<flint::FmpzPoly> ResidueFieldElement::polynomial() const noexcept {
    flint::FmpzPoly out;
    if (!get_polynomial(flint::FmpzPolyRef(out))) {
        return std::nullopt;
    }
    return out;
}

bool ResidueFieldElement::degree_one_scalar(
        flint::FmpzRef out) const noexcept {
    if (!is_defined() || out.raw() == nullptr || parent_.degree() != 1 ||
        fmpz_mod_poly_degree(rep_.raw(), parent_.ctx_.raw()) > 0) {
        return false;
    }

    fmpz_mod_poly_get_coeff_fmpz(out.raw(), rep_.raw(), 0,
                                 parent_.ctx_.raw());
    fmpz_mod(out.raw(), out.raw(), parent_.p_.raw());
    return true;
}

bool ResidueFieldElement::equal(
        const ResidueFieldElement& other) const noexcept {
    return is_defined() && other.is_defined() &&
           parent_.equal(other.parent_) &&
           fmpz_mod_poly_equal(rep_.raw(), other.rep_.raw(),
                               parent_.ctx_.raw()) != 0;
}

bool ResidueFieldElement::add(const ResidueFieldElement& left,
                              const ResidueFieldElement& right) noexcept {
    if (!is_defined() || !left.is_defined() || !right.is_defined() ||
        !parent_.equal(left.parent_) ||
        !left.parent_.equal(right.parent_)) {
        return false;
    }
    fmpz_mod_poly_add(rep_.raw(), left.rep_.raw(), right.rep_.raw(),
                      parent_.ctx_.raw());
    return true;
}

bool ResidueFieldElement::negate(const ResidueFieldElement& input) noexcept {
    if (!is_defined() || !input.is_defined() ||
        !parent_.equal(input.parent_)) {
        return false;
    }
    fmpz_mod_poly_neg(rep_.raw(), input.rep_.raw(), parent_.ctx_.raw());
    return true;
}

bool ResidueFieldElement::subtract(const ResidueFieldElement& left,
                                   const ResidueFieldElement& right) noexcept {
    if (!is_defined() || !left.is_defined() || !right.is_defined() ||
        !parent_.equal(left.parent_) ||
        !left.parent_.equal(right.parent_)) {
        return false;
    }
    fmpz_mod_poly_sub(rep_.raw(), left.rep_.raw(), right.rep_.raw(),
                      parent_.ctx_.raw());
    return true;
}

bool ResidueFieldElement::multiply(const ResidueFieldElement& left,
                                   const ResidueFieldElement& right) noexcept {
    if (!is_defined() || !left.is_defined() || !right.is_defined() ||
        !parent_.equal(left.parent_) ||
        !left.parent_.equal(right.parent_)) {
        return false;
    }
    fmpz_mod_poly_mulmod(rep_.raw(), left.rep_.raw(), right.rep_.raw(),
                         parent_.modulus_.raw(), parent_.ctx_.raw());
    return true;
}

bool ResidueFieldElement::invert(
        const ResidueFieldElement& input) noexcept {
    if (!is_defined() || !input.is_defined() ||
        !parent_.equal(input.parent_) ||
        fmpz_mod_poly_is_zero(input.rep_.raw(), parent_.ctx_.raw()) != 0) {
        return false;
    }

    flint::FmpzModPoly inverse(parent_.ctx_);
    const int ok = fmpz_mod_poly_invmod(
            inverse.raw(), input.rep_.raw(),
            parent_.modulus_.raw(), parent_.ctx_.raw());
    if (ok == 0) {
        return false;
    }
    fmpz_mod_poly_swap(rep_.raw(), inverse.raw(), parent_.ctx_.raw());
    return true;
}

bool ResidueFieldElement::pow_fmpz(
        const ResidueFieldElement& input,
        flint::FmpzConstRef exponent) noexcept {
    if (!is_defined() || !input.is_defined() ||
        !parent_.equal(input.parent_)) {
        return false;
    }

    const flint::FmpzModCtx& ctx = parent_.ctx_;
    const flint::FmpzModPoly& modulus = parent_.modulus_;
    const fmpz_mod_poly_struct* base = input.rep_.raw();
    flint::Fmpz abs_exponent;
    flint::FmpzModPoly inverse(ctx);
    flint::FmpzModPoly result(ctx);

    if (fmpz_sgn(exponent.raw()) < 0) {
        if (fmpz_mod_poly_is_zero(input.rep_.raw(), ctx.raw()) != 0) {
            return false;
        }
        if (fmpz_mod_poly_invmod(inverse.raw(), input.rep_.raw(),
                                 modulus.raw(), ctx.raw()) == 0) {
            return false;
        }
        fmpz_neg(abs_exponent.raw(), exponent.raw());
        base = inverse.raw();
    } else {
        fmpz_set(abs_exponent.raw(), exponent.raw());
    }

    fmpz_mod_poly_powmod_fmpz_binexp(result.raw(), base, abs_exponent.raw(),
                                    modulus.raw(), ctx.raw());
    fmpz_mod_poly_swap(rep_.raw(), result.raw(), ctx.raw());
    return true;
}

bool ResidueFieldElement::multiplicative_order(
        flint::FmpzRef out) const noexcept {
    if (!is_defined() ||
        fmpz_mod_poly_is_zero(rep_.raw(), parent_.ctx_.raw()) != 0) {
        return false;
    }

    ResidueFieldElement power(parent_);
    flint::FmpzFactor factorization;
    flint::Fmpz q;
    flint::Fmpz candidate;
    flint::Fmpz test;
    ResidueFieldElement one(parent_);
    one.one();

    parent_.cardinality(flint::FmpzRef(q));
    fmpz_sub_ui(candidate.raw(), q.raw(), 1);
    fmpz_factor(factorization.raw(), candidate.raw());

    for (slong i = 0; i < factorization.raw()->num; ++i) {
        const fmpz* prime = factorization.raw()->p + i;
        while (fmpz_divisible(candidate.raw(), prime) != 0) {
            fmpz_divexact(test.raw(), candidate.raw(), prime);
            if (!power.pow_fmpz(*this, flint::FmpzConstRef(test)) ||
                !power.equal(one)) {
                break;
            }
            fmpz_set(candidate.raw(), test.raw());
        }
    }

    fmpz_set(out.raw(), candidate.raw());
    return true;
}

bool ResidueFieldElement::discrete_log(
        flint::FmpzRef out,
        const ResidueFieldElement& base) const noexcept {
    if (!is_defined() || !base.is_defined() ||
        !parent_.equal(base.parent_) ||
        fmpz_mod_poly_is_zero(rep_.raw(), parent_.ctx_.raw()) != 0 ||
        fmpz_mod_poly_is_zero(base.rep_.raw(), parent_.ctx_.raw()) != 0) {
        return false;
    }

    ResidueFieldElement current(parent_);
    flint::Fmpz i;
    flint::Fmpz order;
    if (!base.multiplicative_order(flint::FmpzRef(order))) {
        return false;
    }

    current.one();
    for (fmpz_zero(i.raw()); fmpz_cmp(i.raw(), order.raw()) < 0;
         fmpz_add_ui(i.raw(), i.raw(), 1)) {
        if (current.equal(*this)) {
            fmpz_set(out.raw(), i.raw());
            return true;
        }
        if (!current.multiply(current, base)) {
            return false;
        }
    }

    return false;
}

bool ResidueFieldElement::quotient_log_mod_prime(
        flint::FmpzRef out,
        flint::FmpzConstRef ell) const noexcept {
    if (!is_defined() ||
        fmpz_mod_poly_is_zero(rep_.raw(), parent_.ctx_.raw()) != 0 ||
        fmpz_sgn(ell.raw()) <= 0 ||
        fmpz_is_prime(ell.raw()) == 0) {
        return false;
    }

    flint::Fmpz q;
    flint::Fmpz group_order;
    flint::Fmpz cofactor;
    flint::Fmpz local_log;

    parent_.cardinality(flint::FmpzRef(q));
    fmpz_sub_ui(group_order.raw(), q.raw(), 1);
    if (fmpz_divisible(group_order.raw(), ell.raw()) == 0) {
        return false;
    }

    // ell = 2 on a degree-one field F_p: p is odd here (2 | p - 1), and the
    // only element of order 2 in F_p^* is -1, so for every multiplicative
    // generator g the quotient generator g^((p - 1)/2) below is -1.  The
    // image x^((p - 1)/2) is the Legendre symbol (x/p) (Euler's criterion),
    // and the loop below returns 0 when it is 1 and 1 when it is -1.
    // fmpz_jacobi with the odd prime p is that Legendre symbol, so this
    // returns the same log without the generator search or the order
    // factorizations.  A zero symbol cannot occur (x is nonzero mod p).
    if (parent_.degree() == 1 && fmpz_equal_ui(ell.raw(), 2) != 0) {
        flint::Fmpz value;
        if (degree_one_scalar(flint::FmpzRef(value))) {
            const int symbol = fmpz_jacobi(value.raw(), parent_.p_.raw());
            if (symbol == 1 || symbol == -1) {
                fmpz_set_ui(out.raw(), symbol == 1 ? 0 : 1);
                return true;
            }
        }
    }

    ResidueFieldElement generator(parent_);
    ResidueFieldElement quotient_generator(parent_);
    ResidueFieldElement image(parent_);
    fmpz_divexact(cofactor.raw(), group_order.raw(), ell.raw());
    if (!parent_.multiplicative_generator(generator) ||
        !quotient_generator.pow_fmpz(generator,
                                     flint::FmpzConstRef(cofactor)) ||
        !image.pow_fmpz(*this, flint::FmpzConstRef(cofactor)) ||
        !image.discrete_log(flint::FmpzRef(local_log),
                            quotient_generator)) {
        return false;
    }

    fmpz_set(out.raw(), local_log.raw());
    return true;
}

ResidueFieldQuotientLog::ResidueFieldQuotientLog(
        const ResidueField& parent) noexcept {
    define(parent);
}

ResidueFieldQuotientLog::~ResidueFieldQuotientLog() noexcept = default;

ResidueFieldQuotientLog::ResidueFieldQuotientLog(
        ResidueFieldQuotientLog&& other) noexcept {
    swap(other);
}

ResidueFieldQuotientLog& ResidueFieldQuotientLog::operator=(
        ResidueFieldQuotientLog&& other) noexcept {
    if (this != &other) {
        clear();
        swap(other);
    }
    return *this;
}

void ResidueFieldQuotientLog::swap(
        ResidueFieldQuotientLog& other) noexcept {
    parent_.swap(other.parent_);
    ell_.swap(other.ell_);
    order_.swap(other.order_);
    cofactor_.swap(other.cofactor_);
    generator_.swap(other.generator_);
    quotient_generator_.swap(other.quotient_generator_);
    std::swap(is_set_, other.is_set_);
}

void ResidueFieldQuotientLog::clear() noexcept {
    ResidueFieldQuotientLog empty;
    swap(empty);
}

bool ResidueFieldQuotientLog::define(
        const ResidueField& parent) noexcept {
    if (!parent.is_defined()) {
        return false;
    }

    ResidueFieldQuotientLog next;
    if (!next.parent_.set(parent)) {
        return false;
    }
    next.generator_ = ResidueFieldElement(next.parent_);
    next.quotient_generator_ = ResidueFieldElement(next.parent_);
    if (!next.generator_.is_defined() ||
        !next.quotient_generator_.is_defined()) {
        return false;
    }

    swap(next);
    return true;
}

bool ResidueFieldQuotientLog::set(
        const ResidueFieldQuotientLog& other) noexcept {
    if (this == &other) {
        return true;
    }
    if (!other.is_defined()) {
        clear();
        return true;
    }

    ResidueFieldQuotientLog next(other.parent_);
    if (!next.is_defined()) {
        return false;
    }
    fmpz_set(next.ell_.raw(), other.ell_.raw());
    fmpz_set(next.order_.raw(), other.order_.raw());
    fmpz_set(next.cofactor_.raw(), other.cofactor_.raw());
    if (!next.generator_.set(other.generator_) ||
        !next.quotient_generator_.set(other.quotient_generator_)) {
        return false;
    }
    next.is_set_ = other.is_set_;

    swap(next);
    return true;
}

bool ResidueFieldQuotientLog::is_defined() const noexcept {
    return parent_.is_defined() &&
           generator_.is_defined() && quotient_generator_.is_defined();
}

bool ResidueFieldQuotientLog::is_set() const noexcept {
    return is_defined() && is_set_;
}

const ResidueField* ResidueFieldQuotientLog::parent() const noexcept {
    return is_defined() ? &parent_ : nullptr;
}

bool ResidueFieldQuotientLog::degree_one_scalar_(
        flint::Fmpz& out,
        const ResidueFieldElement& element) noexcept {
    return element.degree_one_scalar(flint::FmpzRef(out));
}

bool ResidueFieldQuotientLog::set_ell(
        flint::FmpzConstRef ell_in) noexcept {
    if (!is_defined() || fmpz_sgn(ell_in.raw()) <= 0 ||
        fmpz_is_prime(ell_in.raw()) == 0) {
        return false;
    }

    ResidueFieldQuotientLog next(parent_);
    flint::Fmpz q;
    flint::Fmpz ell_free_cofactor;
    flint::Fmpz ell_primary_order;
    flint::Fmpz quotient_exponent;
    flint::Fmpz k;
    ResidueFieldElement candidate(parent_);
    ResidueFieldElement primary_part(parent_);
    ResidueFieldElement test(parent_);
    ResidueFieldElement one(parent_);
    if (!next.is_defined() || !parent_.cardinality(flint::FmpzRef(q))) {
        return false;
    }

    fmpz_sub_ui(next.order_.raw(), q.raw(), 1);
    if (fmpz_divisible(next.order_.raw(), ell_in.raw()) == 0) {
        return false;
    }

    fmpz_set(next.ell_.raw(), ell_in.raw());
    fmpz_divexact(next.cofactor_.raw(), next.order_.raw(), ell_in.raw());
    const slong ell_valuation = fmpz_remove(
            ell_free_cofactor.raw(), next.order_.raw(), ell_in.raw());
    if (ell_valuation <= 0 ||
        !candidate.is_defined() || !primary_part.is_defined() ||
        !test.is_defined() || !one.is_defined() || !one.one()) {
        return false;
    }
    fmpz_divexact(ell_primary_order.raw(), next.order_.raw(),
                  ell_free_cofactor.raw());
    fmpz_divexact(quotient_exponent.raw(), ell_primary_order.raw(),
                  ell_in.raw());

    // reference `compute_candidates_for_saturate` only needs the ell-primary
    // quotient of the residue-field unit group: it raises a random element to
    // the ell-free cofactor and rejects it if the result dies modulo ell.  The
    // deterministic scan here is the same test over a fixed candidate order.
    //
    // When ell | p - 1 a candidate x is first screened through the norm N
    // from F_q to F_p, as in apply: N(x) = x^((q - 1)/(p - 1)), so
    //     N(x)^((p - 1)/ell) = x^((q - 1)/ell) = test,
    // the last equality because ell_free_cofactor * quotient_exponent =
    // (q - 1)/ell.  A candidate whose norm passes the F_p test therefore has
    // test = 1 and is skipped without its two powers in F_q; the scan visits
    // the same candidates in the same order and stops at the same first k.
    // For ell = 2 (p is odd here, since 2 | q - 1) this is the Legendre
    // symbol of the norm, the upstream system's square test in F_q, with
    // N(x) = Res(m, a) for x = a(theta) and the monic modulus m; sources are
    // listed in docs/reference/algorithms_and_sources.rst.  The candidate that
    // passes the screen still takes both powers: they are the stored
    // generator and quotient generator, and the test != 1 check is kept.
    flint::Fmpz p_minus_one;
    flint::Fmpz norm_cofactor;
    flint::Fmpz norm;
    fmpz_sub_ui(p_minus_one.raw(), parent_.p_.raw(), 1);
    const bool norm_screen =
            fmpz_divisible(p_minus_one.raw(), ell_in.raw()) != 0;
    const bool ell_is_two = fmpz_equal_ui(ell_in.raw(), 2) != 0;
    if (norm_screen) {
        fmpz_divexact(norm_cofactor.raw(), p_minus_one.raw(), ell_in.raw());
    }
    bool found = false;
    for (fmpz_one(k.raw()); fmpz_cmp(k.raw(), q.raw()) < 0;
         fmpz_add_ui(k.raw(), k.raw(), 1)) {
        if (!set_residue_field_element_from_index(
                    candidate, parent_, flint::FmpzConstRef(k))) {
            return false;
        }
        if (norm_screen) {
            fmpz_mod_poly_resultant(norm.raw(), parent_.modulus_.raw(),
                                    candidate.rep_.raw(), parent_.ctx_.raw());
            if (ell_is_two) {
                if (fmpz_jacobi(norm.raw(), parent_.p_.raw()) == 1) {
                    continue;
                }
            } else {
                fmpz_powm(norm.raw(), norm.raw(), norm_cofactor.raw(),
                          parent_.p_.raw());
                if (fmpz_is_one(norm.raw()) != 0) {
                    continue;
                }
            }
        }
        if (!primary_part.pow_fmpz(
                    candidate, flint::FmpzConstRef(ell_free_cofactor)) ||
            !test.pow_fmpz(primary_part,
                           flint::FmpzConstRef(quotient_exponent))) {
            return false;
        }
        if (!test.equal(one)) {
            if (!next.generator_.set(primary_part) ||
                !next.quotient_generator_.set(test)) {
                return false;
            }
            found = true;
            break;
        }
    }
    if (!found) {
        return false;
    }

    next.is_set_ = true;
    swap(next);
    return true;
}

bool ResidueFieldQuotientLog::ell(flint::FmpzRef out) const noexcept {
    if (!is_set()) {
        return false;
    }
    fmpz_set(out.raw(), ell_.raw());
    return true;
}

bool ResidueFieldQuotientLog::generator(
        ResidueFieldElement& out) const noexcept {
    if (!is_set()) {
        return false;
    }
    if (!out.is_defined()) {
        out = ResidueFieldElement(parent_);
        if (!out.is_defined()) {
            return false;
        }
    }
    return out.parent() != nullptr && out.parent()->equal(parent_) &&
           out.set(generator_);
}

bool ResidueFieldQuotientLog::quotient_generator(
        ResidueFieldElement& out) const noexcept {
    if (!is_set()) {
        return false;
    }
    if (!out.is_defined()) {
        out = ResidueFieldElement(parent_);
        if (!out.is_defined()) {
            return false;
        }
    }
    return out.parent() != nullptr && out.parent()->equal(parent_) &&
           out.set(quotient_generator_);
}

bool ResidueFieldQuotientLog::apply(
        flint::FmpzRef out,
        const ResidueFieldElement& element) const noexcept {
    if (!is_set() || element.parent() == nullptr ||
        !element.parent()->equal(parent_) || element.is_zero()) {
        return false;
    }

    if (parent_.degree() == 1) {
        flint::Fmpz value;
        flint::Fmpz quotient_generator;
        if (degree_one_scalar_(value, element) &&
            degree_one_scalar_(quotient_generator, quotient_generator_)) {
            if (quotient_log_mod_prime_apply_ui(
                        out, flint::FmpzConstRef(value),
                        flint::FmpzConstRef(cofactor_),
                        flint::FmpzConstRef(quotient_generator),
                        flint::FmpzConstRef(parent_.p_),
                        flint::FmpzConstRef(ell_))) {
                return true;
            }
            return detail::quotient_log_mod_prime_apply(
                    out, flint::FmpzConstRef(value),
                    flint::FmpzConstRef(cofactor_),
                    flint::FmpzConstRef(quotient_generator),
                    flint::FmpzConstRef(parent_.p_),
                    flint::FmpzConstRef(ell_));
        }
    }

    // Residue degree f > 1 with ell | p - 1: take the log through the norm
    // to F_p.  Let q = p^f and N : F_q^* -> F_p^* the field norm.  Its
    // Galois conjugates are x^(p^i), 0 <= i < f, so
    // N(x) = x^(1 + p + ... + p^(f-1)) = x^((q - 1)/(p - 1)), and since
    // ell | p - 1 the exponents multiply exactly:
    //     N(x)^((p - 1)/ell) = x^((q - 1)/ell).
    // The right side is the image the generic loop below computes, so the
    // returned i in [0, ell) with zeta^i equal to it is the same.  zeta,
    // the stored quotient generator, has order ell, and the ell-th roots of
    // unity of F_q all lie in F_p^* (cyclic of order divisible by ell), so
    // zeta's reduced representative is a constant.  For the monic
    // irreducible modulus m with roots theta^(p^i) and x = a(theta),
    // N(x) = prod_i a(theta^(p^i)) = Res(m, a).  Sources are listed in
    // docs/reference/algorithms_and_sources.rst: the finite-field norm route
    // of the upstream system is primary, Cohen GTM 138 Prop. 4.3.4 secondary.
    // This replaces the powmod in F_q by one resultant over F_p and a
    // powmod in F_p, and then reuses the degree-one walk.
    if (parent_.degree() > 1 &&
        fmpz_mod_poly_degree(quotient_generator_.rep_.raw(),
                             parent_.ctx_.raw()) == 0) {
        flint::Fmpz p_minus_one;
        fmpz_sub_ui(p_minus_one.raw(), parent_.p_.raw(), 1);
        if (fmpz_divisible(p_minus_one.raw(), ell_.raw()) != 0) {
            flint::Fmpz norm_cofactor;
            flint::Fmpz norm;
            flint::Fmpz quotient_generator;
            fmpz_divexact(norm_cofactor.raw(), p_minus_one.raw(),
                          ell_.raw());
            fmpz_mod_poly_resultant(norm.raw(), parent_.modulus_.raw(),
                                    element.rep_.raw(), parent_.ctx_.raw());
            fmpz_mod_poly_get_coeff_fmpz(quotient_generator.raw(),
                                         quotient_generator_.rep_.raw(), 0,
                                         parent_.ctx_.raw());
            if (quotient_log_mod_prime_apply_ui(
                        out, flint::FmpzConstRef(norm),
                        flint::FmpzConstRef(norm_cofactor),
                        flint::FmpzConstRef(quotient_generator),
                        flint::FmpzConstRef(parent_.p_),
                        flint::FmpzConstRef(ell_))) {
                return true;
            }
            return detail::quotient_log_mod_prime_apply(
                    out, flint::FmpzConstRef(norm),
                    flint::FmpzConstRef(norm_cofactor),
                    flint::FmpzConstRef(quotient_generator),
                    flint::FmpzConstRef(parent_.p_),
                    flint::FmpzConstRef(ell_));
        }
    }

    ResidueFieldElement image(parent_);
    ResidueFieldElement current(parent_);
    flint::Fmpz i;
    if (!image.pow_fmpz(element, flint::FmpzConstRef(cofactor_)) ||
        !current.one()) {
        return false;
    }

    for (fmpz_zero(i.raw()); fmpz_cmp(i.raw(), ell_.raw()) < 0;
         fmpz_add_ui(i.raw(), i.raw(), 1)) {
        if (current.equal(image)) {
            fmpz_set(out.raw(), i.raw());
            return true;
        }
        if (!current.multiply(current, quotient_generator_)) {
            return false;
        }
    }

    return false;
}

}  // namespace silex
