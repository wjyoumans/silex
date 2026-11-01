#include <silex/order_element.hpp>

#include <flint/fmpq_mat.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz_mat.h>

#include <silex/flint/fmpq_mat.hpp>
#include <silex/flint/fmpq_poly.hpp>

#include <utility>

#include "order_element_internal.hpp"
#include "../order/order_internal.hpp"

namespace silex {
namespace {

bool fmpz_mat_shape(flint::FmpzMatConstRef matrix,
                    slong rows,
                    slong cols) noexcept {
    return fmpz_mat_nrows(matrix.raw()) == rows &&
           fmpz_mat_ncols(matrix.raw()) == cols;
}

bool fmpz_mat_shape(flint::FmpzMatRef matrix, slong rows, slong cols) noexcept {
    return fmpz_mat_nrows(matrix.raw()) == rows &&
           fmpz_mat_ncols(matrix.raw()) == cols;
}

void set_element_from_power_row(Element& out,
                                flint::FmpqMatConstRef power_row) noexcept {
    flint::FmpqPoly polynomial;
    for (slong j = 0; j < fmpq_mat_ncols(power_row.raw()); ++j) {
        fmpq_poly_set_coeff_fmpq(polynomial.raw(), j,
                                 fmpq_mat_entry(power_row.raw(), 0, j));
    }
    out.set_fmpq_poly(flint::FmpqPolyConstRef(polynomial));
}

void set_element_from_integral_power_row(
        Element& out,
        flint::FmpzMatConstRef power_row) noexcept {
    flint::FmpqPoly polynomial;
    for (slong j = 0; j < fmpz_mat_ncols(power_row.raw()); ++j) {
        fmpq_poly_set_coeff_fmpz(polynomial.raw(), j,
                                 fmpz_mat_entry(power_row.raw(), 0, j));
    }
    out.set_fmpq_poly(flint::FmpqPolyConstRef(polynomial));
}

}  // namespace

OrderElement::OrderElement(const Order& parent) noexcept {
    define(parent);
}

// The destructor is defaulted: clear() only resets members to the state
// their own destructors reach anyway (Order is a shared_ptr reset,
// Element::clear clears the NfElem and then resets the NumberField, and
// coords_ becomes an empty FmpzMat).  Members are destroyed in reverse
// declaration order, so inside Element the NfElem is cleared while its
// NumberField parent_ still keeps the nf_struct alive, as Element::clear
// does.  A moved-from element (null shared_ptrs, null NfElem, empty FmpzMat)
// needs no cleanup beyond those member destructors.
OrderElement::~OrderElement() noexcept = default;

OrderElement::OrderElement(OrderElement&& other) noexcept {
    swap(other);
}

OrderElement& OrderElement::operator=(OrderElement&& other) noexcept {
    if (this != &other) {
        clear();
        swap(other);
    }
    return *this;
}

void OrderElement::swap(OrderElement& other) noexcept {
    parent_.swap(other.parent_);
    value_.swap(other.value_);
    coords_.swap(other.coords_);
}

void OrderElement::clear() noexcept {
    parent_.clear();
    value_.clear();
    coords_ = flint::FmpzMat(0, 0);
}

bool OrderElement::define(const Order& parent) noexcept {
    if (!parent.is_defined() || !parent.has_basis() || parent.parent() == nullptr) {
        return false;
    }

    OrderElement next;
    next.parent_ = parent;
    next.value_ = Element(*parent.parent());
    if (!next.value_.is_defined()) {
        return false;
    }
    next.coords_ = flint::FmpzMat(1, parent.degree());
    if (!next.zero()) {
        return false;
    }

    swap(next);
    return true;
}

bool OrderElement::set(const OrderElement& other) noexcept {
    if (!is_defined() || !other.is_defined() ||
        !parent_.has_same_data(other.parent_)) {
        return false;
    }
    if (this == &other) {
        return true;
    }

    if (!value_.set(other.value_)) {
        return false;
    }
    fmpz_mat_set(coords_.raw(), other.coords_.raw());
    return true;
}

bool OrderElement::is_defined() const noexcept {
    return parent_.is_defined() && value_.is_defined();
}

const Order* OrderElement::parent() const noexcept {
    return is_defined() ? &parent_ : nullptr;
}

slong OrderElement::degree() const noexcept {
    return parent_.is_defined() ? parent_.degree() : 0;
}

bool OrderElement::zero() noexcept {
    if (!is_defined()) {
        return false;
    }
    if (!value_.zero()) {
        return false;
    }
    fmpz_mat_zero(coords_.raw());
    return true;
}

bool OrderElement::one() noexcept {
    if (!is_defined()) {
        return false;
    }

    Element one(*parent_.parent());
    if (!one.one()) {
        return false;
    }
    return set_element(one);
}

bool OrderElement::set_si(slong value) noexcept {
    if (!is_defined()) {
        return false;
    }

    Element element(*parent_.parent());
    if (!element.set_si(value)) {
        return false;
    }
    return set_element(element);
}

bool OrderElement::set_element(const Element& element) noexcept {
    if (!is_defined() || parent_.parent() == nullptr ||
        !element.has_parent(*parent_.parent())) {
        return false;
    }

    flint::FmpqMat rational_coords(1, parent_.degree());
    flint::FmpzMat integral_coords(1, parent_.degree());
    if (!parent_.coordinates(flint::FmpqMatRef(rational_coords), element) ||
        fmpq_mat_get_fmpz_mat(integral_coords.raw(), rational_coords.raw()) == 0) {
        return false;
    }

    Element next_value(*parent_.parent());
    if (!next_value.set(element)) {
        return false;
    }

    value_.swap(next_value);
    fmpz_mat_set(coords_.raw(), integral_coords.raw());
    return true;
}

bool OrderElement::set_coordinates(flint::FmpzMatConstRef coordinates) noexcept {
    if (!is_defined() || !fmpz_mat_shape(coordinates, 1, parent_.degree())) {
        return false;
    }

    const flint::FmpqMat* basis = detail::OrderAccess::basis(parent_);
    if (basis == nullptr) {
        return false;
    }

    Element next_value(*parent_.parent());
    // basis_is_identity is the exact fmpq_mat_is_one test: every diagonal
    // entry is 1 with denominator 1 and every other entry 0.  Then the
    // power-basis row coordinates * basis equals `coordinates` itself, so the
    // multiply is skipped and the integral coordinates are the power-basis
    // coefficients.
    if (detail::OrderAccess::basis_is_identity(parent_)) {
        set_element_from_integral_power_row(next_value, coordinates);
    } else {
        flint::FmpqMat power_row(1, parent_.degree());
        fmpq_mat_mul_r_fmpz_mat(power_row.raw(), coordinates.raw(),
                                basis->raw());
        set_element_from_power_row(next_value,
                                   flint::FmpqMatConstRef(power_row));
    }

    value_.swap(next_value);
    fmpz_mat_set(coords_.raw(), coordinates.raw());
    return true;
}

namespace detail {

bool OrderElementAccess::set_element_with_coordinates(
        OrderElement& out,
        const Element& element,
        flint::FmpzMatConstRef coordinates,
        const DiagnosticsContext* diagnostics) noexcept {
    if (!out.is_defined() || out.parent_.parent() == nullptr ||
        !element.has_parent(*out.parent_.parent()) ||
        !fmpz_mat_shape(coordinates, 1, out.parent_.degree())) {
        return false;
    }
#if defined(SILEX_ENABLE_DEBUG_CHECKS) && SILEX_ENABLE_DEBUG_CHECKS
    // Debug-check builds verify the caller's guarantee when the order
    // module's expensive checks are enabled at run time (the check is a full
    // basis multiply), report a violation through the debug-check facade,
    // and reject it.
    if (debug_check_enabled(diagnostics, DiagnosticsModule::order,
                            DebugLevel::expensive)) {
        constexpr const char* kLabel =
                "order_element.set_element_with_coordinates";
        debug_check_about_to_run(diagnostics, DiagnosticsModule::order,
                                 DebugLevel::expensive, __func__, kLabel);
        OrderElement expected(out.parent_);
        if (!expected.set_coordinates(coordinates) ||
            !expected.value_.equal(element)) {
            debug_check_failed(diagnostics, DiagnosticsModule::order,
                               DebugLevel::expensive, __func__, __FILE__,
                               __LINE__, kLabel,
                               "coordinates * basis == element");
            return false;
        }
    }
#else
    (void)diagnostics;
#endif
    if (!out.value_.set(element)) {
        return false;
    }
    fmpz_mat_set(out.coords_.raw(), coordinates.raw());
    return true;
}

}  // namespace detail

bool OrderElement::get_element(Element& out) const noexcept {
    if (!is_defined() || parent_.parent() == nullptr ||
        !out.has_parent(*parent_.parent())) {
        return false;
    }
    return out.set(value_);
}

bool OrderElement::get_coordinates(flint::FmpzMatRef out) const noexcept {
    if (!is_defined() || !fmpz_mat_shape(out, 1, parent_.degree())) {
        return false;
    }
    fmpz_mat_set(out.raw(), coords_.raw());
    return true;
}

std::optional<flint::FmpzMat> OrderElement::coordinates() const noexcept {
    if (!is_defined()) {
        return std::nullopt;
    }
    flint::FmpzMat out(1, parent_.degree());
    if (!get_coordinates(flint::FmpzMatRef(out))) {
        return std::nullopt;
    }
    return out;
}

bool OrderElement::negate(const OrderElement& input) noexcept {
    if (!is_defined() || !input.is_defined() ||
        !parent_.has_same_data(input.parent_)) {
        return false;
    }

    Element next_value(*parent_.parent());
    if (!next_value.negate(input.value_)) {
        return false;
    }
    value_.swap(next_value);
    fmpz_mat_neg(coords_.raw(), input.coords_.raw());
    return true;
}

bool OrderElement::add(const OrderElement& left,
                       const OrderElement& right) noexcept {
    if (!is_defined() || !left.is_defined() || !right.is_defined() ||
        !parent_.has_same_data(left.parent_) ||
        !left.parent_.has_same_data(right.parent_)) {
        return false;
    }

    Element next_value(*parent_.parent());
    flint::FmpzMat next_coords(1, parent_.degree());
    if (!next_value.add(left.value_, right.value_)) {
        return false;
    }
    fmpz_mat_add(next_coords.raw(), left.coords_.raw(), right.coords_.raw());

    value_.swap(next_value);
    fmpz_mat_set(coords_.raw(), next_coords.raw());
    return true;
}

bool OrderElement::subtract(const OrderElement& left,
                            const OrderElement& right) noexcept {
    if (!is_defined() || !left.is_defined() || !right.is_defined() ||
        !parent_.has_same_data(left.parent_) ||
        !left.parent_.has_same_data(right.parent_)) {
        return false;
    }

    Element next_value(*parent_.parent());
    flint::FmpzMat next_coords(1, parent_.degree());
    if (!next_value.subtract(left.value_, right.value_)) {
        return false;
    }
    fmpz_mat_sub(next_coords.raw(), left.coords_.raw(), right.coords_.raw());

    value_.swap(next_value);
    fmpz_mat_set(coords_.raw(), next_coords.raw());
    return true;
}

bool OrderElement::multiply(const OrderElement& left,
                            const OrderElement& right) noexcept {
    if (!is_defined() || !left.is_defined() || !right.is_defined() ||
        !parent_.has_same_data(left.parent_) ||
        !left.parent_.has_same_data(right.parent_)) {
        return false;
    }

    Element product(*parent_.parent());
    if (!product.multiply(left.value_, right.value_)) {
        return false;
    }
    return set_element(product);
}

bool OrderElement::equal(const OrderElement& other) const noexcept {
    return is_defined() && other.is_defined() &&
           parent_.has_same_data(other.parent_) &&
           fmpz_mat_equal(coords_.raw(), other.coords_.raw()) != 0;
}

bool OrderElement::equal_si(slong value) const noexcept {
    return is_defined() && value_.equal_si(value);
}

}  // namespace silex
