#pragma once

#include <silex/flint/fmpz.hpp>

#include <flint/flint.h>

namespace silex {
class ClassGroupContext;
class Order;
}  // namespace silex

namespace silex::detail {

// Exact relative class number h^-(Q(zeta_n)) = h(Q(zeta_n)) / h(Q(zeta_n)^+)
// of the n-th cyclotomic field, an internal diagnostic only: Silex publishes
// no h^- value and no result or certification label depends on it.
//
// The value follows the reference subcyclohminus (pclgp.c:4081, rel_class_num
// at :3903, unit_index at :3888; doc functions/number_fields/subcyclohminus)
// on H = {1}, from the analytic class number formula stated in that doc and in
// Washington, Introduction to Cyclotomic Fields, GTM 83, 1st ed.
// (1982), Theorem 4.17:
//
//   h^- = Q w prod_{chi odd} (-B_{1,chi} / 2),
//
// chi over the odd Dirichlet characters mod f (each taken primitive), with
// B_{1,chi} = (1/f_chi) sum_{a=1}^{f_chi} a chi(a) for the conductor f_chi of
// chi.  f is the conductor of Q(zeta_n) (n/2 when n = 2 mod 4, else n),
// w = #mu(Q(zeta_f)) (2f for odd f, f for 4 | f), and the Hasse unit index Q
// is 1 when f is a prime power and 2 otherwise (Washington, GTM 83,
// Cor. 4.13, 1st ed., applied to the conductor f because Washington's n is
// not 2 mod 4; and that doc, its case "F = Q(zeta_f)").  The product is taken
// over Galois orbits
// {chi^k : gcd(k, ord chi) = 1}, one per imaginary cyclic subfield, as the
// norm N_{Q(zeta_d)/Q}(-B_{1,chi}/2) for d = ord chi, which is the form of the
// doc's formula; the norm is the resultant of Phi_d with
// sum_a a x^{e(a)}, chi(a) = zeta_d^{e(a)}.
//
// Sets `out` to h^- and `unit_index` to Q and returns true for
// 1 <= n <= kCyclotomicRelativeClassNumberMaxConductor (after replacing n by
// its conductor); returns false, leaving both unchanged, for any other n or
// if the product is not a positive integer.  On the degree-one fields
// (n = 1, 2) h^- = 1 and Q = 1.
bool cyclotomic_relative_class_number(flint::Fmpz& out,
                                      slong& unit_index,
                                      ulong n) noexcept;

// Resource bound on the conductor for the diagnostic (not a mathematical
// limit): the cost is linear in phi(f) character evaluations and resultants
// of degree at most phi(f); far beyond the cyclotomic fields whose class
// group Silex computes.
inline constexpr ulong kCyclotomicRelativeClassNumberMaxConductor = 10000;

// The diagnostic check: false only when h^-(Q(zeta_n)) is computed and does
// not divide `class_number`, or the computation fails for an n within the
// resource bound (a non-integral product).  True otherwise, including for
// n beyond the bound (no check is made).  h^- divides h because
// h = h^- h^+ (h^+ = h(Q(zeta_n)^+) divides h; Washington, Theorem 4.14).
bool cyclotomic_relative_class_number_divides(
        ulong n,
        flint::FmpzConstRef class_number) noexcept;

// The check after a class group of a cyclotomic maximal order is published
// (compute_class_unit_transaction): true unless `order` carries
// CyclotomicOrderData{n} (OrderAccess::cyclotomic_order_index) and
// cyclotomic_relative_class_number_divides(n, h) fails for the published
// class number h of `class_group`.  Reads only; changes neither object.
bool cyclotomic_class_number_diagnostic_holds(
        const ClassGroupContext& class_group,
        const Order& order) noexcept;

}  // namespace silex::detail
