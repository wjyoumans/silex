#include <silex/abelian_group.hpp>
#include <silex/flint/fmpq_poly.hpp>
#include <silex/ideal.hpp>
#include <silex/ideal_factorization.hpp>
#include <silex/order_element.hpp>
#include <silex/relation.hpp>

#include "order_element/order_element_internal.hpp"
#include "relation/relation_internal.hpp"
#include "test_hook_access.hpp"
#include "test_support.hpp"

#include <flint/fmpq.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>

#include <cassert>
#include <cstddef>
#include <utility>
#include <vector>

namespace {
namespace sflint = silex::flint;
using RelationAccess = silex::detail::RelationAccess;

// Setting a relation from a caller-supplied norm or row is internal; the
// public Relation only factors generators itself.  A requires-expression
// reports false for a private or absent member.
template <typename R>
constexpr bool has_public_relation_set_generator_with_norm =
        requires(R& relation,
                 const silex::Element& generator,
                 const sflint::Fmpq& norm) {
            relation.set_generator_with_norm(generator,
                                             sflint::FmpqConstRef(norm));
        };

template <typename R>
constexpr bool has_public_relation_set_generator =
        requires(R& relation, const silex::Element& generator) {
            relation.set_generator(generator);
        };

static_assert(has_public_relation_set_generator<silex::Relation>);
static_assert(!has_public_relation_set_generator_with_norm<silex::Relation>);

void poly_x(sflint::FmpqPoly& polynomial) noexcept {
    sflint::fmpq_poly_zero(polynomial);
    sflint::fmpq_poly_set_coeff_si(polynomial, 1, 1);
}

void poly_x3_minus(sflint::FmpqPoly& polynomial, slong value) noexcept {
    sflint::fmpq_poly_zero(polynomial);
    sflint::fmpq_poly_set_coeff_si(polynomial, 3, 1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 0, -value);
}

silex::NumberField degree_one_field() noexcept {
    sflint::FmpqPoly polynomial;
    poly_x(polynomial);

    return silex::test::field_by_polynomial(
        sflint::FmpqPolyConstRef(polynomial));
}

silex::NumberField quadratic_field(slong radicand) noexcept {
    return silex::test::quadratic_field(radicand);
}

silex::NumberField cubic_field() noexcept {
    sflint::FmpqPoly polynomial;
    poly_x3_minus(polynomial, 2);

    return silex::test::field_by_polynomial(
        sflint::FmpqPolyConstRef(polynomial));
}

bool set_fmpz_si(sflint::Fmpz& out, slong value) noexcept {
    sflint::fmpz_set_si(sflint::FmpzRef(out), value);
    return true;
}

bool set_rational(silex::Element& element,
                  slong numerator,
                  ulong denominator) noexcept {
    sflint::FmpqPoly polynomial;
    sflint::Fmpq coefficient;
    sflint::fmpq_set_si(coefficient, numerator, denominator);
    sflint::fmpq_poly_set_coeff_fmpq(polynomial, 0, coefficient);
    return element.set_fmpq_poly(sflint::FmpqPolyConstRef(polynomial));
}

bool set_linear_rational(silex::Element& element,
                         slong constant_num,
                         ulong constant_den,
                         slong linear_num,
                         ulong linear_den) noexcept {
    sflint::FmpqPoly polynomial;
    sflint::Fmpq coefficient;
    sflint::fmpq_set_si(coefficient, constant_num, constant_den);
    sflint::fmpq_poly_set_coeff_fmpq(polynomial, 0, coefficient);
    sflint::fmpq_set_si(coefficient, linear_num, linear_den);
    sflint::fmpq_poly_set_coeff_fmpq(polynomial, 1, coefficient);
    return element.set_fmpq_poly(sflint::FmpqPolyConstRef(polynomial));
}

bool mat_entry_is_si(const sflint::FmpzMat& matrix,
                     slong row,
                     slong col,
                     slong value) noexcept {
    return sflint::fmpz_equal_si(
            sflint::fmpz_mat_entry(matrix, row, col), value);
}

bool relation_row_is_si(const silex::Relation& relation,
                        slong index,
                        slong value) noexcept {
    sflint::FmpzMat row(1, relation.length());
    return relation.exponents(sflint::FmpzMatRef(row)) &&
           mat_entry_is_si(row, 0, index, value);
}

bool relation_row_equals(const silex::Relation& relation,
                         const slong* expected,
                         slong length) noexcept {
    if (relation.length() != length) {
        return false;
    }
    sflint::FmpzMat row(1, length);
    if (!relation.exponents(sflint::FmpzMatRef(row))) {
        return false;
    }
    for (slong i = 0; i < length; ++i) {
        if (!mat_entry_is_si(row, 0, i, expected[i])) {
            return false;
        }
    }
    return true;
}

bool set_generator_from_order_coordinates(silex::Element& out,
                                          const silex::Order& order,
                                          slong c0,
                                          slong c1) noexcept {
    sflint::FmpzMat coordinates(1, 2);
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates, 0, 0), c0);
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates, 0, 1), c1);

    silex::OrderElement order_element(order);
    return order_element.set_coordinates(sflint::FmpzMatConstRef(coordinates)) &&
           order_element.get_element(out);
}

bool set_element_from_order_coordinates(silex::Element& out,
                                        const silex::Order& order,
                                        const sflint::FmpzMat& coordinates)
        noexcept {
    silex::OrderElement order_element(order);
    return order_element.set_coordinates(
                   sflint::FmpzMatConstRef(coordinates)) &&
           order_element.get_element(out);
}

int test_degree_one_relation() {
    silex::NumberField field = degree_one_field();
    silex::Order order = silex::test::equation_order(field);

    silex::FactorBase base(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(base.build(sflint::FmpzConstRef(bound)));
    assert(base.length() == 1);

    silex::Relation relation(base);
    silex::Relation copy(base);
    silex::Relation other(base);
    silex::Element alpha(field);
    silex::Element generator(field);
    sflint::FmpzMat row(1, 1);

    assert(relation.is_defined());
    assert(!relation.is_set());
    assert(!relation.exponents(sflint::FmpzMatRef(row)));

    assert(alpha.set_si(1));
    assert(relation.set_generator(alpha));
    assert(relation.exponents(sflint::FmpzMatRef(row)));
    assert(mat_entry_is_si(row, 0, 0, 0));
    assert(relation.generator(generator));
    assert(generator.equal_si(1));

    assert(alpha.set_si(2));
    assert(relation.set_generator(alpha));
    assert(relation_row_is_si(relation, 0, 1));
    {
        const sflint::FmpzMatConstRef row_view = relation.exponents_ref();
        assert(sflint::fmpz_mat_nrows(row_view) == 1);
        assert(sflint::fmpz_mat_ncols(row_view) == 1);
        assert(sflint::fmpz_equal_si(
                sflint::fmpz_mat_entry(row_view, 0, 0), 1));
    }

    assert(copy.set(relation));
    assert(relation_row_is_si(copy, 0, 1));
    assert(copy.generator(generator));
    assert(generator.equal_si(2));

    assert(alpha.set_si(4));
    assert(relation.set_generator(alpha));
    assert(relation_row_is_si(relation, 0, 2));

    assert(set_rational(alpha, 1, 2));
    assert(relation.set_generator(alpha));
    assert(relation_row_is_si(relation, 0, -1));

    swap(relation, other);
    assert(!relation.is_set());
    assert(other.is_set());
    assert(relation_row_is_si(other, 0, -1));

    return 0;
}

int test_failure_preserves_relation() {
    silex::NumberField field = degree_one_field();
    silex::Order order = silex::test::equation_order(field);

    silex::FactorBase base(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(base.build(sflint::FmpzConstRef(bound)));

    silex::Relation relation(base);
    silex::Element alpha(field);
    silex::Element generator(field);

    assert(alpha.set_si(2));
    assert(relation.set_generator(alpha));
    assert(relation_row_is_si(relation, 0, 1));

    assert(alpha.set_si(3));
    assert(!relation.set_generator(alpha));
    assert(relation_row_is_si(relation, 0, 1));
    assert(relation.generator(generator));
    assert(generator.equal_si(2));

    assert(set_rational(alpha, 3, 2));
    assert(!relation.set_generator(alpha));
    assert(relation_row_is_si(relation, 0, 1));

    assert(alpha.set_si(0));
    assert(!relation.set_generator(alpha));
    assert(relation_row_is_si(relation, 0, 1));

    assert(set_rational(alpha, 1, 2));
    assert(relation.set_generator(alpha));
    assert(relation_row_is_si(relation, 0, -1));

    assert(set_rational(alpha, 3, 2));
    assert(!relation.set_generator(alpha));
    assert(relation_row_is_si(relation, 0, -1));

    return 0;
}

int test_known_row_reuses_defined_relation() {
    silex::NumberField field = degree_one_field();
    silex::Order order = silex::test::equation_order(field);

    silex::FactorBase base(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(base.build(sflint::FmpzConstRef(bound)));

    silex::Relation relation(base);
    silex::Element alpha(field);
    silex::Element generator(field);
    sflint::FmpzMat row(1, 1);

    assert(alpha.set_si(2));
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(row, 0, 0), 1);
    assert(RelationAccess::set_relation_from_known_row(
            relation, base, alpha, sflint::FmpzMatConstRef(row)));
    assert(relation.generator(generator));
    assert(generator.equal_si(2));
    assert(relation_row_is_si(relation, 0, 1));

    assert(alpha.set_si(4));
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(row, 0, 0), 2);
    assert(RelationAccess::set_relation_from_known_row(
            relation, base, alpha, sflint::FmpzMatConstRef(row)));
    assert(relation.generator(generator));
    assert(generator.equal_si(4));
    assert(relation_row_is_si(relation, 0, 2));

    return 0;
}

int test_set_generator_with_norm() {
    silex::NumberField field = degree_one_field();
    silex::Order order = silex::test::equation_order(field);

    silex::FactorBase base(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(base.build(sflint::FmpzConstRef(bound)));
    assert(base.length() == 1);

    silex::Relation relation(base);
    silex::Element alpha(field);
    sflint::Fmpq norm;

    assert(alpha.set_si(4));
    assert(alpha.norm(sflint::FmpqRef(norm)));
    assert(RelationAccess::set_generator_with_norm(
            relation, alpha, sflint::FmpqConstRef(norm)));
    assert(relation_row_is_si(relation, 0, 2));

    assert(alpha.set_si(3));
    assert(alpha.norm(sflint::FmpqRef(norm)));
    assert(!RelationAccess::set_generator_with_norm(
            relation, alpha, sflint::FmpqConstRef(norm)));
    assert(relation_row_is_si(relation, 0, 2));

    return 0;
}

int test_set_generator_with_integral_coordinates_and_norm() {
    silex::NumberField field = quadratic_field(2);
    silex::Order order = silex::test::equation_order(field);
    assert(order.is_maximal());
    assert(order.is_equation_order());

    silex::FactorBase base(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(base.build(sflint::FmpzConstRef(bound)));
    assert(base.length() == 1);

    silex::Relation normal(base);
    silex::Relation coordinate_relation(base);
    silex::Relation polynomial_relation(base);
    silex::Element alpha(field);
    sflint::Fmpq norm;
    sflint::FmpzPoly coordinate_polynomial;
    sflint::FmpzMat coordinates(1, 2);
    sflint::FmpzMat normal_row(1, base.length());
    sflint::FmpzMat coordinate_row(1, base.length());
    sflint::FmpzMat polynomial_row(1, base.length());

    sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates, 0, 0), 2);
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates, 0, 1), 0);
    assert(set_element_from_order_coordinates(alpha, order, coordinates));
    assert(alpha.norm(sflint::FmpqRef(norm)));
    assert(RelationAccess::set_generator_with_norm(
            normal, alpha, sflint::FmpqConstRef(norm)));
    assert(RelationAccess::set_relation_from_integral_coordinates_and_norm(
            coordinate_relation, alpha,
            sflint::FmpzMatConstRef(coordinates),
            sflint::FmpqConstRef(norm)));
    sflint::fmpz_poly_set_coeff_si(coordinate_polynomial, 0, 2);
    assert(RelationAccess::set_relation_from_integral_coordinates_and_norm(
            polynomial_relation, alpha,
            sflint::FmpzMatConstRef(coordinates),
            sflint::FmpqConstRef(norm), &coordinate_polynomial));
    assert(normal.exponents(sflint::FmpzMatRef(normal_row)));
    assert(coordinate_relation.exponents(
            sflint::FmpzMatRef(coordinate_row)));
    assert(polynomial_relation.exponents(
            sflint::FmpzMatRef(polynomial_row)));
    assert(sflint::fmpz_mat_equal(
            sflint::FmpzMatConstRef(normal_row),
            sflint::FmpzMatConstRef(coordinate_row)));
    assert(sflint::fmpz_mat_equal(
            sflint::FmpzMatConstRef(normal_row),
            sflint::FmpzMatConstRef(polynomial_row)));
    assert(relation_row_is_si(coordinate_relation, 0, 2));

    sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates, 0, 0), 3);
    assert(set_element_from_order_coordinates(alpha, order, coordinates));
    assert(alpha.norm(sflint::FmpqRef(norm)));
    assert(!RelationAccess::set_relation_from_integral_coordinates_and_norm(
            coordinate_relation, alpha,
            sflint::FmpzMatConstRef(coordinates),
            sflint::FmpqConstRef(norm)));
    assert(relation_row_is_si(coordinate_relation, 0, 2));

    sflint::FmpzMat bad_coordinates(2, 2);
    assert(!RelationAccess::set_relation_from_integral_coordinates_and_norm(
            coordinate_relation, alpha,
            sflint::FmpzMatConstRef(bad_coordinates),
            sflint::FmpqConstRef(norm)));
    assert(relation_row_is_si(coordinate_relation, 0, 2));

    return 0;
}

// On the non-equation maximal order of Q(sqrt(-47)) the residue screen does
// not handle the integral element, so the exact-norm entry point reaches the
// principal-ideal fallback (set_principal_ideal_known_norm).  Its exponent
// row must equal that of set_generator, which uses set_principal.
int test_integral_coordinates_and_norm_ideal_fallback() {
    silex::NumberField field = quadratic_field(-47);
    silex::Order equation = silex::test::equation_order(field);
    silex::Order maximal(field);
    assert(maximal.maximal_order(equation));
    assert(maximal.is_maximal());
    assert(!maximal.is_equation_order());

    silex::FactorBase base(maximal);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 3));
    assert(base.build(sflint::FmpzConstRef(bound)));
    assert(base.length() == 4);

    const slong cases[][2] = {{1, -1}, {2, 1}};
    for (const auto& c : cases) {
        sflint::FmpzMat coordinates(1, 2);
        sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates, 0, 0), c[0]);
        sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates, 0, 1), c[1]);
        silex::Element alpha(field);
        sflint::Fmpq norm;
        assert(set_element_from_order_coordinates(alpha, maximal,
                                                  coordinates));
        assert(alpha.norm(sflint::FmpqRef(norm)));

        silex::Relation expected(base);
        silex::Relation actual(base);
        sflint::FmpzMat expected_row(1, base.length());
        sflint::FmpzMat actual_row(1, base.length());
        assert(expected.set_generator(alpha));
        assert(RelationAccess::set_relation_from_integral_coordinates_and_norm(
                actual, alpha, sflint::FmpzMatConstRef(coordinates),
                sflint::FmpqConstRef(norm)));
        assert(expected.exponents(sflint::FmpzMatRef(expected_row)));
        assert(actual.exponents(sflint::FmpzMatRef(actual_row)));
        assert(sflint::fmpz_mat_equal(
                sflint::FmpzMatConstRef(expected_row),
                sflint::FmpzMatConstRef(actual_row)));
    }
    return 0;
}

int test_quadratic_relation() {
    silex::NumberField field = quadratic_field(2);
    silex::Order order = silex::test::equation_order(field);
    assert(order.is_maximal());

    silex::FactorBase base(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(base.build(sflint::FmpzConstRef(bound)));
    assert(base.length() == 1);

    silex::Relation relation(base);
    silex::Element alpha(field);

    assert(alpha.set_si(2));
    assert(relation.set_generator(alpha));
    assert(relation_row_is_si(relation, 0, 2));

    assert(set_rational(alpha, 1, 2));
    assert(relation.set_generator(alpha));
    assert(relation_row_is_si(relation, 0, -2));

    return 0;
}

int test_repeated_residue_valuation_relation() {
    {
        silex::NumberField field = degree_one_field();
        silex::Order order = silex::test::equation_order(field);

        silex::FactorBase base(order);
        sflint::Fmpz bound;
        assert(set_fmpz_si(bound, 2));
        assert(base.build(sflint::FmpzConstRef(bound)));
        assert(base.length() == 1);

        silex::Relation relation(base);
        silex::Element alpha(field);

        assert(alpha.set_si(8));
        assert(relation.set_generator(alpha));
        assert(relation_row_is_si(relation, 0, 3));
    }

    {
        silex::NumberField field = quadratic_field(2);
        silex::Order order = silex::test::equation_order(field);
        assert(order.is_maximal());

        silex::FactorBase base(order);
        sflint::Fmpz bound;
        assert(set_fmpz_si(bound, 2));
        assert(base.build(sflint::FmpzConstRef(bound)));
        assert(base.length() == 1);

        silex::Relation relation(base);
        silex::Element alpha(field);

        assert(alpha.set_si(2));
        assert(relation.set_generator(alpha));
        assert(relation_row_is_si(relation, 0, 2));
    }

    return 0;
}

int test_nonintegral_equation_relation_denominator_split() {
    silex::NumberField field = quadratic_field(2);
    silex::Order order = silex::test::equation_order(field);
    assert(order.is_maximal());
    assert(order.is_equation_order());

    silex::FactorBase base(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(base.build(sflint::FmpzConstRef(bound)));
    assert(base.length() == 1);

    silex::Relation relation(base);
    silex::Element alpha(field);

    assert(set_linear_rational(alpha, 1, 2, 1, 2));
    assert(relation.set_generator(alpha));
    assert(relation_row_is_si(relation, 0, -2));

    assert(set_rational(alpha, 1, 3));
    assert(!relation.set_generator(alpha));
    assert(relation_row_is_si(relation, 0, -2));

    return 0;
}

// In Q(2^(1/3)) with the maximal equation order Z[x], 5 = P Q with
// N(P) = 5 and N(Q) = 25, so a norm bound of 5 gives an incomplete block
// {P} over 5.  The element 1/(2 + x) = (4 - 2x + x^2)/10 has
// (1/(2 + x)) = P2^-1 P^-1, which is smooth, although its numerator
// 4 - 2x + x^2 generates P2^2 Q and is not.  The element (3 - x)/5 has
// ((3 - x)/5) = P^2 / (P Q) = P Q^-1, which is not smooth.
int test_nonintegral_relation_incomplete_denominator_block() {
    silex::NumberField field = cubic_field();
    silex::Order equation = silex::test::equation_order(field);
    silex::Order order(field);
    assert(order.maximal_order(equation));
    assert(order.is_maximal());
    assert(order.is_equation_order());

    silex::FactorBase base(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 5));
    assert(base.build_prime_ideal_norm_bounded(sflint::FmpzConstRef(bound)));
    assert(base.length() == 3);

    silex::Relation beta_relation(base);
    silex::Element beta(field);
    assert(set_linear_rational(beta, 2, 1, 1, 1));
    assert(beta_relation.set_generator(beta));

    silex::Relation relation(base);
    silex::Element alpha(field);
    {
        sflint::FmpqPoly polynomial;
        sflint::Fmpq coefficient;
        sflint::fmpq_set_si(coefficient, 2, 5);
        sflint::fmpq_poly_set_coeff_fmpq(polynomial, 0, coefficient);
        sflint::fmpq_set_si(coefficient, -1, 5);
        sflint::fmpq_poly_set_coeff_fmpq(polynomial, 1, coefficient);
        sflint::fmpq_set_si(coefficient, 1, 10);
        sflint::fmpq_poly_set_coeff_fmpq(polynomial, 2, coefficient);
        assert(alpha.set_fmpq_poly(sflint::FmpqPolyConstRef(polynomial)));
    }
    assert(relation.set_generator(alpha));

    sflint::FmpzMat beta_row(1, base.length());
    sflint::FmpzMat alpha_row(1, base.length());
    assert(beta_relation.exponents(sflint::FmpzMatRef(beta_row)));
    assert(relation.exponents(sflint::FmpzMatRef(alpha_row)));
    slong beta_row_sum = 0;
    for (slong i = 0; i < base.length(); ++i) {
        slong beta_entry = 0;
        while (!mat_entry_is_si(beta_row, 0, i, beta_entry)) {
            assert(beta_entry < 8);
            ++beta_entry;
        }
        assert(mat_entry_is_si(alpha_row, 0, i, -beta_entry));
        beta_row_sum += beta_entry;
    }
    assert(beta_row_sum == 2);

    assert(set_linear_rational(alpha, 3, 5, -1, 5));
    assert(!relation.set_generator(alpha));
    sflint::FmpzMat unchanged_row(1, base.length());
    assert(relation.exponents(sflint::FmpzMatRef(unchanged_row)));
    assert(sflint::fmpz_mat_equal(sflint::FmpzMatConstRef(unchanged_row),
                                  sflint::FmpzMatConstRef(alpha_row)));

    return 0;
}

int test_half_integral_quadratic_relation_fallback() {
    {
        silex::NumberField field = quadratic_field(-47);
        silex::Order equation = silex::test::equation_order(field);
        silex::Order maximal(field);
        assert(maximal.maximal_order(equation));
        assert(maximal.is_maximal());
        assert(!maximal.is_equation_order());

        silex::FactorBase base(maximal);
        sflint::Fmpz bound;
        assert(set_fmpz_si(bound, 3));
        assert(base.build(sflint::FmpzConstRef(bound)));
        assert(base.length() == 4);

        silex::Relation relation(base);
        silex::Element alpha(field);

        const slong row0[] = {0, 2, 0, 1};
        assert(set_generator_from_order_coordinates(alpha, maximal, 1, -1));
        assert(relation.set_generator(alpha));
        assert(relation_row_equals(relation, row0, 4));

        const slong row1[] = {1, 0, 0, 2};
        assert(set_generator_from_order_coordinates(alpha, maximal, 2, 1));
        assert(relation.set_generator(alpha));
        assert(relation_row_equals(relation, row1, 4));
    }

    {
        silex::NumberField field = quadratic_field(5);
        silex::Order equation = silex::test::equation_order(field);
        silex::Order maximal(field);
        assert(maximal.maximal_order(equation));
        assert(maximal.is_maximal());
        assert(!maximal.is_equation_order());

        silex::FactorBase base(maximal);
        sflint::Fmpz bound;
        assert(set_fmpz_si(bound, 2));
        assert(base.build(sflint::FmpzConstRef(bound)));
        assert(base.length() == 1);

        silex::Relation relation(base);
        silex::Element alpha(field);

        const slong row0[] = {2};
        assert(set_generator_from_order_coordinates(alpha, maximal, 4, 4));
        assert(relation.set_generator(alpha));
        assert(relation_row_equals(relation, row0, 1));

        const slong row1[] = {1};
        assert(set_generator_from_order_coordinates(alpha, maximal, 4, -2));
        assert(relation.set_generator(alpha));
        assert(relation_row_equals(relation, row1, 1));
    }

    return 0;
}

int test_generic_cubic_relation() {
    silex::NumberField field = cubic_field();
    silex::Order equation = silex::test::equation_order(field);

    silex::Order maximal(field);
    assert(maximal.maximal_order(equation));

    silex::FactorBase base(maximal);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 5));
    assert(base.build(sflint::FmpzConstRef(bound)));

    silex::Relation relation(base);
    silex::Element alpha(field);
    assert(alpha.set_si(2));
    assert(relation.set_generator(alpha));

    sflint::FmpzMat row(1, base.length());
    assert(relation.exponents(sflint::FmpzMatRef(row)));

    silex::PrimeIdeal prime(maximal);
    sflint::Fmpz p;
    for (slong i = 0; i < base.length(); ++i) {
        assert(base.prime(prime, i));
        assert(prime.rational_prime(sflint::FmpzRef(p)));
        const slong expected = sflint::fmpz_equal_si(p, 2)
                                     ? prime.ramification_index()
                                     : 0;
        assert(mat_entry_is_si(row, 0, i, expected));
    }

    return 0;
}

silex::NumberField field_from_coefficients(const slong* coefficients,
                                           slong length) noexcept {
    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_zero(polynomial);
    for (slong i = 0; i < length; ++i) {
        sflint::fmpq_poly_set_coeff_si(polynomial, i, coefficients[i]);
    }
    return silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(polynomial));
}

struct ScreenFallbackCounts {
    slong screened_smooth = 0;
    slong screened_nonunit = 0;
    slong screened_nonsmooth = 0;
    slong screened_non_theta_integral = 0;
    slong screened_index_smooth = 0;
    slong fallback_index_smooth = 0;
    // Elements whose norm is smooth over the base's rational primes but
    // which are non-smooth, split by whether the norm meets the index prime.
    slong uncovered_nonsmooth = 0;
    slong uncovered_nonsmooth_handled = 0;
    // Elements accepted as alpha / g with g > 1 because the base omits the
    // conjugate of a split prime dividing alpha.
    slong split_conjugate_divided = 0;
    slong split_conjugate_divided_deferred = 0;
};

// On a quadratic base that keeps one prime P of each split p, the internal
// relation-search entry points (the generator with its coordinates,
// set_generator_with_norm, and the deferred row given a divisor) accept an
// element divisible by the omitted conjugate P' as alpha / g, with g a
// product of such p^v_P'(alpha), since pO = P P'.  Check that:
// - an element smooth over the base is accepted unchanged (g = 1);
// - off the index prime, an element whose norm is smooth over the base's
//   rational primes is accepted, and no other element is;
// - the stored generator is alpha / g for a positive integer g, and the
//   stored row is the exact factorization of its fractional principal
//   ideal over the base;
// - all three entry points store the same generator and row.
void check_split_conjugate_relation(ScreenFallbackCounts& counts,
                                    const silex::Order& order,
                                    const silex::FactorBase& base,
                                    const silex::Element& alpha,
                                    const sflint::FmpzMat& coordinates,
                                    const sflint::Fmpq& norm,
                                    bool expected_smooth,
                                    bool norm_smooth_over_blocks,
                                    bool norm_meets_index) noexcept {
    silex::NumberField field(*order.parent());
    silex::Relation known(base);
    const bool accepted =
            RelationAccess::set_relation_from_integral_coordinates_and_norm(
                    known, alpha, sflint::FmpzMatConstRef(coordinates),
                    sflint::FmpqConstRef(norm));
    silex::Relation with_norm(base);
    assert(RelationAccess::set_generator_with_norm(
                   with_norm, alpha, sflint::FmpqConstRef(norm)) ==
           accepted);
    if (expected_smooth) {
        assert(accepted);
    }
    if (norm_smooth_over_blocks && !norm_meets_index) {
        assert(accepted);
    }
    if (!norm_smooth_over_blocks) {
        assert(!accepted);
    }

    silex::Relation deferred(base);
    bool handled = false;
    bool smooth = false;
    sflint::Fmpz divisor;
    assert(RelationAccess::factor_relation_row_from_integral_coordinates_and_norm(
            deferred, handled, smooth, sflint::FmpzMatConstRef(coordinates),
            sflint::FmpqConstRef(norm), nullptr, nullptr, &divisor));
    if (handled) {
        assert(smooth == accepted);
    }
    if (!accepted) {
        return;
    }

    silex::Element generator(field);
    sflint::FmpzMat row(1, base.length());
    assert(known.generator(generator));
    assert(known.exponents(sflint::FmpzMatRef(row)));

    // alpha / generator is a positive rational integer g.
    silex::Element inverse(field);
    silex::Element quotient(field);
    sflint::FmpqPoly quotient_polynomial;
    assert(inverse.invert(generator));
    assert(quotient.multiply(alpha, inverse));
    assert(quotient.get_fmpq_poly(sflint::FmpqPolyRef(quotient_polynomial)));
    assert(::fmpq_poly_length(quotient_polynomial.raw()) == 1);
    assert(::fmpz_is_one(fmpq_poly_denref(quotient_polynomial.raw())) != 0);
    const fmpz* g = fmpq_poly_numref(quotient_polynomial.raw());
    assert(::fmpz_sgn(g) > 0);
    if (expected_smooth) {
        assert(::fmpz_is_one(g) != 0);
    } else {
        assert(::fmpz_is_one(g) == 0);
        ++counts.split_conjugate_divided;
    }

    // (generator) = prod P^row exactly, as a fractional ideal.
    silex::FractionalIdeal principal(order);
    sflint::FmpzMat exact(1, base.length());
    assert(principal.set_principal(generator));
    assert(silex::ideal_factor_over_base(sflint::FmpzMatRef(exact), principal,
                                         base));
    assert(sflint::fmpz_mat_equal(sflint::FmpzMatConstRef(exact),
                                  sflint::FmpzMatConstRef(row)));

    silex::Element other(field);
    sflint::FmpzMat other_row(1, base.length());
    assert(with_norm.generator(other));
    assert(other.equal(generator));
    assert(with_norm.exponents(sflint::FmpzMatRef(other_row)));
    assert(sflint::fmpz_mat_equal(sflint::FmpzMatConstRef(other_row),
                                  sflint::FmpzMatConstRef(row)));
    if (handled) {
        // One screen: the divisor comes back with the pending row and the
        // commit divides the generator by it.
        assert(sflint::fmpz_equal(sflint::FmpzConstRef(divisor),
                                  sflint::FmpzConstRef(g)));
        assert(sflint::fmpz_mat_equal(
                RelationAccess::pending_relation_exponents_ref(deferred),
                sflint::FmpzMatConstRef(row)));
        assert(RelationAccess::commit_relation_generator_from_integral_coordinates(
                deferred, sflint::FmpzMatConstRef(coordinates), nullptr,
                &divisor));
        assert(deferred.generator(other));
        assert(other.equal(generator));
        assert(deferred.exponents(sflint::FmpzMatRef(other_row)));
        assert(sflint::fmpz_mat_equal(sflint::FmpzMatConstRef(other_row),
                                      sflint::FmpzMatConstRef(row)));
        if (!expected_smooth) {
            ++counts.split_conjugate_divided_deferred;
        }
    }
}

// Every element with order coordinates in [-range, range]^n is factored
// three ways: through the integral-coordinate screen (with its handled flag),
// through Relation::set_generator, the coordinate entry point and the
// generator-with-coordinates entry point, and by the
// exact principal-ideal factorization the screen falls back to.  All rows
// must agree, and the screen's row with the last valuation over each prime
// deduced from the norm must equal its row with every valuation computed.
// `index_prime` divides [O : Z[theta]].
void check_screen_matches_ideal_fallback(ScreenFallbackCounts& counts,
                                         const silex::Order& order,
                                         slong bound_value,
                                         slong range,
                                         slong index_prime,
                                         bool norm_bounded = false,
                                         bool retain_one_split = false) noexcept {
    assert(order.is_maximal());
    // The retained-split base also runs on equation orders, the form of the
    // production imaginary quadratic fields (x^2 - x + c).
    assert(retain_one_split || !order.is_equation_order());
    silex::NumberField field(*order.parent());
    const slong n = order.degree();

    silex::FactorBase base(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, bound_value));
    if (retain_one_split) {
        assert(silex::detail::TestHookAccess::
                       build_maximal_imaginary_quadratic(
                               base, sflint::FmpzConstRef(bound)));
    } else if (norm_bounded) {
        assert(base.build_prime_ideal_norm_bounded(
                sflint::FmpzConstRef(bound)));
    } else {
        assert(base.build(sflint::FmpzConstRef(bound)));
    }

    sflint::FmpzMat coordinates(1, n);
    sflint::FmpzMat expected(1, base.length());
    sflint::FmpzMat actual(1, base.length());
    sflint::Fmpq norm;
    sflint::FmpqPoly theta_polynomial;
    silex::Element alpha(field);
    std::vector<slong> digits(static_cast<std::size_t>(n), -range);
    for (;;) {
        bool nonzero = false;
        for (slong j = 0; j < n; ++j) {
            sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates, 0, j),
                                digits[static_cast<std::size_t>(j)]);
            nonzero = nonzero || digits[static_cast<std::size_t>(j)] != 0;
        }
        if (nonzero) {
            silex::OrderElement integral_alpha(order);
            silex::Ideal principal(order);
            assert(integral_alpha.set_coordinates(
                    sflint::FmpzMatConstRef(coordinates)));
            assert(integral_alpha.get_element(alpha));
            assert(alpha.norm(sflint::FmpqRef(norm)));
            assert(principal.set_principal(integral_alpha));
            const bool expected_smooth = silex::ideal_factor_over_base(
                    sflint::FmpzMatRef(expected), principal, base);

            silex::Relation screened(base);
            bool handled = false;
            bool smooth = false;
            assert(RelationAccess::
                           factor_relation_row_from_integral_coordinates_and_norm(
                                   screened, handled, smooth,
                                   sflint::FmpzMatConstRef(coordinates),
                                   sflint::FmpqConstRef(norm)));
            sflint::FmpzMat computed(1, base.length());
            bool computed_handled = false;
            bool computed_smooth = false;
            assert(silex::detail::TestHookAccess::residue_screen_row(
                    sflint::FmpzMatRef(computed), computed_handled,
                    computed_smooth, base,
                    sflint::FmpzMatConstRef(coordinates),
                    sflint::FmpqConstRef(norm), false, nullptr));
            assert(computed_handled == handled);
            assert(computed_smooth == smooth);
            const bool norm_meets_index =
                    ::fmpz_fdiv_ui(fmpq_numref(norm.raw()),
                                   static_cast<ulong>(index_prime)) == 0;
            if (handled) {
                assert(smooth == expected_smooth);
                if (smooth) {
                    assert(sflint::fmpz_mat_equal(
                            RelationAccess::pending_relation_exponents_ref(
                                    screened),
                            sflint::FmpzMatConstRef(expected)));
                    assert(sflint::fmpz_mat_equal(
                            sflint::FmpzMatConstRef(computed),
                            sflint::FmpzMatConstRef(expected)));
                    ++counts.screened_smooth;
                    if (norm_meets_index) {
                        ++counts.screened_index_smooth;
                    }
                    if (::fmpz_mat_is_zero(expected.raw()) == 0) {
                        ++counts.screened_nonunit;
                    }
                    assert(alpha.get_fmpq_poly(
                            sflint::FmpqPolyRef(theta_polynomial)));
                    if (::fmpz_is_one(fmpq_poly_denref(
                                theta_polynomial.raw())) == 0) {
                        ++counts.screened_non_theta_integral;
                    }
                } else {
                    ++counts.screened_nonsmooth;
                }
            } else if (expected_smooth && norm_meets_index) {
                ++counts.fallback_index_smooth;
            }
            bool norm_smooth_over_blocks = expected_smooth;
            if ((norm_bounded || retain_one_split) && !expected_smooth) {
                sflint::Fmpz rest;
                sflint::Fmpz block_prime;
                sflint::fmpz_abs(
                        sflint::FmpzRef(rest),
                        sflint::fmpq_num_ref(sflint::FmpqConstRef(norm)));
                for (slong block = 0;
                     block < base.rational_prime_block_count(); ++block) {
                    slong length = 0;
                    assert(base.rational_prime_block_data(
                            sflint::FmpzRef(block_prime), length, block));
                    while (sflint::fmpz_divisible(
                            sflint::FmpzConstRef(rest),
                            sflint::FmpzConstRef(block_prime))) {
                        sflint::fmpz_divexact(
                                sflint::FmpzRef(rest),
                                sflint::FmpzConstRef(rest),
                                sflint::FmpzConstRef(block_prime));
                    }
                }
                norm_smooth_over_blocks =
                        sflint::fmpz_is_one(sflint::FmpzConstRef(rest));
                if (sflint::fmpz_is_one(sflint::FmpzConstRef(rest))) {
                    ++counts.uncovered_nonsmooth;
                    if (handled) {
                        ++counts.uncovered_nonsmooth_handled;
                    }
                    // Without the index prime in the norm the screen
                    // decides it (index-prime blocks are not decided).
                    assert(handled || norm_meets_index);
                }
            }

            silex::Relation coordinate_relation(base);
            assert(RelationAccess::set_relation_from_integral_coordinates_and_norm(
                           coordinate_relation,
                           sflint::FmpzMatConstRef(coordinates),
                           sflint::FmpqConstRef(norm), nullptr) ==
                   expected_smooth);
            silex::Relation generator_relation(base);
            assert(generator_relation.set_generator(alpha) ==
                   expected_smooth);
            // The generator together with its coordinates: the screen
            // reuses alpha instead of converting the coordinates again.
            silex::Relation known_relation(base);
            const bool known_set =
                    RelationAccess::set_relation_from_integral_coordinates_and_norm(
                            known_relation, alpha,
                            sflint::FmpzMatConstRef(coordinates),
                            sflint::FmpqConstRef(norm));
            if (retain_one_split) {
                // This entry point also accepts alpha / g for the omitted
                // split conjugates; the public set_generator above does not.
                assert(known_set || !expected_smooth);
                check_split_conjugate_relation(
                        counts, order, base, alpha, coordinates, norm,
                        expected_smooth, norm_smooth_over_blocks,
                        norm_meets_index);
            } else {
                assert(known_set == expected_smooth);
            }
            if (expected_smooth) {
                assert(coordinate_relation.exponents(
                        sflint::FmpzMatRef(actual)));
                assert(sflint::fmpz_mat_equal(
                        sflint::FmpzMatConstRef(actual),
                        sflint::FmpzMatConstRef(expected)));
                assert(generator_relation.exponents(
                        sflint::FmpzMatRef(actual)));
                assert(sflint::fmpz_mat_equal(
                        sflint::FmpzMatConstRef(actual),
                        sflint::FmpzMatConstRef(expected)));
                assert(known_relation.exponents(sflint::FmpzMatRef(actual)));
                assert(sflint::fmpz_mat_equal(
                        sflint::FmpzMatConstRef(actual),
                        sflint::FmpzMatConstRef(expected)));
            }
        }

        slong j = 0;
        while (j < n && digits[static_cast<std::size_t>(j)] == range) {
            digits[static_cast<std::size_t>(j)] = -range;
            ++j;
        }
        if (j == n) {
            break;
        }
        ++digits[static_cast<std::size_t>(j)];
    }
}

// The element (c0 + c1 theta + c2 theta^2) / 3 of `order` is decided by the
// integral-coordinate screen, and its row equals the principal-ideal row.
void check_cubic_element_screened(const silex::Order& order,
                                  const silex::FactorBase& base,
                                  slong c0,
                                  slong c1,
                                  slong c2) noexcept {
    silex::NumberField field(*order.parent());
    sflint::FmpqPoly polynomial;
    sflint::Fmpq coefficient;
    const slong coefficients[] = {c0, c1, c2};
    for (slong i = 0; i < 3; ++i) {
        sflint::fmpq_set_si(coefficient, coefficients[i], 3);
        sflint::fmpq_poly_set_coeff_fmpq(polynomial, i, coefficient);
    }
    silex::Element alpha(field);
    assert(alpha.set_fmpq_poly(sflint::FmpqPolyConstRef(polynomial)));
    silex::OrderElement integral_alpha(order);
    assert(integral_alpha.set_element(alpha));
    sflint::FmpzMat coordinates(1, 3);
    assert(integral_alpha.get_coordinates(sflint::FmpzMatRef(coordinates)));
    sflint::Fmpq norm;
    assert(alpha.norm(sflint::FmpqRef(norm)));

    silex::Ideal principal(order);
    assert(principal.set_principal(integral_alpha));
    sflint::FmpzMat expected(1, base.length());
    assert(silex::ideal_factor_over_base(sflint::FmpzMatRef(expected),
                                         principal, base));
    assert(::fmpz_mat_is_zero(expected.raw()) == 0);

    silex::Relation screened(base);
    bool handled = false;
    bool smooth = false;
    assert(RelationAccess::factor_relation_row_from_integral_coordinates_and_norm(
            screened, handled, smooth, sflint::FmpzMatConstRef(coordinates),
            sflint::FmpqConstRef(norm)));
    assert(handled);
    assert(smooth);
    assert(sflint::fmpz_mat_equal(
            RelationAccess::pending_relation_exponents_ref(screened),
            sflint::FmpzMatConstRef(expected)));
}

// On a non-equation maximal order the residue screen reads theta-residue
// primes through the element's theta-polynomial (Kummer-Dedekind for p not
// dividing [O : Z[theta]]).  Primes over an index divisor carry no residue
// polynomial; the screen values them directly instead of sending the whole
// element to the principal-ideal factorization.  Rows match that
// factorization, including elements outside Z[theta] and elements in index
// primes, and every smooth element whose norm meets an index prime is
// decided by the screen.
int test_non_equation_maximal_screen_matches_ideal_fallback() {
    {
        // Dedekind's cubic x^3 - x^2 - 2x - 8: [O : Z[theta]] = 2, and 2 is
        // a common index divisor (it splits completely in O).
        const slong coefficients[] = {-8, -2, -1, 1};
        silex::NumberField field = field_from_coefficients(coefficients, 4);
        silex::Order equation = silex::test::equation_order(field);
        silex::Order maximal(field);
        assert(maximal.maximal_order(equation));
        ScreenFallbackCounts counts;
        check_screen_matches_ideal_fallback(counts, maximal, 30, 3, 2);
        assert(counts.screened_nonunit > 0);
        assert(counts.screened_nonsmooth > 0);
        assert(counts.screened_index_smooth > 0);
        assert(counts.fallback_index_smooth == 0);
        // Z[theta] contains 2O and 1, and O/2O = F_2^3, so every element of
        // odd norm (a unit modulo all three primes over 2) is 1 modulo 2O,
        // hence in Z[theta].  Elements outside Z[theta] have even norm and
        // are decided through the directly valued primes over 2.
        assert(counts.screened_non_theta_integral > 0);
    }
    {
        // x^3 - 19: [O : Z[theta]] = 3 (19 = 1 mod 9).
        const slong coefficients[] = {-19, 0, 0, 1};
        silex::NumberField field = field_from_coefficients(coefficients, 4);
        silex::Order equation = silex::test::equation_order(field);
        silex::Order maximal(field);
        assert(maximal.maximal_order(equation));
        ScreenFallbackCounts counts;
        check_screen_matches_ideal_fallback(counts, maximal, 40, 3, 3);
        assert(counts.screened_nonunit > 0);
        assert(counts.screened_non_theta_integral > 0);
        assert(counts.screened_index_smooth > 0);
        assert(counts.fallback_index_smooth == 0);
        // A norm-bounded base (bound 3: P_2 of norm 2, but not the prime of
        // norm 4 over 2) misses a prime over p = 2, which does not divide
        // the index; the screen decides those elements, and leaves the
        // ones whose norm meets the index prime 3 to the fallback.
        ScreenFallbackCounts bounded;
        check_screen_matches_ideal_fallback(bounded, maximal, 3, 3, 3, true);
        assert(bounded.uncovered_nonsmooth > 0);

        // Outside Z[theta], with norms prime to the index 3 (gp idealfactor):
        // (1 + 4 theta + theta^2) / 3 has norm 50 = N(P_2) N(P_25), and
        // (4 + theta + theta^2) / 3 has norm 8 = N(P_2)^3.
        silex::FactorBase base(maximal);
        sflint::Fmpz bound;
        assert(set_fmpz_si(bound, 40));
        assert(base.build(sflint::FmpzConstRef(bound)));
        check_cubic_element_screened(maximal, base, 1, 4, 1);
        check_cubic_element_screened(maximal, base, 4, 1, 1);
    }
    {
        // Q(sqrt(5)) with basis [1, omega]: residue polynomials are in omega.
        silex::NumberField field = quadratic_field(5);
        silex::Order equation = silex::test::equation_order(field);
        silex::Order maximal(field);
        assert(maximal.maximal_order(equation));
        ScreenFallbackCounts counts;
        check_screen_matches_ideal_fallback(counts, maximal, 30, 6, 2);
        assert(counts.screened_nonunit > 0);
        // A norm-bounded base can miss a prime over p; the screen then
        // decides every norm-smooth non-smooth element itself.
        ScreenFallbackCounts bounded;
        check_screen_matches_ideal_fallback(bounded, maximal, 4, 6, 2,
                                            true);
        // Q(sqrt(5)) has no norm-bounded base that misses a prime over p:
        // split primes have equal norms and inert primes fill their block.
        assert(bounded.uncovered_nonsmooth == 0);
    }
    {
        // Q(sqrt(-3)) with basis [1, omega]: the imaginary-quadratic relation
        // base keeps one prime of each split p, so the block misses the
        // conjugate prime, which the screen decides itself.
        silex::NumberField field = quadratic_field(-3);
        silex::Order equation = silex::test::equation_order(field);
        silex::Order maximal(field);
        assert(maximal.maximal_order(equation));
        ScreenFallbackCounts bounded;
        check_screen_matches_ideal_fallback(bounded, maximal, 30, 6, 2, true,
                                            true);
        assert(bounded.uncovered_nonsmooth > 0);
        assert(bounded.uncovered_nonsmooth_handled ==
               bounded.uncovered_nonsmooth);
        // The relation-search entry points accept those elements as
        // alpha / g, through the full and the deferred path alike.
        assert(bounded.split_conjugate_divided ==
               bounded.uncovered_nonsmooth);
        assert(bounded.split_conjugate_divided_deferred ==
               bounded.uncovered_nonsmooth);
    }
    for (const slong c : {2, 6}) {
        // x^2 - x + c (discriminants -7 and -23) is an equation order that
        // is maximal: the production imaginary quadratic form, whose
        // residues take the coordinate-polynomial and linear-root branch.
        const slong coefficients[] = {c, -1, 1};
        silex::NumberField field = field_from_coefficients(coefficients, 3);
        silex::Order equation = silex::test::equation_order(field);
        silex::Order maximal(field);
        assert(maximal.maximal_order(equation));
        assert(maximal.is_equation_order());
        ScreenFallbackCounts bounded;
        check_screen_matches_ideal_fallback(bounded, maximal, 30, 6, 2, true,
                                            true);
        assert(bounded.uncovered_nonsmooth > 0);
        assert(bounded.uncovered_nonsmooth_handled ==
               bounded.uncovered_nonsmooth);
        assert(bounded.split_conjugate_divided ==
               bounded.uncovered_nonsmooth);
        assert(bounded.split_conjugate_divided_deferred ==
               bounded.uncovered_nonsmooth);
    }
    return 0;
}

// The residue screen deduces the last residue hit's valuation over p from
// v_p(N(alpha)) when the factor-base block holds every prime above p (sum
// of e*f over the block equals the degree), and computes it otherwise.  In
// Q(2^(1/3)) a rational prime p = 2 mod 3 is P Q with f(P) = 1, f(Q) = 2,
// so a norm-bounded base with bound 30 keeps only P above 11 .. 29.  Rows
// with and without the deduction must agree with each other and with
// PrimeIdeal::valuation, and an element p * beta (in Q) must stay with the
// exact fallback over the norm-bounded base, where a deduction would charge
// Q's share of the norm to P.
int test_residue_screen_deduced_last_valuation() {
    silex::NumberField field = cubic_field();
    silex::Order equation = silex::test::equation_order(field);
    silex::Order maximal(field);
    assert(maximal.maximal_order(equation));
    const slong degree = maximal.degree();

    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 30));
    silex::FactorBase complete(maximal);
    assert(complete.build(sflint::FmpzConstRef(bound)));
    silex::FactorBase norm_bounded(maximal);
    assert(norm_bounded.build_prime_ideal_norm_bounded(
            sflint::FmpzConstRef(bound)));
    assert(norm_bounded.length() < complete.length());

    sflint::FmpzMat coordinates(1, degree);
    silex::OrderElement element(maximal);
    silex::Element field_element(field);
    sflint::Fmpq norm;
    auto check = [&](const silex::FactorBase& base, slong& deduced_count,
                     bool& handled, bool& smooth) noexcept {
        assert(element.set_coordinates(sflint::FmpzMatConstRef(coordinates)));
        assert(element.get_element(field_element));
        assert(field_element.norm(sflint::FmpqRef(norm)));
        sflint::FmpzMat row(1, base.length());
        sflint::FmpzMat computed_row(1, base.length());
        slong deduced = 0;
        slong computed_deduced = 0;
        bool computed_handled = false;
        bool computed_smooth = false;
        assert(silex::detail::TestHookAccess::residue_screen_row(
                sflint::FmpzMatRef(row), handled, smooth, base,
                sflint::FmpzMatConstRef(coordinates),
                sflint::FmpqConstRef(norm), true, &deduced));
        assert(silex::detail::TestHookAccess::residue_screen_row(
                sflint::FmpzMatRef(computed_row), computed_handled,
                computed_smooth, base, sflint::FmpzMatConstRef(coordinates),
                sflint::FmpqConstRef(norm), false, &computed_deduced));
        assert(computed_deduced == 0);
        assert(handled == computed_handled);
        assert(smooth == computed_smooth);
        deduced_count += deduced;
        if (!handled || !smooth) {
            return;
        }
        assert(sflint::fmpz_mat_equal(sflint::FmpzMatConstRef(row),
                                      sflint::FmpzMatConstRef(computed_row)));
        silex::Ideal principal(maximal);
        assert(principal.set_principal(element));
        for (slong i = 0; i < base.length(); ++i) {
            const silex::PrimeIdeal* prime = base.prime_at(i);
            assert(prime != nullptr);
            slong valuation = -1;
            assert(prime->valuation(valuation, principal));
            assert(mat_entry_is_si(row, 0, i, valuation));
        }
    };

    slong deduced_complete = 0;
    slong deduced_norm_bounded = 0;
    slong smooth_complete = 0;
    bool handled = false;
    bool smooth = false;
    for (slong a = -6; a <= 6; ++a) {
        for (slong b = -6; b <= 6; ++b) {
            for (slong c = -6; c <= 6; ++c) {
                if (a == 0 && b == 0 && c == 0) {
                    continue;
                }
                const slong values[3] = {a, b, c};
                for (slong j = 0; j < degree; ++j) {
                    sflint::fmpz_set_si(
                            sflint::fmpz_mat_entry(coordinates, 0, j),
                            values[j]);
                }
                check(complete, deduced_complete, handled, smooth);
                if (handled && smooth) {
                    ++smooth_complete;
                }
                check(norm_bounded, deduced_norm_bounded, handled, smooth);
            }
        }
    }
    assert(smooth_complete > 0);
    assert(deduced_complete > 0);

    // p * beta for p = 11, whose block in the norm-bounded base is only P.
    // `screened` counts the elements whose norm is smooth over the base's
    // rational primes, where a deduction at 11 would have given a row.
    sflint::Fmpz p;
    assert(set_fmpz_si(p, 11));
    sflint::Fmpz leftover;
    sflint::Fmpz block_prime;
    slong screened = 0;
    for (slong a = -3; a <= 3; ++a) {
        for (slong b = -3; b <= 3; ++b) {
            for (slong c = -3; c <= 3; ++c) {
                if (a == 0 && b == 0 && c == 0) {
                    continue;
                }
                const slong values[3] = {a, b, c};
                for (slong j = 0; j < degree; ++j) {
                    ::fmpz_mul_si(
                            sflint::fmpz_mat_entry(coordinates, 0, j).raw(),
                            p.raw(), values[j]);
                }
                slong deduced = 0;
                check(norm_bounded, deduced, handled, smooth);
                assert(!handled || !smooth);
                sflint::fmpz_abs(sflint::FmpzRef(leftover),
                                 sflint::fmpq_num_ref(
                                         sflint::FmpqConstRef(norm)));
                for (slong block = 0;
                     block < norm_bounded.rational_prime_block_count();
                     ++block) {
                    slong length = 0;
                    assert(norm_bounded.rational_prime_block_data(
                            sflint::FmpzRef(block_prime), length, block));
                    while (sflint::fmpz_divisible(
                            sflint::FmpzConstRef(leftover),
                            sflint::FmpzConstRef(block_prime))) {
                        sflint::fmpz_divexact(
                                sflint::FmpzRef(leftover),
                                sflint::FmpzConstRef(leftover),
                                sflint::FmpzConstRef(block_prime));
                    }
                }
                if (sflint::fmpz_is_one(sflint::FmpzConstRef(leftover))) {
                    ++screened;
                }
            }
        }
    }
    assert(screened > 0);
    return 0;
}

// When the factor-base primes over p carry less than v_p(N(alpha)), a prime
// over p outside the base divides alpha, and the residue screen decides
// alpha non-smooth itself instead of sending it to the principal-ideal
// factorization.  In Q(2^(1/3)), 5 = P Q with N(P) = 5 and N(Q) = 25, and a
// norm-bounded base with bound 5 is {P2, P3, P} with the block {P} over 5.
// 4 - 2x + x^2 generates P2^2 Q (norm 100): P is not a residue hit.
// 5 = P Q (norm 125): P is a hit of valuation one, leaving 2 of v_5 = 3.
// Every element in a coordinate box whose norm is smooth over the base's
// rational primes is decided by the screen, with the principal-ideal answer.
int test_residue_screen_uncovered_prime_nonsmooth() {
    silex::NumberField field = cubic_field();
    silex::Order equation = silex::test::equation_order(field);
    silex::Order maximal(field);
    assert(maximal.maximal_order(equation));
    assert(maximal.is_equation_order());
    const slong degree = maximal.degree();

    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 5));
    silex::FactorBase base(maximal);
    assert(base.build_prime_ideal_norm_bounded(sflint::FmpzConstRef(bound)));
    assert(base.length() == 3);

    sflint::FmpzMat coordinates(1, degree);
    sflint::FmpzMat row(1, base.length());
    sflint::FmpzMat expected(1, base.length());
    silex::OrderElement element(maximal);
    silex::Element alpha(field);
    sflint::Fmpq norm;
    sflint::Fmpz leftover;
    sflint::Fmpz block_prime;
    // Returns whether the screen handled alpha; checks its answer against
    // the principal-ideal factorization and the relation entry points.
    auto check = [&](bool& expected_smooth,
                     bool& norm_smooth_over_base) noexcept -> bool {
        assert(element.set_coordinates(sflint::FmpzMatConstRef(coordinates)));
        assert(element.get_element(alpha));
        assert(alpha.norm(sflint::FmpqRef(norm)));
        silex::Ideal principal(maximal);
        assert(principal.set_principal(element));
        expected_smooth = silex::ideal_factor_over_base(
                sflint::FmpzMatRef(expected), principal, base);

        bool handled = false;
        bool smooth = false;
        assert(silex::detail::TestHookAccess::residue_screen_row(
                sflint::FmpzMatRef(row), handled, smooth, base,
                sflint::FmpzMatConstRef(coordinates),
                sflint::FmpqConstRef(norm), true, nullptr));
        if (handled) {
            assert(smooth == expected_smooth);
            if (smooth) {
                assert(sflint::fmpz_mat_equal(
                        sflint::FmpzMatConstRef(row),
                        sflint::FmpzMatConstRef(expected)));
            }
        }
        silex::Relation coordinate_relation(base);
        assert(RelationAccess::set_relation_from_integral_coordinates_and_norm(
                       coordinate_relation,
                       sflint::FmpzMatConstRef(coordinates),
                       sflint::FmpqConstRef(norm), nullptr) ==
               expected_smooth);
        silex::Relation generator_relation(base);
        assert(generator_relation.set_generator(alpha) == expected_smooth);

        sflint::fmpz_abs(sflint::FmpzRef(leftover),
                         sflint::fmpq_num_ref(sflint::FmpqConstRef(norm)));
        for (slong block = 0; block < base.rational_prime_block_count();
             ++block) {
            slong length = 0;
            assert(base.rational_prime_block_data(
                    sflint::FmpzRef(block_prime), length, block));
            while (sflint::fmpz_divisible(sflint::FmpzConstRef(leftover),
                                          sflint::FmpzConstRef(block_prime))) {
                sflint::fmpz_divexact(sflint::FmpzRef(leftover),
                                      sflint::FmpzConstRef(leftover),
                                      sflint::FmpzConstRef(block_prime));
            }
        }
        norm_smooth_over_base =
                sflint::fmpz_is_one(sflint::FmpzConstRef(leftover));
        return handled;
    };
    auto set_coordinates = [&](slong c0, slong c1, slong c2) noexcept {
        const slong values[3] = {c0, c1, c2};
        for (slong j = 0; j < degree; ++j) {
            sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates, 0, j),
                                values[j]);
        }
    };

    bool expected_smooth = true;
    bool norm_smooth_over_base = false;
    // No residue hit over 5.
    set_coordinates(4, -2, 1);
    assert(check(expected_smooth, norm_smooth_over_base));
    assert(!expected_smooth);
    assert(norm_smooth_over_base);
    // A residue hit over 5 leaves part of v_5(N(alpha)).
    set_coordinates(5, 0, 0);
    assert(check(expected_smooth, norm_smooth_over_base));
    assert(!expected_smooth);
    assert(norm_smooth_over_base);

    slong uncovered_nonsmooth = 0;
    for (slong a = -5; a <= 5; ++a) {
        for (slong b = -5; b <= 5; ++b) {
            for (slong c = -5; c <= 5; ++c) {
                if (a == 0 && b == 0 && c == 0) {
                    continue;
                }
                set_coordinates(a, b, c);
                const bool handled =
                        check(expected_smooth, norm_smooth_over_base);
                if (norm_smooth_over_base && !expected_smooth) {
                    assert(handled);
                    ++uncovered_nonsmooth;
                }
            }
        }
    }
    assert(uncovered_nonsmooth > 0);
    return 0;
}

int test_relation_matrix() {
    silex::NumberField field = degree_one_field();
    silex::Order order = silex::test::equation_order(field);

    silex::FactorBase base(order);
    silex::FactorBase copied_base(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(base.build(sflint::FmpzConstRef(bound)));
    assert(copied_base.set(base));

    silex::Relation relation(base);
    silex::Relation copied_base_relation(copied_base);
    silex::RelationMatrix matrix(base);
    silex::RelationMatrix copy(base);
    silex::Element alpha(field);
    silex::Element generator(field);
    sflint::FmpzMat row(1, 1);
    sflint::FmpzMat rows(2, 1);
    slong first_nonzero = -1;

    assert(alpha.set_si(2));
    assert(relation.set_generator(alpha));
    assert(matrix.append(relation));
    assert(matrix.length() == 1);
    assert(matrix.row_first_nonzero(first_nonzero, 0));
    assert(first_nonzero == 0);
    assert(matrix.row(sflint::FmpzMatRef(row), 0));
    assert(mat_entry_is_si(row, 0, 0, 1));
    assert(matrix.row_equal(sflint::FmpzMatConstRef(row), 0));
    sflint::fmpz_zero(sflint::fmpz_mat_entry(row, 0, 0));
    assert(!matrix.row_equal(sflint::FmpzMatConstRef(row), 0));
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(row, 0, 0), 1);
    assert(matrix.generator(generator, 0));
    assert(generator.equal_si(2));
    const silex::Element* stored_generator = matrix.generator_at(0);
    assert(stored_generator != nullptr);
    assert(stored_generator->equal_si(2));
    assert(matrix.generator_at(-1) == nullptr);
    assert(matrix.generator_at(1) == nullptr);

    assert(copy.set(matrix));
    assert(copy.length() == 1);
    assert(copy.row(sflint::FmpzMatRef(row), 0));
    assert(mat_entry_is_si(row, 0, 0, 1));
    assert(copy.generator(generator, 0));
    assert(generator.equal_si(2));

    assert(set_rational(alpha, 1, 2));
    assert(relation.set_generator(alpha));
    assert(matrix.generator(generator, 0));
    assert(!generator.equal(alpha));
    assert(copy.generator(generator, 0));
    assert(!generator.equal(alpha));
    assert(matrix.append(relation));
    assert(matrix.length() == 2);
    assert(matrix.rows(sflint::FmpzMatRef(rows)));
    assert(mat_entry_is_si(rows, 0, 0, 1));
    assert(mat_entry_is_si(rows, 1, 0, -1));
    assert(matrix.row(sflint::FmpzMatRef(row), 1));
    assert(matrix.row_equal(sflint::FmpzMatConstRef(row), 1));
    assert(!matrix.row_equal(sflint::FmpzMatConstRef(rows), 0));

    assert(alpha.set_si(1));
    assert(relation.set_generator(alpha));
    assert(matrix.append(relation));
    assert(matrix.length() == 3);
    assert(matrix.row_first_nonzero(first_nonzero, 2));
    assert(first_nonzero == matrix.ncols());
    sflint::FmpzMat rows_with_zero(3, 1);
    assert(matrix.rows(sflint::FmpzMatRef(rows_with_zero)));
    assert(mat_entry_is_si(rows_with_zero, 2, 0, 0));
    sflint::FmpzMat zero_row(1, matrix.ncols());
    sflint::fmpz_mat_zero(sflint::FmpzMatRef(zero_row));
    assert(matrix.row_equal(sflint::FmpzMatConstRef(zero_row), 2));

    assert(alpha.set_si(4));
    assert(copied_base_relation.set_generator(alpha));
    assert(matrix.append(copied_base_relation));
    assert(matrix.length() == 4);

    silex::FactorBase larger_base(order);
    assert(set_fmpz_si(bound, 3));
    assert(larger_base.build(sflint::FmpzConstRef(bound)));
    silex::Relation larger_base_relation(larger_base);
    assert(larger_base_relation.set_generator(alpha));
    assert(!matrix.append(larger_base_relation));
    assert(matrix.length() == 4);

    return 0;
}

int test_relation_matrix_to_abelian_group() {
    silex::NumberField field = degree_one_field();
    silex::Order order = silex::test::equation_order(field);

    silex::FactorBase base2(order);
    silex::FactorBase base3(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(base2.build(sflint::FmpzConstRef(bound)));
    assert(set_fmpz_si(bound, 3));
    assert(base3.build(sflint::FmpzConstRef(bound)));

    silex::Relation relation(base2);
    silex::RelationMatrix matrix(base2);
    silex::FiniteAbelianGroup group;
    silex::Element alpha(field);
    sflint::Fmpz order_out;
    sflint::FmpzMat rel5(1, 1);

    assert(alpha.set_si(2));
    assert(relation.set_generator(alpha));
    assert(matrix.append(relation));
    assert(matrix.to_abelian_group(group));
    assert(group.invariant_count() == 0);
    assert(group.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_is_one(order_out));

    matrix = silex::RelationMatrix(base2);
    assert(matrix.is_defined());
    assert(alpha.set_si(4));
    assert(relation.set_generator(alpha));
    assert(matrix.append(relation));
    assert(matrix.to_abelian_group(group));
    assert(group.invariant_count() == 1);
    assert(group.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_equal_si(order_out, 2));

    assert(alpha.set_si(2));
    assert(relation.set_generator(alpha));
    assert(matrix.append(relation));
    assert(alpha.set_si(8));
    assert(relation.set_generator(alpha));
    assert(matrix.append(relation));
    assert(matrix.length() == 3);
    assert(matrix.to_abelian_group(group));
    assert(group.invariant_count() == 0);
    assert(group.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_is_one(order_out));

    sflint::fmpz_set_si(sflint::fmpz_mat_entry(rel5, 0, 0), 5);
    assert(group.set_relation_matrix(sflint::FmpzMatConstRef(rel5)));
    silex::Relation relation3(base3);
    silex::RelationMatrix rank_deficient(base3);
    assert(alpha.set_si(2));
    assert(relation3.set_generator(alpha));
    assert(rank_deficient.append(relation3));
    assert(!rank_deficient.to_abelian_group(group));
    assert(group.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_equal_si(order_out, 5));

    return 0;
}

int test_cross_parent_copy_swap() {
    silex::NumberField left_field = degree_one_field();
    silex::NumberField right_field = degree_one_field();
    silex::Order left_order = silex::test::equation_order(left_field);
    silex::Order right_order = silex::test::equation_order(right_field);

    silex::FactorBase left_base(left_order);
    silex::FactorBase right_base(right_order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(left_base.build(sflint::FmpzConstRef(bound)));
    assert(right_base.build(sflint::FmpzConstRef(bound)));

    silex::Relation left(left_base);
    silex::Relation right(right_base);
    silex::Element left_alpha(left_field);
    silex::Element right_alpha(right_field);
    silex::Element left_generator(left_field);
    silex::Element right_generator(right_field);
    assert(left_alpha.set_si(2));
    assert(right_alpha.set_si(4));
    assert(left.set_generator(left_alpha));
    assert(right.set_generator(right_alpha));

    assert(left.set(right));
    assert(left.factor_base() != nullptr && left.factor_base()->equal(right_base));
    assert(left.generator(right_generator));
    assert(right_generator.equal_si(4));
    assert(!left.generator(left_generator));

    swap(left, right);
    assert(right.factor_base() != nullptr && right.factor_base()->equal(right_base));
    assert(right.generator(right_generator));
    assert(right_generator.equal_si(4));

    return 0;
}

silex::Relation local_relation() {
    silex::NumberField field = degree_one_field();
    silex::Order order = silex::test::equation_order(field);

    silex::FactorBase base(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(base.build(sflint::FmpzConstRef(bound)));

    silex::Element alpha(field);
    assert(alpha.set_si(2));
    silex::Relation relation(base);
    assert(relation.set_generator(alpha));
    return relation;
}

silex::RelationMatrix local_relation_matrix() {
    silex::NumberField field = degree_one_field();
    silex::Order order = silex::test::equation_order(field);

    silex::FactorBase base(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(base.build(sflint::FmpzConstRef(bound)));

    silex::Element alpha(field);
    assert(alpha.set_si(2));
    silex::Relation relation(base);
    assert(relation.set_generator(alpha));

    silex::RelationMatrix matrix(base);
    assert(matrix.append(relation));
    return matrix;
}

int test_keeps_factor_base_alive() {
    silex::Relation relation = local_relation();
    assert(relation.is_defined());
    assert(relation.is_set());
    assert(relation.factor_base() != nullptr);
    assert(relation.parent() != nullptr);
    assert(relation.parent()->parent() != nullptr);
    assert(relation.length() == 1);
    assert(relation_row_is_si(relation, 0, 1));

    silex::Element generator(*relation.parent()->parent());
    assert(relation.generator(generator));
    assert(generator.equal_si(2));

    silex::RelationMatrix matrix = local_relation_matrix();
    assert(matrix.is_defined());
    assert(matrix.factor_base() != nullptr);
    assert(matrix.parent() != nullptr);
    assert(matrix.parent()->parent() != nullptr);
    assert(matrix.length() == 1);
    assert(matrix.ncols() == 1);

    sflint::FmpzMat row(1, 1);
    assert(matrix.row(sflint::FmpzMatRef(row), 0));
    assert(mat_entry_is_si(row, 0, 0, 1));

    silex::Element matrix_generator(*matrix.parent()->parent());
    assert(matrix.generator(matrix_generator, 0));
    assert(matrix_generator.equal_si(2));
    return 0;
}

// The word-size linear-root residue test of the factor-base screen agrees
// with the fmpz evaluation, for coordinates of any sign and size, roots
// outside [0, p), one-limb primes up to 2^64 - 59, and the fmpz fallback
// for p >= 2^64.  Each case also includes a root at which the polynomial
// vanishes, so both answers are exercised.
int test_linear_root_residue_word_path_matches_fmpz() {
    flint_rand_t state;
    flint_rand_init(state);
    const char* primes[] = {"2", "3", "5", "17", "65537", "2147483647",
                            "2305843009213693951",
                            "9223372036854775837",
                            "18446744073709551557",
                            "18446744073709551629",
                            "340282366920938463463374607431768211507"};
    sflint::Fmpz two64;
    fmpz_one(two64.raw());
    fmpz_mul_2exp(two64.raw(), two64.raw(), 64);
    slong zero_hits = 0;
    for (const char* prime_text : primes) {
        sflint::Fmpz p;
        assert(fmpz_set_str(p.raw(), prime_text, 10) == 0);
        const bool expect_word = fmpz_cmp(p.raw(), two64.raw()) < 0;
        for (slong length = 0; length <= 17; ++length) {
            for (slong trial = 0; trial < 6; ++trial) {
                sflint::FmpzMat coordinates(1, length);
                for (slong i = 0; i < length; ++i) {
                    fmpz_randtest(fmpz_mat_entry(coordinates.raw(), 0, i),
                                  state, 1 + 40 * trial);
                }
                sflint::Fmpz root;
                fmpz_randm(root.raw(), state, p.raw());
                // Shift the constant coordinate so the polynomial vanishes
                // at `root` modulo p.
                if (length > 0) {
                    sflint::Fmpz value;
                    sflint::Fmpz power;
                    fmpz_one(power.raw());
                    for (slong i = 0; i < length; ++i) {
                        fmpz_addmul(value.raw(),
                                    fmpz_mat_entry(coordinates.raw(), 0, i),
                                    power.raw());
                        fmpz_mul(power.raw(), power.raw(), root.raw());
                    }
                    fmpz_mod(value.raw(), value.raw(), p.raw());
                    fmpz_sub(fmpz_mat_entry(coordinates.raw(), 0, 0),
                             fmpz_mat_entry(coordinates.raw(), 0, 0),
                             value.raw());
                }
                sflint::FmpzMat roots(1, 6);
                fmpz_set(fmpz_mat_entry(roots.raw(), 0, 0), root.raw());
                fmpz_add(fmpz_mat_entry(roots.raw(), 0, 1), root.raw(),
                         p.raw());
                fmpz_sub(fmpz_mat_entry(roots.raw(), 0, 2), root.raw(),
                         p.raw());
                fmpz_randm(fmpz_mat_entry(roots.raw(), 0, 3), state, p.raw());
                fmpz_randtest(fmpz_mat_entry(roots.raw(), 0, 4), state, 150);
                fmpz_sub_ui(fmpz_mat_entry(roots.raw(), 0, 5), p.raw(), 1);

                std::vector<int> results;
                bool word_path = !expect_word;
                assert(silex::detail::TestHookAccess::
                               linear_root_residue_paths(
                                       results, word_path,
                                       sflint::FmpzMatConstRef(coordinates),
                                       sflint::FmpzMatConstRef(roots),
                                       sflint::FmpzConstRef(p)));
                assert(word_path == expect_word);
                assert(results.size() == 6 * 4);
                for (std::size_t j = 0; j < 6; ++j) {
                    const int* r = results.data() + 4 * j;
                    assert(r[0] == r[1]);
                    assert(r[2] == r[3]);
                    assert(r[0] == r[2]);
                    zero_hits += r[0];
                }
                // The constructed root and its shifts by p are zeros.
                for (std::size_t j = 0; j < 3; ++j) {
                    assert(results[4 * j] == 1);
                }
            }
        }
    }
    assert(zero_hits > 0);
    flint_rand_clear(state);
    return 0;
}

#if defined(SILEX_ENABLE_DEBUG_CHECKS) && SILEX_ENABLE_DEBUG_CHECKS
void count_order_debug_failure(void* user,
                               silex::DiagnosticsModule module,
                               silex::DebugLevel,
                               const char*,
                               const char*,
                               int,
                               const char*,
                               const char*) noexcept {
    if (module == silex::DiagnosticsModule::order) {
        ++*static_cast<int*>(user);
    }
}
#endif

// The internal copy of an element with its known coordinates rejects a wrong
// shape or field; a debug-check build reports and rejects coordinates that
// are not those of the element.
int test_set_element_with_coordinates_contract() {
    using OrderElementAccess = silex::detail::OrderElementAccess;
    silex::NumberField field = quadratic_field(-5);
    silex::Order order = silex::test::equation_order(field);
    silex::Element three(field);
    assert(three.set_si(3));
    sflint::FmpzMat row(1, 2);
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(row, 0, 0), 3);

    silex::OrderElement out(order);
    assert(OrderElementAccess::set_element_with_coordinates(
            out, three, sflint::FmpzMatConstRef(row)));
    assert(out.equal_si(3));

    sflint::FmpzMat wrong_shape(1, 3);
    assert(!OrderElementAccess::set_element_with_coordinates(
            out, three, sflint::FmpzMatConstRef(wrong_shape)));
    silex::NumberField other_field = cubic_field();
    silex::Element other(other_field);
    assert(other.set_si(3));
    assert(!OrderElementAccess::set_element_with_coordinates(
            out, other, sflint::FmpzMatConstRef(row)));

#if defined(SILEX_ENABLE_DEBUG_CHECKS) && SILEX_ENABLE_DEBUG_CHECKS
    silex::DiagnosticsContext diagnostics;
    silex::diagnostics_context_init(diagnostics);
    int failures = 0;
    silex::diagnostics_set_debug_checks(
            diagnostics, silex::DebugLevel::expensive,
            silex::diagnostics_module_bit(silex::DiagnosticsModule::order),
            count_order_debug_failure, &failures);
    sflint::FmpzMat mismatch(1, 2);
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(mismatch, 0, 0), 4);
    assert(!OrderElementAccess::set_element_with_coordinates(
            out, three, sflint::FmpzMatConstRef(mismatch), &diagnostics));
    assert(failures == 1);
    assert(OrderElementAccess::set_element_with_coordinates(
            out, three, sflint::FmpzMatConstRef(row), &diagnostics));
    assert(failures == 1);
#endif
    return 0;
}

}  // namespace

int main() {
    assert(test_degree_one_relation() == 0);
    assert(test_failure_preserves_relation() == 0);
    assert(test_known_row_reuses_defined_relation() == 0);
    assert(test_set_generator_with_norm() == 0);
    assert(test_set_generator_with_integral_coordinates_and_norm() == 0);
    assert(test_integral_coordinates_and_norm_ideal_fallback() == 0);
    assert(test_quadratic_relation() == 0);
    assert(test_repeated_residue_valuation_relation() == 0);
    assert(test_nonintegral_equation_relation_denominator_split() == 0);
    assert(test_nonintegral_relation_incomplete_denominator_block() == 0);
    assert(test_half_integral_quadratic_relation_fallback() == 0);
    assert(test_generic_cubic_relation() == 0);
    assert(test_non_equation_maximal_screen_matches_ideal_fallback() == 0);
    assert(test_residue_screen_deduced_last_valuation() == 0);
    assert(test_residue_screen_uncovered_prime_nonsmooth() == 0);
    assert(test_relation_matrix() == 0);
    assert(test_relation_matrix_to_abelian_group() == 0);
    assert(test_cross_parent_copy_swap() == 0);
    assert(test_keeps_factor_base_alive() == 0);
    assert(test_linear_root_residue_word_path_matches_fmpz() == 0);
    assert(test_set_element_with_coordinates_contract() == 0);
    return 0;
}
