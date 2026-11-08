#include <silex/class_group.hpp>
#include <silex/cyclotomic_field.hpp>
#include <silex/element.hpp>
#include <silex/factor_base.hpp>
#include <silex/flint/arb.hpp>
#include <silex/flint/fmpq.hpp>
#include <silex/flint/fmpq_mat.hpp>
#include <silex/flint/fmpq_poly.hpp>
#include <silex/flint/fmpz_mat.hpp>
#include <silex/flint/fmpz_poly.hpp>
#include <silex/hom.hpp>
#include <silex/order_element.hpp>
#include <silex/order_unit.hpp>

#include <flint/fmpq_mat.h>
#include <flint/fmpz_mat.h>
#include <flint/fmpz_poly.h>
#include <flint/ulong_extras.h>

#include "class_group/class_group_storage_internal.hpp"
#include "class_group/cyclotomic_galois_images_internal.hpp"
#include "class_group/relation_admission_cache_internal.hpp"
#include "class_group/relation_candidate_internal.hpp"
#include "class_group/relation_search_internal.hpp"
#include "test_support.hpp"

#include <cassert>
#include <cstddef>
#include <initializer_list>
#include <vector>

namespace {
namespace sflint = silex::flint;

silex::NumberField field_from(std::initializer_list<slong> coefficients) {
    sflint::FmpzPoly polynomial;
    slong i = 0;
    for (slong c : coefficients) {
        sflint::fmpz_poly_set_coeff_si(sflint::FmpzPolyRef(polynomial), i,
                                       c);
        ++i;
    }
    return silex::test::field_by_polynomial(
            sflint::FmpzPolyConstRef(polynomial));
}

silex::Order maximal_order_of(const silex::NumberField& field) {
    return silex::test::verified_maximal_order(
            silex::test::equation_order(field));
}

ulong cyclotomic_index(const silex::NumberField& field) {
    ulong n = 99;
    assert(silex::detail::cyclotomic_field_index(n, field));
    return n;
}

// Exactly Phi_n is detected; a field that is cyclotomic only after a change
// of variable, or not cyclotomic at all, is not.
int test_detection() {
    assert(cyclotomic_index(field_from({1, 0, 0, 0, 1})) == 8);
    assert(cyclotomic_index(field_from({1, 1, 1, 1, 1})) == 5);
    assert(cyclotomic_index(field_from({1, -1, 1, -1, 1, -1, 1})) == 14);
    // x^4 + x + 1 is not cyclotomic.
    assert(cyclotomic_index(field_from({1, 1, 0, 0, 1})) == 0);
    // Phi_3(x + 1) = x^2 + 3x + 3 defines Q(zeta_3), but is not Phi_3.
    assert(cyclotomic_index(field_from({3, 3, 1})) == 0);
    // Phi_5(2x) / 16 is monic only over Q; not integral Phi_n.
    assert(cyclotomic_index(field_from({1, 2, 4, 8, 16})) == 0);
    return 0;
}

// sigma_k(x) = x^k on Phi_8, and every image matrix preserves the norm of an
// order element.
int test_image_matrices() {
    silex::NumberField field = field_from({1, 0, 0, 0, 1});
    silex::Order order = maximal_order_of(field);
    silex::detail::CyclotomicGaloisImages images;
    assert(silex::detail::prepare_cyclotomic_galois_images(images, order));
    assert(images.initialized && images.available);
    assert(images.conductor == 8);
    assert(!images.real_subfield);
    assert(images.exponents.size() == 3);
    assert(images.exponents[0] == 3 && images.exponents[1] == 5 &&
           images.exponents[2] == 7);

    silex::Element generator(field);
    assert(generator.gen());
    sflint::FmpqMat generator_coordinates(1, order.degree());
    assert(order.coordinates(sflint::FmpqMatRef(generator_coordinates),
                             generator));
    sflint::FmpzMat x_row(1, order.degree());
    for (slong j = 0; j < order.degree(); ++j) {
        const fmpq* entry =
                fmpq_mat_entry(generator_coordinates.raw(), 0, j);
        assert(fmpz_is_one(fmpq_denref(entry)));
        fmpz_set(fmpz_mat_entry(x_row.raw(), 0, j), fmpq_numref(entry));
    }

    // alpha = 3 - 2x + x^2 + 5x^3 in coordinates on the order basis.
    sflint::FmpzMat alpha_row(1, order.degree());
    {
        sflint::FmpqPoly polynomial;
        const slong coefficients[] = {3, -2, 1, 5};
        for (slong i = 0; i < 4; ++i) {
            sflint::fmpq_poly_set_coeff_si(sflint::FmpqPolyRef(polynomial),
                                           i, coefficients[i]);
        }
        silex::Element alpha(field);
        assert(alpha.set_fmpq_poly(sflint::FmpqPolyConstRef(polynomial)));
        silex::OrderElement alpha_order;
        assert(alpha_order.define(order));
        assert(alpha_order.set_element(alpha));
        assert(alpha_order.get_coordinates(sflint::FmpzMatRef(alpha_row)));
    }

    for (std::size_t i = 0; i < images.exponents.size(); ++i) {
        const slong index = static_cast<slong>(i);
        // The image of x is x^k.
        sflint::FmpzMat image(0, 0);
        assert(silex::detail::cyclotomic_galois_image_coordinates(
                image, images, index, sflint::FmpzMatConstRef(x_row)));
        silex::OrderElement image_element;
        assert(image_element.define(order));
        assert(image_element.set_coordinates(sflint::FmpzMatConstRef(image)));
        silex::Element image_value(field);
        assert(image_element.get_element(image_value));
        silex::Element expected(field);
        sflint::Fmpz exponent;
        fmpz_set_ui(exponent.raw(), images.exponents[i]);
        assert(expected.pow_fmpz(generator, sflint::FmpzConstRef(exponent)));
        assert(image_value.equal(expected));

        // N(sigma_k(alpha)) = N(alpha).
        assert(silex::detail::cyclotomic_galois_image_coordinates(
                image, images, index, sflint::FmpzMatConstRef(alpha_row)));
        silex::OrderElement alpha_element;
        silex::OrderElement alpha_image;
        assert(alpha_element.define(order) && alpha_image.define(order));
        assert(alpha_element.set_coordinates(
                sflint::FmpzMatConstRef(alpha_row)));
        assert(alpha_image.set_coordinates(sflint::FmpzMatConstRef(image)));
        silex::Element alpha_value(field);
        silex::Element alpha_image_value(field);
        assert(alpha_element.get_element(alpha_value));
        assert(alpha_image.get_element(alpha_image_value));
        assert(!alpha_image_value.equal(alpha_value));
        sflint::Fmpq norm;
        sflint::Fmpq image_norm;
        assert(alpha_value.norm(sflint::FmpqRef(norm)));
        assert(alpha_image_value.norm(sflint::FmpqRef(image_norm)));
        assert(fmpq_equal(norm.raw(), image_norm.raw()));
    }

    // Non-cyclotomic and degree-two cyclotomic fields get no images.
    silex::detail::CyclotomicGaloisImages none;
    assert(silex::detail::prepare_cyclotomic_galois_images(
            none, maximal_order_of(field_from({1, 1, 0, 0, 1}))));
    assert(none.initialized && !none.available);
    assert(silex::detail::prepare_cyclotomic_galois_images(
            none, maximal_order_of(field_from({1, 0, 1}))));
    assert(none.initialized && !none.available);
    return 0;
}

// The image matrix of sigma_k : x -> x^k on the basis of `order` the
// generic way: FieldHom::set_generator_image (exact check that Phi_n(x^k) =
// 0) and OrderHom::image_matrix (basis images in order coordinates, checked
// integral).  False when the map does not send the order into itself.
bool generic_image_matrix(sflint::FmpzMat& out,
                          const silex::Order& order,
                          ulong k) {
    const silex::NumberField& field = *order.parent();
    silex::Element generator(field);
    silex::Element image(field);
    sflint::Fmpz exponent;
    fmpz_set_ui(exponent.raw(), k);
    assert(generator.gen());
    assert(image.pow_fmpz(generator, sflint::FmpzConstRef(exponent)));
    silex::FieldHom hom(field, field);
    assert(hom.set_generator_image(image));
    silex::OrderHom order_hom(order, order);
    return order_hom.set_field_homomorphism(hom) &&
           order_hom.image_matrix(out);
}

// The index-permutation image matrices (zeta^i -> zeta^(i k mod n), then
// reduction modulo Phi_n) equal the generic FieldHom/OrderHom matrices
// entry for entry, for composite, prime-power and n = 2 mod 4 indices, on
// the maximal order and on the same order given by a non-identity basis;
// on an order that sigma_k does not preserve both fail.
int test_index_permutation_images_match_generic() {
    const ulong indices[] = {5, 7, 8, 9, 10, 12, 14, 15, 16, 18,
                             20, 21, 24, 25, 27, 30, 32, 36};
    for (ulong n : indices) {
        silex::CyclotomicField cyclotomic = silex::CyclotomicField::by_order(n);
        assert(cyclotomic.is_defined());
        const silex::NumberField& field = cyclotomic.field();
        const slong degree = field.degree();
        silex::Order maximal = maximal_order_of(field);

        // Z[zeta] again, with basis 1, zeta + 1, zeta^2 + zeta, ...
        sflint::FmpqMat shifted_basis(degree, degree);
        for (slong i = 0; i < degree; ++i) {
            fmpq_one(fmpq_mat_entry(shifted_basis.raw(), i, i));
            if (i > 0) {
                fmpq_one(fmpq_mat_entry(shifted_basis.raw(), i, i - 1));
            }
        }
        silex::Order shifted = silex::Order::from_basis(
                field, sflint::FmpqMatConstRef(shifted_basis));
        assert(shifted.is_defined());

        for (const silex::Order* order : {&maximal, &shifted}) {
            silex::detail::CyclotomicGaloisImages images;
            assert(silex::detail::prepare_cyclotomic_galois_images(images,
                                                                   *order));
            assert(images.available && !images.real_subfield);
            assert(images.conductor == n);
            std::size_t expected_count = 0;
            for (ulong k = 2; k < n; ++k) {
                if (n_gcd(k, n) != 1) {
                    continue;
                }
                assert(expected_count < images.exponents.size());
                assert(images.exponents[expected_count] == k);
                sflint::FmpzMat generic(0, 0);
                assert(generic_image_matrix(generic, *order, k));
                assert(fmpz_mat_equal(
                               generic.raw(),
                               images.image_matrices[expected_count].raw()) !=
                       0);
                ++expected_count;
            }
            assert(images.exponents.size() == expected_count);
            assert(images.image_matrices.size() == expected_count);
        }

        // Z[2 zeta] = Z + 2 zeta Z + 4 zeta^2 Z + ...: sigma_k(2 zeta) =
        // 2 zeta^k is not in it, so the generic matrix is not integral and
        // the preparation fails.
        sflint::FmpqMat scaled_basis(degree, degree);
        for (slong i = 0; i < degree; ++i) {
            fmpq_set_si(fmpq_mat_entry(scaled_basis.raw(), i, i),
                        static_cast<slong>(1) << i, 1);
        }
        silex::Order scaled = silex::Order::from_basis(
                field, sflint::FmpqMatConstRef(scaled_basis));
        assert(scaled.is_defined());
        sflint::FmpzMat generic(0, 0);
        bool any_generic_failure = false;
        for (ulong k = 2; k < n; ++k) {
            if (n_gcd(k, n) == 1 &&
                !generic_image_matrix(generic, scaled, k)) {
                any_generic_failure = true;
            }
        }
        assert(any_generic_failure);
        silex::detail::CyclotomicGaloisImages rejected;
        assert(!silex::detail::prepare_cyclotomic_galois_images(rejected,
                                                                scaled));
    }
    return 0;
}

// A prime-ideal-norm-bounded base of a Galois field has complete
// rational-prime blocks, since all primes above p share one residue degree.
// In Q(2^(1/3)) the base of norm at most 10 holds the degree-one prime above
// 5 but not the degree-two one (norm 25), so it is not stable.
bool norm_bounded_base_complete(const silex::Order& order, ulong bound) {
    sflint::Fmpz value;
    fmpz_set_ui(value.raw(), bound);
    silex::FactorBase base(order);
    assert(base.build_prime_ideal_norm_bounded(sflint::FmpzConstRef(value)));
    bool complete = false;
    assert(silex::detail::factor_base_rational_prime_blocks_complete(complete,
                                                                     base));
    return complete;
}

int test_factor_base_stability() {
    assert(norm_bounded_base_complete(
            maximal_order_of(field_from({1, 0, 0, 0, 1})), 30));
    assert(norm_bounded_base_complete(
            maximal_order_of(field_from({1, 1, 1, 1, 1})), 30));
    assert(!norm_bounded_base_complete(
            maximal_order_of(field_from({-2, 0, 0, 1})), 10));
    return 0;
}

// Element sum c_i x^i of `field`.
silex::Element element_from(const silex::NumberField& field,
                            std::initializer_list<slong> coefficients) {
    sflint::FmpqPoly polynomial;
    slong i = 0;
    for (slong c : coefficients) {
        sflint::fmpq_poly_set_coeff_si(sflint::FmpqPolyRef(polynomial), i,
                                       c);
        ++i;
    }
    silex::Element element(field);
    assert(element.set_fmpq_poly(sflint::FmpqPolyConstRef(polynomial)));
    return element;
}

// On psi_11 = x^5 + x^4 - 4x^3 - 3x^2 + 3x + 1, the minimal polynomial of
// x = 2 cos(2 pi / 11), Gal(K/Q) = (Z/11Z)^* / {+-1} acts by
// sigma_k(x) = 2 cos(2 pi k / 11) = D_k(x), k = 2..5, with D_k the Dickson
// polynomial (D_k(t + 1/t) = t^k + t^-k).  The images are checked against
// D_2 = x^2 - 2, D_3 = x^3 - 3x, D_4 = x^4 - 4x^2 + 2, D_5 = x^5 - 5x^3 + 5x
// written out.  psi_7 has degree 3 and gets no images.
int test_real_subfield_images() {
    silex::NumberField field = field_from({1, 3, -3, -4, 1, 1});
    silex::Order order = maximal_order_of(field);
    silex::detail::CyclotomicGaloisImages images;
    assert(silex::detail::prepare_cyclotomic_galois_images(images, order));
    assert(images.initialized && images.available);
    assert(images.real_subfield);
    assert(images.conductor == 11);
    assert(images.exponents.size() == 4);
    for (std::size_t i = 0; i < 4; ++i) {
        assert(images.exponents[i] == i + 2);
    }

    silex::Element generator(field);
    assert(generator.gen());
    silex::OrderElement generator_order;
    assert(generator_order.define(order));
    assert(generator_order.set_element(generator));
    sflint::FmpzMat x_row(1, order.degree());
    assert(generator_order.get_coordinates(sflint::FmpzMatRef(x_row)));

    const silex::Element expected[] = {
            element_from(field, {-2, 0, 1}),
            element_from(field, {0, -3, 0, 1}),
            element_from(field, {2, 0, -4, 0, 1}),
            element_from(field, {0, 5, 0, -5, 0, 1})};
    for (std::size_t i = 0; i < 4; ++i) {
        sflint::FmpzMat image(0, 0);
        assert(silex::detail::cyclotomic_galois_image_coordinates(
                image, images, static_cast<slong>(i),
                sflint::FmpzMatConstRef(x_row)));
        silex::OrderElement image_element;
        assert(image_element.define(order));
        assert(image_element.set_coordinates(sflint::FmpzMatConstRef(image)));
        silex::Element image_value(field);
        assert(image_element.get_element(image_value));
        assert(image_value.equal(expected[i]));
    }

    silex::detail::CyclotomicGaloisImages none;
    assert(silex::detail::prepare_cyclotomic_galois_images(
            none, maximal_order_of(field_from({-1, -2, 1, 1}))));
    assert(none.initialized && !none.available);
    return 0;
}

// The image matrix of sigma_k : x -> D_k(x) on the basis of an order of the
// field defined by psi_n, the generic way: D_k from the Dickson recurrence
// D_0 = 2, D_1 = x, D_(j+1) = x D_j - D_(j-1), then
// FieldHom::set_generator_image and OrderHom::image_matrix as in
// generic_image_matrix.  False when sigma_k does not preserve the order.
bool generic_real_image_matrix(sflint::FmpzMat& out,
                               const silex::Order& order,
                               ulong k) {
    const silex::NumberField& field = *order.parent();
    silex::Element x(field);
    silex::Element previous(field);
    silex::Element current(field);
    assert(x.gen() && previous.set_si(2) && current.set(x));
    for (ulong j = 2; j <= k; ++j) {
        silex::Element product(field);
        silex::Element next(field);
        assert(product.multiply(x, current) &&
               next.subtract(product, previous));
        assert(previous.set(current) && current.set(next));
    }
    silex::FieldHom hom(field, field);
    assert(hom.set_generator_image(current));
    silex::OrderHom order_hom(order, order);
    return order_hom.set_field_homomorphism(hom) &&
           order_hom.image_matrix(out);
}

// On the field defined by psi_n the image matrices equal the generic
// FieldHom/OrderHom matrices of sigma_k, k = 2 .. n/2 coprime to n, entry
// for entry, on the maximal order and on the same order given by a
// non-identity basis.  The indices include n whose group
// (Z/nZ)^* / {+-1} is cyclic (11, 13, 23, 25, 27, 32) and n where it is not
// (24, 40, 48, 56, 60, 84: Z/2 x Z/2, Z/2 x Z/4, Z/2 x Z/4, Z/2 x Z/6,
// Z/2 x Z/4, Z/2 x Z/6), where the matrices come from several generators.
// On Z[2x], which sigma_k does not preserve, the preparation fails.
int test_real_subfield_images_match_generic() {
    const ulong indices[] = {11, 13, 15, 16, 21, 23, 24, 25,
                             27, 32, 40, 48, 56, 60, 84, 120};
    for (ulong n : indices) {
        sflint::FmpzPoly psi;
        fmpz_poly_cos_minpoly(psi.raw(), n);
        silex::NumberField field = silex::test::field_by_polynomial(
                sflint::FmpzPolyConstRef(psi));
        const slong degree = field.degree();
        assert(degree >= 4);
        silex::Order maximal = maximal_order_of(field);

        sflint::FmpqMat maximal_basis(degree, degree);
        assert(maximal.get_basis(sflint::FmpqMatRef(maximal_basis)));
        // The maximal order again, with basis b_0, b_1 + b_0, b_2 + b_1, ...
        sflint::FmpqMat shifted_basis(degree, degree);
        for (slong i = 0; i < degree; ++i) {
            for (slong j = 0; j < degree; ++j) {
                fmpq_set(fmpq_mat_entry(shifted_basis.raw(), i, j),
                         fmpq_mat_entry(maximal_basis.raw(), i, j));
                if (i > 0) {
                    fmpq_add(fmpq_mat_entry(shifted_basis.raw(), i, j),
                             fmpq_mat_entry(shifted_basis.raw(), i, j),
                             fmpq_mat_entry(maximal_basis.raw(), i - 1, j));
                }
            }
        }
        silex::Order shifted = silex::Order::from_basis(
                field, sflint::FmpqMatConstRef(shifted_basis));
        assert(shifted.is_defined());

        for (const silex::Order* order : {&maximal, &shifted}) {
            silex::detail::CyclotomicGaloisImages images;
            assert(silex::detail::prepare_cyclotomic_galois_images(images,
                                                                   *order));
            assert(images.available && images.real_subfield);
            assert(images.conductor == n);
            std::size_t expected_count = 0;
            for (ulong k = 2; 2 * k < n; ++k) {
                if (n_gcd(k, n) != 1) {
                    continue;
                }
                assert(expected_count < images.exponents.size());
                assert(images.exponents[expected_count] == k);
                sflint::FmpzMat generic(0, 0);
                assert(generic_real_image_matrix(generic, *order, k));
                assert(fmpz_mat_equal(
                               generic.raw(),
                               images.image_matrices[expected_count].raw()) !=
                       0);
                ++expected_count;
            }
            assert(expected_count + 1 == static_cast<std::size_t>(degree));
            assert(images.exponents.size() == expected_count);
            assert(images.image_matrices.size() == expected_count);
        }

        // Z[2x] = Z + 2x Z + 4x^2 Z + ...: sigma_k(2x) = 2 D_k(x) is not in
        // it for some k (for k = 2, 2x^2 - 4), so the preparation fails.
        sflint::FmpqMat scaled_basis(degree, degree);
        for (slong i = 0; i < degree; ++i) {
            fmpq_set_si(fmpq_mat_entry(scaled_basis.raw(), i, i),
                        static_cast<slong>(1) << i, 1);
        }
        silex::Order scaled = silex::Order::from_basis(
                field, sflint::FmpqMatConstRef(scaled_basis));
        assert(scaled.is_defined());
        sflint::FmpzMat generic(0, 0);
        bool any_generic_failure = false;
        for (ulong k = 2; 2 * k < n; ++k) {
            if (n_gcd(k, n) == 1 &&
                !generic_real_image_matrix(generic, scaled, k)) {
                any_generic_failure = true;
            }
        }
        assert(any_generic_failure);
        silex::detail::CyclotomicGaloisImages rejected;
        assert(!silex::detail::prepare_cyclotomic_galois_images(rejected,
                                                                scaled));
    }
    return 0;
}

// Q(zeta_5) with the factor base of prime-ideal norm at most 30: P5, the
// inert prime 2 (norm 16) and the four primes above 11.  pi = 2 + zeta has
// norm Phi_5(-2) = 11, and its conjugates 2 + zeta^k (k = 2, 3, 4) generate
// the other three primes above 11.  The uncapped Galois-image step runs
// from degree kLargeFieldRelationSearchMinDegree on; unless `crossover` is
// set, the setup lowers that degree for its context to 4 (an internal test
// seam) so that the uncapped step runs on Q(zeta_5).  With `crossover` set,
// Q(zeta_5) (degree 4) gets the capped rule below the crossover.
struct Zeta5RelationSetup {
    silex::NumberField field = field_from({1, 1, 1, 1, 1});
    silex::Order order = maximal_order_of(field);
    silex::ClassGroupContext context{order};

    explicit Zeta5RelationSetup(bool crossover = false) {
        sflint::Fmpz bound;
        fmpz_set_ui(bound.raw(), 30);
        silex::FactorBase base(order);
        assert(base.build_prime_ideal_norm_bounded(
                sflint::FmpzConstRef(bound)));
        assert(context.set_factor_base(base));
        assert(context.generator_count() == 6);
        if (!crossover) {
            assert(silex::detail::ClassGroupRelationSearchAccess::
                           set_galois_image_min_degree(context, 4));
        }
    }

    // Tries alpha = pi * sigma_2(pi) as a search candidate of certification
    // `requested` while generator relations are kept unless they duplicate
    // a stored row (the policy of the LLL route), with kernel-unit target
    // `target`.
    void try_pi_sigma2_pi(slong target, bool& goal_reached,
                          silex::CertificationMode requested =
                                  silex::CertificationMode::grh) {
        silex::Element alpha(field);
        assert(alpha.multiply(element_from(field, {2, 1}),
                              element_from(field, {2, 0, 1})));
        try_candidate(alpha, target, goal_reached, requested);
    }

    // Tries `alpha` as try_pi_sigma2_pi does.
    void try_candidate(const silex::Element& alpha,
                       slong target,
                       bool& goal_reached,
                       silex::CertificationMode requested =
                               silex::CertificationMode::grh) {
        silex::OrderElement alpha_order;
        assert(alpha_order.define(order));
        assert(alpha_order.set_element(alpha));
        sflint::FmpzMat coordinates(1, order.degree());
        assert(alpha_order.get_coordinates(sflint::FmpzMatRef(coordinates)));
        using Access = silex::detail::ClassGroupRelationSearchAccess;
        const Access::GeneratorRelationPolicyScope policy(
                context, Access::DependentRelationPolicy::keep_nonduplicate);
        slong candidates_tried = 0;
        slong accepted_relations = context.relation_count();
        bool partial_throttle_exit = false;
        goal_reached = false;
        assert(silex::detail::relation_search::try_coordinate_candidate(
                context, order, coordinates, nullptr,
                silex::ClassGroupRelationSource::Search, target, 100, 100,
                candidates_tried, accepted_relations, requested,
                goal_reached, partial_throttle_exit));
    }

    const silex::detail::CyclotomicGaloisImages& images() {
        const silex::detail::CyclotomicGaloisImages* out =
                silex::detail::ClassGroupRelationSearchAccess::
                        cyclotomic_galois_images(context);
        assert(out != nullptr);
        return *out;
    }
};

// Below degree kLargeFieldRelationSearchMinDegree (30) only fields defined
// by exactly Phi_n of degree at most 20, or exactly psi_n of degree at most
// 18, or either with a factor-base bound of at least 300, get images
// (Silex's own measured gate).
int test_capped_image_gate() {
    static_assert(silex::detail::kLargeFieldRelationSearchMinDegree == 30);
    static_assert(silex::detail::kCappedGaloisImageMaxDegree == 20);
    static_assert(
            silex::detail::kCappedRealCyclotomicGaloisImageMaxDegree == 18);
    static_assert(silex::detail::kCappedGaloisImageMinFactorBaseBound == 300);
    sflint::Fmpz bound;
    const auto selected = [&bound](slong degree, ulong value,
                                   bool real_subfield = false) {
        fmpz_set_ui(bound.raw(), value);
        return silex::detail::capped_galois_images_selected(
                degree, sflint::FmpzConstRef(bound), real_subfield);
    };
    assert(selected(4, 0));
    assert(selected(20, 80));
    assert(!selected(22, 115));
    assert(!selected(24, 299));
    assert(selected(24, 300));
    assert(selected(24, 636));
    assert(selected(5, 0, true));
    assert(selected(18, 154, true));
    assert(!selected(20, 95, true));
    assert(!selected(20, 299, true));
    assert(selected(20, 300, true));
    assert(!selected(22, 299, true));
    assert(selected(29, 373, true));

    // The gate reads the bound the context's factor base was built from,
    // and zero for a base set directly.
    using Access = silex::detail::ClassGroupRelationSearchAccess;
    silex::Order order = maximal_order_of(field_from({1, 1, 1, 1, 1}));
    silex::ClassGroupContext built{order};
    fmpz_set_ui(bound.raw(), 30);
    assert(built.build_factor_base(sflint::FmpzConstRef(bound)));
    assert(fmpz_equal(Access::factor_base_build_bound(built).raw(),
                      bound.raw()));
    const Zeta5RelationSetup set_directly(true);
    assert(fmpz_is_zero(
            Access::factor_base_build_bound(set_directly.context).raw()));
    return 0;
}

// Below the crossover a grh candidate on Q(zeta_5) (degree 4, admitted by
// the gate) gets its images under the capped rule; before full rank the
// cap does not apply, so a + b and two of its images are stored, as in
// test_images_before_full_rank.  A proven candidate gets none at any
// degree.  A field defined by psi_n below the crossover gets them when the
// gate admits it (psi_11, degree 5), and otherwise none and no automorphism
// data (psi_41, degree 20, factor-base bound 30).
int test_images_below_crossover_or_proven() {
    using Access = silex::detail::ClassGroupRelationSearchAccess;
    Zeta5RelationSetup crossover(true);
    assert(Access::galois_image_min_degree(crossover.context) == 30);
    bool goal_reached = false;
    crossover.try_pi_sigma2_pi(100, goal_reached);
    assert(crossover.images().image_candidates == 3);
    assert(crossover.images().image_relations == 2);
    assert(crossover.context.relation_count() == 3);
    assert(Access::galois_image_relations(crossover.context) == 2);
    assert(Access::galois_image_kernel_relations(crossover.context) == 0);
    assert(Access::galois_image_capped_kernel_relations(crossover.context) ==
           0);

    Zeta5RelationSetup proven;
    proven.try_pi_sigma2_pi(100, goal_reached,
                            silex::CertificationMode::proven);
    assert(proven.images().image_candidates == 0);
    assert(proven.context.relation_count() == 1);

    // psi_11, degree 5, admitted by the gate.
    silex::NumberField real_field = field_from({1, 3, -3, -4, 1, 1});
    silex::Order real_order = maximal_order_of(real_field);
    silex::ClassGroupContext real_context{real_order};
    sflint::Fmpz bound;
    fmpz_set_ui(bound.raw(), 30);
    silex::FactorBase base(real_order);
    assert(base.build_prime_ideal_norm_bounded(sflint::FmpzConstRef(bound)));
    assert(real_context.set_factor_base(base));
    silex::OrderElement candidate;
    assert(candidate.define(real_order));
    assert(candidate.set_element(element_from(real_field, {-2, 1})));
    sflint::FmpzMat coordinates(1, real_order.degree());
    assert(candidate.get_coordinates(sflint::FmpzMatRef(coordinates)));
    slong candidates_tried = 0;
    slong accepted_relations = 0;
    bool partial_throttle_exit = false;
    assert(silex::detail::relation_search::try_coordinate_candidate(
            real_context, real_order, coordinates, nullptr,
            silex::ClassGroupRelationSource::Search, 100, 100, 100,
            candidates_tried, accepted_relations,
            silex::CertificationMode::grh, goal_reached,
            partial_throttle_exit));
    const silex::detail::CyclotomicGaloisImages* real_images =
            Access::cyclotomic_galois_images(real_context);
    assert(real_images != nullptr);
    assert(real_images->initialized && real_images->available);
    assert(real_images->real_subfield && real_images->conductor == 11);
    // x - 2 has norm psi_11(2) = 11 and generates the prime above 11, the
    // only one, so its relation raises the rank and its four images
    // D_k(x) - 2 are tried; they give the same row, which does not raise
    // the rank, so none is stored.
    assert(real_images->image_candidates == 4);
    assert(real_images->image_relations == 0);
    assert(real_context.relation_count() == 1);

    // psi_41, degree 20: the gate excludes it at this bound.
    silex::NumberField excluded_field = field_from(
            {1, -10, -55, 165, 495, -792, -1716, 1716, 3003, -2002, -3003,
             1365, 1820, -560, -680, 136, 153, -18, -19, 1, 1});
    silex::Order excluded_order = maximal_order_of(excluded_field);
    silex::ClassGroupContext excluded_context{excluded_order};
    silex::FactorBase excluded_base(excluded_order);
    assert(excluded_base.build_prime_ideal_norm_bounded(
            sflint::FmpzConstRef(bound)));
    assert(excluded_context.set_factor_base(excluded_base));
    silex::OrderElement excluded_candidate;
    assert(excluded_candidate.define(excluded_order));
    assert(excluded_candidate.set_element(
            element_from(excluded_field, {2, 1})));
    sflint::FmpzMat excluded_coordinates(1, excluded_order.degree());
    assert(excluded_candidate.get_coordinates(
            sflint::FmpzMatRef(excluded_coordinates)));
    candidates_tried = 0;
    accepted_relations = 0;
    assert(silex::detail::relation_search::try_coordinate_candidate(
            excluded_context, excluded_order, excluded_coordinates, nullptr,
            silex::ClassGroupRelationSource::Search, 100, 100, 100,
            candidates_tried, accepted_relations,
            silex::CertificationMode::grh, goal_reached,
            partial_throttle_exit));
    const silex::detail::CyclotomicGaloisImages* excluded_images =
            Access::cyclotomic_galois_images(excluded_context);
    assert(excluded_images != nullptr);
    assert(excluded_images->initialized && !excluded_images->available);
    assert(excluded_images->image_matrices.empty());
    assert(excluded_images->image_candidates == 0);
    return 0;
}

// The capped rule at full rank: in a round of relation target 0 the kernel
// images stop once 0 + |G| - 1 = 3 are stored, and they count toward the
// kernel-unit target (galois_image_capped_kernel_relations, not
// galois_image_kernel_relations).  The three images of a + b fill the cap,
// so the next relation, 2a + b from pi^2 sigma_2(pi), gets no image tried.
int test_capped_images_at_full_rank() {
    using Access = silex::detail::ClassGroupRelationSearchAccess;
    Zeta5RelationSetup setup(true);
    for (const silex::Element& generator :
         {element_from(setup.field, {2}), element_from(setup.field, {1, -1}),
          element_from(setup.field, {2, 1}),
          element_from(setup.field, {2, 0, 1}),
          element_from(setup.field, {2, 0, 0, 1}),
          element_from(setup.field, {1, -1, -1, -1})}) {
        assert(setup.context.try_append_generator_relation(generator));
    }
    assert(setup.context.relation_rank() == 6);
    Access::start_galois_image_round(setup.context, 0);
    assert(Access::galois_image_round_kernel_limit(setup.context) == 0);

    bool goal_reached = false;
    setup.try_pi_sigma2_pi(100, goal_reached);
    assert(setup.images().image_candidates == 3);
    assert(setup.images().image_relations == 3);
    assert(setup.context.relation_count() == 10);
    assert(Access::galois_image_relations(setup.context) == 3);
    assert(Access::galois_image_kernel_relations(setup.context) == 0);
    assert(Access::galois_image_capped_kernel_relations(setup.context) == 3);

    silex::Element pi(setup.field);
    silex::Element alpha(setup.field);
    assert(pi.multiply(element_from(setup.field, {2, 1}),
                       element_from(setup.field, {2, 1})));
    assert(alpha.multiply(pi, element_from(setup.field, {2, 0, 1})));
    setup.try_candidate(alpha, 100, goal_reached);
    assert(setup.context.relation_count() == 11);
    assert(setup.images().image_candidates == 3);
    assert(Access::galois_image_capped_kernel_relations(setup.context) == 3);

    // A new round moves the cap to 3 + 0 + 3 = 6, so the images of the next
    // relation, a + 2b from pi sigma_2(pi)^2, are tried again.
    Access::start_galois_image_round(setup.context, 0);
    assert(Access::galois_image_round_kernel_limit(setup.context) == 3);
    silex::Element sigma2_pi(setup.field);
    assert(sigma2_pi.multiply(element_from(setup.field, {2, 0, 1}),
                              element_from(setup.field, {2, 0, 1})));
    assert(alpha.multiply(element_from(setup.field, {2, 1}), sigma2_pi));
    setup.try_candidate(alpha, 100, goal_reached);
    assert(setup.images().image_candidates == 6);
    assert(Access::galois_image_capped_kernel_relations(setup.context) == 6);

    Access::start_galois_image_round(setup.context, -1);
    assert(Access::galois_image_round_kernel_limit(setup.context) == -1);
    return 0;
}

// Before full modular rank an image is kept only when it raises the rank
// (reference add_rel_i with m = NULL, buch2.c:2350-2351; the generator
// path has no surplus allowance).  With P11 = a, b, c, d for pi,
// sigma_2(pi), sigma_4(pi), sigma_3(pi), alpha = pi * sigma_2(pi) gives
// a + b and its images b + c, a + d and c + d; any two of the images span
// the third with a + b, so the third is not kept.
int test_images_before_full_rank() {
    Zeta5RelationSetup setup;
    bool goal_reached = false;
    setup.try_pi_sigma2_pi(100, goal_reached);
    assert(!goal_reached);
    assert(setup.images().image_candidates == 3);
    assert(setup.images().image_relations == 2);
    assert(setup.context.relation_count() == 3);
    assert(setup.context.relation_rank() == 3);
    using Access = silex::detail::ClassGroupRelationSearchAccess;
    assert(Access::galois_image_relations(setup.context) == 2);
    assert(Access::galois_image_kernel_relations(setup.context) == 0);
    return 0;
}

// At full modular rank every stored relation gets its images, and every
// image that is not already known is kept (buch2.c:2294, 2350).  The
// images b + c, a + d and c + d of alpha are new rows, so all three are
// stored; none raises the rank, so all three are kernel images, which the
// kernel-unit target leaves out.
int test_images_at_full_rank() {
    Zeta5RelationSetup setup;
    for (const silex::Element& generator :
         {element_from(setup.field, {2}), element_from(setup.field, {1, -1}),
          element_from(setup.field, {2, 1}),
          element_from(setup.field, {2, 0, 1}),
          element_from(setup.field, {2, 0, 0, 1}),
          element_from(setup.field, {1, -1, -1, -1})}) {
        assert(setup.context.try_append_generator_relation(generator));
    }
    assert(setup.context.relation_count() == 6);
    assert(setup.context.relation_rank() == 6);

    bool goal_reached = false;
    setup.try_pi_sigma2_pi(2, goal_reached);
    assert(setup.images().image_candidates == 3);
    assert(setup.images().image_relations == 3);
    assert(setup.context.relation_count() == 10);
    assert(setup.context.relation_rank() == 6);
    using Access = silex::detail::ClassGroupRelationSearchAccess;
    assert(Access::galois_image_relations(setup.context) == 3);
    assert(Access::galois_image_kernel_relations(setup.context) == 3);
    assert(Access::capped_relation_count(setup.context) == 7);
    return 0;
}

// The admission-cache path (the port of the reference relation cache)
// admits each image as a non-random relation, as reference add_rel_i with
// m = NULL: one that raises the rank, or a dependent one while the
// surplus allowance relsup is open (buch2.c:2351-2361).  Initialization
// stores the rational-prime relations of 5, 2 and 11 (the last is
// a + b + c + d), so after a + b and its image b + c the images a + d and
// c + d are dependent and stored under the allowance.
int test_admission_cache_images() {
    Zeta5RelationSetup setup;
    silex::detail::RelationAdmissionCache cache;
    assert(silex::detail::initialize_relation_admission_cache(
            setup.context, cache, setup.order, 3));
    assert(setup.context.relation_count() == 3);
    assert(cache.missing == 3);
    assert(cache.relation_surplus == 3);

    silex::Element alpha(setup.field);
    assert(alpha.multiply(element_from(setup.field, {2, 1}),
                          element_from(setup.field, {2, 0, 1})));
    silex::OrderElement alpha_order;
    assert(alpha_order.define(setup.order));
    assert(alpha_order.set_element(alpha));
    sflint::FmpzMat coordinates(1, setup.order.degree());
    assert(alpha_order.get_coordinates(sflint::FmpzMatRef(coordinates)));
    sflint::Fmpz den;
    fmpz_one(den.raw());
    slong candidates_tried = 0;
    slong accepted_relations = 0;
    bool goal_reached = false;
    bool partial_throttle_exit = false;
    assert(silex::detail::relation_search::try_coordinate_candidate_den(
            setup.context, setup.order, coordinates,
            sflint::FmpzConstRef(den), nullptr,
            silex::ClassGroupRelationSource::Search, 100, 100, 100,
            candidates_tried, accepted_relations,
            silex::CertificationMode::grh, goal_reached,
            partial_throttle_exit, &cache));
    assert(setup.images().image_candidates == 3);
    assert(setup.images().image_relations == 3);
    assert(setup.context.relation_count() == 7);
    assert(accepted_relations == 4);
    assert(cache.missing == 1);
    assert(cache.relation_surplus == 1);
    using Access = silex::detail::ClassGroupRelationSearchAccess;
    assert(Access::galois_image_kernel_relations(setup.context) == 2);
    assert(Access::capped_relation_count(setup.context) == 4);
    return 0;
}

// A Galois image is left out of the relation cap as an image
// (galois_image_relations) only, never also as a rank-neutral relation of
// the grh small-field attempt (relation_candidate.cpp,
// relation_left_out_of_cap), even when it is stored below full rank without
// raising it.  In the run of test_admission_cache_images the images a + d
// and c + d are such relations; with a rank-neutral limit set on the
// context, as on that attempt, the counts are unchanged and no relation is
// left out as rank-neutral.
int test_admission_cache_images_not_left_out_as_rank_neutral() {
    using Access = silex::detail::ClassGroupRelationSearchAccess;
    Zeta5RelationSetup setup;
    silex::detail::RelationAdmissionCache cache;
    assert(silex::detail::initialize_relation_admission_cache(
            setup.context, cache, setup.order, 3));
    assert(Access::set_rank_neutral_relation_limit(setup.context, 100));

    silex::Element alpha(setup.field);
    assert(alpha.multiply(element_from(setup.field, {2, 1}),
                          element_from(setup.field, {2, 0, 1})));
    silex::OrderElement alpha_order;
    assert(alpha_order.define(setup.order));
    assert(alpha_order.set_element(alpha));
    sflint::FmpzMat coordinates(1, setup.order.degree());
    assert(alpha_order.get_coordinates(sflint::FmpzMatRef(coordinates)));
    sflint::Fmpz den;
    fmpz_one(den.raw());
    slong candidates_tried = 0;
    slong accepted_relations = 0;
    bool goal_reached = false;
    bool partial_throttle_exit = false;
    assert(silex::detail::relation_search::try_coordinate_candidate_den(
            setup.context, setup.order, coordinates,
            sflint::FmpzConstRef(den), nullptr,
            silex::ClassGroupRelationSource::Search, 100, 100, 100,
            candidates_tried, accepted_relations,
            silex::CertificationMode::grh, goal_reached,
            partial_throttle_exit, &cache));
    assert(setup.images().image_relations == 3);
    assert(setup.context.relation_count() == 7);
    assert(cache.missing == 1);
    assert(Access::galois_image_kernel_relations(setup.context) == 2);
    assert(Access::uncapped_rank_neutral_relations(setup.context) == 0);
    assert(accepted_relations == 4);
    assert(Access::capped_relation_count(setup.context) == 4);
    return 0;
}

struct ClassUnitRun {
    bool computed = false;
    silex::CertificationMode certification = silex::CertificationMode::unknown;
    slong class_order = 0;
    slong image_candidates = 0;
    slong image_relations = 0;
    sflint::Arb regulator;
};

ClassUnitRun class_unit_run(const silex::Order& order,
                            silex::CertificationMode requested) {
    ClassUnitRun run;
    sflint::Fmpz minkowski;
    assert(silex::factor_base_class_group_bound(sflint::FmpzRef(minkowski),
                                               order));
    silex::ClassGroupComputeOptions options;
    options.max_candidates = 5000;
    options.max_relations = 500;
    options.zeta_bf_max_cutoff = 20000;
    options.requested_certification = requested;
    silex::ClassGroupContext context;
    silex::OrderUnitGroup units;
    run.computed = units.compute_with_class_group(
            context, order, sflint::FmpzConstRef(minkowski), options, 128);
    if (!run.computed) {
        return run;
    }
    run.certification = context.certification_status();
    sflint::Fmpz class_order;
    assert(context.order(sflint::FmpzRef(class_order)));
    assert(sflint::fmpz_fits_si(class_order));
    run.class_order = sflint::fmpz_get_si(class_order);
    assert(units.regulator(sflint::ArbRef(run.regulator)));
    const silex::detail::CyclotomicGaloisImages* images =
            silex::detail::ClassGroupRelationSearchAccess::
                    cyclotomic_galois_images(context);
    assert(images != nullptr);
    run.image_candidates = images->image_candidates;
    run.image_relations = images->image_relations;
    return run;
}

// A grh class/unit run adds image relations on Q(zeta_64) (degree 32, at
// least the crossover; class group Z/17, Washington, Introduction to
// Cyclotomic Fields, class number tables) and tries images under the capped
// rule on Q(zeta_8) (degree 4, below it, admitted by the gate; h = 1).
// The capped images leave the regulator unchanged: it overlaps that of a
// proven run, which gets no images, and contains the known value
// 2 log(1 + sqrt 2) = 1.76274717403908605...: the unit index of Q(zeta_8)
// over Q(sqrt 2) is 1 for the prime power 8 (Washington, Introduction to
// Cyclotomic Fields, Corollary 4.13), so 1 + sqrt 2 is a fundamental unit.
int test_class_unit_runs() {
    silex::Order small = maximal_order_of(field_from({1, 0, 0, 0, 1}));
    const ClassUnitRun below =
            class_unit_run(small, silex::CertificationMode::grh);
    assert(below.computed);
    assert(below.certification == silex::CertificationMode::grh);
    assert(below.class_order == 1);
    assert(below.image_candidates > 0);
    assert(below.image_candidates >= below.image_relations);
    const ClassUnitRun no_images =
            class_unit_run(small, silex::CertificationMode::proven);
    assert(no_images.computed);
    assert(no_images.class_order == 1);
    assert(no_images.image_candidates == 0);
    assert(arb_overlaps(below.regulator.raw(), no_images.regulator.raw()) !=
           0);
    sflint::Arb expected;
    arb_sqrt_ui(expected.raw(), 2, 128);
    arb_add_ui(expected.raw(), expected.raw(), 1, 128);
    arb_log(expected.raw(), expected.raw(), 128);
    arb_mul_2exp_si(expected.raw(), expected.raw(), 1);
    assert(arb_overlaps(below.regulator.raw(), expected.raw()) != 0);
    assert(arb_rel_accuracy_bits(below.regulator.raw()) > 32);

    silex::Order large = maximal_order_of(field_from(
            {1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
             0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1}));
    const ClassUnitRun above =
            class_unit_run(large, silex::CertificationMode::grh);
    assert(above.computed);
    assert(above.certification == silex::CertificationMode::grh);
    assert(above.class_order == 17);
    assert(above.image_relations > 0);
    assert(above.image_candidates >= above.image_relations);
    return 0;
}

// prepare_field_automorphism_images on fields not given as Phi_n or psi_n
// finds every automorphism of the field (counts from GP 2.17
// #nfgaloisconj(f)) and nothing on a field with none: the image matrices,
// with the identity, are closed under products, as the matrices of a group
// of automorphisms of the order must be, and none is the identity.
int test_field_automorphism_images() {
    struct Row {
        std::initializer_list<slong> coefficients;
        std::size_t automorphisms;
    };
    const Row rows[] = {
            // x^4 - 10x^3 - 6x^2 + 10x + 1 (simplest quartic, t = 10),
            // cyclic of order 4.
            {{1, 10, -6, -10, 1}, 4},
            // x^4 - 7: only x -> -x.
            {{-7, 0, 0, 0, 1}, 2},
            // x^8 - 3x^6 + 8x^4 - 3x^2 + 1, Q(i, sqrt(-3), sqrt(5)).
            {{1, 0, -3, 0, 8, 0, -3, 0, 1}, 8},
            // The cyclic degree 10 field of corpus row
            // cyclotomic_real_q10_c11_deg10 (not given as psi_n): f has no
            // root modulo any of the 15 primes the order bound tests (103 to
            // 179), so the lifting prime comes from the search past them;
            // the first unramified prime with a root is 197 (10 roots).
            {{238831, -228566, -128567, 146666, -15113, -13352, 2746, 334,
              -97, -2, 1},
             10},
            // x^5 - 3 and x^3 - x - 1: trivial automorphism group.
            {{-3, 0, 0, 0, 0, 1}, 1},
            {{-1, -1, 0, 1}, 1},
    };
    for (const Row& row : rows) {
        silex::NumberField field = field_from(row.coefficients);
        silex::Order order(field);
        assert(order.maximal_order(silex::test::equation_order(field)));
        silex::detail::CyclotomicGaloisImages images;
        assert(silex::detail::prepare_field_automorphism_images(images,
                                                                order));
        assert(images.initialized);
        assert(images.order.has_same_data(order));
        assert(images.available == (row.automorphisms > 1));
        assert(images.image_matrices.size() == row.automorphisms - 1);
        const slong n = order.degree();
        std::vector<sflint::FmpzMat> group;
        group.emplace_back(n, n);
        fmpz_mat_one(group.back().raw());
        for (const sflint::FmpzMat& matrix : images.image_matrices) {
            assert(fmpz_mat_nrows(matrix.raw()) == n &&
                   fmpz_mat_ncols(matrix.raw()) == n);
            assert(!fmpz_mat_is_one(matrix.raw()));
            group.emplace_back(n, n);
            fmpz_mat_set(group.back().raw(), matrix.raw());
        }
        sflint::FmpzMat product(n, n);
        for (const sflint::FmpzMat& a : group) {
            for (const sflint::FmpzMat& b : group) {
                fmpz_mat_mul(product.raw(), a.raw(), b.raw());
                bool found = false;
                for (const sflint::FmpzMat& c : group) {
                    found = found || fmpz_mat_equal(product.raw(), c.raw());
                }
                assert(found);
            }
        }
    }
    return 0;
}

// Below the crossover the capped image gate admits a grh field of degree
// at least kCappedFieldAutomorphismImageMinDegree defined by neither Phi_n
// nor psi_n when its factor base is complete and the automorphism finder
// finds an automorphism: after one grh candidate on the cyclic degree 10
// field of corpus row cyclotomic_real_q10_c11_deg10, with the base of
// prime-ideal norm at most 250 (complete: the field is normal, and the
// primes 2, 3 and 11 give primes of norm 32, 243 and 121; GP 2.17
// idealprimedec), the context holds the finder's nine non-identity
// automorphisms.  At norm bound 30 its base has no prime ideal (none of
// norm at most 30), so it is not complete and the field records no
// images without running the finder.  A degree 9 field without automorphisms
// (x^9 - 2: its only real root generates it, so Aut is trivial) records
// none, and so does the degree 8 field Q(i, sqrt(-3), sqrt(5)), which has
// eight automorphisms but is below the floor, without building any data.
int test_finder_image_gate() {
    static_assert(silex::detail::kCappedFieldAutomorphismImageMinDegree == 9);
    using Access = silex::detail::ClassGroupRelationSearchAccess;
    struct Row {
        std::initializer_list<slong> coefficients;
        ulong bound;
        std::size_t images;
    };
    const Row rows[] = {
            {{238831, -228566, -128567, 146666, -15113, -13352, 2746, 334,
              -97, -2, 1},
             250,
             9},
            {{238831, -228566, -128567, 146666, -15113, -13352, 2746, 334,
              -97, -2, 1},
             30,
             0},
            {{-2, 0, 0, 0, 0, 0, 0, 0, 0, 1}, 250, 0},
            {{1, 0, -3, 0, 8, 0, -3, 0, 1}, 250, 0},
    };
    for (const Row& row : rows) {
        silex::NumberField field = field_from(row.coefficients);
        silex::Order order(field);
        assert(order.maximal_order(silex::test::equation_order(field)));
        silex::ClassGroupContext context{order};
        sflint::Fmpz bound;
        fmpz_set_ui(bound.raw(), row.bound);
        silex::FactorBase base(order);
        assert(base.build_prime_ideal_norm_bounded(
                sflint::FmpzConstRef(bound)));
        assert(context.set_factor_base(base));
        silex::OrderElement candidate;
        assert(candidate.define(order));
        assert(candidate.set_element(element_from(field, {2, 1})));
        sflint::FmpzMat coordinates(1, order.degree());
        assert(candidate.get_coordinates(sflint::FmpzMatRef(coordinates)));
        slong candidates_tried = 0;
        slong accepted_relations = 0;
        bool goal_reached = false;
        bool partial_throttle_exit = false;
        assert(silex::detail::relation_search::try_coordinate_candidate(
                context, order, coordinates, nullptr,
                silex::ClassGroupRelationSource::Search, 100, 100, 100,
                candidates_tried, accepted_relations,
                silex::CertificationMode::grh, goal_reached,
                partial_throttle_exit));
        const silex::detail::CyclotomicGaloisImages* images =
                Access::cyclotomic_galois_images(context);
        assert(images != nullptr);
        assert(images->initialized);
        assert(images->order.has_same_data(order));
        assert(images->available == (row.images > 0));
        assert(images->image_matrices.size() == row.images);
        assert(!images->real_subfield && images->exponents.empty());
    }
    return 0;
}

// field_automorphism_order_bound_prefix over the first k primes the order
// bound of prepare_field_automorphism_images tests (those after 101 not
// dividing disc(f)): a multiple of the full 15-prime bound and of |Aut(K)|
// for every k, the degree n on a normal field for every k, and above the
// full bound where the prefix misses the primes that lower it.  Root counts
// of f modulo p and automorphism counts from GP 2.17: polrootsmod(f, p);
// #nfgaloisconj(f).
int test_field_automorphism_order_bound_prefix() {
    struct Row {
        std::initializer_list<slong> coefficients;
        slong automorphisms;
        slong full_bound;
        slong three_prime_bound;
    };
    const Row rows[] = {
            // x^4 - 10x^3 - 6x^2 + 10x + 1 (simplest quartic, t = 10),
            // cyclic of order 4: normal.
            {{1, 10, -6, -10, 1}, 4, 4, 4},
            // x^4 - 7: 2 roots modulo 103, the first prime tested.
            {{-7, 0, 0, 0, 1}, 2, 2, 2},
            // x^4 - 5: no root modulo 103 or 107 and 4 modulo 109; the
            // first prime with 2 roots is 131, the sixth tested.
            {{-5, 0, 0, 0, 1}, 2, 2, 4},
            // x^5 - 3: trivial automorphism group.
            {{-3, 0, 0, 0, 0, 1}, 1, 1, 1},
    };
    for (const Row& row : rows) {
        silex::NumberField field = field_from(row.coefficients);
        silex::Order order(field);
        assert(order.maximal_order(silex::test::equation_order(field)));
        slong full = 0;
        assert(silex::detail::field_automorphism_order_bound_prefix(
                full, order, 15));
        assert(full == row.full_bound);
        slong three = 0;
        assert(silex::detail::field_automorphism_order_bound_prefix(
                three, order, 3));
        assert(three == row.three_prime_bound);
        for (slong k = 0; k <= 16; ++k) {
            slong prefix = 0;
            assert(silex::detail::field_automorphism_order_bound_prefix(
                    prefix, order, k));
            assert(prefix >= 1 && prefix <= order.degree());
            assert(prefix % full == 0 && full % row.automorphisms == 0);
            assert(row.automorphisms != order.degree() ||
                   prefix == order.degree());
        }
    }
    return 0;
}

}  // namespace

int main() {
    if (test_detection() != 0 || test_image_matrices() != 0 ||
        test_index_permutation_images_match_generic() != 0 ||
        test_real_subfield_images() != 0 ||
        test_real_subfield_images_match_generic() != 0 ||
        test_factor_base_stability() != 0 ||
        test_capped_image_gate() != 0 ||
        test_images_below_crossover_or_proven() != 0 ||
        test_capped_images_at_full_rank() != 0 ||
        test_images_before_full_rank() != 0 ||
        test_images_at_full_rank() != 0 ||
        test_admission_cache_images() != 0 ||
        test_admission_cache_images_not_left_out_as_rank_neutral() != 0 ||
        test_class_unit_runs() != 0 ||
        test_field_automorphism_images() != 0 ||
        test_finder_image_gate() != 0 ||
        test_field_automorphism_order_bound_prefix() != 0) {
        return 1;
    }
    return 0;
}
