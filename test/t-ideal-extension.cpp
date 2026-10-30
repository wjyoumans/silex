// Extension of ideals from an order to an overorder (detail::ideal_extend)
// and its interplay with contraction (detail::ideal_contract).

#include <flint/fmpq_mat.h>
#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>

#include <silex/element.hpp>
#include <silex/flint/fmpq_mat.hpp>
#include <silex/flint/fmpq_poly.hpp>
#include <silex/flint/fmpz.hpp>
#include <silex/flint/fmpz_mat.hpp>
#include <silex/ideal.hpp>
#include <silex/ideal_factorization.hpp>
#include <silex/order.hpp>
#include <silex/order_element.hpp>
#include <silex/prime_ideal.hpp>

#include "ideal/ideal_extension_internal.hpp"
#include "order/order_internal.hpp"
#include "test_support.hpp"

#include <cassert>
#include <cstdio>

namespace {
namespace sflint = silex::flint;

silex::NumberField field_from_coefficients(const slong* coefficients,
                                           slong length) noexcept {
    sflint::FmpqPoly polynomial;
    for (slong i = 0; i < length; ++i) {
        sflint::fmpq_poly_set_coeff_si(polynomial, i, coefficients[i]);
    }
    return silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(polynomial));
}

silex::Order maximal_order_of(const silex::Order& order) noexcept {
    silex::Order maximal(*order.parent());
    assert(maximal.maximal_order(order));
    return maximal;
}

// f * O as an ideal of O.
silex::Ideal scalar_ideal(const silex::Order& order, slong scalar) noexcept {
    silex::OrderElement generator(order);
    assert(generator.set_si(scalar));
    silex::Ideal out(order);
    assert(out.set_principal(generator));
    return out;
}

// The ideal of `order` with Z-basis rows[i] / den, each row in power-basis
// coordinates, as the gp helper `pb` below prints it.
silex::Ideal ideal_from_power_rows(const silex::Order& order,
                                   const slong* rows,
                                   slong den) noexcept {
    const slong n = order.degree();
    sflint::FmpqMat basis(n, n);
    sflint::FmpqMat basis_inv(n, n);
    sflint::FmpqMat generators(n, n);
    sflint::FmpqMat coordinates(n, n);
    sflint::FmpzMat integral(n, n);
    assert(order.get_basis(sflint::FmpqMatRef(basis)));
    assert(::fmpq_mat_inv(basis_inv.raw(), basis.raw()) != 0);
    for (slong i = 0; i < n; ++i) {
        for (slong j = 0; j < n; ++j) {
            ::fmpq_set_si(fmpq_mat_entry(generators.raw(), i, j),
                          rows[i * n + j], static_cast<ulong>(den));
        }
    }
    ::fmpq_mat_mul(coordinates.raw(), generators.raw(), basis_inv.raw());
    assert(::fmpq_mat_get_fmpz_mat(integral.raw(), coordinates.raw()) != 0);
    silex::Ideal out(order);
    assert(out.set_hnf(sflint::FmpzMatConstRef(integral)));
    return out;
}

// p O + g(alpha) O for a polynomial g with integer coefficients, alpha the
// field generator; `order` must contain alpha.
silex::Ideal two_generator_ideal(const silex::Order& order,
                                 slong p,
                                 const slong* g,
                                 slong g_length) noexcept {
    sflint::FmpqPoly polynomial;
    for (slong i = 0; i < g_length; ++i) {
        sflint::fmpq_poly_set_coeff_si(polynomial, i, g[i]);
    }
    silex::Element element(*order.parent());
    assert(element.set_fmpq_poly(sflint::FmpqPolyConstRef(polynomial)));
    silex::OrderElement generator(order);
    assert(generator.set_element(element));
    silex::Ideal principal(order);
    assert(principal.set_principal(generator));
    silex::Ideal out(order);
    assert(out.add(scalar_ideal(order, p), principal));
    return out;
}

// a O + b O for pseudorandom a, b given by their coordinates in the basis of
// `order` (entries in [-6, 6]).
silex::Ideal pseudorandom_ideal(const silex::Order& order,
                                slong seed) noexcept {
    const slong n = order.degree();
    silex::Ideal out(order);
    bool first = true;
    for (slong g = 0; g < 2; ++g) {
        sflint::FmpzMat coordinates(1, n);
        bool zero = true;
        for (slong j = 0; j < n; ++j) {
            const slong c =
                    ((seed * (31 + 7 * j) + 11 * g * (j + 1) + 5 * j * j + 3) %
                     13) - 6;
            ::fmpz_set_si(fmpz_mat_entry(coordinates.raw(), 0, j), c);
            zero = zero && c == 0;
        }
        if (zero) {
            ::fmpz_set_si(fmpz_mat_entry(coordinates.raw(), 0, 0), seed + 2);
        }
        silex::OrderElement generator(order);
        assert(generator.set_coordinates(sflint::FmpzMatConstRef(coordinates)));
        silex::Ideal principal(order);
        assert(principal.set_principal(generator));
        if (first) {
            assert(out.set(principal));
            first = false;
        } else {
            silex::Ideal sum(order);
            assert(sum.add(out, principal));
            assert(out.set(sum));
        }
    }
    return out;
}

// One prime of O_K, in power-basis rows over `den`, with its exponent.
struct ExpectedPrime {
    slong den;
    slong rows[9];
    slong exponent;
};

// extend(P) factors in O_K exactly as `expected` lists: same primes (as
// lattices) and exponents, and each prime is one of decompose_prime(O_K, p).
void check_extended_factorization(const silex::Ideal& extended,
                                  const silex::Order& maximal,
                                  slong p,
                                  const ExpectedPrime* expected,
                                  slong expected_count) noexcept {
    silex::IdealFactorization factorization(maximal);
    assert(factorization.factor(extended));
    assert(factorization.length() == expected_count);

    sflint::Fmpz prime_p;
    sflint::fmpz_set_si(sflint::FmpzRef(prime_p), p);
    silex::PrimeIdealList primes;
    assert(silex::decompose_prime(primes, maximal,
                                  sflint::FmpzConstRef(prime_p)));

    for (slong i = 0; i < expected_count; ++i) {
        silex::Ideal want = ideal_from_power_rows(maximal, expected[i].rows,
                                                  expected[i].den);
        bool found = false;
        for (slong k = 0; k < factorization.length(); ++k) {
            silex::PrimeIdeal prime(maximal);
            silex::Ideal got(maximal);
            slong exponent = 0;
            assert(factorization.prime(prime, k));
            assert(factorization.exponent(exponent, k));
            assert(prime.get_ideal(got));
            if (!got.equal(want)) {
                continue;
            }
            assert(!found);
            found = true;
            assert(exponent == expected[i].exponent);
            slong valuation = -1;
            assert(prime.valuation(valuation, extended));
            assert(valuation == expected[i].exponent);
        }
        assert(found);

        bool listed = false;
        for (slong k = 0; k < primes.size(); ++k) {
            silex::Ideal candidate(maximal);
            assert(primes.at(k)->get_ideal(candidate));
            listed = listed || candidate.equal(want);
        }
        assert(listed);
    }
}

// For Z + f O_K: the conductor F is f O_K as an ideal of O, F O_K = f O_K,
// and contracting f O_K gives F back.
void check_quadratic_conductor_round_trip(slong radicand,
                                          slong conductor) noexcept {
    silex::NumberField field = silex::test::quadratic_field(radicand);
    sflint::Fmpz f;
    sflint::fmpz_set_si(sflint::FmpzRef(f), conductor);
    silex::Order order =
            silex::Order::quadratic_order(field, sflint::FmpzConstRef(f));
    assert(order.is_defined());
    sflint::Fmpz recorded;
    assert(order.quadratic_conductor(sflint::FmpzRef(recorded)));
    assert(sflint::fmpz_equal_si(recorded, conductor));
    silex::Order maximal = maximal_order_of(order);

    silex::Ideal f_order(order);
    assert(silex::detail::order_conductor(f_order, order, maximal));

    silex::Ideal extended(maximal);
    assert(silex::detail::ideal_extend(extended, f_order, maximal));
    assert(extended.parent()->has_same_data(maximal));
    assert(extended.equal(scalar_ideal(maximal, conductor)));

    silex::Ideal contracted(order);
    assert(silex::detail::ideal_contract(contracted, extended, order));
    assert(contracted.equal(f_order));
}

int test_conductor_round_trip_quadratic() {
    check_quadratic_conductor_round_trip(5, 2);  // Z[sqrt(5)]: F = 2 O_K
    check_quadratic_conductor_round_trip(2, 3);  // Z[3 sqrt(2)]: F = 3 O_K
    check_quadratic_conductor_round_trip(-3, 5);
    check_quadratic_conductor_round_trip(13, 6);
    return 0;
}

// The conductor is an ideal of O_K, so F O_K = F as a lattice and
// contraction returns F.  For x^3 - 54, F = 9 O_K; for x^3 - x - 216 it is
// the ideal checked in t-order.cpp, of norm 4 in O_K (2 in Z[alpha]).
int test_conductor_round_trip_cubic() {
    const slong polynomials[2][4] = {{-54, 0, 0, 1}, {-216, -1, 0, 1}};
    for (const slong* coefficients : polynomials) {
        silex::NumberField field = field_from_coefficients(coefficients, 4);
        silex::Order order = silex::test::equation_order(field);
        silex::Order maximal = maximal_order_of(order);
        silex::Ideal conductor(order);
        assert(silex::detail::order_conductor(conductor, order, maximal));
        silex::Ideal extended(maximal);
        assert(silex::detail::ideal_extend(extended, conductor, maximal));
        silex::Ideal contracted(order);
        assert(silex::detail::ideal_contract(contracted, extended, order));
        assert(contracted.equal(conductor));
        sflint::Fmpz order_norm;
        sflint::Fmpz extended_norm;
        assert(conductor.norm(sflint::FmpzRef(order_norm)));
        assert(extended.norm(sflint::FmpzRef(extended_norm)));
        // [O : F] = [O_K : F] / [O_K : O].
        sflint::Fmpz index;
        assert(silex::order_index(sflint::FmpzRef(index), order, maximal));
        ::fmpz_mul(order_norm.raw(), order_norm.raw(), index.raw());
        assert(::fmpz_equal(order_norm.raw(), extended_norm.raw()) != 0);
    }
    {
        silex::NumberField field = field_from_coefficients(polynomials[0], 4);
        silex::Order order = silex::test::equation_order(field);
        silex::Order maximal = maximal_order_of(order);
        silex::Ideal conductor(order);
        assert(silex::detail::order_conductor(conductor, order, maximal));
        silex::Ideal extended(maximal);
        assert(silex::detail::ideal_extend(extended, conductor, maximal));
        assert(extended.equal(scalar_ideal(maximal, 9)));
    }
    return 0;
}

// Primes P = (p, g(alpha)) of an equation order Z[alpha] extended to O_K,
// against the external reference GP 2.17.4.  Every P below has norm
// p^deg(g), so g divides f mod p and Z[alpha]/P = F_p[x]/(g); g is also
// irreducible mod p (it is linear, or x^2 - x + 1 mod 5, whose discriminant
// -3 = 2 is not a square mod 5), so Z[alpha]/P is a field and P is prime.  The gp
// values were computed with
//   pb(nf,I)={my(n=poldegree(nf.pol),
//       B=matrix(n,n,i,j,polcoeff(lift(nfbasistoalg(nf,I[,j])),i-1)),
//       d=denominator(B));[d,mathnf(d*B)~]};
//   ext(f,p,g)={my(nf=nfinit(f),I=idealhnf(nf,p,g),F=idealfactor(nf,I));
//       print(pb(nf,I));
//       for(k=1,#F~,print(F[k,2]," ",pb(nf,idealhnf(nf,F[k,1]))))};
// where idealhnf(nf,p,g) is the O_K-ideal generated by p and g(alpha), that
// is P O_K, and pb prints [d, R]: the rows of R over d are a Z-basis in
// power-basis coordinates.
struct PrimeCase {
    slong p;
    slong g[3];
    slong g_length;
    slong norm;
    ExpectedPrime extended;
    slong prime_count;
    ExpectedPrime primes[2];
};

void check_prime_cases(const slong* coefficients,
                       slong length,
                       const PrimeCase* cases,
                       slong case_count) noexcept {
    silex::NumberField field = field_from_coefficients(coefficients, length);
    silex::Order order = silex::test::equation_order(field);
    silex::Order maximal = maximal_order_of(order);
    for (slong c = 0; c < case_count; ++c) {
        const PrimeCase& item = cases[c];
        silex::Ideal prime =
                two_generator_ideal(order, item.p, item.g, item.g_length);
        sflint::Fmpz norm;
        assert(prime.norm(sflint::FmpzRef(norm)));
        assert(sflint::fmpz_equal_si(norm, item.norm));

        silex::Ideal extended(maximal);
        assert(silex::detail::ideal_extend(extended, prime, maximal));
        assert(extended.equal(ideal_from_power_rows(
                maximal, item.extended.rows, item.extended.den)));
        check_extended_factorization(extended, maximal, item.p, item.primes,
                                     item.prime_count);

        // contract(P O_K) contains P.
        silex::Ideal contracted(order);
        assert(silex::detail::ideal_contract(contracted, extended, order));
        assert(contracted.contains(prime));
    }
}

int test_prime_extension_quadratic() {
    // Z[sqrt(5)], f = x^2 - 5; conductor 2 O_K.
    //   ext(x^2-5,2,x+1)  -> [1,[2,0;1,1]];  1 [1,[2,0;1,1]]
    //   ext(x^2-5,5,x)    -> [2,[10,0;5,1]]; 1 [2,[10,0;5,1]]
    //   ext(x^2-5,11,x-4) -> [2,[22,0;7,1]]; 1 [2,[22,0;7,1]]
    //   ext(x^2-5,11,x+4) -> [2,[22,0;15,1]]; 1 [2,[22,0;15,1]]
    // 2 is inert in O_K; (2, 1 + sqrt(5)) of Z[sqrt(5)] extends to 2 O_K.
    const slong polynomial[3] = {-5, 0, 1};
    const PrimeCase cases[4] = {
            {2, {1, 1, 0}, 2, 2,
             {1, {2, 0, 1, 1}, 1}, 1,
             {{1, {2, 0, 1, 1}, 1}}},
            {5, {0, 1, 0}, 2, 5,
             {2, {10, 0, 5, 1}, 1}, 1,
             {{2, {10, 0, 5, 1}, 1}}},
            {11, {-4, 1, 0}, 2, 11,
             {2, {22, 0, 7, 1}, 1}, 1,
             {{2, {22, 0, 7, 1}, 1}}},
            {11, {4, 1, 0}, 2, 11,
             {2, {22, 0, 15, 1}, 1}, 1,
             {{2, {22, 0, 15, 1}, 1}}},
    };
    check_prime_cases(polynomial, 3, cases, 4);
    return 0;
}

int test_prime_extension_cubic() {
    {
        // f = x^3 - 54 = (3 cbrt(2))^3, [O_K : Z[alpha]] = 27, F = 9 O_K.
        //   ext(x^3-54,2,x)       -> [9,[18,0,0;0,3,0;0,0,1]];
        //                            1 [9,[18,0,0;0,3,0;0,0,1]]
        //   ext(x^3-54,3,x)       -> [3,[9,0,0;0,3,0;0,0,1]];
        //                            3 [9,[27,0,0;9,3,0;18,0,1]]
        //   ext(x^3-54,5,x+1)     -> [9,[45,0,0;18,3,0;9,0,1]];
        //                            1 [9,[45,0,0;18,3,0;9,0,1]]
        //   ext(x^3-54,5,x^2-x+1) -> [9,[45,0,0;0,15,0;36,9,1]];
        //                            1 [9,[45,0,0;0,15,0;36,9,1]]
        // (3, alpha) extends to 3 O_K, the cube of the prime above 3.
        const slong polynomial[4] = {-54, 0, 0, 1};
        const PrimeCase cases[4] = {
                {2, {0, 1, 0}, 2, 2,
                 {9, {18, 0, 0, 0, 3, 0, 0, 0, 1}, 1}, 1,
                 {{9, {18, 0, 0, 0, 3, 0, 0, 0, 1}, 1}}},
                {3, {0, 1, 0}, 2, 3,
                 {3, {9, 0, 0, 0, 3, 0, 0, 0, 1}, 1}, 1,
                 {{9, {27, 0, 0, 9, 3, 0, 18, 0, 1}, 3}}},
                {5, {1, 1, 0}, 2, 5,
                 {9, {45, 0, 0, 18, 3, 0, 9, 0, 1}, 1}, 1,
                 {{9, {45, 0, 0, 18, 3, 0, 9, 0, 1}, 1}}},
                {5, {1, -1, 1}, 3, 25,
                 {9, {45, 0, 0, 0, 15, 0, 36, 9, 1}, 1}, 1,
                 {{9, {45, 0, 0, 0, 15, 0, 36, 9, 1}, 1}}},
        };
        check_prime_cases(polynomial, 4, cases, 4);
    }
    {
        // f = x^3 - x - 216, conductor of norm 2 in Z[alpha]; 2 splits
        // completely in O_K, and (2, alpha + 1) extends to a product of two
        // of its primes.
        //   ext(x^3-x-216,2,x)   -> [2,[4,0,0;0,2,0;0,1,1]];
        //                           1 [2,[4,0,0;0,2,0;0,1,1]]
        //   ext(x^3-x-216,2,x+1) -> [1,[2,0,0;1,1,0;1,0,1]];
        //                           1 [2,[4,0,0;2,2,0;0,1,1]]
        //                           1 [2,[4,0,0;2,2,0;2,1,1]]
        const slong polynomial[4] = {-216, -1, 0, 1};
        const PrimeCase cases[2] = {
                {2, {0, 1, 0}, 2, 2,
                 {2, {4, 0, 0, 0, 2, 0, 0, 1, 1}, 1}, 1,
                 {{2, {4, 0, 0, 0, 2, 0, 0, 1, 1}, 1}}},
                {2, {1, 1, 0}, 2, 2,
                 {1, {2, 0, 0, 1, 1, 0, 1, 0, 1}, 1}, 2,
                 {{2, {4, 0, 0, 2, 2, 0, 0, 1, 1}, 1},
                  {2, {4, 0, 0, 2, 2, 0, 2, 1, 1}, 1}}},
        };
        check_prime_cases(polynomial, 4, cases, 2);
    }
    return 0;
}

// Invariants on pseudorandom ideals I of O and J of O_K:
//   contract(extend(I)) contains I, extend(contract(J)) is contained in J,
//   extend(I1 I2) = extend(I1) extend(I2), and, for I coprime to the
//   conductor F, contract(extend(I)) = I.  The last follows by localization
//   from Neukirch, Algebraic Number Theory, Ch. I, Prop. 12.10 (a prime p of
//   O not dividing F is regular, and then O_p = (O_K)_p): a prime p
//   containing I does not divide F, so both sides localize to I_p; at the
//   other primes both sides localize to O_p.
void check_pseudorandom_invariants(const silex::Order& order,
                                   slong rounds) noexcept {
    silex::Order maximal = maximal_order_of(order);
    silex::Ideal conductor(order);
    assert(silex::detail::order_conductor(conductor, order, maximal));
    slong coprime_seen = 0;
    for (slong t = 0; t < rounds; ++t) {
        silex::Ideal ideal = pseudorandom_ideal(order, t);
        silex::Ideal extended(maximal);
        assert(silex::detail::ideal_extend(extended, ideal, maximal));
        silex::Ideal back(order);
        assert(silex::detail::ideal_contract(back, extended, order));
        assert(back.contains(ideal));
        bool coprime = false;
        assert(ideal.is_coprime(coprime, conductor));
        if (coprime) {
            assert(back.equal(ideal));
            ++coprime_seen;
        }

        silex::Ideal other = pseudorandom_ideal(order, 101 + 3 * t);
        silex::Ideal product(order);
        assert(product.multiply(ideal, other));
        silex::Ideal product_extended(maximal);
        assert(silex::detail::ideal_extend(product_extended, product,
                                           maximal));
        silex::Ideal other_extended(maximal);
        assert(silex::detail::ideal_extend(other_extended, other, maximal));
        silex::Ideal extended_product(maximal);
        assert(extended_product.multiply(extended, other_extended));
        assert(product_extended.equal(extended_product));

        silex::Ideal upper = pseudorandom_ideal(maximal, 37 + 5 * t);
        silex::Ideal down(order);
        assert(silex::detail::ideal_contract(down, upper, order));
        silex::Ideal up(maximal);
        assert(silex::detail::ideal_extend(up, down, maximal));
        assert(upper.contains(up));
    }
    assert(coprime_seen > 0);
}

int test_pseudorandom_invariants() {
    {
        silex::NumberField field = silex::test::quadratic_field(2);
        sflint::Fmpz f;
        sflint::fmpz_set_si(sflint::FmpzRef(f), 3);
        check_pseudorandom_invariants(
                silex::Order::quadratic_order(field, sflint::FmpzConstRef(f)),
                12);
    }
    {
        const slong polynomial[3] = {-5, 0, 1};
        check_pseudorandom_invariants(
                silex::test::equation_order(
                        field_from_coefficients(polynomial, 3)),
                12);
    }
    {
        const slong polynomial[4] = {-54, 0, 0, 1};
        check_pseudorandom_invariants(
                silex::test::equation_order(
                        field_from_coefficients(polynomial, 4)),
                10);
    }
    {
        const slong polynomial[4] = {-216, -1, 0, 1};
        check_pseudorandom_invariants(
                silex::test::equation_order(
                        field_from_coefficients(polynomial, 4)),
                10);
    }
    return 0;
}

// Z + 9 O_K inside the non-maximal overorder Z + 3 O_K of Q(sqrt(2)).
// Z + 9 O_K = Z + 3 (Z + 3 O_K), so its conductor in Z + 3 O_K is
// F = 3 (Z + 3 O_K), of index 3 in Z + 9 O_K; F extends to 3 (Z + 3 O_K)
// and contracts back to F.  Extension is transitive:
// (I (Z + 3 O_K)) O_K = I O_K.
int test_extension_to_non_maximal_overorder() {
    silex::NumberField field = silex::test::quadratic_field(2);
    sflint::Fmpz nine;
    sflint::Fmpz three;
    sflint::fmpz_set_si(sflint::FmpzRef(nine), 9);
    sflint::fmpz_set_si(sflint::FmpzRef(three), 3);
    silex::Order order =
            silex::Order::quadratic_order(field, sflint::FmpzConstRef(nine));
    silex::Order middle =
            silex::Order::quadratic_order(field, sflint::FmpzConstRef(three));
    assert(order.is_defined() && middle.is_defined());
    silex::Order maximal = maximal_order_of(order);

    silex::Ideal conductor(order);
    assert(silex::detail::order_conductor(conductor, order, middle));
    sflint::Fmpz norm;
    assert(conductor.norm(sflint::FmpzRef(norm)));
    assert(sflint::fmpz_equal_si(norm, 3));
    silex::Ideal extended(middle);
    assert(silex::detail::ideal_extend(extended, conductor, middle));
    assert(extended.parent()->has_same_data(middle));
    assert(extended.equal(scalar_ideal(middle, 3)));
    silex::Ideal contracted(order);
    assert(silex::detail::ideal_contract(contracted, extended, order));
    assert(contracted.equal(conductor));

    silex::Ideal scalar(middle);
    assert(silex::detail::ideal_extend(scalar, scalar_ideal(order, 6),
                                       middle));
    assert(scalar.equal(scalar_ideal(middle, 6)));

    for (slong t = 0; t < 8; ++t) {
        silex::Ideal ideal = pseudorandom_ideal(order, t);
        silex::Ideal to_middle(middle);
        assert(silex::detail::ideal_extend(to_middle, ideal, middle));
        silex::Ideal back(order);
        assert(silex::detail::ideal_contract(back, to_middle, order));
        assert(back.contains(ideal));
        silex::Ideal via_middle(maximal);
        assert(silex::detail::ideal_extend(via_middle, to_middle, maximal));
        silex::Ideal direct(maximal);
        assert(silex::detail::ideal_extend(direct, ideal, maximal));
        assert(via_middle.equal(direct));
    }
    return 0;
}

int test_extension_identities_and_failures() {
    const slong polynomial[3] = {-5, 0, 1};
    silex::NumberField field = field_from_coefficients(polynomial, 3);
    silex::Order order = silex::test::equation_order(field);
    silex::Order maximal = maximal_order_of(order);

    // The unit ideal extends to the unit ideal, and extension to the
    // ideal's own order is a copy.
    silex::Ideal unit = scalar_ideal(order, 1);
    silex::Ideal extended(maximal);
    assert(silex::detail::ideal_extend(extended, unit, maximal));
    assert(extended.is_one());
    silex::Ideal three = scalar_ideal(maximal, 3);
    silex::Ideal copied(maximal);
    assert(silex::detail::ideal_extend(copied, three, maximal));
    assert(copied.equal(three));
    silex::Ideal same(order);
    silex::Ideal two_order = scalar_ideal(order, 2);
    assert(silex::detail::ideal_extend(same, two_order, order));
    assert(same.equal(two_order));

    // O_K is not contained in Z[sqrt(5)]: an ideal of O_K has no extension
    // to Z[sqrt(5)], and the output is unchanged.
    silex::Ideal out = scalar_ideal(order, 7);
    silex::Ideal before = scalar_ideal(order, 7);
    assert(!silex::detail::ideal_extend(out, three, order));
    assert(out.equal(before));

    // The output must already be defined over the overorder.
    silex::Ideal wrong_parent = scalar_ideal(order, 7);
    assert(!silex::detail::ideal_extend(wrong_parent, two_order, maximal));
    assert(wrong_parent.equal(before));
    silex::Ideal undefined;
    assert(!silex::detail::ideal_extend(undefined, two_order, maximal));
    assert(!undefined.is_defined());

    // An input ideal without a basis.
    silex::Ideal empty(order);
    silex::Ideal kept = scalar_ideal(maximal, 5);
    silex::Ideal kept_before = scalar_ideal(maximal, 5);
    assert(!silex::detail::ideal_extend(kept, empty, maximal));
    assert(kept.equal(kept_before));

    // Orders of different fields.
    silex::NumberField other = silex::test::quadratic_field(2);
    silex::Order other_order = silex::test::equation_order(other);
    silex::Ideal other_ideal = scalar_ideal(other_order, 3);
    assert(!silex::detail::ideal_extend(kept, other_ideal, maximal));
    assert(kept.equal(kept_before));

    // Z + 2 O_K and Z + 3 O_K in Q(sqrt(2)): both proper, and neither
    // contains the other (2 sqrt(2) lies only in the first, 3 sqrt(2) only
    // in the second), so neither order's ideals extend to the other.
    sflint::Fmpz two_f;
    sflint::Fmpz three_f;
    sflint::fmpz_set_si(sflint::FmpzRef(two_f), 2);
    sflint::fmpz_set_si(sflint::FmpzRef(three_f), 3);
    silex::Order by_two =
            silex::Order::quadratic_order(other, sflint::FmpzConstRef(two_f));
    silex::Order by_three = silex::Order::quadratic_order(
            other, sflint::FmpzConstRef(three_f));
    assert(by_two.is_defined() && by_three.is_defined());
    silex::Ideal in_three = scalar_ideal(by_three, 5);
    silex::Ideal in_three_before = scalar_ideal(by_three, 5);
    assert(!silex::detail::ideal_extend(in_three, scalar_ideal(by_two, 7),
                                        by_three));
    assert(in_three.equal(in_three_before));
    silex::Ideal in_two = scalar_ideal(by_two, 5);
    silex::Ideal in_two_before = scalar_ideal(by_two, 5);
    assert(!silex::detail::ideal_extend(in_two, scalar_ideal(by_three, 7),
                                        by_two));
    assert(in_two.equal(in_two_before));
    return 0;
}

}  // namespace

int main() {
    int status = 0;
    status |= test_conductor_round_trip_quadratic();
    status |= test_conductor_round_trip_cubic();
    status |= test_prime_extension_quadratic();
    status |= test_prime_extension_cubic();
    status |= test_pseudorandom_invariants();
    status |= test_extension_to_non_maximal_overorder();
    status |= test_extension_identities_and_failures();
    if (status == 0) {
        std::puts("t-ideal-extension: ok");
    }
    return status;
}
