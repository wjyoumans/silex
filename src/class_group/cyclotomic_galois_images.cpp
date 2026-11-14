#include "cyclotomic_galois_images_internal.hpp"

#include <silex/element.hpp>
#include <silex/flint/fmpq_mat.hpp>
#include <silex/flint/fmpq_poly.hpp>
#include <silex/flint/fmpz.hpp>
#include <silex/flint/fmpz_lll.hpp>
#include <silex/flint/fmpz_mat.hpp>
#include <silex/flint/fmpz_poly.hpp>
#include <silex/flint/nmod_poly.hpp>
#include <silex/flint/nmod_poly_factor.hpp>
#include <silex/hom.hpp>

#include "../factor_base/factor_base_internal.hpp"
#include "../number_field/number_field_internal.hpp"
#include "../unit/unit_internal.hpp"

#include <flint/fmpz_lll.h>
#include <flint/fmpz_mat.h>
#include <flint/fmpq_mat.h>
#include <flint/fmpz_poly.h>
#include <flint/nf.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_factor.h>
#include <flint/ulong_extras.h>

#include <cstddef>
#include <utility>
#include <vector>

namespace silex::detail {

bool cyclotomic_field_index(ulong& n, const NumberField& field) noexcept {
    n = 0;
    if (field.raw_flint_field() == nullptr) {
        return false;
    }
    // The field records n at construction when its defining polynomial is
    // exactly Phi_n (NumberFieldData::cyclotomic_index).
    n = NumberFieldAccess::cyclotomic_index(field);
    return true;
}

namespace {

// Image matrices of sigma_k : zeta -> zeta^k on the basis of `order`, for
// the field Q(zeta_n) defined by exactly Phi_n, by the index permutation
// zeta^i -> zeta^(i k mod n) followed by reduction modulo Phi_n (reference
// v0.39.19 src/Map/automorphisms.jl:29-35, the cyclotomic specialization of
// _automorphisms).  Phi_n divides x^n - 1, so in the power basis row i of
// sigma_k's matrix is the coefficient vector of x^(i k mod n) modulo Phi_n.
// On an order with basis matrix B (rows in power coordinates) the matrix is
// B P_k B^(-1); it is the matrix OrderHom::image_matrix gives for the
// FieldHom x -> x^k, entry for entry, and as there an entry that is not an
// integer means sigma_k does not map the order into itself, which fails.
bool append_index_permutation_images(CyclotomicGaloisImages& next,
                                     const Order& order,
                                     ulong n) noexcept {
    const NumberField* field = order.parent();
    const nf_struct* raw = field->raw_flint_field();
    const slong degree = field->degree();
    if (raw == nullptr || degree < 1 ||
        n <= static_cast<ulong>(degree)) {
        return false;
    }

    // powers row m = x^m modulo Phi_n, m in [0, n).  The defining
    // polynomial is Phi_n, monic and integral.
    flint::FmpzPoly phi;
    flint::fmpq_poly_get_numerator(flint::FmpzPolyRef(phi),
                                   flint::FmpqPolyConstRef(raw->pol));
    const slong rows = static_cast<slong>(n);
    flint::FmpzMat powers(rows, degree);
    for (slong m = 0; m < degree; ++m) {
        fmpz_one(fmpz_mat_entry(powers.raw(), m, m));
    }
    flint::Fmpz top;
    for (slong m = degree; m < rows; ++m) {
        // x^m = x * x^(m-1); the x^degree term is replaced by
        // -(Phi_n - x^degree).
        fmpz_set(top.raw(), fmpz_mat_entry(powers.raw(), m - 1, degree - 1));
        for (slong j = degree - 1; j > 0; --j) {
            fmpz_set(fmpz_mat_entry(powers.raw(), m, j),
                     fmpz_mat_entry(powers.raw(), m - 1, j - 1));
        }
        for (slong j = 0; j < degree; ++j) {
            fmpz_submul(fmpz_mat_entry(powers.raw(), m, j), top.raw(),
                        fmpz_poly_get_coeff_ptr(phi.raw(), j));
        }
    }

    flint::FmpqMat basis(degree, degree);
    if (!order.get_basis(flint::FmpqMatRef(basis))) {
        return false;
    }
    const bool power_basis = fmpq_mat_is_one(basis.raw()) != 0;
    flint::FmpzMat basis_num(degree, degree);
    flint::FmpzMat inverse_num(degree, degree);
    flint::Fmpz denominator;
    if (!power_basis) {
        flint::FmpqMat inverse(degree, degree);
        flint::Fmpz basis_den;
        flint::Fmpz inverse_den;
        if (fmpq_mat_inv(inverse.raw(), basis.raw()) == 0) {
            return false;
        }
        fmpq_mat_get_fmpz_mat_matwise(basis_num.raw(), basis_den.raw(),
                                      basis.raw());
        fmpq_mat_get_fmpz_mat_matwise(inverse_num.raw(), inverse_den.raw(),
                                      inverse.raw());
        fmpz_mul(denominator.raw(), basis_den.raw(), inverse_den.raw());
    }

    for (ulong k = 2; k < n; ++k) {
        if (n_gcd(k, n) != 1) {
            continue;
        }
        flint::FmpzMat matrix(degree, degree);
        ulong exponent = 0;
        for (slong i = 0; i < degree; ++i) {
            // exponent = i k mod n; both summands are below n.
            for (slong j = 0; j < degree; ++j) {
                fmpz_set(fmpz_mat_entry(matrix.raw(), i, j),
                         fmpz_mat_entry(powers.raw(),
                                        static_cast<slong>(exponent), j));
            }
            const ulong step = k;
            exponent = exponent >= n - step ? exponent - (n - step)
                                            : exponent + step;
        }
        if (!power_basis) {
            flint::FmpzMat left(degree, degree);
            flint::FmpzMat product(degree, degree);
            fmpz_mat_mul(left.raw(), basis_num.raw(), matrix.raw());
            fmpz_mat_mul(product.raw(), left.raw(), inverse_num.raw());
            for (slong i = 0; i < degree; ++i) {
                for (slong j = 0; j < degree; ++j) {
                    fmpz* entry = fmpz_mat_entry(product.raw(), i, j);
                    if (!fmpz_divisible(entry, denominator.raw())) {
                        return false;
                    }
                    fmpz_divexact(entry, entry, denominator.raw());
                }
            }
            matrix = std::move(product);
        }
        next.exponents.push_back(k);
        next.image_matrices.emplace_back(std::move(matrix));
    }
    return true;
}

// The representative in [1, n/2) of the class {r, n - r} of a unit r
// modulo n > 2 (r != n/2, since gcd(r, n) = 1).
ulong fold_real_residue(ulong r, ulong n) noexcept {
    return r < n - r ? r : n - r;
}

// One step of building G = (Z/nZ)^* / {+-1} (folded residues, see
// fold_real_residue) from generators: the image matrix of sigma_element is
// the product of those of sigma_factor and sigma_generator.
struct RealResidueProduct {
    ulong element = 0;
    ulong factor = 0;
    ulong generator = 0;
};

// Generators of G = (Z/nZ)^* / {+-1} for n > 4, chosen greedily: each next
// generator is the smallest k whose adjunction to the subgroup H generated
// by the earlier ones gives the largest subgroup, |H| times the order of k
// modulo H.  When G is cyclic the first generator is the smallest k that
// generates it.  `products` lists every element of G other than 1 and the
// generators as element = factor * generator, with factor = 1 never used
// and factor either a generator or an element listed earlier, so the image
// matrices can be filled in list order.  The choice affects only which
// image matrices are built through FieldHom/OrderHom; every matrix is that
// of sigma_k on the order's basis either way.
void real_residue_generators(std::vector<ulong>& generators,
                             std::vector<RealResidueProduct>& products,
                             ulong n) noexcept {
    generators.clear();
    products.clear();
    const ulong n_inverse = n_preinvert_limb(n);
    std::size_t group_size = 0;
    for (ulong k = 1; 2 * k < n; ++k) {
        if (n_gcd(k, n) == 1) {
            ++group_size;
        }
    }
    std::vector<unsigned char> member(static_cast<std::size_t>(n / 2 + 1),
                                      0);
    std::vector<ulong> subgroup{1};
    member[1] = 1;
    while (subgroup.size() < group_size) {
        ulong best = 0;
        ulong best_order = 0;
        for (ulong k = 2; 2 * k < n; ++k) {
            if (member[k] != 0 || n_gcd(k, n) != 1) {
                continue;
            }
            // Order of k modulo the subgroup.
            ulong order = 1;
            ulong power = k;
            while (member[power] == 0) {
                power = fold_real_residue(
                        n_mulmod2_preinv(power, k, n, n_inverse), n);
                ++order;
            }
            if (order > best_order) {
                best = k;
                best_order = order;
            }
        }
        generators.push_back(best);
        // The new elements h * best^i, i = 1 .. best_order - 1, h in the
        // old subgroup; the coset for i is the coset for i - 1 times best.
        const std::size_t old_size = subgroup.size();
        std::size_t coset_start = 0;
        for (ulong i = 1; i < best_order; ++i) {
            const std::size_t next_start = subgroup.size();
            for (std::size_t j = 0; j < old_size; ++j) {
                const ulong factor = subgroup[coset_start + j];
                const ulong element = fold_real_residue(
                        n_mulmod2_preinv(factor, best, n, n_inverse), n);
                member[element] = 1;
                subgroup.push_back(element);
                if (factor != 1) {
                    products.push_back(
                            RealResidueProduct{element, factor, best});
                }
            }
            coset_start = next_start;
        }
    }
}

}  // namespace

bool prepare_cyclotomic_galois_images(CyclotomicGaloisImages& out,
                                      const Order& order) noexcept {
    CyclotomicGaloisImages next;
    const NumberField* field = order.parent();
    if (field == nullptr || !order.has_basis()) {
        return false;
    }
    // Share the order's data so Order::has_same_data identifies it later.
    next.order = order;
    next.initialized = true;

    ulong n = 0;
    if (!cyclotomic_field_index(n, *field)) {
        return false;
    }
    bool real_subfield = false;
    if (n == 0) {
        n = real_cyclotomic_defining_polynomial_index(*field);
        real_subfield = n != 0;
    }
    if (n == 0 || field->degree() < 4) {
        out = std::move(next);
        return true;
    }

    if (!real_subfield) {
        if (!append_index_permutation_images(next, next.order, n)) {
            return false;
        }
        next.conductor = n;
        next.available = !next.image_matrices.empty();
        out = std::move(next);
        return true;
    }

    // sigma_k for k = 2 .. n/2 coprime to n, in increasing k; slot[k] is
    // the position of k in next.exponents.
    std::vector<slong> slot(static_cast<std::size_t>(n / 2 + 1), -1);
    for (ulong k = 2; 2 * k < n; ++k) {
        if (n_gcd(k, n) == 1) {
            slot[k] = static_cast<slong>(next.exponents.size());
            next.exponents.push_back(k);
            next.image_matrices.emplace_back(0, 0);
        }
    }
    std::vector<ulong> generators;
    std::vector<RealResidueProduct> products;
    real_residue_generators(generators, products, n);
    std::vector<unsigned char> is_generator(slot.size(), 0);
    for (ulong g : generators) {
        is_generator[g] = 1;
    }

    Element generator(*field);
    if (!generator.is_defined() || !generator.gen()) {
        return false;
    }
    // On psi_n, the images are the Dickson polynomials D_k(x), from
    // D_0 = 2, D_1 = x and D_(j+1) = x D_j - D_(j-1).
    Element previous(*field);
    Element current(*field);
    if (!previous.is_defined() || !current.is_defined() ||
        !previous.set_si(2) || !current.set(generator)) {
        return false;
    }
    for (ulong k = 2; 2 * k < n; ++k) {
        // current = D_(k-1), previous = D_(k-2); image = D_k.
        Element image(*field);
        Element product(*field);
        if (!image.is_defined() || !product.is_defined() ||
            !product.multiply(generator, current) ||
            !image.subtract(product, previous) ||
            !previous.set(current) || !current.set(image)) {
            return false;
        }
        if (n_gcd(k, n) != 1) {
            continue;
        }
        // psi_n: sigma_k(x) = D_k(x).  set_generator_image checks
        // psi_n(image) = 0 in K exactly, for every k.  For a generator k,
        // image_matrix checks that sigma_k maps the order into itself with
        // integral coordinates.
        FieldHom hom(*field, *field);
        if (!hom.is_defined() || !hom.set_generator_image(image)) {
            return false;
        }
        if (is_generator[k] == 0) {
            continue;
        }
        OrderHom order_hom(next.order, next.order);
        flint::FmpzMat matrix(0, 0);
        if (!order_hom.is_defined() ||
            !order_hom.set_field_homomorphism(hom) ||
            !order_hom.image_matrix(matrix)) {
            return false;
        }
        next.image_matrices[static_cast<std::size_t>(slot[k])] =
                std::move(matrix);
    }
    // The other images by the group law sigma_a sigma_b = sigma_(ab), with
    // sigma_k = sigma_(n-k) on psi_n.  Row j of a matrix holds the
    // coordinates of sigma(b_j), so the matrix of sigma_a sigma_b is
    // M_b M_a; G is abelian, so this is M_a M_b as well.  The products are
    // exact and integral, and they preserve the order because the
    // generators do; each equals the matrix OrderHom::image_matrix gives for
    // sigma_ab, entry for entry.
    const slong degree = field->degree();
    for (const RealResidueProduct& step : products) {
        flint::FmpzMat matrix(degree, degree);
        fmpz_mat_mul(matrix.raw(),
                     next.image_matrices[static_cast<std::size_t>(
                                                 slot[step.factor])]
                             .raw(),
                     next.image_matrices[static_cast<std::size_t>(
                                                 slot[step.generator])]
                             .raw());
        next.image_matrices[static_cast<std::size_t>(slot[step.element])] =
                std::move(matrix);
    }

    next.real_subfield = real_subfield;
    next.conductor = n;
    next.available = !next.image_matrices.empty();
    out = std::move(next);
    return true;
}

namespace {

// Reference v0.39.19 automorphisms.jl:_order_bound (lines 66-89) tests 15
// unramified primes from the first prime above 101.
constexpr ulong kOrderBoundFirstPrime = UWORD(101);
constexpr slong kOrderBoundPrimes = 15;

// Number of distinct roots of `f` modulo p: the degree of
// gcd(f, x^p - x) in F_p[x].  `f` is squarefree modulo p.
slong root_count_mod_p(const flint::FmpzPoly& f, ulong p) noexcept {
    flint::NmodPoly reduced(p);
    flint::NmodPoly x(p);
    flint::NmodPoly power(p);
    flint::NmodPoly common(p);
    fmpz_poly_get_nmod_poly(reduced.raw(), f.raw());
    nmod_poly_set_coeff_ui(x.raw(), 1, 1);
    nmod_poly_powmod_ui_binexp(power.raw(), x.raw(), p, reduced.raw());
    nmod_poly_sub(power.raw(), power.raw(), x.raw());
    nmod_poly_gcd(common.raw(), reduced.raw(), power.raw());
    return nmod_poly_degree(common.raw());
}

// `root` = the root of f modulo `modulus` = p^k lifting the simple root
// `root` modulo p, by Newton iteration (doubling the precision each step).
bool hensel_lift_root(flint::Fmpz& root,
                      const flint::FmpzPoly& f,
                      const flint::FmpzPoly& derivative,
                      ulong p,
                      const flint::Fmpz& modulus) noexcept {
    flint::Fmpz current;
    flint::Fmpz value;
    flint::Fmpz slope;
    flint::Fmpz inverse;
    fmpz_set_ui(current.raw(), p);
    while (fmpz_cmp(current.raw(), modulus.raw()) < 0) {
        fmpz_mul(current.raw(), current.raw(), current.raw());
        if (fmpz_cmp(current.raw(), modulus.raw()) > 0) {
            fmpz_set(current.raw(), modulus.raw());
        }
        fmpz_poly_evaluate_fmpz(value.raw(), f.raw(), root.raw());
        fmpz_poly_evaluate_fmpz(slope.raw(), derivative.raw(), root.raw());
        if (fmpz_invmod(inverse.raw(), slope.raw(), current.raw()) == 0) {
            return false;
        }
        fmpz_mul(value.raw(), value.raw(), inverse.raw());
        fmpz_sub(root.raw(), root.raw(), value.raw());
        fmpz_mod(root.raw(), root.raw(), current.raw());
    }
    return true;
}

// The element z(x) of Z[x] with z = target modulo P^k = (p^k, x - a_k) that
// Babai rounding against the LLL-reduced basis `reduced` of P^k (rows in
// power coordinates; `inverse` / `inverse_den` its inverse) gives, as the
// coefficient row `out`.
void round_against_basis(flint::FmpzMat& out,
                         const flint::FmpzMat& reduced,
                         const flint::FmpzMat& inverse,
                         const flint::Fmpz& inverse_den,
                         const flint::Fmpz& target) noexcept {
    const slong n = fmpz_mat_nrows(reduced.raw());
    flint::FmpzMat mu(1, n);
    flint::Fmpz numerator;
    flint::Fmpz remainder;
    for (slong j = 0; j < n; ++j) {
        // (target, 0, ..., 0) * inverse = target * row 0 of inverse.
        fmpz_mul(numerator.raw(), target.raw(),
                 fmpz_mat_entry(inverse.raw(), 0, j));
        fmpz_ndiv_qr(fmpz_mat_entry(mu.raw(), 0, j), remainder.raw(),
                     numerator.raw(), inverse_den.raw());
    }
    flint::FmpzMat lattice_part(1, n);
    fmpz_mat_mul(lattice_part.raw(), mu.raw(), reduced.raw());
    flint::FmpzMat row(1, n);
    fmpz_set(fmpz_mat_entry(row.raw(), 0, 0), target.raw());
    fmpz_mat_sub(row.raw(), row.raw(), lattice_part.raw());
    out = std::move(row);
}

// The reference's order bound on |Aut(K)| (_order_bound) as
// prepare_field_automorphism_images uses it, over at most `max_primes` of
// the unramified primes it tests (kOrderBoundPrimes for the reference's
// bound).  `usable` is false when the field is not handled (degree below 2,
// defining polynomial not monic and integral); otherwise `f` is the
// defining polynomial, `bound` the gcd of n and the positive root counts of
// f modulo the unramified primes tested, and `lift_prime` the tested prime
// with the fewest positive root count.  When no tested prime has a root and
// `bound` exceeds 1, `lift_prime` is, with `search_lift_prime`, the first of
// the next kFieldAutomorphismLiftSearchPrimesPerDegree * n unramified
// primes modulo which f has a root (Silex's lifting-prime search, see
// cyclotomic_galois_images_internal.hpp; those primes do not enter
// `bound`), and otherwise 0.  Fails only on an undefined field or a zero
// discriminant.
struct FieldAutomorphismOrderBound {
    bool usable = false;
    flint::FmpzPoly f;
    slong bound = 1;
    ulong lift_prime = 0;
};

bool compute_field_automorphism_order_bound(FieldAutomorphismOrderBound& out,
                                            const NumberField& field,
                                            slong max_primes,
                                            bool search_lift_prime) noexcept {
    const nf_struct* raw = field.raw_flint_field();
    if (raw == nullptr) {
        return false;
    }
    const slong n = field.degree();
    out.usable = false;
    out.bound = 1;
    out.lift_prime = 0;
    if (n < 2 || !fmpz_is_one(fmpq_poly_denref(raw->pol))) {
        return true;
    }
    flint::fmpq_poly_get_numerator(flint::FmpzPolyRef(out.f),
                                   flint::FmpqPolyConstRef(raw->pol));
    if (fmpz_poly_degree(out.f.raw()) != n ||
        !fmpz_is_one(fmpz_poly_lead(out.f.raw()))) {
        return true;
    }
    flint::Fmpz discriminant;
    fmpz_poly_discriminant(discriminant.raw(), out.f.raw());
    if (fmpz_is_zero(discriminant.raw())) {
        return false;
    }

    // Order bound (reference _order_bound): gcd of n and the root counts of f
    // modulo unramified primes.  The prime with the fewest positive root
    // count is kept for the lifting.
    slong bound = n;
    ulong lift_prime = 0;
    slong lift_roots = n + 1;
    ulong p = kOrderBoundFirstPrime;
    for (slong tested = 0; tested < max_primes && bound != 1;) {
        p = n_nextprime(p, 1);
        if (fmpz_fdiv_ui(discriminant.raw(), p) == 0) {
            continue;
        }
        ++tested;
        const slong roots = root_count_mod_p(out.f, p);
        if (roots > 0) {
            bound = static_cast<slong>(
                    n_gcd(static_cast<ulong>(bound),
                          static_cast<ulong>(roots)));
            if (roots < lift_roots) {
                lift_roots = roots;
                lift_prime = p;
            }
        }
    }
    // Lifting-prime search (a Silex rule, not the reference's prime
    // choice).  The loop above leaves lift_prime 0 with bound > 1 only when
    // f has no root modulo any of the max_primes primes it tested, all of
    // them tested; the search goes on from the last of them.  It only picks
    // the lifting prime: the bound stays the reference's.
    if (search_lift_prime && bound > 1 && lift_prime == 0) {
        const slong search_primes =
                kFieldAutomorphismLiftSearchPrimesPerDegree * n;
        for (slong tested = 0; tested < search_primes;) {
            p = n_nextprime(p, 1);
            if (fmpz_fdiv_ui(discriminant.raw(), p) == 0) {
                continue;
            }
            ++tested;
            if (root_count_mod_p(out.f, p) > 0) {
                lift_prime = p;
                break;
            }
        }
    }
    out.usable = true;
    out.bound = bound;
    out.lift_prime = lift_prime;
    return true;
}

// True when f(beta) != 0 in K is shown at a root of f modulo the prime p,
// for a monic integral f with roots `roots` modulo p.  When p does not
// divide the denominator of beta, x -> r for a root r of f modulo p is a
// ring map Z_(p)[x]/(f) -> F_p, so f(beta) = 0 in K would give
// f(beta(r)) = 0 in F_p for every such r.  False when p divides the
// denominator (nothing is shown).  This only rejects candidates that the
// exact check (FieldHom::set_generator_image) would reject; a candidate it
// does not reject still takes the exact check.
bool root_test_fails_at_residue_roots(const Element& beta,
                                      const flint::FmpzPoly& f,
                                      ulong p,
                                      const std::vector<ulong>& roots) noexcept {
    flint::FmpqPoly value;
    if (!beta.get_fmpq_poly(flint::FmpqPolyRef(value))) {
        return false;
    }
    const ulong den = fmpz_fdiv_ui(fmpq_poly_denref(value.raw()), p);
    if (den == 0) {
        return false;
    }
    flint::FmpzPoly numerator;
    fmpq_poly_get_numerator(numerator.raw(), value.raw());
    flint::NmodPoly f_mod_p(p);
    flint::NmodPoly beta_mod_p(p);
    fmpz_poly_get_nmod_poly(f_mod_p.raw(), f.raw());
    fmpz_poly_get_nmod_poly(beta_mod_p.raw(), numerator.raw());
    nmod_poly_scalar_mul_nmod(beta_mod_p.raw(), beta_mod_p.raw(),
                              n_invmod(den, p));
    for (const ulong r : roots) {
        const ulong at_r = nmod_poly_evaluate_nmod(beta_mod_p.raw(), r);
        if (nmod_poly_evaluate_nmod(f_mod_p.raw(), at_r) != 0) {
            return true;
        }
    }
    return false;
}

}  // namespace

bool field_automorphism_order_bound_prefix(slong& bound,
                                           const Order& order,
                                           slong primes) noexcept {
    const NumberField* field = order.parent();
    if (field == nullptr) {
        return false;
    }
    FieldAutomorphismOrderBound computed;
    if (!compute_field_automorphism_order_bound(
                computed, *field,
                primes < kOrderBoundPrimes ? primes : kOrderBoundPrimes,
                false)) {
        return false;
    }
    bound = computed.usable ? computed.bound : 1;
    return true;
}

bool prepare_field_automorphism_images(CyclotomicGaloisImages& out,
                                       const Order& order) noexcept {
    CyclotomicGaloisImages next;
    const NumberField* field = order.parent();
    if (field == nullptr || !order.has_basis()) {
        return false;
    }
    next.order = order;
    next.initialized = true;
    FieldAutomorphismOrderBound computed;
    if (!compute_field_automorphism_order_bound(computed, *field,
                                                kOrderBoundPrimes, true)) {
        return false;
    }
    const slong n = field->degree();
    const flint::FmpzPoly& f = computed.f;
    const slong bound = computed.bound;
    if (!computed.usable || bound == 1 || computed.lift_prime == 0) {
        out = std::move(next);
        return true;
    }

    // Roots of f modulo the lifting prime: a = the image of x modulo
    // P = (p, x - a), the others candidate images of x.
    const ulong p = computed.lift_prime;
    std::vector<ulong> roots;
    {
        flint::NmodPoly reduced(p);
        flint::NmodPolyFactor factors;
        fmpz_poly_get_nmod_poly(reduced.raw(), f.raw());
        nmod_poly_roots(factors.raw(), reduced.raw(), 0);
        for (slong i = 0; i < factors.raw()->num; ++i) {
            const nmod_poly_struct* linear = factors.raw()->p + i;
            if (nmod_poly_degree(linear) != 1) {
                return false;
            }
            // linear = x + c, root -c.
            const ulong c = nmod_poly_get_coeff_ui(linear, 0);
            roots.push_back(c == 0 ? 0 : p - c);
        }
    }
    if (roots.size() < 2) {
        out = std::move(next);
        return true;
    }

    flint::FmpzPoly derivative;
    fmpz_poly_derivative(derivative.raw(), f.raw());
    Element generator(*field);
    Element derivative_at_x(*field);
    Element inverse_derivative(*field);
    {
        flint::FmpqPoly derivative_q;
        fmpq_poly_set_fmpz_poly(derivative_q.raw(), derivative.raw());
        if (!generator.is_defined() || !generator.gen() ||
            !derivative_at_x.is_defined() || !inverse_derivative.is_defined() ||
            !derivative_at_x.set_fmpq_poly(
                    flint::FmpqPolyConstRef(derivative_q)) ||
            !inverse_derivative.invert(derivative_at_x)) {
            return false;
        }
    }

    const slong coefficient_bits = FLINT_ABS(fmpz_poly_max_bits(f.raw()));
    const slong budget_bits = kFieldAutomorphismLiftBitsPerDegree * n *
                    (n + coefficient_bits) + 64;
    const slong prime_bits = static_cast<slong>(FLINT_BIT_COUNT(p));
    std::vector<bool> found(roots.size(), false);
    found[0] = true;
    slong found_count = 1;
    for (slong bits = 64; found_count < bound &&
                          found_count < static_cast<slong>(roots.size());
         bits *= 2) {
        const slong capped_bits = bits < budget_bits ? bits : budget_bits;
        const ulong k = static_cast<ulong>(
                (capped_bits + prime_bits - 2) / (prime_bits - 1));
        flint::Fmpz modulus;
        fmpz_ui_pow_ui(modulus.raw(), p, k);
        flint::Fmpz a;
        fmpz_set_ui(a.raw(), roots[0]);
        if (!hensel_lift_root(a, f, derivative, p, modulus)) {
            return false;
        }
        // P^k in Z[x], power coordinates: p^k and x^j - a^j (Hensel.jl
        // _get_basis for the factor x - a).
        flint::FmpzMat basis(n, n);
        fmpz_set(fmpz_mat_entry(basis.raw(), 0, 0), modulus.raw());
        flint::Fmpz power;
        fmpz_one(power.raw());
        for (slong j = 1; j < n; ++j) {
            fmpz_mul(power.raw(), power.raw(), a.raw());
            fmpz_smod(power.raw(), power.raw(), modulus.raw());
            fmpz_neg(fmpz_mat_entry(basis.raw(), j, 0), power.raw());
            fmpz_one(fmpz_mat_entry(basis.raw(), j, j));
        }
        flint::FmpzLll lll;
        ::fmpz_lll(basis.raw(), nullptr, lll.raw());
        flint::FmpzMat inverse(n, n);
        flint::Fmpz inverse_den;
        if (fmpz_mat_inv(inverse.raw(), inverse_den.raw(), basis.raw()) ==
            0) {
            return false;
        }
        flint::Fmpz scale;
        fmpz_poly_evaluate_fmpz(scale.raw(), derivative.raw(), a.raw());
        for (std::size_t i = 1; i < roots.size(); ++i) {
            if (found[i]) {
                continue;
            }
            flint::Fmpz root;
            fmpz_set_ui(root.raw(), roots[i]);
            if (!hensel_lift_root(root, f, derivative, p, modulus)) {
                return false;
            }
            // f'(x) beta = f'(a) r modulo P^k.
            flint::Fmpz target;
            fmpz_mul(target.raw(), scale.raw(), root.raw());
            fmpz_smod(target.raw(), target.raw(), modulus.raw());
            flint::FmpzMat row(0, 0);
            round_against_basis(row, basis, inverse, inverse_den, target);
            flint::FmpqPoly numerator;
            for (slong j = 0; j < n; ++j) {
                fmpq_poly_set_coeff_fmpz(numerator.raw(), j,
                                         fmpz_mat_entry(row.raw(), 0, j));
            }
            Element candidate(*field);
            Element image(*field);
            FieldHom hom(*field, *field);
            if (!candidate.is_defined() || !image.is_defined() ||
                !hom.is_defined() ||
                !candidate.set_fmpq_poly(
                        flint::FmpqPolyConstRef(numerator)) ||
                !image.multiply(candidate, inverse_derivative)) {
                return false;
            }
            // set_generator_image keeps the map only when f(image) = 0
            // exactly; any other outcome leaves this root for a higher
            // precision.  A nonzero f(image(r)) modulo p at a root r of f
            // modulo p skips the exact evaluation for a candidate it would
            // reject anyway.
            if (image.equal(generator) ||
                root_test_fails_at_residue_roots(image, f, p, roots) ||
                !hom.set_generator_image(image)) {
                continue;
            }
            OrderHom order_hom(next.order, next.order);
            flint::FmpzMat matrix(0, 0);
            if (!order_hom.is_defined() ||
                !order_hom.set_field_homomorphism(hom) ||
                !order_hom.image_matrix(matrix)) {
                return false;
            }
            next.image_matrices.emplace_back(std::move(matrix));
            found[i] = true;
            ++found_count;
        }
        if (capped_bits == budget_bits) {
            break;
        }
    }

    next.available = !next.image_matrices.empty();
    out = std::move(next);
    return true;
}

bool factor_base_rational_prime_blocks_complete(
        bool& complete,
        const FactorBase& base) noexcept {
    complete = false;
    if (!base.is_defined()) {
        return false;
    }
    const slong blocks = base.rational_prime_block_count();
    for (slong block = 0; block < blocks; ++block) {
        bool block_complete = false;
        if (!FactorBaseBlockAccess::rational_prime_block_is_complete(
                    block_complete, base, block)) {
            return false;
        }
        if (!block_complete) {
            return true;
        }
    }
    complete = blocks > 0;
    return true;
}

bool cyclotomic_galois_image_coordinates(
        flint::FmpzMat& out,
        const CyclotomicGaloisImages& images,
        slong index,
        flint::FmpzMatConstRef coordinates) noexcept {
    if (!images.available || index < 0 ||
        index >= static_cast<slong>(images.image_matrices.size())) {
        return false;
    }
    const flint::FmpzMat& matrix =
            images.image_matrices[static_cast<std::size_t>(index)];
    const slong degree = fmpz_mat_nrows(matrix.raw());
    if (fmpz_mat_ncols(coordinates.raw()) != degree) {
        return false;
    }
    flint::FmpzMat product(fmpz_mat_nrows(coordinates.raw()),
                           fmpz_mat_ncols(matrix.raw()));
    fmpz_mat_mul(product.raw(), coordinates.raw(), matrix.raw());
    out = std::move(product);
    return true;
}

}  // namespace silex::detail
