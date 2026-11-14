#pragma once

#include <silex/factor_base.hpp>
#include <silex/flint/fmpz_mat.hpp>
#include <silex/number_field.hpp>
#include <silex/order.hpp>

#include <vector>

namespace silex::detail {

// Galois images of class-group relations on cyclotomic fields.
//
// Sources.  Reference buch2.c (2.17.3), add_rel (lines 2380-2410) tries the
// image of every relation for which add_rel_i (lines 2284-2376) returns
// k > 0 under each non-trivial automorphism, and passes each image to
// add_rel_i with m = NULL.  add_rel_i returns k > 0 for a relation that
// raises the modular rank, for a dependent relation stored under the
// surplus allowance relsup (lines 2351-2361), and for every new relation
// once the rank is full (cache->missing == 0, line 2350); so the reference
// keeps every image that is not already known (already_known, line 2294)
// once the rank is full.  Reference Rel_add.jl:class_group_add_relation
// (v0.38.6, lines 97-131) adds images only for a relation that add_gen!
// reports as a new generator, and keeps an image only when it is again
// one, so it adds none after full rank.
//
// Silex adds images without a cap on fields of degree at least
// kLargeFieldRelationSearchMinDegree (30, class_group_storage_internal.hpp),
// the crossover of the one-random-ideal-per-pass rule.  Below it, a field
// defined by exactly Phi_n or psi_n adds images only when
// capped_galois_images_selected admits it (a factor-base bound of at least
// 300, or degree at most 20 for Phi_n and at most 18 for psi_n), and only
// under a capped rule: within one relation round of the LLL route, kernel
// images (images stored at full modular rank) stop once the round's
// relation target plus |G| - 1 of them are stored, and those kernel images
// count toward the kernel-unit target.
// The crossover, the gate and the cap are Silex's own rules, set by
// measurement (the references add images at every degree, and the
// reference relation cache, buch2.c:2295 with pre_allocate, lines 351-355,
// is never this tight): uncapped images stored after full rank cost more
// relation work than they save on several cyclotomic corpus rows below
// degree 30.
//
// Silex follows buch2.c here.  It tries the images of every stored
// relation for which add_rel_i would return k > 0, and keeps an image by
// the rule of add_rel_i with m = NULL: before full modular rank only when
// it raises the rank (the generator path has no surplus allowance and
// skips dependent rows; the admission cache, the port of the reference
// relation cache, also applies relsup), and at full rank whenever it is
// not already known.  The bookkeeping on the generator path is Silex's
// own, not the reference's: the images of one relation are stored as a
// batch: they run no presentation publication of their
// own, they are left out of the relation cap max_relations, and, from
// degree 30 on, images stored without raising the rank are left out of the
// kernel-unit target (ClassGroupContextStorage::
// galois_image_kernel_relations; under the capped rule below degree 30
// they count toward it and are counted in
// galois_image_capped_kernel_relations instead).  The
// exclusion holds only where the caps and targets use
// ClassGroupRelationSearchAccess::capped_relation_count and the kernel
// counts that subtract the image counters (the LLL route and the goal
// checks of relation_search.cpp); other readers of relation_count() and
// relation_kernel_unit_count() (the relation-cap stops of the search
// driver, the completion scheduler, relation_kernel_target_open) still
// include images.  Images stored on the admission-cache path are counted
// in the same counters, so they too are left out of that later cap and
// target.  On a grh
// class/unit request for a field defined by Phi_n the cyclotomic units are
// seeded into the unit context before relation search (source
// add_cyclotomic_units, buch2.c:3626-3636; src/order_unit/compute.cpp)
// and count toward the kernel-unit need there, as the source counts them
// in zc (buch2.c:4060).  On a field defined by psi_n the real cyclotomic
// units (src/unit/cyclotomic_units.cpp) are seeded there in the same way;
// the source seeds nothing on such fields.
//
// FB_aut_perm (buch2.c lines 197-249) maps every factor-base prime to a
// factor-base prime above the same rational prime with the same residue
// degree, so the reference requires a factor base stable under the
// automorphisms.  Both references take the automorphisms from a general
// automorphism routine (buch2.c:automorphism_matrices, line 2724, through
// galoisconj).  Silex has no general automorphism algorithm for the cyclotomic
// routes: they cover only a field whose defining polynomial is exactly the
// cyclotomic polynomial Phi_n, or exactly psi_n, the minimal polynomial of
// 2 cos(2 pi / n).  The grh small-field retry (small_field_images) instead
// takes the automorphisms from the internal finder of
// cyclotomic_galois_images.cpp.  On Phi_n, K = Q(zeta_n) with zeta_n = x, and Gal(K/Q)
// is (Z/nZ)^* acting by sigma_k(x) = x^k for k coprime to n (Washington,
// Introduction to Cyclotomic Fields, 2nd ed., Theorem 2.5).  On psi_n,
// K = Q(zeta_n)^+ with x = zeta_n + zeta_n^-1, Gal(K/Q) is the quotient
// (Z/nZ)^* / {+-1}, and the restriction of sigma_k maps x to
// zeta_n^k + zeta_n^-k = D_k(x), the Dickson polynomial
// (D_0 = 2, D_1 = x, D_(j+1) = x D_j - D_(j-1)), for 1 < k < n / 2.
//
// Silex does not permute exponent vectors as the references do.  It forms
// the image element sigma_k(alpha) exactly (its order coordinates times the
// exact integral image matrix of sigma_k) and factors it through the
// ordinary exact relation path, so every image relation is checked exactly
// like any searched relation, and a relation whose image is not smooth over
// the base is simply not added.  The reference stops the image loop of a
// relation at the first image row that is already known (Rel_add.jl:122);
// Silex tries every image, so it may add independent images the reference
// would skip.  Each is still an exact relation.
//
// Factor-base stability.  A field automorphism maps a prime P above p to a
// prime above the same p with the same residue degree, and it permutes the
// primes above p (Neukirch, Algebraic Number Theory, Proposition I.9.1 for a
// Galois extension; for a field that is not Galois the same holds because
// sigma is a ring automorphism of O_K fixing pO_K, so it preserves e and f);
// moreover v_{sigma(P)}(sigma(alpha)) = v_P(alpha).  So if the factor base
// contains every prime ideal above each rational prime it uses, it is stable
// under every automorphism, and the image of a relation that is smooth over
// the base is again smooth over it.  Silex records exactly that property per
// rational-prime block (FactorBaseBlockAccess::rational_prime_block_is_complete);
// the route runs only when every block is complete.
struct CyclotomicGaloisImages {
    // `order` is the order whose coordinates the matrices act on; the data
    // is rebuilt when a different order is passed.
    bool initialized = false;
    bool available = false;
    // True when the field is defined by psi_n (the maximal real subfield of
    // Q(zeta_n)), false for Phi_n.
    bool real_subfield = false;
    ulong conductor = 0;
    Order order;
    // image_matrices[i] is the integral matrix of sigma_{exponents[i]} on the
    // basis of `order`: row j holds the coordinates of sigma(b_j), so the
    // coordinate row c of alpha maps to c * image_matrices[i].
    std::vector<ulong> exponents;
    std::vector<flint::FmpzMat> image_matrices;
    // Counters of image candidates tried and image relations appended.
    slong image_candidates = 0;
    slong image_relations = 0;

    void clear() noexcept {
        initialized = false;
        available = false;
        real_subfield = false;
        conductor = 0;
        order.clear();
        exponents.clear();
        image_matrices.clear();
        image_candidates = 0;
        image_relations = 0;
    }
};

// Sets `n` to the index of the cyclotomic polynomial equal to the defining
// polynomial of `field`, or to 0 when the defining polynomial is not exactly
// some Phi_n.  Reads the index the field recorded at construction
// (NumberFieldAccess::cyclotomic_index: exact, by FLINT
// fmpz_poly_is_cyclotomic on a monic integral defining polynomial).  Fails
// only on an undefined field.
bool cyclotomic_field_index(ulong& n, const NumberField& field) noexcept;

// Builds the automorphisms sigma_k : x -> x^k, k in [2, n) coprime to n, of a
// field of degree at least 4 defined by exactly Phi_n, or
// sigma_k : x -> D_k(x), 2 <= k < n / 2 coprime to n, of one defined by
// exactly psi_n (real_subfield), and their integral image matrices on the
// basis of `order`.  On Phi_n the matrices come from the index permutation
// zeta^i -> zeta^(i k mod n) followed by reduction modulo Phi_n (reference
// v0.39.19 src/Map/automorphisms.jl:29-35), the matrices
// OrderHom::image_matrix gives for x -> x^k; on psi_n only the
// generators of (Z/n)^*/{+-1} take that route (exact FieldHom generator
// images, FieldHom::set_generator_image checking f(image) = 0 in K for the
// defining polynomial f, and OrderHom::image_matrix); the other matrices are
// exact integer products from sigma_a sigma_b = sigma_ab.  Either way a matrix with a non-integral entry
// (sigma_k does not map the order into itself) fails.  Leaves `available`
// false for any other field.  Degree-two cyclotomic fields are imaginary
// quadratic: their class-group route keeps one prime per split rational
// prime (an unstable base), so they are excluded.  Fails only when an exact
// construction step fails on a field that is exactly Phi_n or psi_n.
bool prepare_cyclotomic_galois_images(CyclotomicGaloisImages& out,
                                      const Order& order) noexcept;

// Automorphisms of a field that is not given as Phi_n or psi_n, for the
// Galois images of relations on the grh small-field Galois-image retry
// (compute_class_unit_transaction in src/order_unit/class_unit_transaction.cpp;
// relation_candidate.cpp, the Galois-image step).
//
// Sources.  Reference v0.39.19, src/Map/automorphisms.jl:25-63
// (_automorphisms for a simple absolute field): bound |Aut(K)| by
// _order_bound (lines 66-89), stop when the bound is 1, and otherwise take
// the automorphisms x -> beta from the roots beta in K of the defining
// polynomial f.  The roots come from Hensel lifting and lattice
// reconstruction, src/NumFieldOrd/NfOrd/Hensel.jl:_roots_hensel (lines
// 57-232) and _hensel (lines 313-640): the roots of f modulo a prime ideal
// P are lifted to P^k, f'(x) beta is reconstructed in Z[x] from its residue
// modulo P^k by rounding against an LLL-reduced basis of P^k in Z[x]
// (_get_basis, lines 241-264), and a candidate is kept only when it is a
// root of f exactly.  f'(x) beta lies in Z[x] for every integral beta
// (Kronecker; the `den` of _hensel for a monic integral f).
//
// Silex's port differs as follows; every difference only decides which
// automorphisms are found, never whether a found one is correct, since
// every kept map is checked exactly (FieldHom::set_generator_image checks
// f(beta) = 0 in K, and OrderHom::image_matrix that the map sends the order
// into itself with integral coordinates).
// - Only a monic integral defining polynomial is handled, and only a prime
//   ideal of residue degree one (P = (p, x - a)), taken at the prime with
//   the fewest roots of f modulo p among the primes the order bound tests
//   (the reference also prefers a residue field with fewer roots,
//   Hensel.jl:131-181).  The number of roots of f modulo such a p is a
//   multiple of |Aut(K)|, since Aut(K) permutes the degree-one primes above
//   an unramified p freely.
// - When f has no root modulo any of those primes and the order bound
//   exceeds 1, the lifting prime is the first of the next
//   kFieldAutomorphismLiftSearchPrimesPerDegree * n unramified primes
//   modulo which f has a root; the reference would lift at a prime ideal of
//   larger residue degree there (Hensel.jl:131-181).  This search is a
//   Silex rule, not the reference's prime choice, and its primes do not
//   enter the order bound.  It finds a lifting prime on a field defined by
//   f none of whose 15 order-bound primes splits completely, such as the
//   cyclic degree 10 field 238831 - 228566x - ... - 2x^9 + x^10 (first
//   root modulo 197, the 19th prime tested).  The primes modulo which f
//   has a root have density at least 1/n: f has a root modulo an
//   unramified p when its Frobenius lies in a conjugate of the stabilizer H
//   of a root in the Galois group G of f.  By the Chebotarev density
//   theorem the union of those conjugates has density at least
//   |H| / |G| = 1/n (equal when H is normal), but the theorem is
//   asymptotic and promises nothing in a finite window.  The cap of 8n
//   primes is a Silex cost limit, a few times that 1/n spacing.  When no
//   prime within it has a root, no automorphism is found.
// - The order bound keeps the reference's count of linear factors but not
//   its non-normal correction (automorphisms.jl:84-87), which only lowers
//   the bound; the search stops early when the bound is reached.
// - The lifting precision p^k is doubled from 64 bits until every
//   candidate root is reconstructed or it passes a Silex budget of
//   kFieldAutomorphismLiftBitsPerDegree * n * (n + b) + 64 bits, n the
//   degree and b the bit size of the largest coefficient of f, instead of
//   the reference's a priori exponent (_lifting_expo, Hensel.jl:674-721);
//   a root not reconstructed within the budget is not used.
// - Before the exact check, a candidate beta is evaluated modulo the
//   lifting prime p at each root r of f modulo p (x -> r is a ring map
//   Z_(p)[x]/(f) -> F_p when p does not divide the denominator of beta);
//   a nonzero f(beta(r)) shows f(beta) != 0 in K, and the candidate is
//   dropped without the exact evaluation.  This is a cost shortcut only:
//   it drops no candidate the exact check would keep, and every kept map
//   still passes the exact check.
// `exponents` is left empty and `conductor` 0.  Leaves `available` false for
// a field of degree below 2, a defining polynomial that is not monic and
// integral, or a field with no automorphism found.  Fails only when an exact
// construction step fails.
inline constexpr slong kFieldAutomorphismLiftBitsPerDegree = 8;
inline constexpr slong kFieldAutomorphismLiftSearchPrimesPerDegree = 8;
bool prepare_field_automorphism_images(CyclotomicGaloisImages& out,
                                       const Order& order) noexcept;

// The order bound of prepare_field_automorphism_images (the reference's
// _order_bound as ported above) over only the first `primes` (at most 15)
// of the unramified primes it tests: the gcd of the degree n and the
// positive root counts of the defining polynomial f modulo those primes,
// n when none of them has a root, and 1 for a field
// prepare_field_automorphism_images does not handle (it finds no
// automorphism there).  Fails only when that call would fail before
// lifting.
//
// Why this prefix bound is an upper bound on |Aut(K)| that can only
// overstate the full one.  |Aut(K)| divides n, and the root count of f
// modulo every tested p with a root (Aut(K) permutes the degree-one primes
// above such a p freely, see above), so it divides the gcd over any set of
// tested primes.  The full bound B is the gcd over a superset of the
// prefix's primes, so B divides the prefix bound B': |Aut(K)| <= B <= B'
// <= n.  Hence B' < n implies that K is not normal, B' = 1 that it has no
// automorphism, and on a normal field (|Aut(K)| = n) B' = n always.
bool field_automorphism_order_bound_prefix(slong& bound,
                                           const Order& order,
                                           slong primes) noexcept;

// True when every rational-prime block of `base` contains all prime ideals
// above its rational prime; see the stability note above.
bool factor_base_rational_prime_blocks_complete(
        bool& complete,
        const FactorBase& base) noexcept;

// out = coordinates * images.image_matrices[index].
bool cyclotomic_galois_image_coordinates(
        flint::FmpzMat& out,
        const CyclotomicGaloisImages& images,
        slong index,
        flint::FmpzMatConstRef coordinates) noexcept;

}  // namespace silex::detail
