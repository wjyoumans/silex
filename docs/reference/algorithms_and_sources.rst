Algorithms and Sources
======================

Silex is a native C++ library built on FLINT.  Its public API, storage model,
diagnostics, and failure contracts are Silex-owned.  Several mathematical
algorithms retain documented lineage from established systems; that lineage
is an engineering and attribution obligation, not a runtime dependency.

Authority and provenance
------------------------

Production mathematical behavior follows the authority order in
:doc:`../algorithms_and_sources`: an approved Silex requirement, cited
upstream behavior, current Silex behavior and tests, then the contracts of the
FLINT primitives in use.  A source translation does not automatically define
the public C++ API.

The 0.1.1 foundation was imported from a historical Silex native-library tree.
SHA ``7fdce40f30abbb08e024253347efba0d4e5fcc5a`` is a private archival anchor,
not an object in the public repository and not a public reproducibility claim.
Retained translations and adaptations require ``GPL-3.0-or-later``
distribution.  See :doc:`../legal_and_provenance` for public source anchors
and legal attribution.

External source anchors are fixed for reproducibility:

* PARI/GP 2.17.3 is the primary source for the class-group, unit, ideal,
  relation-search, enumeration, zeta, and S-unit behavior identified below.
* Hecke.jl v0.38.6, commit
  ``74215ba3d34f296e6f709e415e8007d225524287`` and root tree
  ``5758221d5c6c176b4781dbafe267bb056099d56b``, supplies selected order,
  ideal, LLL relation-search, class/unit, compact-element, and saturation
  behavior.
* Hecke.jl v0.39.19, commit
  ``122658620f5ac3c8260785c06d9ce7062f037498`` and root tree
  ``b538e80d8c6d6eb783b99b0a217c864458cc7b99``, separately supplies the
  S-class/S-unit source and comparison baseline.
* FLINT contracts govern exact arithmetic, storage, HNF/SNF, polynomial,
  number-field, and modular-linear-algebra primitives used directly by Silex.

Sparse matrices and lattices
----------------------------

``src/fmpz_smat`` implements canonical sparse integer rows and matrices,
dense/modular conversion, transpose, multiplication, one-shot and persistent
modular rank, and incremental exact HNF/index contexts.  These operations use
FLINT ``fmpz``, ``fmpz_mat``, and ``nmod_mat`` contracts; sparse rows are
strictly column-sorted and never store zero values.  When ``HnfContext``
refreshes a retained HNF of less than full rank without a transformation, it
folds the new rows into that HNF with the row-addition step of the
Pernet--Stein HNF algorithm as FLINT 3.6.0 implements it
(``src/fmpz_mat/hnf_pernet_stein.c``, ``add_rows``; C. Pernet and W. Stein,
"Fast computation of Hermite normal forms of random integer matrices",
*J. Number Theory* 130 (2010), 1675--1683), as the relation-module
checkpoint already does; other refreshes call ``fmpz_mat_hnf`` or
``fmpz_mat_hnf_transform``.  The canonical row HNF is unique, so the result
is the one ``fmpz_mat_hnf`` returns for all rows.

``src/lat`` implements exact row lattices, HNF and transformation matrices,
containment, sum, intersection, index, saturation, LLL reduction, and bounded
short-vector enumeration.  FLINT HNF/SNF and exact solve contracts are the
baseline for canonical operations.  The coordinate bound that routes
enumeration is the Fincke--Pohst bound: U. Fincke and M. Pohst, "Improved
methods for calculating vectors of short length in a lattice, including a
complexity analysis", *Math. Comp.* 44 (1985), 463--471, and H. Cohen, *A
Course in Computational Algebraic Number Theory*, GTM 138, section 2.7.3 (the
citations given at ``enum_double_coordinates_bounded`` in ``src/lat/lat.cpp``).
Silex uses the bound only to choose the route for uncapped calls
(``max_coord < 0``); the enumeration itself is a witness search as described
in :doc:`lat`.  Optional fplll and flatter integrations remain backend
comparisons rather than mathematical authorities.

The LLL reference checks compare FLINT's optional transformation argument in
three forms: a zero matrix, an identity-initialized matrix, and a null pointer.
They check the unimodular row identity, canonical HNF, independent reducedness,
and identical reduced bases within the same build.  This is a regression gate,
not a promise of a canonical reduced basis across backend versions.  PARI
2.17.3 ``src/basemath/lll.c:ZM_lll_norms`` omits transformation tracking for
``LLL_INPLACE``, as used by ``src/basemath/buch2.c:SPLIT``; this supplies the
basis-only source precedent.  FLINT's ``src/fmpz_lll/lll.c``,
``lll_with_removal_ulll.c``, and ``test/t-lll.c`` establish the optional
transformation boundary, including retention of internal truncation
transformations.  Native tests cover both sides of the 250-bit truncation
threshold and the honesty-search benchmarks check every searched prime-ideal
lattice in their fixed quartic and quintic fixtures.

The independent test-only rational Gram--Schmidt oracle follows the
size-reduction and Lovasz inequalities in section 1.2.2 of Damien Stehle's
`Floating-Point LLL: Theoretical and Practical Aspects
<https://perso.ens-lyon.fr/damien.stehle/downloads/LLL25.pdf>`_
(author's chapter manuscript).  Parameters are converted from binary doubles
exactly, not replaced by decimal fractions.  Certifier benchmarks separately
measure ``fmpz_lll_is_reduced`` and ``fmpz_mat_is_reduced`` on prebuilt reduced
bases.  FLINT's ``src/fmpz_mat/is_reduced.c`` implements the latter using
rigorous ball arithmetic with rational fallback; this is distinct from the
``src/fmpz_lll/is_reduced_mpfr.c`` checker.

``Lat::lll_reduce`` first normalizes to full-row-rank HNF.  For 2--14 rows,
at most 14 columns, and coefficients of at most 250 bits in absolute value,
it takes the certified first LLL phase described next; larger inputs call
``fmpz_lll`` directly.  The existing zero-initialized transformation argument
is retained.

The certified first LLL phase is one internal helper shared by
``Lat::lll_reduce``, the unit-candidate kernel and the relation-saturation
kernel basis of the class-group computation, the rounded-embedding
integer LLL, the finite-ideal T2 enumeration setup (below) and the FLINT
route of the stored-unit reduction (the LLL of the scaled unit log rows,
which the optional flatter and fplll routes precede when built in).  For a ``Z_BASIS``, ``APPROX`` context, at least two rows
and coefficients of at most 250 bits it runs
``fmpz_lll_d_with_removal_knapsack`` with no removal bound and accepts the
result only when an exact reducedness certificate holds with the unchanged
parameters.  The reducer's status is not a reducedness certificate or a rank.
A failed reduction or certificate restores the original matrix and
transformation before calling ``fmpz_lll``; ineligible inputs call it
directly.  The certificate decides the predicate of ``fmpz_mat_is_reduced``
(every Gram--Schmidt norm nonzero, ``|mu_ij| <= eta`` and
``(delta - mu_{i,i-1}^2) |b*_{i-1}|^2 <= |b*_i|^2``, with ``delta`` and ``eta``
read as the exact rationals of the doubles).  It equals that predicate for
FLINT's parameter range ``eta^2 < delta``; all callers use
``eta = 0.51`` with ``delta = 0.99`` or ``delta = 0.5``.
When the reducer's output has
entries of at most 20 bits it is decided in integers with the integral
Gram--Schmidt recurrence of Cohen, *A Course in Computational Algebraic
Number Theory*, GTM 138, Algorithm 2.6.7, step 2; otherwise by
``fmpz_mat_is_reduced`` itself.  The cutoff only chooses the cheaper exact
test: on a busy machine the integer test was faster on every matrix the
class/unit rows produced before the cutoff was raised (up to 14 bits after
the reducer) and on dense reduced matrices up to about 16 bits with 81 rows;
it may be slower above about 20 bits as the row count grows, a case not
measured, since the later 16 to 21-bit timings were probably decided by the
interval screen and not by the exact recurrence.  The cutoff was raised from 16 to 20 bits for
the unit-candidate kernel bases of 17 to 20 bits (up to 16 by 76 on the grh
row ``real_quadratic_d1000000000009``), where the integer test takes about
an eighth of the instructions of ``fmpz_mat_is_reduced``.  The result is the matrix and transformation
``fmpz_lll`` returns, for three reasons: a passing certificate excludes zero
Gram--Schmidt vectors, so FLINT's own check (``fmpz_mat_is_reduced`` after
stripping initial zero rows) accepts the same output; a failed certificate
reruns ``fmpz_lll`` from the restored input; and the double phase is
deterministic.  Only "certificate true implies FLINT accepts" is used.  This
is Silex-specific routing, not FLINT's default checker order.  The source
anchors are FLINT ``src/fmpz_lll/lll.c`` (``fmpz_lll`` is
``fmpz_lll_with_removal_ulll`` with a 250-bit truncation),
``wrapper_with_removal_knapsack.c`` (first phase and mandatory
certification), ``lll_with_removal_ulll.c`` (the 250-bit truncation
boundary) and ``is_reduced.c``, inspected at revision
``b574c48f46ca505d6d48dd843c0fe95e1199ecdc`` (FLINT 3.6.0).  PARI 2.17.3
``src/basemath/lll.c:ZM_lll_norms`` likewise retains provable reduction after
its fast phases unless certification is explicitly disabled; Silex does not
disable it.  Tests force both rejection routes after scratch mutation at
every call site and require exact agreement with ``fmpz_lll``.

The same helper serves the two-LLL ideal-lattice route (grh class group,
``ideal_lattice_lll.cpp``).  Its two pre-reduction ``Z_BASIS`` sites use
parameters (0.5, 0.51) with ``eta^2 < delta`` and the certificate above.  Its
two ``GRAM`` sites are eligible when the context is ``APPROX`` and the matrix
is square with at least two rows, with no bit bound (FLINT's
``lll_with_removal_ulll.c`` makes one wrapper call for ``GRAM`` at every
size).  The GRAM certificate is the integer test above (Cohen, GTM 138,
Algorithm 2.6.7, step 2, applied to the Gram matrix) while rows times maximal
entry bits is at most 3000, and FLINT's own ``fmpz_lll_is_reduced(B, fl,
120)`` above that, the very call FLINT's wrapper makes on the same matrix.
``fmpz_mat_is_reduced_gram`` is not used: it divides by zero on a zero
Gram--Schmidt norm, whereas a passing integer test excludes zero norms, so
the exact quantities agree and FLINT's check accepts too.  The cutoff is
measured: on corpus site matrices the integer test took at most 0.79 of
FLINT's check up to about 2500, was even near 3400 (degree 32) and was far
slower at degree 81.  The transformation argument does not steer the
``GRAM`` d-pass: at the pinned revision ``lll_d.c`` reads it only for its row
count (452-456) and in the ``update_b`` test (458), which needs more columns
than rows and never holds for a square Gram matrix; all other uses write row
operations into it.  The original matrix and transformation are restored
before any ``fmpz_lll`` fallback.

Number fields, orders, and ideals
---------------------------------

``src/number_field`` and ``src/element`` retain established Silex behavior for
validated field construction, the polynomial generator, exact arithmetic,
trace, norm, conjugation, roots, and failure preservation.  PARI
``src/basemath/quad.c``, ``base1.c``, and ``base2.c`` are source anchors for
quadratic normalization, generic field data, and local data.  The natural
integral generator of a quadratic maximal order is kept distinct from the
field's polynomial generator.

Field construction requires a defining polynomial that is irreducible over
``Q``.  The check factors the primitive integral multiple of the polynomial
with FLINT ``fmpz_poly_factor`` (``src/fmpz_poly_factor``; contract from FLINT
3.6 ``src/fmpz_poly_factor/factor.c``), which returns the
content separately and the remaining factors as primitive irreducible
polynomials with multiplicities; by Gauss's lemma the polynomial is
irreducible over ``Q`` exactly when that list is one factor of multiplicity
one.  ``Element::invert`` also rejects zero divisors exactly: through the
zero norm (FLINT ``nf_elem_norm``) in the quadratic representation, and in the
generic representation through the gcd of the same ``fmpq_poly_xgcd`` call
that FLINT's generic ``_nf_elem_inv`` branch (``src/nf_elem/inv.c``) makes.

``Element::norm`` uses FLINT ``nf_elem_norm`` except in two field shapes.
Quadratic fields use ``a^2 - d b^2``.  When the defining polynomial is
``f = x^n + c`` with integer ``c`` and even ``n >= 4``, the norm is computed
by halving the degree.  FLINT 3.6 ``src/nf_elem/norm.c`` (``_nf_elem_norm``,
generic branch) computes the norm of ``Z/d`` as a resultant: for monic
integral ``f`` it is ``Res(f, Z) / d^n`` (Cohen, *A Course in Computational
Algebraic Number Theory*, GTM 138, Proposition 4.3.4: ``N(a) = d^(-n)
R(T, A)`` for ``a = A(theta)/d``), the product of ``Z(alpha)`` over
the roots ``alpha`` of ``f``.  Write ``f = h(x^2)`` with ``h = y^(n/2) + c``
and ``Z(x) = E(x^2) + x O(x^2)``.  The roots of ``f`` are the two square
roots of each root ``beta`` of ``h``, so ``Res(f, Z) = Res(h, G)``, where
``G(y) = E(y)^2 - y O(y)^2`` is the Graeffe transform of ``Z``,
``G(x^2) = Z(x) Z(-x)`` (PARI 2.17.3 ``src/basemath/rootpol.c``,
``ZX_graeffe``; GP ``polgraeffe``).  ``G`` is first reduced modulo ``h``,
and the step repeats while the degree is even; for ``x^12 + 7`` it goes
from degree 12 to 6 to 3, and the last step is FLINT's integer resultant.
The identity ``Res(f, Z) = Res(h, G)`` is the proof; it does not need ``h``
to be irreducible.  (When ``f`` is irreducible, ``h`` is too, because
``[K : Q(alpha^2)] <= 2``, and the step is transitivity of the norm through
``Q(alpha^2)``.)  The arithmetic is
exact and the result is the same canonical rational that ``nf_elem_norm``
returns, which a randomized differential test checks.

``src/order`` implements validated order bases, trace forms, discriminants,
multiplication tables, indices, p-maximal overorders, and global maximal-order
construction.  PARI ``src/basemath/base2.c`` (including the ``nfmaxord``
family) and Hecke
``src/NumFieldOrd/NfOrd/MaxOrd/MaxOrd.jl`` and
``MaxOrd/DedekindCriterion.jl`` are the main external anchors.  The standard
quadratic identity ``disc(O_f) = disc(O_K) f^2`` governs direct conductor
orders.

Before the Round 2 multiplier-ring loop, ``maximal_order`` and
``pmaximal_overorder`` apply Dedekind's criterion to an equation-order input
``Z[theta]`` whose defining polynomial ``f`` is monic integral (Cohen, GTM 138,
Theorem 6.1.4 (2) and Algorithm 6.1.8 steps 4-5, the ``m = 0`` case; PARI 2.17.3
``src/basemath/base2.c:ZX_Dedekind`` and ``maxord``, where a gcd of degree 0
means ``p``-maximal).  When ``Z[theta]`` is ``p``-maximal the input order is
kept as is, which is the order the multiplier ring would return (Cohen,
Theorem 6.1.3).  In ``maximal_order`` the test is also valid after
enlargements at other primes: the running order contains ``Z[theta]``, and
the criterion holds for any order containing ``Z[theta]`` with index prime to
``p`` (Cohen, GTM 138, p. 306).  The criterion only replaces a computation that would
return index 1; nonmaximal primes still go through the multiplier-ring loop.

``src/ideal`` implements integral and fractional canonical row-HNF ideal
lattices, principal construction, containment, norm, sum, intersection,
product, inverse, colon, and normalized numerator/denominator storage.  PARI
``src/basemath/base4.c`` and Hecke
``src/NumFieldOrd/NfOrd/Ideal/Ideal.jl`` are the principal ideal-arithmetic
anchors.  Output is published only after validation, so documented failures
preserve prior caller state.

General ideal multiplication uses PARI 2.17.3
``src/basemath/base4.c:idealmul_aux``, ``idealmulelt``,
``get_random_a``, ``ok_elt``, ``idealHNF_mul`` and ``idealHNF_mul_two``
for scalar/principal handling, content removal, verified two-generator
extraction and multiplication.  Hecke v0.38.6
``src/NumFieldOrd/NfOrd/Ideal/Ideal.jl:assure_has_minimum`` supplies the
coordinate-solve treatment of order bases whose first element is not one.
Silex uses row HNF throughout, so upstream column indices are not copied.

A principal ideal ``g O`` is the row lattice of the matrix ``M`` of
multiplication by ``g`` in the order basis, and
``|det M| = |N(g)| = [O : g O]``.  When the relation
search already knows N(g) exactly (the fallback that factors an integral
relation generator as an ideal), it computes the HNF of M with FLINT 3.6.0
``fmpz_mat_hnf_modular`` (``src/fmpz_mat/hnf_modular.c``), the HNF modulo D
of Domich, Kannan and Trotter (1987; H. Cohen, *A Course in Computational
Algebraic Number Theory*, Algorithm 2.4.8), with ``D = |N(g)|``.  Its
precondition, D a positive multiple of the lattice determinant, holds since
``adj(M) M = det(M) I``.  FLINT documents the output as the unique row HNF, the
one ``fmpz_mat_hnf`` returns, so the stored HNF is unchanged.  A diagonal
product other than D, or a norm that is not a nonzero integer, takes the
``fmpz_mat_hnf`` route.  The norm is trusted, as the residue screen already
trusts it for valuations: the diagonal check catches only some wrong norms (one
that properly divides ``det M`` can pass) and is not a proof of the norm.  Other principal-ideal constructions use
``fmpz_mat_hnf``.

The relation search inverts each search-base prime ideal P of a maximal order
with ``detail::prime_ideal_inverse_num_den`` instead of the general inverse.
It follows PARI 2.17.3 ``src/basemath/base4.c:pr_inv_p`` and ``pr_inv``
(p P^(-1) = p Z_K + t Z_K) with ``src/basemath/base2.c:get_pr`` (t a kernel
vector modulo p, "Z_K + t/p Z_K = P^(-1)"), and Hecke
``src/NumFieldOrd/NfOrd/Ideal/Prime.jl:anti_uniformizer``.  Silex takes the
common kernel modulo p of y -> y b over the HNF rows b of P, stopping at
dimension log_p N(P), and accepts p Z_K + t Z_K only if its index is
p^(n - f); otherwise the general inverse runs.  Silex's implementation is its
own; tests compare the numerator HNF and denominator with the general inverse.

The extraction checks equality of the complete ideal lattice, not merely
norm equality.  Reduced multiplication matrices are used only during search;
the exact multiplication matrix is reconstructed before forming the product.
Search tries basis generators and at most 32 reproducibly seeded random
combinations.  This finite budget is a Silex resource-policy deviation from
the upstream unbounded search, not a completeness claim.  Exhaustion falls
back to the original exhaustive basis-product algorithm.  General extraction
requires a known maximal order; scalar and known-principal arithmetic retain
their existing order scope.  Witnesses are operation-local, with no new
public cache, normalization, certification or failure-publication contract.
The fixed general-product lattices in ``test/data/ideal_product_lattices.json``
were checked in a common polynomial power basis against PARI/GP 2.17.4;
representative quadratic, cubic and quartic products were also checked with
Hecke v0.39.19.  These executable comparison versions are distinct from the
algorithm-source versions above.

Roots of unity
--------------

``roots_of_unity``, ``root_of_unity_order`` and ``root_of_unity_generator``
in ``src/unit/roots_of_unity.cpp`` compute the number ``w`` of roots of unity
of a field and a generator.  Fields with a real place, quadratic fields and
``x^4 + 1`` have direct answers.  Every other field follows the polynomial
branch of PARI/GP 2.17.3 ``src/basemath/nffactor.c:nfrootsof1``:

1. ``guess_roots``: for primes ``p >= 3`` not dividing ``disc(T)`` of the
   monic integral defining polynomial ``T`` of ``theta' = L theta``, ``w``
   divides ``p^g - 1`` with ``g`` the gcd of the residue degrees above ``p``.
   ``T`` and the positive integer ``L`` come from PARI's
   ``src/basemath/base1.c:ZX_primitive_to_monic`` (lines 390-446), which
   ``nfmaxord`` applies to non-monic polynomials: for each ``p^e`` exactly
   dividing the leading coefficient of the primitive integral numerator
   ``a(x)`` of the defining polynomial, ``L`` takes the factor ``p^k`` for
   the least ``k`` that makes ``p^(k n - e) a(x / p^k)`` integral.
   ``L = 1`` and ``theta' = theta`` when ``a`` is monic.
   The gcd of these values is a proven multiple of ``w``.  As in PARI, the
   loop stops when the gcd fits in a word and has not changed for more than
   ``n + 20`` consecutive good primes.  As in Hecke v0.38.6
   ``src/NumFieldOrd/NfOrd/TorsionUnits.jl:_torsion_group_order_divisor``
   (lines 274-345), it also stops at once when the gcd is 2, and it resets
   the stability count while ``phi(gcd)`` does not divide ``n = [K : Q]``:
   ``Q(zeta_w)`` is a subfield of ``K``, so ``phi(w) | n``, and a gcd with
   ``phi(gcd)`` not dividing ``n`` is a strict multiple of ``w``, so the
   reset only delays the stop, so the final gcd still divides the one
   the reference ``guess_roots`` rule would return.

   By the Chebotarev density theorem the gcd over all good primes equals
   ``w``: for each prime ``l`` dividing ``w``, let
   ``l^a = l^(v_l(w) + 1)``, so ``zeta_(l^a)`` is not in ``K``, and let
   ``M`` be the Galois closure of ``K(zeta_(l^a))`` over ``Q``.  The
   subgroup of ``Gal(M/Q)`` fixing ``K`` does not fix ``zeta_(l^a)``, so it
   contains some ``sigma`` that moves it.  The good primes whose Frobenius
   is conjugate to ``sigma`` have positive density; each has a
   residue-degree-one prime in ``K``, so ``gcd f = 1``, and satisfies
   ``p != 1 (mod l^a)``, so ``l^a`` does not divide ``p^(gcd f) - 1 = p - 1``.
   Only finitely many ``l`` divide the first term, so the gcd over all good
   primes is ``w``.  So a bound larger than ``w`` comes only from stopping
   early, never from a wrong gcd value.
2. The degree and ramification conditions of ``nfrootsof1`` lower each prime
   power of the bound: ``Q(zeta_(p^k))`` has degree ``(p - 1) p^(k-1)`` and a
   known ``p``-adic discriminant valuation.  Like PARI's polynomial branch,
   Silex uses ``disc(T)``, which gives a weaker but still valid reduction.
3. When ``phi(bound) = n``, ``ZXirred_is_cyclo_translate`` tests whether
   ``T(y) = Phi_N(+-y + c)``, reading ``c`` from the trace coefficient.  Silex
   takes the two candidates ``+-(theta' + c)`` and certifies them by exact order
   instead of PARI's Graeffe comparison.
4. Otherwise Silex looks for a primitive ``p^e``-th root of unity for each
   prime power ``p^e > 2`` of the bound and multiplies them.  PARI uses
   ``nfisincl(polcyclo(p^e), T)``; Silex follows Hecke v0.38.6
   ``TorsionUnits.jl:_torsion_units_gen`` (lines 414-456).  The search runs
   in a monic integral model: the field itself when its defining polynomial
   is monic and integral, and otherwise ``Q(theta')`` defined by ``T``.  A
   root ``g(theta')`` found there is the element ``g(L theta)`` of the
   field.

   a. Silex first tries its exact square and power roots, which need degree
      less than 10: ``zeta_4 = sqrt(-1)``, then square roots up to
      ``zeta_(2^e)``; ``zeta_3 = (-1 + sqrt(-3))/2``, then cube roots up to
      ``zeta_(3^e)``.  Any ``p``-th root of a primitive ``p^j``-th root of
      unity is a primitive ``p^(j+1)``-th root.  If ``zeta_(p^(j+1))`` lies
      in ``K``, the ``p``-th power map from the cyclic group
      ``mu_(p^(j+1))`` onto ``mu_(p^j)`` is surjective, so every ``p^j``-th
      root of unity is a ``p``-th power in ``K``.  Together these make the
      choice of root at each step irrelevant.
   b. When that fails or is unsupported (``p >= 5``, or degree 10 or more),
      Silex finds a root of ``Phi_(p^e)`` in ``K`` as Hecke's
      ``_roots_hensel(Phi_(p^e), max_roots = 1, is_normal = true,
      root_bound = ones)`` does (``src/NumFieldOrd/NfOrd/Hensel.jl`` lines
      57-232 and ``_hensel``, lines 313-637).  It chooses a prime ``P`` of
      the equation order where ``T`` and ``Phi_(p^e)`` are squarefree
      (lines 83-181), takes a root of ``Phi_(p^e)`` in the residue field,
      and lifts it and the inverse of the derivative by Newton steps
      (lines 593-596).  It multiplies by ``T'(theta)`` and reconstructs the
      element by rounding against an LLL-reduced basis of ``P^k``
      (lines 599-611).  The exponent ``k`` is the Friedrich-Fieker bound
      ``_lifting_expo`` (lines 674-721) with root bound 1 at every place,
      since every conjugate of a root of unity has absolute value 1.  Hecke
      stops when a residue field has fewer than ``deg Phi_(p^e)`` roots,
      which proves that ``K`` has none, because ``Q(zeta_(p^e))`` is normal.
      Silex reports failure there.  Hecke lifts every residue root.  Silex
      lifts one, which loses nothing: a normal ``Phi_(p^e)`` with a root in
      ``K`` has all its roots in ``K``, and their reductions are all the
      residue roots.

When ``T`` is exactly a cyclotomic polynomial ``Phi_m``, Silex skips steps
1 and 2 and takes the bound ``w = lcm(2, m)``, as Hecke v0.38.6
``TorsionUnits.jl:_torsion_units_gen`` (lines 416-423) returns ``f`` for even
``f`` and ``2f`` for odd ``f`` on the cyclotomic field ``Q(zeta_f)``.  Hecke
reads a field attribute; Silex recognizes ``Phi_m`` with FLINT's
``fmpz_poly_is_cyclotomic``, which, after a constant-term and palindrome screen, compares ``T``
coefficient for coefficient with ``Phi_m`` for each ``m`` with
``phi(m) = n``.  The bound is ``w``
itself: ``K`` contains ``+-zeta_m``, so ``lcm(2, m) | w``, and
``Q(zeta_w)`` is a subfield of ``K``, so ``phi(w) <= phi(m)``, which no strict
multiple of the even number ``lcm(2, m)`` satisfies.  Translates
``Phi_m(+-y + c)`` that are not themselves a cyclotomic polynomial and every
other ``T`` take steps 1 and 2.
Step 3 or 4 then certifies the root as before.

The same recognition gives the Belabas--Friedman prime loop its count of
degree-one primes above ``p`` in closed form.  For ``T = Phi_n`` and ``p``
not dividing ``n``, ``Phi_n`` factors modulo ``p`` into ``phi(n)/d``
distinct irreducibles of degree ``d``, the order of ``p`` modulo ``n``
(Lidl and Niederreiter, *Finite Fields*, Theorem 2.47(ii); Washington,
*Introduction to Cyclotomic Fields*, Theorem 2.13).  The count is therefore
``phi(n)`` when ``p = 1 mod n`` and ``0`` otherwise.  Primes dividing ``n``
keep the root count modulo ``p``: for ``p = 2`` and ``n = 2 mod 4`` the
prime ``2`` is unramified in ``Q(zeta_n)`` yet divides ``n``, and the closed
form is not applied there (``n = 2`` would give ``0``, but ``x + 1`` has a
root modulo ``2``).  For ``T = psi_n``, the minimal polynomial of
``2 cos(2 pi / n)``, the count is ``phi(n)/2`` when ``p = +-1 mod n`` and
``0`` otherwise for ``p`` not dividing ``n``, and primes dividing ``n`` again
keep the root count modulo ``p``.  The counts equal the modulo-``p`` counts,
so no value or proof input changes.
Where the loop needs the full decomposition type of ``p`` (small ``p``, and
the residue degrees of the defining-polynomial route generally), it takes
it in closed form as well, instead of the distinct-degree factorisation
modulo ``p``.  For ``T = Phi_n`` and ``p`` not dividing ``n``, that is
``phi(n)/f`` degrees ``f``, ``f`` the order of ``p`` modulo ``n`` (Lidl and
Niederreiter, Theorem 2.47(ii)).  For ``T = psi_n``, ``n >= 3``, of degree
``d = phi(n)/2``, and ``p`` not dividing ``n``, it is ``d/f`` degrees ``f``,
``f`` the least ``f >= 1`` with ``p^f = +-1 mod n``, the order of ``p`` in
``(Z/n)^*/{+-1}``.  Derivation: the roots of ``psi_n`` modulo ``p`` are the
``d`` distinct sums ``a_k = zeta^k + zeta^-k`` above, ``k`` in ``(Z/n)^*``
up to sign, so ``psi_n`` is squarefree modulo ``p``; Frobenius sends
``a_k`` to ``a_k^p = a_(pk)``; the irreducible factors over ``F_p`` of a
squarefree polynomial correspond to the Frobenius orbits on its roots, each
of degree the orbit's length (Lidl and Niederreiter, Theorem 2.14: the
roots of an irreducible polynomial of degree ``m`` over ``F_q`` are
``alpha, alpha^q, ..., alpha^(q^(m-1))``, all distinct); and the orbit of ``a_k`` has length the least
``f`` with ``p^f k = +-k mod n``, that is with ``p^f = +-1 mod n`` because
``k`` is invertible, the same ``f`` for every ``k``.  The case ``f = 1`` is
the linear count above.  Primes dividing ``n`` keep the factorisation.
Every factor has the same degree, so the degree list is the one the
factorisation gives.
For a cubic defining polynomial ``f`` the defining-polynomial route also
takes the residue degrees at an odd prime ``p`` without ``x^p mod f`` when
the order discriminant is a non-square modulo ``p``.  Stickelberger's
theorem (Swan, Pacific J. Math. 12 (1962), 1099--1106, Theorem 1): for ``f``
monic with ``p``-adic integral coefficients, of degree ``n``, squarefree
modulo ``p``, with ``r`` irreducible factors modulo ``p``, ``r = n mod 2``
exactly when ``disc(f)`` is a square in ``Q_p``.  For odd ``p`` prime to
``disc(f)`` that is the same as ``disc(f)`` a square modulo ``p`` (Hensel's
lemma).  The route's gate excludes ``p`` dividing the order discriminant
``disc(O)`` or the equation-order index, so ``disc(f) = [O : Z[theta]]^2
disc(O)`` (Cohen, GTM 138, Proposition 4.4.4) is prime to ``p``, ``f`` is
squarefree modulo ``p``, and ``(disc(f)/p) = (disc(O)/p)``.  With ``n = 3``,
``(disc(O)/p) = -1`` gives ``r = 2``, and the only splitting of 3 into two
parts is ``1 + 2``, so the degrees are ``{1, 2}``, as the root count gives.
The prime ``p = 2``, the primes dividing ``disc(O)`` or the index, and the
primes with ``(disc(O)/p) = 1`` keep the root count; an order discriminant
that is an integer square (a cyclic cubic) is a square modulo every ``p``
and skips the Jacobi symbol.  No value or proof input changes.
The split-prime search applies a closed-form criterion for ``Phi_n`` and
for its real-subfield polynomial ``psi_n``: with ``p`` not dividing ``n``,
``Phi_n`` splits into distinct linear factors modulo ``p`` exactly when
``p = 1 mod n``, and ``psi_n`` does so exactly when ``p = +-1 mod n``.  The
search accepts such ``p`` and confirms it with an exact root check modulo
``p``.

Silex publishes ``w`` only when it certifies a root of unity whose exact
order is the reduced bound.  The certificate is ``z^w = 1`` and
``z^(w/l) != 1`` for every prime ``l | w``.  With the upper bound, this
proves ``w``.  The certificate is checked in the field itself, after mapping
back from the monic model, so neither step 4a nor step 4b has to be
trusted.  PARI accepts a smaller prime power after a "wrong guess" warning.
Silex fails closed instead.  This happens when the good-prime loop stops
with a bound above ``w``, including ``w = 2`` whenever the reduced bound is
not 2.  It also happens when the Hensel search finds no root, for example
at its limit of 256 primes or when its lifting bound cannot be evaluated.
Fields with a real place and quadratic fields, including those with a
non-monic polynomial, take the direct cases above and do not reach these
steps.
``test/t-unit.cpp`` checks ``Q(zeta_n)`` for ``n = 3..30`` against
``nfrootsof1`` from PARI/GP 2.17.4.  It also checks non-cyclotomic
presentations of ``Q(zeta_n)`` for ``n = 5, 7, 9, 11, 12, 16, 27`` and 32,
where degrees 16 and 18 use step 4b for 2- and 3-power roots.  It checks
non-monic presentations with ``w = 2``, a non-monic cyclotomic translate,
and non-monic presentations with ``w = 10``, 12, 18, 32 and 50.  It checks
the Hensel search on its own, and fail-closed behavior against bounds that
are too large or not multiples of the proven bound.  For every ``m`` with
``phi(m) <= 40`` it checks that the cyclotomic shortcut and steps 1 and 2
give the same bound ``lcm(2, m)`` on ``Phi_m``, and that translates keep the
bound of steps 1 and 2.
Earlier versions used only ``sqrt(-1)`` and ``sqrt(-3)`` without comparing
the result to the bound, and returned ``w = 6`` for ``Q(zeta_9)``, where the
true value is 18.

Element powers and roots
------------------------

``Element::is_power`` and ``Element::is_square`` answer rational constants
exactly, route quadratic squares through the radicand, and otherwise use a
private port of the pure-power Hensel root finder for monic integral fields of
every degree.  A definite ``true`` is published only after the lifted
candidate ``c`` satisfies ``c^n == a`` exactly, and a definite ``false`` only
after a residue disproof (below); every unported or unverified case, and
every lift that ends without a verified candidate, returns failure
(unsupported) and leaves the caller's root unchanged.  Earlier versions
lifted only in degree less than 10, so in degree 10 and higher only the
residue disproof could answer, and only with ``false``; two saturation
consumers keep that limit (below).

* Hensel lifting follows Hecke v0.38.6
  ``src/NumFieldOrd/NfOrd/Hensel.jl:_roots_hensel`` (lines 57-232, with
  ``ispure = true`` and ``is_normal = true``), its lifting loop and exact
  candidate check (lines 612-622), and the Friedrich-Fieker lifting exponent
  ``_lifting_expo`` (lines 674-756), with the equation order in place of
  ``any_order(K)``.
* The prime choice follows the same routine with ``ispure = true``
  (``Hensel.jl`` lines 102-106 and 175-188).  Every examined factor of a
  good prime whose residue is not an ``n``-th power proves ``false`` (lines
  159-161).  Below degree 10 (``STABILIZED = 0``) the first factor with a
  residue root is lifted.  From degree 10 on (``STABILIZED = 2``) the
  factors of further good primes are compared, keeping the factor with the
  fewest residue roots and then the largest residue degree, until one does
  not improve the choice.  The root is lifted at the kept factor.
  Two differences from Hecke are sound.  Hecke starts the prime search
  above ``deg f = n`` (``p = degree(f)+1``, ``Hensel.jl`` line 83) and has
  no cap on the number of primes.  Silex starts at 5 and stops after 256
  primes, leaving the answer unsupported.
* Hecke skips a prime when the reduction of ``y^n - a`` is not squarefree
  (``Hensel.jl`` lines 153-155).  Since ``y^n - a`` is inseparable modulo
  ``p`` whenever ``p | n``, Silex skips every prime ``p | n`` for lifting
  directly.  The residue-field membership disproof below is valid at every
  good prime, including ``p | n``, so it is not skipped there.
* The residue test follows PARI 2.17.3
  ``src/basemath/FpX.c:Fq_ispower`` (lines 2509-2523): ``a`` is an ``n``-th
  power in ``F_q^*`` exactly when ``a^((q - 1)/gcd(q - 1, n)) = 1``.  A failed
  test at a good prime proves that ``a`` is not an ``n``-th power in ``K``.
* **Silex extension** (not in Hecke): pre-lift residue disproof.  Hecke tests
  only the first factor of the first good prime before lifting (in degree
  below 10), and when no lifted candidate verifies it answers ``false``;
  Silex instead fails closed there.  So that such inputs still get an exact
  answer without the lift, Silex first applies the residue test, in degree
  below 10, to every
  factor of the chosen prime and of up to 40 further admissible primes, and
  answers ``false`` at the first residue that is not an ``n``-th power; if
  there is none, the lift runs exactly as before.  A rational prime ``p`` is
  admissible when the monic integral defining polynomial ``f`` is
  squarefree modulo ``p`` and the power-basis coordinates of ``a`` are
  ``p``-integral; only factors ``g`` of ``f mod p`` with ``a mod g`` nonzero
  are tested.  Argument: ``p`` does not divide ``disc(f)``, so ``p`` is
  unramified and prime to ``[O_K : Z[theta]]``, and by Dedekind-Kummer
  (Cohen, *A Course in Computational Algebraic Number Theory*, Theorem
  4.8.13) ``P = (p, g(theta))`` is a prime of ``O_K`` with
  ``O_K / P = F_p[x] / (g)``.  ``a`` lies in ``Z_(p)[theta]`` and is a
  ``P``-unit, so if ``a = b^n`` with ``b`` in ``K`` then ``b`` is a
  ``P``-unit and ``a mod P = (b mod P)^n``.  A residue that fails the test
  above therefore proves that ``a`` is not an ``n``-th power; ``p | n`` is
  allowed.  The test runs on each block of the distinct-degree factorisation
  of ``f mod p`` (with the factors where ``a`` vanishes divided out), which by
  the Chinese remainder theorem is equivalent to testing each factor of that
  degree.  The bound 40 is a resource limit only, and any value is sound: for
  ``n = 2`` a rational number is a square in every ``F_(p^f)`` with ``f``
  even, so ``c b^2`` with ``c`` in ``Q`` can be disproved only at primes of
  odd residue degree, and the class-group saturation rows
  ``multiquadratic_m3_m5_m7`` and ``lmfdb_8_8_73116160000_2`` need up to 21
  and 36 further primes.
* **Silex extension**: residue disproof in degree 10 and higher.  When the
  monic integral defining polynomial has degree at least 10 and no earlier
  path decided, Silex applies the same residue test (and the same
  admissibility argument) to every factor of each of the first 40
  admissible primes from 5 upward, and answers ``false`` at the first
  residue that is not an ``n``-th power.  This corresponds to Hecke v0.38.6
  ``_roots_hensel`` (``Hensel.jl`` lines 159-161), which returns no roots as soon as
  ``y^n - a`` has no root modulo a factor of a good prime, and which in
  degree 10 and higher examines further factors before lifting
  (``STABILIZED = 2``, lines 102-106).  Hecke stops after a few factors and
  then lifts; Silex runs this scan as its pre-lift disproof in degree 10 and
  higher, in place of the scan of the chosen prime above, and lifts only
  when it finds no disproving residue.  The scan is memoized, so after a
  failed lift the same input is answered from the memo.  A true power is
  never disproved: the lift answers it, or, when no lifted candidate
  verifies, it returns failure (unsupported), as does a non-power with no
  disproving residue within the prime bound.  The bound 40 (the
  same as the pre-lift disproof) is a resource limit only, and any value is
  sound.  Every true power runs to the bound.  A
  residue can fail to be an ``n``-th power only in a residue field of order
  ``q`` with ``gcd(n, q - 1) > 1`` (``F_q^*`` is cyclic of order ``q - 1``;
  Lidl and Niederreiter, *Finite Fields*, Theorem 2.8), and every residue
  degree is at most ``N``.  So a prime ``p`` with ``gcd(n, p^f - 1) = 1``
  for every ``f <= N`` cannot disprove the input; Silex skips it exactly,
  without factoring, and does not count it towards the bound.  The scan also stops after 256
  attempts, skipped primes included, and for a large ``n`` that attempt cap
  is the bound that ends it.  Without that
  skip, the 9 non-powers each of the compact-root kernel rows of the
  ``proven`` runs on ``Q(zeta_25)`` and ``Q(zeta_44)`` needed 9 to 218
  admissible primes; with it, all 18 are disproved within the bound.
* Residue roots follow PARI 2.17.3
  ``src/basemath/bb_group.c:gen_Shanks_sqrtn`` (lines 899-953): the Bezout
  exponent of ``n`` modulo ``q - 1`` gives the unique root when
  ``gcd(n, q - 1) = 1``, and otherwise ``y^n = a`` is reduced to
  ``y^g = a^u`` with ``g = gcd(n, q - 1)`` and ``n u + (q - 1) v = g``.  For
  an ``a`` that passed the residue test above, the two equations have the
  same roots in ``F_q``.  Without that test they can differ: for ``q = 11``,
  ``n = 6``, ``g = 2`` and ``u = 2``, every ``a`` solves ``y^2 = a^2``, but
  not every ``a`` is a sixth power.
* For a non-integral input ``a`` (equivalently ``lc(P_a) > 1``, with ``P_x``
  as in the height filter below), Silex follows Hecke v0.38.6
  ``src/NumField/NfAbs/Elem.jl:is_power`` (lines 674-711): it lifts a root of
  ``y^n = a d^n``, where ``d`` is the power-basis denominator of ``a`` (the
  denominator of ``a`` in ``Z[theta]``, not in a maximal order), and returns
  ``y / d``.  This is needed because the Hensel reconstruction above recovers
  ``f'(theta) c`` as an element of ``Z[theta]``, which holds for every
  integral ``c`` (since ``f'(theta) O_K`` is contained in ``Z[theta]``) but
  fails for most non-integral ``c``; ``d c`` is integral by construction, so
  the rescaled root is reconstructible.  A residue disproof on ``a d^n`` is
  valid for ``a``, since ``a d^n = (d c)^n`` whenever ``a = c^n``.
  **Deviation** (documented at the call site): Silex rescales only when ``a``
  is not an algebraic integer.  Hecke rescales whenever ``d != 1``.  Every
  integral root is already reconstructible from the unscaled input, so
  behavior for integral ``a`` is unchanged either way; Hecke's choice of
  ``d`` from a maximal order, when known, only gives a smaller denominator
  and is not a correctness difference.

Three Silex pre-filters run before the lift or the exact check ``c^n == a``
and only reject, so a rejection leaves the query unsupported and never
changes a definite answer.  None is in the upstream sources: Hecke's
polynomial degree ``n`` is a machine integer bounded by the polynomial it
builds, while Silex accepts ``n`` up to ``2^63 - 1`` and must not form
``c^n``, or the rescaled radicand ``a d^n`` above, blindly.

* Norm filter: ``N(c)^n = N(a)`` by multiplicativity of the norm.  When
  ``N(c)`` is not ``0`` or ``+-1``, the comparison needs ``n`` below the bit
  size of ``N(a)``, so ``c^n`` is formed only for inputs at least that large.
* Height filter, for candidates of norm ``+-1``: if ``c^n = a`` then
  ``h(a) = n h(c)`` for the absolute logarithmic Weil height, so
  ``n log M(P_c) = log M(P_a)``, where ``P_x`` is the primitive integral
  characteristic polynomial of ``x`` over ``Q`` and ``M`` is its Mahler
  measure, ``log M(P_x) = log |lc(P_x)| + sum_i log max(1, |sigma_i(x)|)``
  over the ``[K : Q]`` complex embeddings (Bombieri and Gubler, *Heights in
  Diophantine Geometry*, sections 1.5 and 1.6).  The leading coefficient
  accounts for non-integral candidates.  A candidate is rejected only when
  Arb enclosures prove ``n log M(P_c) > log M(P_a) + 1``.  A passing
  candidate therefore has ``h(c^n) <= h(a) + (1 + r)/d``, where
  ``d = [K : Q]`` and ``r`` is the sum of the widths (twice the radii) of
  the two enclosures ``n log M(P_c)`` and ``log M(P_a)``.
  A root of unity (``M(P_c) = 1``) always passes, and binary powering keeps
  its coefficients bounded, so ``c^n`` stays cheap.  The working precision
  is 128 bits plus the largest coefficient bit size of ``c``, ``a`` and the
  defining polynomial.  If the enclosures are too wide to decide, the
  candidate goes on to the exact check.
* Denominator (leading-coefficient) filter, ahead of the rescaling above: by
  the same finite-place identity used for the height filter,
  ``log lc(P_x) = sum`` over finite places ``v`` of
  ``d_v log max(1, |x|_v)``, so ``lc(P_{c^n}) = lc(P_c)^n`` exactly whenever
  ``c^n = a``.  A non-integral ``a`` has only non-integral roots, and a
  non-integral ``c`` has ``lc(P_c) >= 2``, so ``lc(P_a)`` must be an exact
  ``n``-th power of an integer ``>= 2``; this also bounds
  ``n < bits(lc(P_a))``, and hence the size of ``d^n``, before it is formed.
  The query is left unsupported when ``lc(P_a)`` is not such a power or when
  ``n >= bits(lc(P_a))``.  This is a stronger, denominator-ideal-norm form of
  the norm filter's reasoning (``lc(P_x)`` is the norm of the denominator
  ideal of ``x``), and it is sound as a disproof: per project decision, it is
  not promoted to a definite ``false``, and the existing residue disproof
  above still runs on the original, unscaled ``a``.

**Silex route choice**: two saturation consumers keep the degree limit the
lift had before it ran in every degree (``kSaturationLiftDegree = 10``,
``src/element/element_internal.hpp``).  The square tests of class-relation
saturation with units (``saturation_relation_with_units``, reached from
``ClassGroupContext::saturate_local_once_with_units_``) and the kernel-row
root tests of the local saturation proofs
(``OrderUnitGroup::prove_local_saturated_`` and
``prove_local_saturated_stable_in_place_``, through ``kernel_row_root``, for
every exponent) run inside a scope in which the lift returns failure
(unsupported) in degree 10 and higher.  Those tests are then decided only by
the residue disproof, and an undecided test is handled by the consumer as
before (see the saturation sections below).  This changes no answer that is
given: ``true`` still needs the exact check and ``false`` a residue
disproof.  On the ``grh`` and ``proven`` corpora following the lift there
published the same results and only added time (``cyclotomic_real_136_deg32``
``grh`` about 15% and ``cyclotomic_25_phi20`` ``proven`` about 24% more
instructions).  The deferral of ``ell >= 3`` kernel rows in the stable proof
step (``kKernelRowRootDeferralDegree``, below) and the factored residue
screen of the reduced power test (``kHighDegreeResidueScanDegree``) keep
their degree-10 routes as well.  The public ``Element`` and
``FactoredElement`` square and power tests, and kernel-row root tests outside
the proofs, lift in every degree.

Embedding root contexts
-----------------------

``src/embedding`` stores certified complex roots of the defining polynomial
for archimedean evaluation.  Hecke v0.38.6 ``src/Misc/acb_root_ctx.jl``
(``_roots!``) is the source: it refines by calling FLINT
``acb_poly_find_roots`` with the previous roots as initial approximations,
doubling the working precision, and accepts the result once all roots are
isolated, accurate enough, and pass ``acb_poly_validate_real_roots``.  The
first isolation follows Hecke's constructor ``acb_root_ctx(x, p = 32)``
(``src/HeckeTypes.jl``): roots isolated at 32 bits, then refined from them by
``_refine_roots!`` and re-sorted with FLINT ``_acb_vec_sort_pretty``.  The
fallback uses FLINT ``arb_fmpz_poly_complex_roots``.  The signature comes from
FLINT ``fmpz_poly_signature`` and is computed when the context is defined.

Silex deviates from the source in six intentional ways:

* A different first isolation.  Silex isolates the 32-bit roots with FLINT
  ``arb_fmpz_poly_complex_roots`` at relative accuracy 32, where Hecke's
  ``_roots`` calls ``acb_poly_find_roots`` for an absolute tolerance of
  ``2^-32``.  It then refines them with the checks below, matches each
  refined ball one-to-one to a 32-bit ball, and re-sorts once, the way FLINT
  3.6.0 sorts its own output (``arb_fmpz_poly/complex_roots.c``): pairs whose
  ``|Im|`` differ by less than the refined balls resolve may therefore be
  ordered differently from FLINT's full isolation, an order FLINT also
  documents (complex pairs in arbitrary order).  When the sort does not put
  exactly the real balls first, Silex keeps the refined 32-bit order instead.
  Requests of at most 32 bits, polynomials in ``x^k`` for ``k > 1`` (FLINT
  isolates those through the deflated polynomial, which costs less), a zero
  constant term, and a refinement that does not certify use full isolation
  with ``arb_fmpz_poly_complex_roots`` at the requested precision.

* No re-sort after later refinements.  Hecke re-sorts with FLINT
  ``_acb_vec_sort_pretty``, whose ``acb_cmp_pretty`` comparator orders by
  ``|Im|`` only when the difference is resolved and otherwise by real part,
  so place indices can change with precision.  Silex matches each refined
  ball to the previous ball it overlaps and requires the match to be
  one-to-one.  Because both vectors isolate the roots with pairwise disjoint
  balls, a new ball that overlaps exactly one previous ball encloses the same
  root.  Place order is therefore fixed once roots are set, which cached
  logarithmic embeddings rely on.
* A guarded starting precision.  Hecke's first refinement attempt works at
  the requested precision.  Root finding there returns balls a few bits short
  of the requested accuracy, so that attempt fails and is repeated at double
  the precision.  Silex starts 32 guard bits above the requested precision
  and keeps the same acceptance checks and the doubling.  This changes only
  the precision schedule, not what is verified.
* A precision cap on refinement from previous roots.  Hecke doubles up to
  ``2^22`` bits and then raises an error.  Silex stops that loop at eight times
  its starting precision and falls back to FLINT's certified isolation.  The
  factor is a tuning constant, not a correctness condition.
* No refinement of roots that already meet the request.  When every stored
  ball already has the requested relative accuracy, Silex keeps the stored
  balls: they passed the isolation, real-root validation, and place-order
  checks when they were stored, and the accuracy check depends only on the
  balls.  Refining them anyway is slow with FLINT 3.6.0, whose
  ``acb_poly_find_roots`` then runs its full iteration budget because every
  correction is zero and its early-stop test never fires.
* A retrying fallback.  When a full isolation does not yet match the previous
  balls one-to-one, Silex isolates again at double the precision.  This
  terminates because each root is at positive distance from the closed
  previous balls that do not contain it.  Refinement fails only when the
  working precision would overflow, for a non-squarefree polynomial, or for
  invalid input.

``EmbeddingContext::evaluate_all`` evaluates an element at every root by one
of two routes.  For fields of degree at most 64 it takes one dot product of
the element's exact numerator coefficients with a stored row of root powers,
divided by the denominator.  The rows come from FLINT ``_acb_vec_set_powers``
and the dot product is FLINT ``arb_dot_fmpz``; the enclosure is rigorous
because each power and each exact integer coefficient is enclosed.  A table
built at some precision serves any request at or below that precision, since
a more accurate enclosure of the same root powers is still a valid enclosure;
a higher request rebuilds it, and any change of the roots discards it.  Larger
degrees keep FLINT's product-tree multipoint evaluation.

Local algebra and relations
---------------------------

``src/prime_ideal``, ``src/residue_ring``, ``src/residue_field``,
``src/factor_base``, ``src/ideal_factorization``, and ``src/relation`` cover
prime decomposition, reduction, valuation, residue arithmetic, factor bases,
factorization over a base, and relation rows.  Hecke
``src/NumFieldOrd/NfOrd/Ideal/Prime.jl`` and ``ResidueField.jl`` and PARI's
``idealprimedec`` behavior are the external decomposition and residue-field
anchors.  Dedekind--Kummer factor data is interpreted in the correct integral
generator, not silently relabeled as polynomial-generator data.  On an equation
order, a degree-one Dedekind--Kummer prime ``(p, theta - r)`` stores the
closed-form HNF of ``pO + (theta - r)O``, traced to Hecke
``Ideal.jl:basis_mat_prime_deg_1``.  A Dedekind--Kummer prime
``(p, g(theta))`` with a monic factor ``g`` of degree ``f > 1`` stores the
analogous closed-form HNF of ``pO + g(theta)O``.  The identification
``Z[theta] / (p, g(theta)) = F_p[x] / (g)``, on which ``x^(n-f), ...,
x^(n-1)`` are a basis because ``x`` is a unit, is elementary and holds for
every ``p``, including primes dividing the index of ``Z[theta]``; Cohen, GTM
138, Theorem 4.8.13 is the setting in which these primes arise, not a
hypothesis the formula needs.  No upstream routine computes this HNF for
``f > 1`` (Hecke's ``basis_mat_prime_deg_1`` covers degree one only); the
formula and its proof are Silex's own derivation, given in the comment on
``IdealAccess::set_known_factor_two_generator`` in ``src/ideal/ideal.cpp``.
Any input either closed form cannot confirm takes the generic two-generator
route.

When ``p`` divides the index of the maximal order, ``decompose_prime`` splits
the etale algebra ``O/(p, I_p)``, where ``I_p`` is the ``p``-radical (equal
to ``pO`` when ``p`` is unramified), into its fields through Frobenius-fixed
idempotents.  It first tries two bounded enumerations of the fixed
subalgebra, a separating element as in Hecke
``AlgAss/Decompose.jl:_dec_com_finite`` but taken from deterministic
combinations, then the fixed idempotents themselves, and both stop when
``p`` raised to the number of primes above ``p`` exceeds 4096.  Beyond that
bound it next tries the Dedekind--Kummer route through a monogenic generator
of the maximal order, and only if that search finds none does it split
recursively as PARI 2.17.3 ``src/basemath/base2.c:primedec_aux`` does
(lines 2316--2350, after Cohen, GTM 138, Algorithm 6.2.9): a piece that is not a field has a non-scalar fixed
element whose minimal polynomial splits into distinct linear factors, and
each root cuts off a smaller piece, with no bound on ``p`` and no
randomness.  Silex keeps a piece as an idempotent ``e`` rather than PARI's
subspace, takes the first ``e k_j`` (``k_j`` the fixed-kernel basis) that is
not a multiple of ``e``, and returns the fields in the order the idempotent
enumeration lists them (by the base-``p`` combination index of their
fixed-kernel coordinates).  The primitive idempotents are unique, so neither
the prime ideals nor their order depend on the element chosen.  Because the
recursive split runs last, decompositions the bounded enumerations or a
monogenic generator already produced are unchanged, prime order included.
Unlike PARI, Silex does not split off Dedekind--Kummer factors before the
radical when ``p`` divides the index.

The residue degrees alone of an unramified index divisor ``p`` (what the
Bach-Friedman sums of a ``grh`` computation read, when they keep no
decomposition) are taken without that split when an order basis element
``w_i``, ``i = 0`` or ``1``, has characteristic polynomial ``chi`` with
``p`` not dividing ``disc(chi)``.  Then ``chi`` is squarefree modulo ``p``,
hence it is the minimal polynomial of ``w_i``; ``disc(chi) = [O : Z[w_i]]^2
disc(O)`` (Cohen, GTM 138, Proposition 4.4.4, ``O`` being maximal here), so
``p`` does not divide the index of ``Z[w_i]``, and by the Dedekind--Kummer theorem (Cohen, GTM 138,
Theorem 4.8.13) the degrees are those of the irreducible factors of ``chi``
modulo ``p`` (FLINT ``nmod_poly_factor_distinct_deg``).  The theorem does
not give the order of the primes above, so the degrees are used only when
they are all equal, where they fix the sequence the split would list.
``chi`` and ``disc(chi)`` are computed once per order and kept on it.  The
two candidates are a cost choice, not from a source; every other prime
splits ``O/pO``.

Residue reduction follows PARI 2.17.3 ``src/basemath/base2.c:modprinit``
in the branch where ``p`` does not divide the index: an order element is
mapped to its ``alpha``-polynomial through the order basis (PARI
``nf_get_zkprimpart`` and ``nf_get_zkden``) and reduced modulo
``(p, g)``.  Silex does not implement PARI's anti-uniformizer handling of
denominators divisible by ``p`` (``Rg_to_ff``); such inputs fail.  PARI
takes that polynomial branch only for residue degree ``f > 1``; for
``f = 1`` it projects with ``dim1proj`` on the prime's HNF (``base2.c``
lines 2520--2526), whereas Silex uses the polynomial reduction for every
``f``.  PARI's ``nf`` is always the maximal order, so applying the same
reduction on an equation order is Silex's own extension, justified by
``Z[alpha]/(p, g(alpha)) = F_p[x]/(g)`` for an irreducible factor ``g`` of
the defining polynomial modulo ``p``.  On a
maximal quadratic-backend order the residue polynomial is instead taken in
the integral generator ``omega`` of PARI ``quadgen``/``quadpoly``, whose
``[1, omega]`` coordinates are already the ``omega``-polynomial.  The
generator in use is chosen by one shared predicate when a prime is built and
stored in the prime, so it cannot drift from the stored residue polynomial.

On that quadratic integral-generator route (``decompose_prime`` and the
single prime per split ``p`` that the maximal imaginary quadratic relation
base retains), a
rational prime ``p`` that fits a word is decomposed in closed form instead of
by FLINT ``fmpz_mod_poly_factor``.  For the minimal polynomial
``x^2 + b x + c`` of ``omega`` and odd ``p``, the residue of
``b^2 - 4c`` modulo ``p`` gives the splitting type (Cohen, GTM 138,
Proposition 5.1.4): zero gives the ramified factor ``(x - r)^2`` with
``r = -b/2``, a nonresidue gives the inert prime, and a nonzero square
``s^2`` gives the split factors ``x - r`` with ``r = (-b +- s)/2``.  The
square root is FLINT ``n_sqrtmod`` (Tonelli--Shanks, Cohen, GTM 138,
Algorithm 1.5.1), and every root is checked by squaring; a failed check
falls back to ``fmpz_mod_poly_factor``.  For ``p = 2`` the roots are read
off ``f(0)`` and ``f(1)``.  Larger ``p`` keep ``fmpz_mod_poly_factor``.
For word-size ``p``, the two primes above a split ``p`` are listed in
increasing order of the root ``r`` in ``[0, p)``, which fixes their factor-base order and the
retained prime; FLINT's order of split factors is not a function
of the roots, so it is not reproduced.

The same closed form serves the Dedekind--Kummer routes of a monic
quadratic defining polynomial ``f = x^2 + b x + c`` (the ``nonindex_factor``
and ``equation_factor`` routes of ``decompose_prime`` and the matching
``decompose_prime_containing`` routes).  Since ``f`` is already reduced modulo
``p``, the factorization of ``f`` in ``F_p[x]`` gives the primes above ``p``
by the Dedekind--Kummer theorem (Cohen, GTM 138, Theorem 4.8.13 for primes
not dividing the index, and the equation-order construction above).  The
splitting type is read from ``b^2 - 4c`` modulo ``p`` as in Proposition 5.1.4,
the square root is ``n_sqrtmod`` (Algorithm 1.5.1) and is checked by
squaring (for ``p = 2`` the roots are read off ``f(0)`` and ``f(1)``), and any failed check or a prime that does not fit a word
falls back to ``fmpz_mod_poly_factor``.  For word-size ``p``, split
factors are listed in increasing order of the root in ``[0, p)``, the same
canonical order as on the integral-generator route; larger ``p`` keep
FLINT's order.  The ``squarefree_roots`` route
and the factorization of index-divisor minimal polynomials keep FLINT's own
order.

Every other factorization of these routes (degree above two, and the
minimal polynomial of a monogenic generator at an index divisor) has the
result of FLINT ``fmpz_mod_poly_factor``, factors and order included.
Where that function takes its Cantor--Zassenhaus route
(``5 * bits(p) + deg f <= 75``, so ``p < 2^14``), Silex runs the same loop
as ``fmpz_mod_poly_factor_cantor_zassenhaus``, the distinct-degree
factorization of Cohen, GTM 138, Algorithm 3.4.3: step ``i`` takes
``h = x^(p^i) mod v`` and ``g = gcd(h - x, v)``, the product of the
distinct irreducible factors of degree ``i``.  Cohen assumes ``v``
squarefree; the multiplicities of a non-squarefree ``v`` come from removing
each ``g`` to its full multiplicity, which is FLINT's extension, not Cohen's.  The Frobenius powers, gcds and
divisions are ``nmod_poly`` word arithmetic; each ``g`` is the same monic
polynomial in either arithmetic.  For a binomial ``v = x^n + c`` the power
``x^(p^i) mod v`` is a single term, ``t x^e``, so step ``i`` raises that
term to the ``p``-th power in closed form instead of running a modular
power.  A ``g`` of step ``i > 1`` with ``deg g > i`` (more than one
factor of degree ``i``) is split by FLINT
``fmpz_mod_poly_factor_equal_deg_with_frob`` on ``(x^p mod v) mod g``, which
is the polynomial FLINT 3.6.0 ``fmpz_mod_poly_factor_equal_deg`` computes
itself; every other ``g`` is split by
``fmpz_mod_poly_factor_equal_deg``.  The factors and their order are those of
``fmpz_mod_poly_factor``.  That function is not documented in FLINT 3.6.0;
the tests ``test_factor_mod_prime_*_match_flint_order`` pin the behavior and
the choice needs a re-check at a FLINT upgrade.  Other primes call
``fmpz_mod_poly_factor``.

Valuations at primes of a maximal order that have no Kummer quotient map
(index divisors) use, when the bound is at least two, the element lies in
the prime, the norm shortcut does not apply, the rational prime fits in a
word and ``P`` is not ``pO`` (otherwise the containment definition is used), an
anti-uniformizer ``beta/p`` with ``O + (beta/p) O = P^-1``: the element
``beta`` is any nonzero solution in ``O/pO`` of ``beta b_i in pO`` for the
Hermite basis rows ``b_i`` of ``P`` that are nonzero mod ``p``, and the
valuation counts how often ``x (beta/p)`` stays integral.  This follows PARI
2.17.3 ``base2.c`` ``get_pr`` and ``base3.c`` ``ZC_nfvalrem`` and Cohen, GTM
138, Algorithm 4.8.17 steps 1-2, which solve the same system over a generating set
of ``P``; Silex uses the Hermite basis rows as that set.  PARI instead takes
``beta`` from a two-element generator of ``P``.

The one-large-prime step of relation factoring takes valuations of an element
``alpha`` of the maximal order at the primes above each rational prime ``p``
of its norm that the factor base does not account for.  When
``decompose_prime`` would build those primes by Dedekind--Kummer (``p`` prime
to ``[O : Z[theta]]``, off the quadratic integral-generator route), it builds
only the ``P_i = (p, g_i(theta))`` with ``g_i`` dividing the reduction of
``A`` modulo ``p``, where ``alpha = A(theta)/d`` with ``d`` prime to ``p``.
``P_i`` meets ``Z[theta]`` in ``p Z[theta] + g_i(theta) Z[theta]`` (Cohen,
GTM 138, Theorem 4.8.13 and its proof), so ``alpha`` lies in ``P_i`` exactly
when ``g_i`` divides ``A`` modulo ``p``; the primes left out have valuation 0
and were skipped before.  The primes that are built, and their order, are
those of ``decompose_prime``.

On a maximal order that is not the equation order, the class-group search
does not build the large prime when the partial is found, if what is left of ``v_q(N(alpha))``
after the factor-base valuations above ``q`` is 1.  ``|N(alpha)| =
N(alpha O_K)`` and ``N(P) = q^f`` (Cohen, GTM 138, Section 4.8, as in the
residue screen below; PARI ``buch2.c:divide_p_elt``) make that remainder the sum of
``f(P) v_P(alpha)`` over the primes ``P`` above ``q`` outside the factor
base, so a remainder of 1 means exactly one such prime, of residue degree 1
and valuation 1, with norm ``q``.  The bound check needs only ``q``.  The
partial relation is stored with ``q`` and its generator's coordinates, and
a large prime is built, by the step above, only when a comparison with
another partial above the same ``q`` needs it; partials above different
rational primes never pair.  Any other remainder is decided by building the primes, as before.
Two deferred large primes above the same ``q`` are compared without building
either when, on the Dedekind--Kummer route above, ``gcd(f, A)`` modulo ``q``
has degree 1 for both generators: ``gcd(f, A) = c (x - r)`` with ``r`` in
``[0, q)``.  Then ``x - r`` is the only factor ``g_i`` dividing ``A``, so
the one prime containing ``alpha`` is ``(q, theta - r)``, the prime the
deferred build returns.  Roots ``r`` and ``s`` give the same prime exactly
when ``r = s``: if one prime ``P`` contained ``theta - r`` and
``theta - s``, it would contain ``r - s``, and ``P`` meets ``Z`` in
``qZ``.  The direct partial-relation route on maximal equation orders keys
its partials by the same degree-one gcd.  So comparing roots decides what
comparing the two built primes as ideals decides.  Any other pair is built
and compared as ideals.
The store, match and drop decisions, and so the published outputs, are
those of building every large prime at once.

A relation generator ``alpha`` in a maximal order is first factored by a
residue screen.  For each rational prime ``p`` dividing ``N(alpha)``, it
tests ``alpha`` against the residue polynomial of every factor-base prime
over ``p``.  If the residue degrees of the primes containing ``alpha`` add up
to ``v_p(N(alpha))``, each of those primes has valuation one.  Otherwise
their exact valuations are computed, and the row is published only when
those valuations account for all of ``v_p(N(alpha))``, so a published row is
the exact valuation vector of ``(alpha)``.  On a maximal order, when the
block of a rational prime ``p`` lacks a prime over ``p`` (the sum of ``e f``
over the block is below ``n``), ``p`` does not divide ``[O : Z[theta]]`` and
no block prime of ``p`` lacks a residue polynomial, the row is decided
non-smooth, with no valued hits or with a positive remainder of
``v_p(N(alpha))`` after the exact valuations: the norm identity
``v_p(N(alpha)) = sum f(P/p) v_P(alpha)`` over ``P | p`` (Cohen, GTM 138,
Section 4.8) then puts a prime over ``p`` outside the base in ``(alpha)``.
This is the leftover test of PARI 2.17.3 ``buch2.c:divide_p_elt``, which
returns 0 on a nonzero remainder after the base primes over ``p``.  It
applies to an integral generator.  Any other case goes to the exact
factorization of the principal ideal.  On the equation order the integral
coordinates are the ``theta``-polynomial coefficients.  On a maximal order
that is not the equation order, the screen tests a prime over ``p`` not
dividing ``[O : Z[theta]]`` on the ``theta``-polynomial numerator of the
element, by the ``modprinit`` branch above (Cohen, GTM 138, Theorem 4.8.13).
That numerator's denominator divides the order basis denominator, so it is
prime to ``p``.  The index is the order's cached ``[O : Z[theta]]``, which
exists when ``Z[theta]`` is contained in ``O``.  A prime over an index
divisor ``p`` that carries no residue polynomial is valued directly in the
screen (PARI ``buch2.c:divide_p_elt`` values every prime with ``ZC_nfval``).
Only a ``theta``-residue prime over a ``p`` dividing ``[O : Z[theta]]``, or
over a ``p`` dividing the denominator of the element's ``theta``-polynomial,
sends the element to the principal-ideal factorization.  The
exception is a prime stored in the quadratic generator ``omega``, which is
tested on the element's ``[1, omega]`` coordinates, its ``omega``-polynomial,
for every ``p``, since the order is ``Z[omega]``.

Relation factoring over the factor base (the integral residue screen of
``Relation`` and the direct one-large-prime partial-relation row of the
class-group search) needs, for each rational prime ``p`` of ``N(alpha)``,
the valuations of ``alpha`` at the factor-base primes above ``p``.  On a
maximal equation order the residue test above finds the primes above ``p``
that contain ``alpha`` (the hits), and exact valuations are computed only at
hits.  The last hit's valuation is not computed when the factor-base block
of ``p`` holds every prime above ``p``, that is, when the sum of ``e f`` over
the block equals ``[K : Q]`` (Cohen, GTM 138, Section 4.8; the factor base
keeps distinct primes, one block per rational prime).  Then
``|N(alpha)| = N(alpha O_K)`` and ``N(P) = p^f`` give
``v_p(N(alpha)) = sum over P | p of f(P) v_P(alpha)``, every prime above
``p`` with positive valuation is a hit or a directly valued prime (a prime
with no residue polynomial, valued first), and the last entry's valuation is
what is left of ``v_p(N(alpha))`` after the other entries, divided by its
residue degree.  PARI 2.17.3 ``src/basemath/buch2.c:divide_p_elt`` does the same
norm accounting, subtracting ``v f`` per prime, but computes every
valuation.  The deduction is used only when what is left is a positive
multiple of the residue degree; otherwise, and for blocks that miss a prime
above ``p`` (a norm-bounded base, for example), the valuation is computed,
so the exponent rows are unchanged.

When ``N(alpha)`` divides out completely over the factor base's rational
primes, a partial relation of the class-group search can still have one
large prime: a prime above some ``p`` of the base that the block of ``p``
misses.  The same norm accounting locates it without factoring
``alpha O_K``.  The valuations of ``alpha`` at the base primes above each
``p`` leave a deficit, ``v_p(N(alpha))`` minus the base primes' ``f v``, and
that deficit is the sum of ``f v`` over the primes above ``p`` outside the
base.  No deficit means no prime outside the base.  Deficits at two
rational primes mean two distinct primes outside the base.  Either way the
element is not a one-large-prime partial, as the full factorization finds.
With one deficient ``p``, only ``p`` is decomposed.  The first prime above
``p`` outside the base with positive valuation is the large prime exactly
when its valuation is 1 and its residue degree equals the deficit; otherwise
another prime outside the base, or an exponent other than 1, rejects the
element.  The decomposition and the valuation are the ones the full
factorization uses (``decompose_prime`` and the element valuation with
``v_p(N(alpha))`` that ``PrimeIdeal::valuation`` takes for a principal
ideal), so the row and the large prime are unchanged.  PARI 2.17.3
``src/basemath/buch2.c:divide_p_elt`` does the same per-prime norm
accounting.

Class groups and order units
----------------------------

``src/class_group``, ``src/order_unit``, and ``src/zeta`` implement
factor-base relation collection, finite abelian presentations, relation and
unit saturation, analytic class-regulator validation, proof metadata, and
transactional paired publication.  PARI 2.17.3
``src/basemath/buch2.c`` supplies primary relation-completion, analytic
finishing, HNF/regulator reconstruction, saturation, and unit-log validation
logic.  ``base1.c``, ``base2.c``, ``base3.c``, and ``bibli1.c`` supply
supporting ideal, relation-search, enumeration, and zeta behavior.

Hecke ``src/NumFieldOrd/NfOrd/Clgp.jl`` and its class-group implementation
supply selected LLL relation-search, relation-unit reduction, validation, and
saturation control flow.  Silex keeps candidate, ``grh``, and proven outcomes
distinct and never upgrades certification without the corresponding proof
record.  ``test/t-class-group.cpp`` and ``test/t-order-unit.cpp`` are the
focused regression surfaces.  Cross-engine campaign orchestration is outside
this repository's scope.

For ``grh`` requests on an exact cyclotomic presentation (the defining
polynomial is ``Phi_m``), the cyclotomic units of the field are added to the
unit context before relation search, so they count toward the kernel units
the class/unit loop waits for before unit extraction; the relation search
itself is unchanged.  PARI 2.17.3 ``src/basemath/buch2.c`` does the same:
``add_cyclotomic_units`` (lines 3626-3636, called at line 3873) seeds them,
the comment above ``nfcyclotomicunits`` (lines 3583-3587) states which units
are produced, and the relation count needed after seeding is the logic at
lines 4047-4061.  Silex reimplements the construction in
``src/unit/cyclotomic_units.cpp`` from that comment, checks that every seed
has norm ``+-1`` exactly, and leaves ``proven`` requests without seeds.  The
seeds only add units; the published class group and regulator still pass the
same analytic validation.

The same ``grh`` requests on an exact maximal real cyclotomic presentation
(the defining polynomial is ``psi_n``, the minimal polynomial of
``2 cos(2 pi / n)``, FLINT ``fmpz_poly_cos_minpoly``) seed ``r = deg - 1``
independent real cyclotomic units.  PARI seeds nothing on these fields
(``nfcyclotomicunits`` returns no units when ``w <= 6``, ``buch2.c`` line
3594), so the seeding is Silex's own.  For ``n`` prime the units follow
Hecke ``_cyclotomic_units_totally_real_prime_conductor``
(``src/NumField/NfAbs/Cyclotomic.jl`` lines 47-87, after Schoof, *Class
numbers of real cyclotomic fields of prime conductor*, Math. Comp. 72 (2003),
Section 2): ``eta = U_(g-1)(x / 2)`` for a primitive root ``g`` and its
images under the Galois group.  For ``n`` a prime power they follow Hecke
``_cyclotomic_units_totally_real_prime_power_conductor`` (lines 89-136, after
Washington, *Introduction to Cyclotomic Fields*, Lemma 8.1), written directly
in ``x`` as ``1 + D_1(x) + ... + D_m(x)`` with ``D_j`` the Dickson
polynomials.  For other ``n`` neither PARI nor Hecke has a routine; Silex
takes the real elements of the group generated by ``+-zeta_n`` and the
``1 - zeta_n^a`` (Dickson and Chebyshev polynomials in ``x``), the integer
kernel of the exponents of the primes dividing ``n`` in their norms,
LLL-reduced, and the products it gives.  ``psi_n`` with ``n = 2 (mod 4)`` is
treated as ``psi_(n/2)`` at ``-x``.  Every candidate is checked exactly to be
integral (integer coordinates in the power basis) with norm ``+-1``.  The
seeds are ``r`` candidates whose logarithmic embeddings have a positive Gram
determinant, the test of ``units_independent``.  For other ``n``, where
there are more candidates than ``r``, double-precision Gram-Schmidt on the
ball midpoints only proposes ``r`` of them; the ball test decides, and if
it is not positive each candidate in order is kept when the test stays
positive with it.  A construction that fails any check, or proves fewer
than ``r``, seeds nothing.  The construction is not proof
input: the seeds may have index above one in the unit group, and the
published class group and regulator pass the same analytic validation.

On ``grh`` requests on a field given by exactly ``Phi_m`` or ``psi_n``, for
fields of degree 30 or more (below 30, only on fields admitted by the gate and
under the cap described below), when every rational prime of the factor base has all of its prime ideals in the base
(so the base is stable under the Galois group), the relation search also
tries the Galois images of its
relations, as PARI 2.17.3 ``buch2.c`` ``add_rel`` (lines 2380-2410) does:
every stored relation for which ``add_rel_i`` (lines 2284-2376) returns
``k > 0`` gets its images ``sigma_k(alpha)``, ``sigma_k(x) = x^k`` for ``k``
prime to ``m`` (Washington, *Introduction to Cyclotomic Fields*, 2nd ed.,
Theorem 2.5), and on ``psi_n``, where ``x = zeta_n + zeta_n^-1`` and the
Galois group is ``(Z/nZ)^* / {+-1}``, ``sigma_k(x) = D_k(x)`` for
``1 < k < n / 2`` prime to ``n``, with ``D_k`` the Dickson polynomial
(``D_k(t + 1/t) = t^k + t^-k``; the restriction of the same ``sigma_k``).
On ``psi_n`` each image of ``x`` is checked exactly to be a root of the
defining polynomial.  On ``Phi_m`` the image ``x^k`` is a root by Theorem
2.5, so no root check is made: the image matrix is formed from the index
permutation ``x^i -> x^(ik mod m)`` reduced modulo ``Phi_m`` (Hecke
v0.39.19 ``src/Map/automorphisms.jl`` lines 29-35 likewise builds
``x -> x^k`` with ``check = false``).  On both, each image matrix is checked to be integral.  Each image is kept by the rule of ``add_rel_i`` with
``m = NULL``: before full modular rank only when it raises the rank, and at
full rank whenever it is not already known (line 2294).  Silex forms each
image element exactly and factors it like a searched candidate, rather than
permuting exponent vectors.  The bookkeeping is Silex's own: the images of a
relation are stored as one batch with a single presentation update, on the
routes that subtract them (the LLL route and the goal checks) they do
not count toward ``max_relations``, and, from degree 30 on, images that do
not raise the rank do not count toward the kernel-unit target; images stored
on the admission-cache path are counted the same way.  The degree-30
crossover is also Silex's own (PARI adds images at every degree): it is the
crossover of the one-random-ideal-per-pass rule of the pivot relation search,
and on the cyclotomic corpus uncapped images cut the relation work of every
row of degree 30 or more but add up to 92% more on some rows of degree 12 to
24, where the images stored after full rank outweigh the searched relations
they save.

Below degree 30 the images run under two further rules of Silex's own, both
measured: the ``Phi_m`` gate and cap were set by measurement on the
corpus ``Phi_m`` rows below degree 30, the ``psi_n`` gate on the 65-field
``psi_n`` sweep below, and the ``psi_n`` cap reuses the ``Phi_m``
measurement without being re-measured; neither is taken from PARI or Hecke.  The gate: only a field given by exactly ``Phi_m``
of degree at most 20, or a field given by exactly ``psi_n`` of degree at most
18, or any such field with a factor-base bound of at least 300, gets images;
on the degree 22 and 24 ``Phi_m`` fields with a smaller bound the image setup
and image factoring cost more than the search they save.  For ``psi_n`` the
degree limit was set on 65 fields (``n`` not 2 mod 4, degree 4 to 29): the
images save work on every field of degree at most 18 and on every field with
a bound of at least 300, but cost more on ``psi_41`` and ``psi_132``, two of
the six degree 20 fields with a smaller bound.  A field outside the gate
builds no automorphism data.  The
cap: within one relation round of the LLL route (the order small-LLL phase,
and each pass of the outer loop), images stored at full modular rank stop
once the round's relation target plus ``|G| - 1`` of them are stored, and
these kernel images do count toward the kernel-unit target, unlike the
degree-30 rule.  Stored images count toward the round's relation target, as
they already do from degree 30 on.  PARI's relation cache is not this tight: ``add_rel_i`` stops
storing only when the cache is full (``buch2.c:2295``), its length starts at
``10n + 50`` (``init_rel``, line 3564) and ``pre_allocate`` (lines 351-355)
only grows it; ``cache.end = last + need`` (line 3899) is a stop target, not
a storage cap.  Kernel vectors from images can give units of large index;
acceptance still goes through the same analytic ``hR`` validation, so the
cap bounds search work and cannot change a published result.
The code and the sources are in
``src/class_group/cyclotomic_galois_images_internal.hpp``.

For a maximal-order field not given as ``Phi_m`` or ``psi_n``, the same image
step takes its automorphisms from an internal finder, a reduced port of the
Hecke.jl v0.39.19 routine: ``src/Map/automorphisms.jl:25-63`` bounds
``|Aut(K)|`` by ``_order_bound`` (lines 66-89) and takes the maps
``x -> beta`` from the roots ``beta`` in ``K`` of the defining polynomial,
found by the Hensel lifting and lattice reconstruction of
``src/NumFieldOrd/NfOrd/Hensel.jl`` (``_roots_hensel``, lines 57-232;
``_hensel``, lines 313-640).  Differences are listed in the header: only a
monic integral polynomial, a residue-degree-one prime, no non-normal
correction of the bound, and a Silex lifting-precision budget in place of
``_lifting_expo``.  When none of the 15 primes of the order bound has a
root of the defining polynomial, Silex keeps searching the next ``8n``
unramified primes for one that has, where Hecke would lift at a prime of
larger residue degree (``Hensel.jl`` lines 131-181).  This search is a Silex
rule, not the reference's prime choice, and its primes do not enter the
order bound.  These only decide which automorphisms are found; every
kept map is checked exactly.  On a field of degree at least 9 (below the
degree-30 crossover, within the ``Phi_m`` degree and bound gate above) the
images are tried on every ``grh`` search, under the capped rule, as on
``Phi_m`` and ``psi_n``.  The degree floor 9 is Silex's own: on smaller
fields images on every first attempt made rows that publish without them up
to 24% slower in callgrind instructions, while the cyclic degree 10 corpus
row ``cyclotomic_real_q10_c11_deg10`` (not given as ``psi_n``) gains as its
``psi_n`` neighbours do.  Below degree 9 the images are tried only on the
retry of the small-field ``grh`` attempt after it stalls on relation rank.
Either way they are tried only when every rational prime of the base has
all its prime ideals in the base.
Where the retry can run, a field with automorphisms that is not normal runs
it at once in place of the attempt.  Silex tells such a field by the order
bound over only the first three primes ``_order_bound`` tests, a Silex cost
limit: that bound is a multiple of the full bound and of ``|Aut(K)|``, so a
value strictly between 1 and the degree shows the field is not normal, and on
a normal field it is always the degree.
This complete-block condition is Silex's own sufficient condition for a base
stable under the automorphisms, the one its image step uses; it is not the
reference's.  ``FB_aut_perm`` of ``buch2.c`` lines 197-249 only needs each
(p, f) group of the base to be closed, and the strictly norm-bounded base of
``FBgen`` (lines 654-690) always is, since the norm is preserved by
automorphisms.  On a base that is not complete the retry does not run.

Every Smith form of a finite abelian presentation (``FiniteAbelianGroup``,
including the class group presentation published from the relation HNF
checkpoint) is taken from the HNF basis after its unit pivots are split off.
This follows H. Cohen, *A Course in Computational Algebraic Number Theory*,
Algorithm 5.5.2, steps 10 and 12: suppress row and column ``i`` of the HNF for
every ``h_ii = 1`` and take the Smith form of the remaining matrix.  PARI
2.17.3 does the same reduction (``src/basemath/hnf_snf.c:hnfspec_i`` removes
the rows with a single unit entry, and only the dense remainder reaches
``ZM_snfall`` from ``buch2.c``).  Silex reimplements the textbook step: the
unit-pivot columns of a row HNF are unit vectors, unimodular column
operations clear their rows, ``fmpz_mat_snf_transform`` runs on the remaining
block, and the transforms are assembled around it (the argument is in
``src/abelian_group/abelian_group.cpp``).  The Smith form, and so the
invariants, equal those of ``fmpz_mat_snf_transform`` on the whole basis by
uniqueness of the Smith form (Cohen, Theorem 2.4.12); the transforms, and so
the invariant generators, can differ, as Smith transforms are not unique.

The ``proven`` analytic finish needs a small basis of the integer kernel
of the relation matrix ``A`` (the unit exponent rows).  Silex reduces the
rows of ``[c*A | I]`` with ``fmpz_lll`` for a power-of-two scale ``c`` of
``2^40``, and takes the identity parts of the rows whose ``A`` part is zero
as the kernel basis.  This follows the orthogonal-lattice construction of
J. Chen, D. Stehle, and G. Villard, "Computing an LLL-reduced basis of the
orthogonal lattice" (arXiv:1805.03418), Proposition 4.1, adapted from
Nguyen and Stern (1997), whose sufficient scale is
``K > 2^((n-1)/2) * lambda_{n-k}``, where ``k`` is the rank of the matrix.
The proposition assumes a matrix of full column rank, which the relation
matrix generally is not, so Silex does not rely on it.  Silex does not rely
on the scale being large enough: the number of candidate rows must equal ``n`` minus
the rank, and every row is checked exactly against ``v*A = 0``.  When
either check fails, the helper uses the rows of the HNF transform that
belong to the zero rows of the HNF, which are an exact kernel basis; the
HNF transform is computed only in that case.  As
in the reducer paragraph below, the basis claim relies on FLINT's guarantee
that ``fmpz_lll`` applies only unimodular row operations; Silex adds no
determinant check.  The relation-saturation kernel keeps FLINT's final
reducedness check on its fallback routes; on its extension route the kernel
rows are accepted only when ``fmpz_mat_is_reduced`` certifies them, and that
route first tries the phase described next without FLINT's check (see the
relation-saturation kernel basis below).  The unit
witnesses and the analytic finish's unit logs (its count of independent units
and its regulator product) take a variant without that check: for entries of at most 250 bits, FLINT's ULLL
truncation threshold, it runs ``fmpz_lll_d_with_removal_knapsack``, the
double-precision first phase that ``fmpz_lll`` runs on such a matrix
(FLINT 3.6.0 ``lll.c``, ``lll_with_removal_ulll.c``,
``wrapper_with_removal_knapsack.c``), and keeps its rows when the phase
does not return ``-1`` and both exact checks pass.  The phase changes the
rows only by row moves and by adding integer multiples of one row to
another (``lll_d.c``, ``lll_check_babai.c``), so the identity part is a
unimodular transform, which is all the two checks need; the kernel claim
never uses LLL-reducedness.  Otherwise the variant takes the
``fmpz_lll`` route above on the unchanged input.  When FLINT's check
would accept the phase output, ``fmpz_lll`` returns that same output, so
the rows are those of the ``fmpz_lll`` route; otherwise they are another
basis of the same kernel lattice, which can be less reduced, and the unit
witnesses composed from them are equally valid generators of the same unit
lattice.  The finish's unit count and regulator do not depend on the basis;
only the precision the finish needs can (its pivot choice, residual test and
precision escalation depend on the basis), never its values or labels.
Without a finish workspace the finish rows are the witness rows, and the
finish's logs are never combined with the witness rows.  The rank
passed in must be the exact rank of ``A``; the full-lattice claim depends on
it.  The finish checks that the relation rank it passes equals
``fmpz_mat_rank`` of ``A``, the number of nonzero rows of its HNF.  The
two routes return different bases of the same kernel lattice.  A finish
workspace keeps no HNF of the relations and no HNF transform.  A sync that
appends relations checks that ``fmpz_mat_rank`` of all stored relations
equals the relation rank, and fails, leaving the workspace unchanged,
otherwise; a sync that appends none keeps the rank checked by the earlier
sync.  The workspace's finish kernel does not repeat the check: it runs
only after a sync on the same context, and the stored relations are
append-only, with the workspace cleared when they are.  It takes its unit
rows from the bases above (the finish variant for the analytic finish; for
the witness extraction the witness rows, or the finish rows of the same sync
when its finish kernel was taken first), computed at most once per sync,
never from the zero-row part of an HNF transform, which is an exact but
unreduced kernel basis whose entries can have tens of thousands of bits and
which no finish precision can use.  For
the finish rows the workspace keeps the phase output of its last finish
kernel, ``U * [c*A_m | I_m]`` for the first ``m`` relations and a
unimodular ``U``.  After a sync appends relations, the phase input is that
matrix, padded with zero columns for the new relations, followed by the new
rows ``[c*a_i | e_i]``: that is ``diag(U, I) * [c*A | I_n]``, a basis of the
same lattice whose identity part is again unimodular, so the same two exact
checks and the exact rank give the same kernel claim.  When the phase or the
checks fail on it, the workspace runs the phase on ``[c*A | I_n]``, and
then the finish variant above.  The workspace's finish rows can therefore be
another basis of the same kernel lattice than the path without a workspace,
depending on the relation counts at which earlier finish checks ran; as
above, only the precision the finish needs can depend on that basis.  The class
group, the regulator, and the unit lattice do not depend on the
route; later LLL reductions start from the basis they receive, so the
specific unit generators are not shown to be route-independent.  When the
witness extraction runs after a finish kernel of the same sync, as at the
end of a ``proven`` relation search, it takes the finish rows instead of a
second reduction from ``[c*A | I_n]``.  They pass the same two exact checks
on the same exact rank, and the cached extension has a unimodular identity
part (see above), so they are a basis of the same kernel lattice and
the witnesses composed from them generate the same unit lattice; the unit
logs combined with those witnesses are taken from the same cached rows.  The
published unit generators, and the radius of the published regulator ball,
can then differ from those of the reduction from scratch, while the class
group and the labels do not and the regulator balls overlap (on the
``proven`` corpus, 10 of 179 compared rows publish different unit
generators).

In ``proven`` computations on fields of positive unit rank, the finish first
tries a check on a subset of the relations.  The full check takes the kernel
of the whole relation matrix ``A`` (``n`` relations of rank ``rk``), whose
unit logs span a lattice of regulator ``R_full``, and stops when
``q = h_cand R_full / A_hR`` lies in the window ``(0.75, 1.3)`` of PARI
2.17.3 ``src/basemath/buch2.c:bad_check``, where ``A_hR`` is the finish's
analytic ``hR`` estimate, a heuristic and not an enclosure.  The subset
``S`` is ``rk`` relations independent modulo the prime ``2^60 - 93`` (so
independent over ``Q``, and ``A_S`` has exact rank ``rk``, the precondition
of the kernel helper above) and the first ``unit_rank + 12`` other stored
relations.  Its kernel is ``ker(A)`` restricted to ``Z^S``, so its unit logs
span a sublattice of the full one, of full rank (the regulator product checks
it), and its regulator is ``k R_full`` with ``k >= 1`` an integer.  The class
number comes from all relations, so the subset quotient is ``q_S = k q``.
Write ``a = hR / A_hR`` and ``I = h_cand R_full / hR``.  The full check's
conclusion ``I = 1`` rests on ``a > 0.65``, on ``I`` being an integer, which
needs the factor base to generate the class group (checked only after the
finish), and on the rational reconstruction returning the regulator of the
true lattice.  Under these assumptions ``k I >= 2`` gives ``q_S > 1.3``, so a
subset quotient in the window forces ``k = I = 1`` and ``q_S = q``: the full
check would stop too, possibly only after a precision retry, since the two
enclosures differ.  These are the same assumptions the full check needs, not
stronger ones.  Since ``q_S >= q``, the subset check reports a defect
whenever the full check does.  Outside the first two assumptions the two
checks can stop at different relation counts: for example with ``I = 1``,
``k = 2`` and ``a`` in ``(0.375, 0.65)``, with ``I = k = 2`` and ``a`` in
``(0.1875, 0.325)``, or when the factor base does not generate and
``I = 1/k``, the subset check can stop while the full check keeps raising the
precision.
Unlike the row-subset attempt of the extension-first route below, which
accepts its subset only after an exact equal-index check, no cheap exact test
of ``k = 1`` exists here: equal row lattices give
``ker(A) = ker(A_S) + span{e_j - c_j}``, which adds new units.  The subset
acceptance is therefore analytic, like the full check.  Only a subset
``finished`` decision is taken; a subset defect or an inconclusive subset
quotient falls through to the full check.  The finish decides only when the
relation search stops: the published class group, regulator and units are
built from the full relations, and ``proven`` labels come from the
downstream proofs, so a wrong subset stop can only lead to a fail-closed
outcome or to validation refinement, never to a wrong label.  The subset is
tried on the first check of a relation search and after a full check that
did not report a relation defect; this is a cost choice, not from a source,
and any such choice is sound.  The ``12`` extra relations are also a cost
choice.  ``grh`` computations do not use the subset check.

The quadratic relation search takes its sub-factor base as PARI 2.17.3
``src/basemath/buch2.c:subFBgen`` takes ``subFB``: prime ideals by
increasing norm, skipping a prime ideal that is the last one above a
rational prime all of whose prime ideals are in the base (``bad_subFB``).
When no prime ideal qualifies, for example when every rational prime up to
the bound is ramified or inert (``x^2 - 3`` at bound 7, ``x^2 - 255`` at
bound 15), ``Buchall_param`` goes back to ``START`` (line 3858), which
raises the bound with ``src/basemath/buch1.c:bnf_increase_LIMC`` (double
it while it is at most ``LIMCMAX / 13.333``, otherwise add
``LIMCMAX / 20``) up to ``LIMCMAX = 4 log^2 |D|`` (``buch2.c`` lines 3774
and 3836).  Silex does the same: it rebuilds the factor base at the next
bound of that schedule, with the same limit, until the sub-factor base is
not empty, and the search fails as before when the limit is reached first.
Only the factor base of the relation search grows; every finish, honesty
and certification check is the same.  Before, such fields ended in
``class_unit_computation_failed``; among the squarefree ``n`` up to 1200,
``x^2 - n`` failed this way in ``proven`` mode for 22 values, and all 729
now publish the class group that PARI/GP 2.17.4 ``bnfinit`` gives
(``bnfcertify`` returns 1 for ``x^2 - 3`` and ``x^2 - 255``).  The ``grh`` results did not change on the rows checked.

The class/unit relation prepass of degree 3 and higher follows the same
rule: when its initial sub-factor base is empty, it rebuilds the factor base
at the next bound of the ``bnf_increase_LIMC`` schedule, up to the same
``LIMCMAX``, until the sub-factor base is not empty, and fails as before
when the limit is reached first.  The real cyclic quartic
``x^4 - x^3 - 4x^2 + 4x + 1`` (discriminant 1125) is such a field: at the
default bound 10, 2 and 7 are inert, ``3 = P^2`` with ``N(P) = 9`` and
``5 = P^4``.  Before its first finish check, the prepass then runs the
inner ``do { ... } while (need)`` loop of PARI 2.17.3
``src/basemath/buch2.c:Buchall_param`` (lines 3890-4086): each pass is a
``small_norm`` pass while ``done_small <= KC + 1``, ``small_fail <=
fail_limit`` and the ``2 KC + 2 RU + RELSUP`` count allow it (line 3903),
with the multiplier index ``done_small mod (KC + 1)`` and its filter
(lines 3922-3935), and an ``rnd_rel`` pass otherwise (lines 3950-3961);
``need`` is recomputed from the rank and unit deficits after each pass
(lines 4047-4061), and the loop ends when it is zero.  Before the first
check ``A`` and ``R`` are not set, so there is no full-rank "lie" and a pass
that adds relations resets ``small_fail`` (line 3939).  The loop also stops on the
candidate and relation caps, when a random pass returns before it reaches
the sub-factor-base schedule (no useful pivot or no relation room), and when
the sub-factor base can no longer grow or rotate (the prepass has no
factor-base restart there), so it can end short of the goal and the prepass
fails as before.  A random pass that reaches the schedule is repeated even
when the norm prefilter rejected all of its candidates, as in PARI: it
advances ``nreldep``, which rotates and then grows the sub-factor base, and
the next pass uses a new seed.  Before, the prepass ran one small-norm
pass, or one random pass when no small-norm pass ran, and failed when that
pass left a deficit; the quartic above then ended in
``class_unit_computation_failed`` after a small-norm pass that left a
relation-rank deficit of 2.  It
now publishes the ``proven`` trivial class group and the regulator
``1.16545519432417...`` that PARI/GP 2.17.4 ``bnfinit`` gives
(``bnfcertify`` returns 1).  The finish, honesty and certification checks
are unchanged.

When a ``proven`` finish check reports a relation defect, the class/unit
relation prepass adds relations and checks again, as PARI 2.17.3
``src/basemath/buch2.c:Buchall_param`` does: ``compute_R`` returning
``fupb_RELAT`` sets ``need = 1`` (line 4125), and the next pass runs either
``small_norm`` (lines 3903-3948, under its ``done_small``, ``small_fail``
and ``2 KC + 2 RU + RELSUP`` conditions) or ``rnd_rel`` (lines 3950-3961)
for that relation.  Silex asks the relation scheduler for the relations
its rank and unit deficits need, and takes the small-norm branch under the
same conditions.  From the fourth failed check that leads to a refinement
on, a random-relation refinement instead asks for a batch on top of the
stored relations, 2, 4, 8, 16 and then 16 each time, at most ``max_relations``
in all, or for the scheduler's count when that is larger.  One random
sweep adds at most one relation per useful pivot, which can be fewer than
the batch, so such a refinement repeats its sweep, with ``need`` recomputed
after each, until the batch is reached, the candidate or relation cap is
hit, or a sweep adds nothing; no finish check runs between those sweeps.
The repeat is Silex's own rule: ``Buchall_param`` recomputes ``need`` after
``rnd_rel`` from the rank and unit deficit only (lines 4048-4052) and runs
one ``rnd_rel`` per refinement once the rank is full, so it never repeats a
sweep to fill a batch.  Only the ``nreldep`` schedule, which advances before
each ``rnd_rel`` (lines 3950-3961), is PARI's, and each repeated sweep
advances it.  The part of
that batch the refinement does not reach is dropped afterwards, so the next
request again follows the deficits.  The scheduler's own count is kept, so a
refinement that finds no relation ends the prepass, as a reference
refinement that finds none does.  Small-norm refinements keep the
scheduler's count.  This rule is Silex's own, not in
PARI or Hecke.  It changes only which relations the finish checks see,
not what certifies: every stop still passes the same analytic finish and
honesty checks, and the ``proven`` labels still come from the downstream
proofs.  On the ``proven`` release corpus rows of degree 3 to 20 that
were measured, it changes the published relation counts of two rows, with
the same class groups and regulators: ``x^4 - 10x^3 - 6x^2 + 10x + 1``,
whose finish fails about 70 checks with the reference requests, publishes
from 88 relations instead of 148 (after 13 finish checks; 152 relations
after 24 checks while the batch stopped at 8, and 142 relations after 46
checks before the sweeps were repeated, when one sweep of its 3 useful
pivots fell short of each batch of 8), and ``x^12 + 7`` from 65 instead of
93.  The cap of 16 is the cheapest of the caps 8, 12, 16, 24 and 32 on
``x^4 - 10x^3 - 6x^2 + 10x + 1`` (instruction counts), the only one of
those rows whose batches pass 8, and costs less than 8 on the simplest
quartics ``x^4 - t x^3 - 6x^2 + t x + 1`` with ``t = 11, 24, 46``, the
other ``t <= 60`` whose batches pass 8.  The cost does not fall steadily
with the cap: on ``t = 10``, 12 and 24 save far less than 16 and 32.
Before the sweeps were repeated, starts
from the first to the fourth check gave the same result there, and
starting at the eighth less of the saving; this has not been measured again.  Growing the small-norm requests as well, starting at the first
check, made ``x^4 - 6x^3 - 6x^2 + 6x + 1`` need 94 relations instead of 19,
at about 17 times the cost.

Continued-fraction fundamental unit of a real quadratic field
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``quadratic_fundamental_unit`` in ``src/unit/unit.cpp`` computes the
fundamental unit of the maximal order of a real quadratic field by the
classical continued-fraction period theorem.  It accepts the explicit
quadratic backend and any field with a monic integral defining polynomial
``x^2 + b*x + c`` of positive nonsquare discriminant.  The basis is
unconditional: no GRH or heuristic hypothesis enters.

Source.  The core follows PARI 2.17.3 ``src/basemath/quad.c``.  It is the
sequential convergent recurrence of ``quadunit_uv_basecase`` (lines 280-316):
the ``sqrtremi`` start with its parity correction, the even-period and
odd-period exits, ``u = (a + D*b)/q`` and ``v = (c - a - b)/q``, the
``u -= v`` adjustment for odd discriminant, and the final halving.
``quadunit_uv`` (lines 428-474) is the same algorithm with a product tree of
the partial-quotient matrices; PARI's ``quadunit`` (lines 475-518) calls it
for discriminants of at least ``2000000`` and the basecase below that.  The
nonmaximal-conductor branch of ``quadunit`` (lines 492-516), which raises the
maximal-order unit to the index from ``quadunitindex``, is not ported.  For a
nonmaximal order Silex instead computes this unit for the maximal order and
takes the unit group of the order as a kernel, following Hecke (see Unit
groups of non-maximal orders below).

Presentation map.  With ``D = b^2 - 4*c = f^2*d`` and ``d`` squarefree, a root
``theta`` satisfies ``(2*theta + b)^2 = D``, so
``sqrt(d) = (2*theta + b)/f`` is the square root of ``d`` in the field that is
positive at the real embedding sending ``theta`` to the larger root
(``monic_integral_quadratic_radicand_map``, ``src/unit/unit.cpp:72-146``,
which factors ``D`` to split off ``f``).  For the explicit quadratic backend
the generator is ``sqrt(d)`` itself and the map is ``b = 0``, ``f = 2``
(``fundamental_unit_radicand_map``, ``src/unit/unit.cpp:148-163``); it relies
on the backend radicand being squarefree, which
``is_valid_quadratic_radicand`` (``src/number_field/number_field.cpp:66-69``)
enforces whenever that backend is set.  The squarefree ``d`` matters: on a
non-squarefree radicand the core would in general return a unit that is not
fundamental for the maximal order.  The continued-fraction core runs on
``d``, so the unit does not depend on the presentation.  Its coefficients are rewritten through this map: the ``theta``
coefficient is ``2*B/f`` and the constant is ``A + B*b/f``, where the unit is
``A + B*sqrt(d)`` (``set_quadratic_coefficients``,
``src/unit/unit.cpp:37-70``).  The ``x^2 - d`` presentation with ``d``
squarefree is the case ``b = 0``, ``f = 2``.  Here ``f`` is not the conductor
of ``Z[theta]``, which is ``f/2`` when ``d = 2, 3 (mod 4)``.  For a
nonmaximal ``Z[theta]`` the unit is generally not in ``Z[theta]``; only the
maximal order is claimed.

Runtime checks.  Together these establish that the result is a non-torsion
unit of the maximal order; none of them certifies that it is fundamental.

* The order is maximal: ``OrderUnitGroup::compute`` runs this routine only
  when ``order.is_maximal()`` (``src/order_unit/compute.cpp:4819``).  For any
  other order of a real quadratic field it computes the maximal order and its
  proven unit group by this routine, then calls
  ``compute_from_maximal_order_units`` (see Unit groups of non-maximal orders
  below).
* The divisions in the coefficient reconstruction are checked to be exact
  (``src/unit/unit.cpp:431-459``).
* The unit has norm ``+1`` or ``-1``, tested exactly in integers as a norm
  numerator of ``+-4`` for odd discriminant and ``+-1`` otherwise
  (``src/unit/unit.cpp:482-487``).
* The unit is then published through ``set_units``
  (``src/order_unit/compute.cpp:3509``), whose validating path
  (``src/order_unit/order_unit.cpp:1174-1319``) computes the torsion exactly
  (``rank_zero_torsion``, line 1230), checks that the generator is a unit of
  the order (``evaluated_is_order_unit``, line 530), and checks log
  independence, so the generator is not torsion (``compact_independent``,
  line 1286).

That the unit is fundamental rests on the period theorem and the reference
``quadunit``, the same basis the ``x^2 - d`` route already had.

Certification label.  On success of ``quadratic_fundamental_unit`` the caller
sets ``CertificationMode::proven``
(``src/order_unit/compute.cpp:3507-3513``) with no unit proof record
(``unit_proof_record_count`` is 0).  This does not contradict the sentence
above that Silex never upgrades certification without the corresponding proof
record: nothing is upgraded, because the label is ``proven`` from the start by
the unconditional theorem rather than by a record, and no candidate or ``grh``
result is promoted.

The class group depends on this route.  For degree-2, rank-1 orders the
paired class and unit computations take this unit directly
(``src/order_unit/compute.cpp:3699``, ``:4161``, ``:4410``).  Validation then
treats a ``proven`` quadratic unit as the full unit group and attributes any
remaining ``h*R`` index to missing class relations
(``independently_proven_quadratic_unit``,
``src/order_unit/validation.cpp:1478-1491``).  A class number certified there
from ``h*R`` uses this unit's ``proven`` label and its regulator, so a proven
class group of a real quadratic field also rests on the period theorem.

The ideal-lattice LLL step of relation search follows Hecke 0.39.19
``src/NumFieldOrd/NfOrd/LLL.jl:_lll``, which rounds the scaled Minkowski Gram
matrix from ``NfOrd.jl:minkowski_gram_mat_scaled``.  Hecke computes that
matrix from ``minkowski_matrix(O, prec + 2)``, whose entries meet the
absolute tolerance ``2^-(prec + 2)``.  Silex embeds at the relative precision
``prec + 64`` and checks that every scaled entry rounds with radius at most
``0.1``.  On high-degree power bases (for example the real cyclotomic fields
of conductor 37 and 41) the large entries miss that check at every
precision, so doubling ``prec`` never succeeds.  As an intentional deviation
in the precision schedule only, when the rounding check fails Silex keeps
``prec`` and raises the embedding precision by the measured shortfall,
again while the shortfall at least halves, before it falls back to
doubling.  A raise is kept when ``prec`` doubles.  The same schedule applies
to the weighted reduction.  Hecke's weighted branch of ``_lll``
(``LLL.jl:104-128``) differs from its unweighted one: it rounds
``minkowski_matrix(K, prec)`` (``src/conjugates.jl:105-158``), BigFloat
values at relative precision ``prec``, with ``round_scale!``
(``Misc/Matrix.jl:405``) and no radius check.  Silex's radius check on that
path is therefore already stricter than Hecke's, and the raise moves Silex
toward Hecke's behavior there of rounding at the first precision.
Attempts that pass the rounding check are unchanged, and every relation is
still verified exactly.
In its general case Hecke's ``lll`` (``LLL.jl:47-86``) starts every ideal
at the caller's precision and doubles it after each failed attempt.  As a second deviation in
the precision schedule only, Silex remembers, per order (in the relation
search's per-order cache and for the search ideals of one ideal-relation
witness), the precision at which the last two-LLL reduction succeeded, and
starts the next ideal of that order there when it is higher than the
requested precision.  An order whose ideals all fail at the requested
precision then pays for the failed attempts once rather than once per ideal.
A warm-started reduction is the reduction Silex's own schedule (with its
embedding-precision raise) returns when started at that precision, with the
same checks; an ideal that would have passed at a lower precision gets the
reduced basis at the higher one, a different but equally valid basis.  The
one-LLL/two-LLL route check builds its two-LLL basis through the same cache,
so after an earlier ideal fell back to a higher precision it compares
against that basis, which can change the route chosen for later ideals of
the order.

The small-LLL phase of the LLL relation search reduces each ideal with one
integer LLL, as PARI 2.17.3 ``buch2.c:Fincke_Pohst_ideal`` (2461-2462) does
on the rounded embedding matrix ``nf_get_roundG``, which
``base1.c`` (1851) stores as ``RM_round_maxrank(G)`` (``base4.c``
2631-2640): the embeddings scaled by ``2^e`` for ``e`` = 4, 8, 16, ...
and rounded, until the result has full rank.  Silex rounds the order's
Minkowski rows this way once per order and per relation route, and reduces
``B R`` for the ideal's HNF basis ``B``.  PARI rounds the embeddings of a
T2-reduced integral basis; Silex rounds those of its order basis, which is
not reduced.  The rounded matrix only steers the reduction: Silex checks
exactly that the transformed basis reproduces the LLL output, forms the
scaled T2 Gram of the reduced basis in integers from the order Gram of the
Hecke precision schedule above, and applies only the two diagonal bounds of
the Hecke route's checks, on ``|b_1|^2`` and on the product of the
``|b_i|^2``.  It skips the ``LLL.jl:_lll`` check on the size of the Gram
transform, as this route has no Gram transform.  When a check fails, or the
order data cannot be formed, the ideal is reduced by the Hecke route above.
After a one-LLL basis is rejected (by the T2 checks or by the exact check),
every later ideal of the order in the class-group context is reduced by the
Hecke route without a one-LLL attempt, and gets its one-LLL attempt only
when its Hecke reduction fails.  This order-level switch is a Silex
scheduling choice that is in neither source.
Because Silex's order basis is not reduced, its rounded rows can be too
coarse to steer the LLL: on a badly conditioned basis the reduced basis
passes the two diagonal bounds yet is far longer than the Hecke route's.
Silex therefore adds a check that is not in either source: for the first
ideal whose one-LLL basis is accepted in an order (once per order in a
class-group context, not once per relation slice), it also reduces the ideal
by the Hecke route, and when the product of the one-LLL basis's T2 diagonal
entries exceeds ``2^n`` times the Hecke route's (``n`` the degree, so on
average a factor 2 per entry), that ideal and every later ideal of the order
are reduced by the Hecke route.  When the Hecke reduction of that ideal
fails, the one-LLL basis is used and the check waits for the next ideal;
when the comparison inputs are malformed, the order is switched to the
Hecke route.  On a switched order, an ideal whose Hecke reduction fails is
reduced by the one-LLL route.

The one integer LLL of this route takes the certified first LLL phase
described with ``Lat::lll_reduce`` (above): for at least two rows and
entries of at most 250 bits it runs ``fmpz_lll_d_with_removal_knapsack`` and
accepts the result only when the exact certificate holds, and otherwise
restores the input and calls ``fmpz_lll``.  The FLINT files and functions
named here are those of the revision pinned in that paragraph (b574c48).
The matrix and transform are those ``fmpz_lll`` returns, for the three
reasons given there.  Only the certificate is cheaper.
The two-LLL grh route uses the same helper at its ``Z_BASIS`` and ``GRAM``
integer LLL sites, with the ``GRAM`` certificate and size cutoff described
there.

The finite-ideal T2 enumeration reduces the ideal lattice from its embeddings
rounded at an integer scale; the scales are 4, 8, ... as in PARI
``src/basemath/base4.c: RM_round_maxrank``.  PARI rounds the embeddings of a T2-reduced integral
basis; Silex's order basis is not reduced, so the rounding error times the LLL
transform can swamp the reduced vectors (for the degree-one primes above 89 in
the real cyclotomic field of conductor 11 and degree 10, the last
Gram-Schmidt pivot was about ``-1e-8`` at every precision and the ten
precision retries repeated the same input).  As an intentional deviation,
when the double-precision Gram-Schmidt test fails, or the reduced basis
misses Hecke's ideal-LLL acceptance bounds (``LLL.jl:_lll``: the bound on
``|b_1|^2`` and the bound on the product of the ``|b_i|^2``, with ``d`` the
determinant of the Gram matrix), Silex reduces the same lattice again from
the next finer full-rank scale (4, 8, ... up to the working precision).
As in Hecke (``LLL.jl:164``, the same line in v0.38.6 and v0.39.19), ``d`` is
the exact ``|disc(O)| N(I)^2``: the weighted Minkowski rows are the T2 form,
so this is the determinant of the T2 Gram matrix of every basis of ``I``.
Silex forms no Arb Cholesky factor of the Gram matrix; positivity of the
double Gram-Schmidt pivots of the Gram midpoints is checked, which the
enumeration needs anyway.  The bound test and that test only select the reduced basis:
every enumerated element is verified exactly.
The loop for an ideal starts at a per-order hint, the smallest scale accepted
for an earlier ideal of the same order, instead of at 4; the hint lowers only
when a rerun from 4 accepts a coarser scale.  If the hinted loop ends in
fallback or failure, the loop reruns in full from 4, so those results are the
unhinted loop's.  An ideal whose own loop would accept a scale below the hint
gets a different, equally valid basis of the same lattice (the acceptance
test is applied to its own Gram matrix), and the T2 enumeration only searches
for witnesses that are verified exactly, so this cannot yield a false proof.
Sharing one rounding per field has PARI precedent: ``buch2.c:
Fincke_Pohst_ideal`` uses ``nf_get_roundG(nf)`` for every ideal.
When a finer reduction fails, or no finer scale is left, the first reduced
basis that had quadratic-form data is kept.  The lattice and the bound rule
are unchanged; the bound value and the enumeration order follow the new
reduced basis.  Each of these integer LLLs (``Z_BASIS``, ``APPROX``,
``delta = 0.99``, ``eta = 0.51``) takes the certified first LLL phase
described with ``Lat::lll_reduce`` (above): for rounded rows with entries of
at most 250 bits it runs ``fmpz_lll_d_with_removal_knapsack`` and accepts the
result only when the exact certificate holds, and otherwise restores the
rows and transform and calls ``fmpz_lll``; rows above 250 bits call
``fmpz_lll`` directly.  The reduced rows and transform are those
``fmpz_lll`` returns, for the three reasons given there, so the reduced
basis, its quadratic-form data and the bound are unchanged.

The working precision of this setup (the embedding rows carry 64 further
guard bits) starts where Hecke v0.38.6 starts the matching route and, when
the setup at that precision fails (no reduced basis with quadratic-form
data, or the LLL, Gram or bound step fails), retries at
``ceil(1.2 * prec)`` up to 1000 bits, as
``src/NumFieldOrd/NfOrd/Clgp/Rel_enum.jl:class_group_small_real_elements_relation_start``
does on ``LowPrecisionLLL`` and ``LowPrecisionCholesky``.  A basis with
quadratic-form data that misses the LLL bounds is kept as the fallback and
does not trigger a retry.  Silex clamps the last step to 1000; Hecke stops at
its last value not above 1000.  Relation search
starts at that function's default of 200 bits.  The factor-base honesty
witness search starts at 100 bits, the value Hecke's unconditional proof
passes in (``Clgp/Proof.jl:class_group_proof`` and
``_class_group_proof_one_primedeal``, ``prec = 100``).  Because the rounding
scales stop at half the working precision, the honesty search reaches
scales up to 64 at its first precision rather than 128.  The precision only
selects the reduced basis and so the order of the enumerated candidates:
every witness passes the exact norm-accounting check described with the
honesty scan below, so a lower start cannot accept a false witness.
Witness and bookkeeping counts can differ from a 200-bit start.

The ``proven`` honesty witness search forms the T2 setup of each witness ideal
in double precision before it uses Arb (``T2EnumerationGram::double_rows`` in
``ideal_t2_enumeration.cpp``; the ``grh`` relation search keeps the Arb setup).
The LLL is unchanged, but on this route its integer input is formed from
integers: the ideal HNF times the order's Minkowski row midpoints rounded at
``2^(s + 64)``, divided by ``2^64`` and rounded to the nearest integer
(``round_t2_ideal_rows_at_scale``), rather than the rounding at ``2^s`` of
the midpoints of the ideal's Arb rows from ``arb_dot_fmpz``.  The two inputs
agree up to the errors of the two approximations of the same exact sum (at
most ``|b|_1 2^-65`` for the integer product, ``b`` the HNF row, and the
``arb_dot_fmpz`` midpoint error, about ``sum_k |b_k| |m_kj| 2^(s - p_e)`` at
the embedding precision ``p_e``), so an entry can differ only near a rounding
boundary.  Either input only preconditions the enumeration, and a different
reduced basis is an equally valid one.  Only the product of the
reduced basis (order coordinates) with the cached double rows of the order
basis, and the Gram matrix built from it, are formed in doubles; the basis
returned is always the exact ``transform * HNF``.  The multiplication uses the
order's rows rather than the per-ideal rows because the cancellation then
comes from the order basis, not from the size of the transform.  No proof
input depends on these values.  Only double values are read downstream, and
every enumerated vector
becomes an exact order element accepted only by the exact
``factor_base_principal_witness`` check.  Exhaustion of the enumeration is
never read as a claim.  The route is therefore of the same kind as PARI's
``Fincke_Pohst_ideal``, which runs ``gaussred_from_QR`` in ordinary
floating-point reals at the field precision.  The design is that of the
internal proposal for this change, with one numerical check added after it:
when the order basis has large rows and the reduced basis large coordinates,
the double rows cancel to entries far smaller than their terms and keep
rounding errors comparable to those entries.  Such a Gram matrix can be
positive definite and pass the pivot and LLL bound tests while not being the
T2 form of the lattice; on ``multiquadratic_m23_m31_m47`` it made the
enumeration visit about twelve times as many candidates.  The setup therefore
compares the product of the double Gram-Schmidt pivots with the exact
``d = |disc(O)| N(I)^2`` that the LLL bound test already takes (rule 3 below).
The tolerance, ``2^-20`` in ``log2 d``, lies far above the discrepancy that
rounding alone leaves (below ``3e-8`` on the proven corpus rows measured, and
below ``1e-12`` on most) and below every discrepancy measured on
``multiquadratic_m23_m31_m47`` (above ``1e-6``, mostly above one bit).

The setup falls back to the whole Arb route at the same precision when

#. a value is not finite, or a reduced-basis entry (order coordinates)
   exceeds ``2^53``;
#. the double Gram-Schmidt pivot test fails;
#. the product of the double Gram-Schmidt pivots differs from the exact ``d``
   by more than ``2^-20`` in ``log2 d``, or ``d`` is not available;
#. the LLL bound test, on the Gram diagonal ``|b_i|^2``, fails at every
   rounding scale, so no basis is accepted (the scale loops run from the
   rounding-scale hint and then from the first scale, as the Arb route
   does); or
#. the enumeration of the double-row data ends exhausted without a witness.
   The ideal is then enumerated again from the Arb data, and the counts, the
   rounding-scale hint and the step-cap seam record only that Arb enumeration.

Under rules 1 to 4 the Arb route's Gram matrix and bounds are formed from the
Arb rows of the ideal, built only then, but its LLL inputs keep the integer
rounding of the double-row route.  Under rule 5 the honesty search sets the
ideal up again on the Arb route alone, whose LLL input rounds the midpoints of
the ideal's Arb rows exactly as the ``grh`` setup does; so do the precision
retries.

Rules 1 to 3 test the double data rather than the basis, so on any of them
the setup goes to the Arb route at once, without trying other rounding scales
in double; a second double loop from the first scale could accept a basis
from a coarser scale than the one the Arb route accepts at the hint.

So every ideal for which the Arb setup gives a witness still gives one, and
the route returns no ``failed`` outcome of its own.  Precision retries stay on
the Arb path.  The fallback reuses the LLL reductions the double-row loops
already made at that precision (with the integer rounding the reduction is a
deterministic function of the minimum rounding scale), so it does not repeat
them.  On some fields the
route falls back always: the corpus field ``cyclotomic_real_q10_c11_deg10``,
because its maximal-order basis gives reduced bases with coordinates above
``2^53`` and ill-conditioned double rows, and ``multiquadratic_m23_m31_m47``,
by rule 3, so that it enumerates the same candidates as the Arb route.  Where
the double data is accepted, the double Gram differs from the Arb midpoints at
the level of the order basis's cancellation (1.24 times ``n 2^-50`` on one
twisted ideal of ``random_d9_h4_s8``), so the selected
basis, the order of candidates, ties, the accepted scale and the scale hint can
differ from the Arb route's on some ideals; this is the same category as the
start-precision change above.  The diagnostics profile labels of the route are
``class_group.finite_enumeration_setup.double_rows_gram``,
``double_rows_unavailable``, ``double_rows_pivot_failed``,
``double_rows_determinant_mismatch``, ``double_rows_outside_lll_bounds``,
``double_rows_arb_fallback``, ``lll_reduction_reused``, and
``class_group.honesty_enumerate_witness.double_rows_arb_retry``.

In the honesty search the Arb route applies rule 3 as well, as a test of the
reduced basis (``T2BasisAcceptance::lll_bounds_and_determinant``; the ``grh``
and ``proven`` relation searches keep ``lll_bounds``).  A scale's basis is
accepted only when it meets the LLL bounds and the product of the double
Gram-Schmidt pivots of its Gram midpoints reproduces ``d`` within ``2^-20`` in
``log2 d``.  Otherwise the same lattice is reduced again from the next finer
full-rank scale, as on a failed bound test, and the first basis with
quadratic-form data stays the fallback.  When ``d`` is not available the test
is not decided and does not reject.  This is a Silex choice, not reference
behavior.  PARI rounds the embeddings of a T2-reduced integral basis, but
Silex rounds those of its maximal-order basis, and that basis can be badly
conditioned.  On ``cyclotomic_33_phi20_reduced`` the bases LLL-reduced from
the first full-rank roundings (scales 8, 16 and 32) meet the bound test: its
slack on the diagonal product is ``2^(n (n - 1) / 2)``, which is ``2^190`` in
degree 20.  Yet these bases are so far from reduced in the T2 form that their
double pivots span about 14 decimal orders and miss ``d`` by tens of bits.
Their enumeration ball is large, so the 500-attempt stage-0 cap ended before
a witness for 32 of 41 targets, and the search fell back to random twists.
The test rejects those bases, and the setup of most witness ideals of that
field then accepts at scale 64, the last scale of the honesty search's first
precision.  Like the bound test, this test only selects the reduced
basis: every witness passes the exact ``factor_base_principal_witness``
check, and the lattice is unchanged.  Its profile event is
``class_group.finite_enumeration_setup.determinant_mismatch``.

In degree 2 the ``proven`` honesty search first takes an exact integer route
(``T2EnumerationGram::exact_quadratic``, ``t2_exact_quadratic_setup`` in
``ideal_t2_enumeration.cpp``) instead of the Arb or double-row setup.  The
witness ideals are integral ``Ideal`` objects of the order, so no denominator
is involved.  The T2 form of a quadratic order is the integral Gram matrix
``G_ij = Tr(b_i tau(b_j))`` of its basis, with ``tau`` the identity in the
real case and complex conjugation in the imaginary case; it is formed from
``Order::trace_matrix``, and the Gram of the ideal's HNF basis ``H`` is
``H G_O H^T``, computed entry by entry in ``fmpz``.  The 2 by 2 form is then
Gauss reduced with exact integers (Cohen, *A Course in Computational
Algebraic Number Theory*, GTM 138, Alg. 1.3.14, and Alg. 5.4.2 for forms),
giving ``|2b| <= a <= c`` for the reduced Gram ``[[a, b], [b, c]]``.  The
reduction replaces the rounding-scale loop, the LLL, the pivot test and the
precision retries; it needs no working precision.  PARI's
``Fincke_Pohst_ideal`` instead runs LLL and ``gaussred_from_QR`` in
floating-point reals, so this is a recorded deviation (see
:doc:`../development/source_fidelity`).  The reduction only shortens the search;
the enumerated vectors are still accepted only by the exact
``factor_base_principal_witness`` check, so no proof rule changes.

The exact route fails closed.  It is accepted only when

#. the determinant of the Gram equals ``|disc(O)| N(I)^2``, ``a > 0`` and
   ``a c - b^2 > 0``;
#. the transform ``U`` of the reduction has ``|det U| = 1``;
#. ``|2b| <= a <= c`` holds; and
#. the reduced Gram equals the exact Gram of the rows ``U H``.

A failed check fails the setup, and the ``proven`` honesty check then
fails; it does not fall back to another setup.  The setup reports the data
as unavailable, and continues with the double-row route above, only when an
entry of the reduced Gram ``[[a, b], [b, c]]`` is ``2^53`` or more in
absolute value (the enumeration reads doubles), the enumeration bound cannot
be formed from the exact form, or the Gauss reduction reaches its step cap.
Cohen's Prop. 5.4.3 (with its proof) bounds the number of Euclidean steps
of Alg. 5.4.2 by ``2 + ceil(lg(a / sqrt|D|))`` with
``|D| = 4 (a c - b^2)``; the cap, the bit sizes of ``a`` and ``c`` plus 16,
lies above that bound and is kept as a guard.  If the enumeration of the
exact data ends without a witness, the honesty search resets its
counts and enumerates the ideal again with the double-row setup and its Arb
retry, so every ideal for which that setup gives a witness still gives one.
The diagnostics profile labels are
``class_group.finite_enumeration_setup.exact_quadratic``,
``exact_quadratic_unavailable`` and
``class_group.honesty_enumerate_witness.exact_quadratic_retry``.  The selected
basis, the order of candidates and the counts can differ from the double-row
route's.

On a field defined by exactly a cyclotomic polynomial ``Phi_n`` or a
real-subfield polynomial ``psi_n`` of degree at least 4, the ``proven``
honesty witness search reuses one reduced T2 basis across the Galois
conjugates of a prime ideal (``ConjugateT2Basis`` in
``factor_base_honesty.cpp``).  This is Silex's own choice: PARI's honesty
check (``buch2.c:be_honest``) builds every target's reduction itself.  The
automorphisms ``sigma_k`` and their integral image matrices ``M_k`` on the
order basis come only from ``prepare_cyclotomic_galois_images``, which builds
them only for those defining polynomials and checks each image exactly; every
other field takes the previous path.  The Galois group permutes the primes
above ``p`` transitively (Neukirch, *Algebraic Number Theory*, Prop. I.9.1),
so the later targets above ``p`` are images ``sigma_k(P)`` of the first
target ``P``.  T2 is invariant under every automorphism: the weighted
Minkowski rows give T2 as the sum of ``|tau(x)|^2`` over all ``n``
embeddings ``tau``, and ``tau o sigma`` runs over the embeddings as ``tau``
does.  So when the rows of ``B`` are a reduced T2 basis of ``P`` in order
coordinates, the rows of ``B M_k`` are a basis of ``sigma_k(P)`` with the
same exact T2 Gram matrix, and the stored quadratic-form data of ``B``
enumerates it.  The index ``k`` of a target ``Q`` is found with a separator:
a row ``beta`` of ``B`` that lies in no other prime of the decomposition of
``p``.  Since ``sigma_k`` permutes those primes, ``sigma_k(beta)`` lies in
``Q`` exactly when ``Q = sigma_k(P)``, which is tested by exact HNF
membership; with no separator or no such ``k`` the target takes its own
setup.  The reuse runs only at stage 0, for the target's own ideal (no
twist), and not for exact-quadratic data.  Every candidate is still accepted
only by the exact ``factor_base_principal_witness`` check, and exhaustion is
never a claim.  When the image enumeration finds no witness, the search
resets its counts and the prefilter count and runs the target's own setup,
as the double-row and exact-quadratic retries do, so no target that the own
setup witnesses loses its witness.  The basis, the order of candidates and
the counts can differ from the own setup's, so the witness found can differ.
The diagnostics profile labels are ``class_group.honesty_conjugate_t2_basis``
and ``class_group.honesty_enumerate_witness.conjugate_t2_fallback``.

Adjoining a dependent unit ``y`` to a full-rank unit group follows Hecke
v0.38.6 ``src/NumFieldOrd/NfOrd/Unit/UnitGrpCtx.jl:_add_dependent_unit!`` and
``Unit/Relation.jl:_find_rational_relation!``.  Silex computes the
coordinates of ``y`` against the generators' log matrix in Arb, replaces each
coordinate ball by the simplest rational inside it (FLINT
``_fmpq_simplest_between`` on the exact ball endpoints, as Nemo
``simplest_rational_inside``), and takes the least common multiple ``m`` of
the denominators.  A ball of radius above one, or a denominator or ``m``
above the regulator index bound ``B``, makes the attempt inconclusive.
Silex accepts each denominator ``q`` in the closed range ``q <= B``.
Hecke's ``simplest_inside`` requires each denominator below the bound, while
its lcm test accepts ``m`` equal to it.  The closed range is the one the
bound proves: with ``G`` the group generated so far and ``U`` the unit group,
every denominator divides the least ``m`` with ``y^m`` in ``G`` modulo
torsion, and ``m <= [U:G] <= B``, so ``m = B`` can occur.  The candidate
relation is only a guess until it passes the exact power-root or torsion
check.  When adjoining ``y``, Silex decides the candidate as Hecke does, with
the certified log screen of ``Unit/Relation.jl:_check_relation_mod_torsion``
and adjoins ``y`` itself.  When the screen is inconclusive, Hecke raises a
precision error; Silex instead adds its own exact-expansion fallback to the
check.  It extracts an ``m``-th root only when that check cannot complete.
The bounded relation-kernel refinement
(``OrderUnitGroup::set_relation_kernel_units_bounded``) uses a different,
Silex-specific rule that has no cited source.  For ``m >= 2`` it first looks
for any exact ``m``-th root of ``prod u_i^{a_i} zeta^i``, where ``zeta``
generates the torsion.  It adjoins the first exact root found without
comparing it with ``y``.  For that root the relation certifies that its
``m``-th power lies in the current group modulo torsion; it certifies nothing
about ``y``.  When the candidate is a true relation for ``y``, any such root
equals ``y`` up to torsion.  When the candidate is a wrong guess, the refined
group may not contain ``y``.  When that search does not find a root or cannot
complete, Silex checks ``y`` with ``_check_relation_mod_torsion`` and, if the
relation holds, adjoins ``y`` itself, as Hecke does.  The adjoined element is
always the one whose relation was verified.  Hecke's ``_add_dependent_unit!`` always decides
with ``_check_relation_mod_torsion`` on ``y`` (``UnitGrpCtx.jl`` line 97 in
v0.38.6) and adjoins ``y`` itself through ``_transform(vcat(U.units, y), m)``
(line 131).  The root is an exact field element, and it is adjoined only
after an exact check that it lies in the order.  The refined group is
therefore still a subgroup of the order's units.  An inconclusive attempt or
a failed check doubles the precision.  Hecke's loop is unbounded; Silex stops at a fixed precision cap
and then leaves the group unchanged.  The loop terminates below the cap in
the usual case: when the true coordinate is ``a/b`` with ``b`` at most the
bound ``B`` and the ball radius is below ``1/(2B^2)``, the ball has diameter
below ``1/B^2``, while every other fraction ``p/q`` with ``q <= b`` lies at
distance at least ``1/(qb) >= 1/B^2`` from ``a/b``, so the simplest rational
in the ball is ``a/b``.

Hecke's ``B`` is the a priori bound ``R_G / R_low``, with ``R_G`` the
regulator of ``G`` and ``R_low`` the unconditional lower regulator bound,
and it may have any size.  Silex's search takes a word-size ``B``, so when
the a priori bound does not fit in ``slong`` the attempt leaves the group
unchanged, except in a ``grh`` class/unit request.  There, while the class
group relations improve the units, the bound is replaced by the class/unit
index bound, the outward-rounded ceiling of the upper endpoint of the ball
quotient ``h_cand R_G / hR``, with ``hR`` the GRH-conditional
Belabas-Friedman value.  The fallback always uses the class/unit validation
estimate, whereas validation may use the Belabas-Friedman validation
estimate instead.  The replacement is made provided the factor base generates
the class group unconditionally or under GRH and the replacement fits in
``slong``.  Under GRH ``h`` divides ``h_cand``, so ``[U:G] = R_G / R`` is at
most ``h_cand R_G / hR`` and the closed range above still holds.  The bound
is recomputed for the current group after each adjoined unit.  It is a
Silex choice, not Hecke's; candidate relations are still verified exactly,
so a bound that is too small only misses relations.  ``proven`` requests and
the other callers keep the a priori bound.

Extracting independent units for a ``grh`` class/unit computation decides, for
each candidate unit, whether its logarithmic row is independent of the rows
already kept.  Hecke ``src/NumFieldOrd/NfOrd/Unit/Independent.jl:_isindependent``
tests the Gram determinant of the kept rows plus the candidate against a lower
bound.  Silex keeps the rows, the inverse of their Gram matrix ``G`` and ``det G``
and evaluates that determinant incrementally.  After an accepted candidate it
extends the inverse by the block-inverse formula (Horn and Johnson, 0.7.3),
``[[G, g], [g^T, c]]^{-1} = [[G^{-1} + w w^T / s, -w / s], [-w^T / s, 1 / s]]``
with ``w = G^{-1} g`` and ``s = c - g^T w``, and the determinant to
``det(G) s``, from the balls the test just computed, in place of rebuilding
``G`` from the rows; the extension needs a positive ball ``s`` and otherwise
the next test rebuilds ``G``.  These balls also contain the true values, but
are usually wider, so a test that stays undecided on them is run again from
rebuilt Gram matrices before the full Gram determinant is used.  With ``L`` the kept rows, ``v`` the
candidate row, ``g = L v`` and ``c = v . v``, the Schur complement identity
(Horn and Johnson, *Matrix Analysis*, 0.8.5) gives
``det [[G, g], [g^T, c]] = det(G) (c - g^T G^{-1} g)``.  Every factor is a ball
enclosure, so the result contains the true determinant, and the decision rule
(dependent below the lower bound or exactly zero, independent when positive) is
the one applied to the full determinant.  If the matrix inverse cannot be
proved, or the ball is undecided, the precision is doubled up to the same cap
as before, and the full Gram determinant is used when the test stays
undecided.  An undecided ball contains zero, and both outcomes are decided
once its radius falls below about half the lower bound; the radius shrinks
like ``2^-p`` at working precision ``p``, so Silex skips the doublings below
the precision at which the radius would reach the bound (a Silex scheduling
choice, not Hecke's).  Each candidate starts at the precision at which the
previous candidate in the same extraction was decided dependent, when there
was one (also a Silex scheduling choice).  After an undecided ball the test
first tries that estimated precision plus 32 bits, rounded up to a multiple of
64, when this lies below the next doubling precision, and goes on to that
doubling precision if the ball is still undecided, as after any undecided
ball, skipping the doubling precisions below the new estimate (a Silex scheduling choice;
the 32 bits cover the factor of two between the bound and the radius the
decision needs, and the rough scaling of the radius).  The skipped doubling
precisions, and then the ones below the start, are tried last, before the full
determinant, so the incremental test tries every precision plain doubling
tries.  Every decision is the true answer, so the kept units are unchanged;
only the cost changes.  In the ``grh`` computation of the real subfield of the
31st cyclotomic field the lower bound is about ``2^-305`` and a dependent
candidate's radius at 128 bits about ``2^-56``, so the estimated precisions
are 380 to 406 bits; such candidates are decided at 448 bits, where plain
doubling would reach 512 after a 256-bit pass.  Starting at the previous reject's precision evaluates some
logarithmic embeddings at a higher precision than before, and the target-step
precisions (448 or 576 bits here, instead of 512 or 1024) change which cached
ball a later lookup returns.  The embedding
context caches them, and a later lookup at a lower precision returns the
cached higher-precision ball, so the published regulator ball can come out
with a slightly different radius.  On the tested corpus the midpoints were
identical.  Whenever the full test decides, the incremental test gives the
same decision.  Two cases differ, both sound.  A candidate that the full test
dropped at the precision cap may now be decided, since the incremental ball
can decide at the same level, and no cap event is then emitted.  And when the
logarithmic embedding failed at some precision ``p``, the full test dropped the
candidate without doubling, whereas the incremental loop retries at ``2p``,
where the embedding's own cap is larger, and may decide.  Both cases need
about ``2^20`` bits of precision.

The compact regulator of a candidate unit group must reach a ball radius below
``2^-64``.  Its precision loop starts at 128 bits.  When a pass at precision
``p`` of at least 128 misses with a finite ball, Silex measures the shortfall
between that radius and the target, and runs the next pass at ``p`` plus the
shortfall plus 24 bits when this is below ``2p`` and within the precision cap,
in place of the doubling it skips; if that pass also misses, it returns to
plain doubling, so it visits the doubling sequence plus at most one extra
pass.  This is a Silex scheduling choice with no source.  The model behind it,
that the radius shrinks by about one bit per bit of working precision (about
``2^-(p-71)`` on ``cyclotomic_real_37_deg18`` in the T-802 gate), is empirical
and is used only to pick a precision; acceptance still tests the radius of the
ball computed at that pass's own precision.

When the incremental ball for a candidate ``u`` is undecided, Silex first tries
to decide it dependent from a rational relation.  The coordinates
``w = G^{-1} L v`` already computed for the block inverse are balls; the
reconstruction that dependent-relation extraction uses (Hecke
``Unit/Relation.jl:_find_rational_relation!``) turns them into integers
``c_1, ..., c_k`` and ``m >= 1`` with ``c_i = -m a_i``, ``a_i`` the simplest
rational in ball ``i``.  The guess is not trusted.  With ``l`` the product-mode
logarithmic embedding, which is a homomorphism on units, the element
``z = u^m prod u_i^{c_i}`` has ``l(z) = m l(u) + sum c_i l(u_i)``, and an
enclosure of this is computed with exact integer multipliers.  The check is the
torsion test of Hecke ``src/NumFieldOrd/NfOrd/FacElem.jl:is_torsion_unit``
(lines 24-72, v0.38.6; the bound ``log(1 + log(d) / (6 d^2))`` is at line 40,
and Hecke does not name its source there): ``z`` is declared a root of unity
only when every ``|log|sigma(z)||`` (the product-mode entry halved at a complex
place) is at most a ball containing that bound, ``d`` here the degree of the
field.  The result needed is Dobrowolski's: a nonzero algebraic integer of
degree ``d`` that is not a root of unity has house (largest absolute value of a
conjugate) greater than ``1 + log(d) / (6 d^2)`` (Dobrowolski, Bull. Acad.
Polon. Sci. Ser. Sci. Math. Astronom. Phys. 26 (1978), 291-292).  The primary
paper was not read for this entry: the statement is taken from Smyth's survey,
*Mahler measure of algebraic numbers: a survey*, arXiv math/0701397, Section
7.1 (reference [53]).  The inequality need not be strict for this use: for
``d >= 2`` the bound is transcendental (Hermite-Lindemann) while the house is
algebraic, so a house at most the bound gives a root of unity with no further
argument.  The degree ``e`` of ``z`` divides the field degree
``d``; for ``e = 1``, ``z = +-1``, and for ``2 <= e <= d`` the function
``log(x) / x^2`` decreases for ``x >= 2``, so ``log(e) / (6 e^2) >=
log(d) / (6 d^2)`` and the field-degree bound is no larger than the one for
``e``.  Hence a passing check shows ``z`` is a root of unity, ``l(z) = 0``,
``m l(u) = -sum c_i l(u_i)`` with ``m >= 1``, the true Gram determinant of the
rows is zero, and "dependent" is the answer the full test gives.  The step
only ever sets "dependent": a failed reconstruction, a non-torsion or
inconclusive check leaves the test undecided, and it goes on as before (more
precision, then the full determinant), so the kept units are unchanged.  The
step assumes, like the lower bound of the Gram test, that the entries of the
unit list are units.  It uses no denominator bound for the guess, since only the
check decides.  The decision no longer waits for the Gram ball to shrink, which
changes the precision at which some logarithmic embeddings are evaluated and so,
by the caching described above, the radius of the published regulator ball;
the midpoint is unchanged.

The unit-basis transform that follows a reduction applies the integer matrix
to the stored factored units.  Hecke keeps factored elements as ``FacElem``
dictionaries with ``ZZRingElem`` exponents (``FactoredElem.jl:_transform``,
339-365; ``Reduction.jl``, 88-112), so the transform never overflows.
Silex's public ``FactoredElement`` has word-size exponents.  The transform
first runs in word-size form; when an exponent overflows, Silex repeats it
with integer exponents of any size, merging equal bases as a ``FacElem``
dictionary does.  When the merged exponents fit in ``slong``, those products
are the new units.  Otherwise the group keeps the wide form in private
storage, and ``free_generator`` returns the equal unit rebuilt in word-size
form by the bounded compact reconstruction, which ports PARI 2.17.3
``buch2.c`` ``vec_chinese_units`` (1214-1240), ``chinese_unit`` and
``FlxqX_chinese_unit`` (1026-1100), the bounds ``log2fubound`` and
``log2Mbound`` (1180-1212), and ``ZM_remove_unused`` (1104-1118).  Returning
the rebuilt unit instead of the wide factored form is a deviation from
Hecke; the unit is equal, so no published value changes.  Equality rests on
the coordinate bound, not on a separate check afterwards: PARI evaluates
``log2Mbound`` and ``log2fubound`` in doubles, while Silex evaluates them
with Arb balls and raises the precision until the ceiling of the bound is
stable, and the CRT runs until the modulus exceeds twice that bound, so the
centred coordinates are exact.

PARI's comment on ``log2Mbound`` (``buch2.c``:1201) states the quantity it
bounds: :math:`\log_2(|x|_\infty / |y|_\infty)` for the solution ``x`` of
``RgM_solve_realimag(M, y)``, that is :math:`\log_2 \|S^{-1}\|_\infty` (the
largest absolute row sum) for the matrix ``S`` of real parts of the
:math:`r_1 + r_2` embeddings and imaginary parts of the :math:`r_2` complex
ones.  ``log2Mbound`` itself is a Hadamard and Cramer estimate of that norm
on PARI's T2-LLL-reduced integral basis.  Silex evaluates the formula on its
own order basis (with 1 moved first), often a power basis, where the
estimate also carries the basis's orthogonality defect.  As a Silex
evaluation choice, not PARI's literal expression, Silex evaluates
:math:`\|S^{-1}\|_\infty` itself from a certified Arb inverse of the same
weighted embedding matrix (the upper end of the ball is an outward-rounded
bound) and publishes that bound whenever it is certified: the inverse
succeeds at the working precision and the ceiling of the total is stable.
Only when it is not certified does Silex publish the bound from PARI's
expression.  The PARI expression alone still decides success, the precision
ladder and failure.  The norm never exceeds
``log2Mbound`` on any signature, so the published bit bound never exceeds
the bound from PARI's expression (Cramer's rule, Cauchy-Schwarz and
Hadamard's inequality, with the basis element 1 of smallest T2 norm).  For
:math:`r_2 > 0` the proof inverts the weighted matrix, whose determinant is
:math:`\sqrt{|D|}` and whose weights sum to :math:`n + 2 r_2`; this pays for
PARI's :math:`r_2 \ln 2`, with margin at least
:math:`r_2 \ln 2 - \tfrac12 \log_2 (1 + 2 r_2 / n)`, sharp: attained for
some bases of imaginary quadratic fields (for example
:math:`\mathbb{Z}[i]` with basis :math:`1, 1+i`).  The CRT therefore never uses more primes than before.
For the totally real degree-32 subfield of the 136th
cyclotomic field the Minkowski term falls from 442.6 to 18.9 bits, so the
wide-unit bound falls from 454 to 30 bits and the CRT uses 1 prime instead
of 8.

Modulo each CRT prime ``p``, the reconstruction evaluates the power products
in ``R = (Z/pZ)[x]/(f)`` for the reduced defining polynomial ``f``, with
interleaved sliding-window exponentiation (Moller, "Algorithms for
multi-exponentiation", SAC 2001, Section 3.1; Menezes, van Oorschot and
Vanstone, *Handbook of Applied Cryptography*, Algorithm 14.85).  PARI's
``FlxqV_factorback`` uses the exponents as given.  As a Silex evaluation
choice, when ``f`` is squarefree modulo ``p`` and some exponent exceeds
``p - 1`` in magnitude, Silex first reduces the large exponents.  By the
Chinese remainder theorem, ``R`` is then the product of the fields
``F_p[x]/(f_i) = F_(p^d_i)`` over the distinct irreducible factors ``f_i`` of
``f`` (Lidl and Niederreiter, *Finite Fields*, Theorem 1.61), and every
``a`` in ``F_q`` satisfies ``a^q = a``, zero included (Lemma 2.3).  So with
``lambda = lcm(p^d_i - 1)``, the exponent of the unit group of ``R``, every
element satisfies ``a^(lambda + 1) = a``.  An exponent ``e > lambda`` is
replaced by ``((e - 1) mod lambda) + 1``, which gives the same power of every
element of ``R``.  Plain ``e mod lambda`` would not: it turns ``a^lambda``
into ``1`` for a zero divisor ``a``.  An exponent ``e < -lambda`` is replaced
in the same way only for a base that is a unit of ``R``.  The prime is
rejected before this point when a base with a negative exponent is not a
unit, as before.  The degrees ``d_i`` come from FLINT's
``nmod_poly_factor_distinct_deg``.  When ``f`` is not squarefree modulo
``p``, the exponents are used as given.  The residues are the same elements
of ``R`` either way, so no reconstructed unit changes.  The reduction saves
work only when an exponent exceeds ``lambda``.

At the first prime above ``2^63`` the 41st cyclotomic polynomial splits into
8 quintics, so ``lambda = p^5 - 1`` has 316 bits and the wide unit exponents
of ``cyclotomic_41_phi40`` (at most 136 bits) are not reduced.  Silex
therefore chooses the CRT primes differently from PARI's
``init_modular_big`` sequence when some exponent has more than ``FLINT_BITS``
bits: for each prime the CRT needs, it scans at most ``4 * degree``
candidates (a Silex limit, not a sourced constant) and takes the first prime
``p`` with ``x^p = x`` modulo ``f``.  Such a prime has ``f`` split into
distinct linear factors, so
``lambda = p - 1`` (Lidl and Niederreiter, Theorem 1.61 and Lemma 2.3); by
the Chebotarev density theorem a positive proportion of primes splits a
Galois polynomial.  If the scan finds no such prime, the next prime of the
PARI sequence is used and the preference stops.  The skipped primes are
counted in the internal report field ``nonsplit_prime_skips``.  For a split
prime the unit group exponent is at most 64 bits, so a negative
exponent is also made positive (``e`` plus a multiple of ``lambda``) when the
sliding-window cost model finds that cheaper; a small negative exponent is
otherwise kept, since the positive form would need about 63 bits.  This
applies to any row with an inverse, at any prime where ``lambda`` is
available (non-split squarefree primes included), once some exponent in the
batch exceeds ``p - 1``; it affects cost only.  Batches with no exponent above ``FLINT_BITS`` bits
scan only under the cost rule below, and their exponents are reduced only
where some magnitude exceeds ``p - 1``.  The residues are the same elements of ``R``, so no
reconstructed unit changes.  For ``cyclotomic_41_phi40`` 11 primes are
skipped, ``lambda`` has 64 bits, and the exponent bits fall from 373k to
179k; for the degree-32 real subfield of the 136th cyclotomic field, 40
primes are skipped and the exponent bits fall from 159k to 150k.

At a prime found to split by that scan, Silex also computes the power
products in evaluation form, which PARI does not: ``FlxqX_chinese_unit``
works in ``F_p[x]/(T)`` through ``FlxqV_factorback``.  With ``r_1, ..., r_n``
the distinct roots of ``f`` modulo ``p``, evaluation at the ``r_j`` is a ring
isomorphism from ``R`` to ``F_p^n`` (the Chinese remainder theorem for
``F_p[x]`` with the coprime moduli ``x - r_j``, whose inverse is Lagrange
interpolation; von zur Gathen and Gerhard, *Modern Computer Algebra*,
sections 5.2 and 5.4).  Each multiplication of the interleaved
sliding-window evaluation becomes ``n`` products in ``F_p`` and each inverse
``n`` inverses.  A base is invertible exactly when none of its values is
zero, and the matrix of the basis values at the roots is invertible exactly
when the order basis is invertible modulo ``p``, so the same primes are
rejected.  Interpolation is folded into the change to order coordinates: a
row of values times the inverse of that matrix is the row of order
coordinates.  The residues are the same, so no reconstructed unit changes.
Primes not found to split by the scan use the power basis.

When ``f`` is exactly ``Phi_n`` or exactly ``psi_n``, the minimal
polynomial of ``2 cos(2 pi / n)`` (the exact detectors used for the
Belabas-Friedman count above), the scan decides ``x^p = x`` modulo ``f`` in
closed form for ``p`` not dividing ``n``: ``Phi_n`` modulo ``p`` is then a
product of distinct irreducible factors of degree the order of ``p`` modulo
``n`` (Lidl and Niederreiter, Theorem 2.47(ii); Washington, *Introduction to
Cyclotomic Fields*, Theorem 2.13), so it splits exactly when
``p = 1 mod n``, and ``psi_n``, whose roots modulo ``p`` are the distinct
sums ``zeta^k + zeta^-k``, splits exactly when ``p = +-1 mod n``.  The
answer is the same as the exponentiation's, so the same primes are chosen;
primes dividing ``n`` and other polynomials use the exponentiation.  The
cost model below still charges each split test as one exponentiation.

The same scan also runs for a batch whose exponents all have at most
``FLINT_BITS`` bits when a cost model favors it, which PARI does not do.  The
model counts the multiplications modulo ``f`` of the power-basis products at
one prime: the sliding-window model already used to choose the window widths
(table cost and windows) plus up to ``b - 1`` squarings for an output whose
longest exponent has ``b`` bits (Moller, "Algorithms for
multi-exponentiation", Section 3.1).  A split test is one exponentiation
``x^p`` modulo ``f``, at most ``FLINT_BITS - 1`` squarings by left-to-right
binary exponentiation (Menezes, van Oorschot and Vanstone, *Handbook of
Applied Cryptography*, Algorithm 14.79), and is charged ``FLINT_BITS``
multiplications.  If a candidate splits with probability ``delta``, a scan
of at most ``L`` candidates succeeds with probability
``P = 1 - (1 - delta)^L`` after ``P / delta`` tests on average, and a split
prime saves about the modeled count ``M``, so the expected gain
``P (M - FLINT_BITS / delta)`` is not negative exactly when
``M >= FLINT_BITS / delta``.  Silex scans when
``M >= degree * FLINT_BITS``, which is that break-even point for
``delta = 1 / degree``, the Chebotarev density of the completely split primes
of a Galois field.  This threshold is a Silex cost rule, not a sourced
constant.  For a field that is not Galois ``delta`` is smaller, and the scan
can cost up to ``4 * degree`` split tests without finding
a prime.  The model leaves out the root finding and change of basis at a
split prime and the inverses modulo ``f`` at other primes.

Reducing relation units modulo the unit group follows Hecke v0.38.6
``src/NumFieldOrd/NfOrd/Clgp/Map.jl:reduce_mod_units``: round the Arb
coordinates of each unit against the generators' log matrix and divide by
the rounded product, doubling the precision while the rounding fails.  The
rounding differs at a half-integer.  Hecke's ``round(ZZMatrix, C)`` calls
Nemo ``src/HeckeMoreStuff.jl:Base.round(::Type{ZZRingElem}, ::ArbFieldElem)``,
which accepts any coordinate ball of radius at most 0.1 and rounds its
midpoint.  Silex needs a certified nearest integer, so an exact half-integer
coordinate never rounds.  Silex stops doubling and leaves the unit unreduced
once some coordinate ball has radius at most 0.1 and contains a
half-integer, and every coordinate ball that defeats the approximate
rounding (for example one with 0 strictly inside it, see below) also has
radius at most 0.1.
When those balls hold an exact tie and exact zeros, this is the result the
precision ladder reached at the cap.  It can differ from the cap result in a
near-tie, or beside a small nonzero coordinate whose narrow ball still
contains 0, where more precision would have let the rounding succeed.

**Deviation** (decided, kept): when exact rounding fails, Hecke v0.38.6
``reduce_mod_units`` computes ``round_approx``, sets ``exact = false``, doubles
the precision and takes an unconditional ``continue``, so the approximate
coefficients are never applied (checked against the v0.38.6 source,
``Map.jl`` lines 638-658).  Silex applies the approximate coefficients and
retries at the same precision.  The loop ends when an exact rounding succeeds,
when the coefficients are all zero (whether from exact or approximate
rounding), or, through the branch where the approximate rounding fails, when a
half-integer tie stops it or the cap is reached.  Two branches change the
precision: the failing branch and the retry limit described next.
Approximate coefficients need not make progress, so the loop could otherwise cycle at one precision.  As a termination bound,
after 10 approximate reductions at one precision (the count of Hecke's
``cnt = 10``, which ``reduce_mod_units`` declares at ``Map.jl`` line 614 but
never reads) Silex doubles the precision as Hecke does, and stops at the cap
with the values reduced so far.  The all-zero exit is where Silex can be less reduced
than Hecke: an approximate rounding of a ball such as 0.5 +- 0.45 gives zero,
where Hecke would double the precision and might round exactly to a nonzero
value.  The function also reduces class-group relation generators and unit
candidates before the torsion test, so the argument is not about a unit basis
only: each output is its input times an exact product of the current unit
generators (exact ``FactoredElement`` arithmetic), so it generates the same
principal ideal and, with the current units, the same group.  Correctness does
not depend on which integer coefficients are applied; only which
representatives are kept differs, so the published generators and basis can
differ from Hecke's.  Silex keeps this
behavior on purpose.

The reduced value ``value * prod_j g_j^(-c_j)`` is stored with equal factors
merged: one entry per distinct factor, in order of first occurrence, with
the sum of its exponents, and no entry for a factor whose exponents cancel.
This follows Hecke v0.38.6 ``src/NumFieldOrd/NfOrd/Clgp/Map.jl:reduce_mod_units``,
which multiplies by ``U.units[j]^(-V[i,j])`` with ``mul!`` on ``FacElem``
(``src/Misc/FactoredElem.jl``, 281-289), adding exponents per key with
``add_to_key!(..., remove_zero = true)``.  Hecke's dictionary has no
order; the order of first occurrence is Silex's choice.  Factors are
compared as ``FactoredElement::logarithmic_embedding`` compares them when it
merges equal bases (see "Factored elements and analytic products"), so the
stored list gives that embedding the same terms in the same order, and its
result is unchanged.
The generators of a relation unit group are long products of a few distinct
relation elements; without the merge, every reduction appends each
generator's whole list again.  When an exponent sum does not fit ``slong``,
or every exponent cancels, the concatenated product is stored instead, as
before.  The merge applies only to this reduction; ``FactoredElement``
arithmetic still does not merge factors.
When a scaled exponent ``-c_j * e`` of some generator factor does not fit
``slong``, the same merged product is formed with ``fmpz`` exponents, as
Hecke's ``ZZRingElem`` exponents allow, and stored when every merged
exponent fits ``slong``.  On this path a full cancellation stores the
empty product (the value 1), because the concatenated list cannot be held.

**Deviation** (word-size exponents): when some ``-c_j`` does not fit
``slong``, Silex does not form the reduced product, and when a merged
exponent does not fit ``slong``, a ``FactoredElement`` cannot hold the
reduced value.  Silex then leaves every value of the call unchanged and ends
the reduction, where Hecke stores the reduced ``FacElem``.  Each output is
then its input times the empty product of generators, so, as above,
correctness does not depend on it; only the representatives kept differ.
A scaled exponent past ``slong`` previously failed the class/unit
computation.  A ``-c_j`` past ``slong`` previously left the values
unchanged with exact coefficients, and with inexact coefficients retried the
same coefficients at the same precision without end.

The approximate rounding itself ports Hecke v0.38.6
``src/NumFieldOrd/NfOrd/Clgp/Map.jl:round_approx(ZZMatrix, ArbMatrix)``.  Its
width check forms ``lower - upper`` (the floor of the lower bound minus the
ceiling of the upper bound) and compares it with ``sqrt(abs(x))``.  That
difference is never positive, so the check never rejects; Hecke has the same
sign and Silex keeps it.  A wide ball rounds to ``div(upper + lower, 2)``.

**Deviation** (documented in the code): Silex also fails the rounding
when the ball or ``sqrt(abs(x))`` is not finite; Hecke has no such test.
FLINT ``arb_abs`` keeps the radius, and ``arb_sqrt`` returns an indeterminate
ball when that ball contains negative numbers.  So Silex fails for a ball
with 0 strictly inside it, such as ``0 +/- 1/2``.  Hecke's ``>`` reaches
FLINT ``arb_lt`` through Nemo, which is false for an indeterminate ball, so
Hecke returns 0 there.  An exact 0, or a ball such as ``1/2 +/- 1/2`` whose endpoint is 0,
rounds in both.  The half-integer stop rule above relies on this failure.

Saturation-backed class-group proof follows Hecke v0.38.6
``src/NumFieldOrd/NfOrd/Clgp/Proof.jl:_class_group_proof``: verify generation
up to the proven generation requirement (the Minkowski-type bound, or
Zimmert's twin-class bound where it applies; see below), then saturate at every prime dividing the
candidate class order.  Once the factor base generates the class group, the
full relation lattice contains the computed one with index ``h_cand / h``,
which divides ``h_cand``; the relations are complete exactly when they are
saturated at every prime ``p | h_cand``.  Silex therefore publishes a
saturation-backed ``proven`` only when all of the following hold: verified
generation up to the bound, with every prime ideal up to the bound in the
factor base or discharged by the principal ideal ``pO_K``; proven units and
regulator; and a verified ``ell``-local proof for every prime ``p`` dividing
``h_cand``.  When every prime ideal above ``p`` has norm at most the bound
and the last one in the decomposition is unramified, that one is
discharged: ``pO_K = P_1^e_1 ... P_g^e_g`` with ``e_g = 1`` puts ``[P_g]``
in the subgroup generated by the others.  This includes an inert ``p``
(``g = 1``), whose only prime ideal is ``pO_K`` itself and so is principal;
the relation-completion base omits inert primes.  PARI 2.17.3
``src/basemath/buch2.c:be_honest`` and ``buch2.c:bnftestprimes`` skip the
same last unramified ideal, also when the list of primes is cut off at the
norm bound (Silex skips it only for a complete decomposition), and ``buch2.c:FBgen`` keeps inert primes out of
the factor base; see also Cohen, *A Course in Computational Algebraic
Number Theory*, GTM 138, Section 4.8, for ``sum e_i f_i = n``.  A totally
ramified ``p`` with a single prime ideal stays a target, because ``pO_K``
gives only ``e [P] = 0``.  The required primes are derived
from the published presentation; the internal index-bound gate proves the
union of the primes up to its bound and the prime divisors of ``h_cand``.
A prime ``ell`` whose ``ell``-local target rank is zero (``ell`` divides
neither ``h_cand`` nor the computed torsion order ``w``, and the unit rank is
zero) needs no discrete-logarithm check: the index of the computed relation
lattice in the full one divides ``h_cand``, and the unit index divides ``w``,
so the ``ell``-part of the S-unit index is trivial.  Silex records a verified
``ell``-local proof with rank 0 and target 0 for such a prime.  This rests on
that index argument, not on a matching upstream routine.
Otherwise the check appends, for each degree-one prime ``P`` with
``ell | N(P) - 1``, the column of quotient logarithms mod ``ell`` of the
rows' residues, and the proof is verified once the columns have rank equal to
the target mod ``ell``.  For ``ell = 2`` the log of a residue ``x`` mod ``p``
is 0 or 1 as the Legendre symbol ``(x/p)`` is 1 or -1 (Euler's criterion,
``x^((p - 1)/2) = (x/p)``, taken with FLINT ``fmpz_jacobi``), the same value
``ResidueFieldElement::quotient_log_mod_prime`` gives from a generator, since
``-1`` is the only element of order 2.  For ``ell > 2`` a column uses one
``ResidueFieldQuotientLog`` for the prime, whose root of unity ``zeta'`` is
``zeta^c`` for the generator-based ``zeta`` and some ``c`` prime to ``ell``;
the column is then ``c^-1`` times the generator-based column, and scaling a
column by a unit mod ``ell`` changes no rank mod ``ell``, so the same primes
are used and the same rank and column count are recorded.  Both are cost
choices only.
Gates that accept a supplied index bound or analytic class-regulator product
are not installed; public certification uses only values Silex computes or
verifies itself, and proven unit publication through the class/unit gates
re-derives the torsion subgroup of the order rather than trusting a stored
one.

``factor_base_class_group_bound`` returns the generation bound for a
maximal order: every ideal class contains an integral ideal of norm at most the
bound, so verifying that the prime ideals up to it lie in the factor base
proves generation.  It is 1 in degree one, ``floor(sqrt(|d|/3))`` for
imaginary quadratic and ``floor(sqrt(d)/2)`` for real quadratic fields.  In
degree ``n = r1 + 2 r2 >= 3`` it is the smallest of three proven bounds,
which is valid because each of them is:

* H. Zimmert, "Ideale kleiner Norm in Idealklassen und eine
  Regulatorabschätzung", *Invent. Math.* 62 (1981), 367--380, Satz 2
  (p. 372), used in every degree: every ideal class contains an integral
  ideal ``a`` with ``log(sqrt|d| / N(a)) >= L``, where
  ``L = r1 (-psi((1+gamma)/2) - log Gamma(1/2+gamma) + log Gamma(1+gamma) +
  (1/2) log pi) + r2 (-2 psi(1+gamma) + 2 log 2 + log(1/2+gamma) + log pi) -
  2/(gamma-alpha) - log[(1+1/alpha) (1+1/gamma)^(-2)
  (1+1/(2 gamma-alpha))^(-1)]`` for every ``gamma > alpha > 0``.  Silex
  takes ``alpha = gamma - gamma(gamma+1)/sqrt(1+3 gamma+3 gamma^2)`` from
  Bemerkung 1 (p. 373) and, for each signature, a fixed ``gamma`` in
  hundredths that maximizes ``L`` over the grid ``k/100``,
  ``1 <= k <= 300``; where Tabelle 1 (p. 368) prints a ``gamma``, including
  the rows with ``n = 100``, Silex's choice equals it, and ``exp(L)``
  reproduces the printed constants.  Satz 2 places no restriction on the
  degree, and its proof (p. 373, Satz 1 with ``a = r1 + r2`` and
  ``b = r2``) does not depend on it.  For ``n <= 20`` the ``gamma`` come
  from a hand-checked table; for ``21 <= n <= 64`` from
  ``src/factor_base/zimmert_gamma_table.inc``, written by the generator
  ``tools/zimmert_gamma_table.cpp`` (target ``silex-zimmert-gamma-table``;
  to regenerate, build it and redirect its output to that file); above 64
  Silex runs the same search when it computes the bound.  The search
  compares the midpoints of the Arb enclosures of ``L``, taking the
  smallest ``k`` on ties; Arb computes them in software, so the choice is
  the same on every platform.  The choice of ``gamma`` affects only the
  size of the bound, not its validity.  Silex evaluates ``L`` with Arb at
  128 bits and uses the ceiling of the upper endpoint of
  ``sqrt|d| exp(-L)``.  PARI's ``zimmertbound``
  (``src/basemath/buch3.c``) uses Minkowski's bound above degree 20, so
  Silex's proven bound is smaller there; on ``Q(zeta_23)`` it is 28378
  against Minkowski's 9324407.
* Minkowski's bound ``n! n^(-n) (4/pi)^r2 sqrt|d|`` (S. Lang, *Algebraic
  Number Theory*, p. 119, Theorem 4, as quoted by Zimmert 1981, p. 367),
  evaluated the same way.
* The exact integer form ``max(1, ceil(n! ceil(sqrt|d|) 2^r2 / n^n))``, which
  replaces ``4/pi`` with the larger ``2``.  This was the whole bound before
  Zimmert's bound was adopted; it remains the fallback if an Arb evaluation
  does not give a finite enclosure, and it guarantees that the bound never
  exceeds its former value.

Neither of the first two dominates: for ``(r1, r2) = (1, 1)`` Minkowski's
constant ``27/(6 (4/pi))`` exceeds Zimmert's ``exp(L)``, so Minkowski's bound
is the smaller one there.  For larger degrees Zimmert's bound is much smaller;
for ``x^19 - x - 1`` it is 6135 against the former 43837247.
``test/t-generation-bound.cpp`` pins Zimmert's bound against an independent
evaluation of Satz 2 (``test/zimmert_satz2_oracle.py`` above degree 20),
checks the Tabelle 1 rows with ``n = 20`` and ``n = 100``, checks every
``gamma`` of both tables against the search, and pins the combined bound for
a corpus of fields.  ``test/zimmert_satz2_oracle.py --gammas 64 --check``
compares the generated table with an independent mpmath maximization.
``factor_base_class_group_bound`` promises a small integral ideal in every
class; it does not use Zimmert's twin-class bound below, which promises less.

A ``proven`` class/unit computation verifies generation up to the *proven
generation requirement*, which is ``factor_base_class_group_bound`` unless
Zimmert's twin-class bound applies and is smaller.  Zimmert 1981, Korollar 1
(p. 376), a consequence of Satz 4, says: for every ideal class ``K`` there
are integral ideals ``a`` in ``K`` and ``b`` in ``[D] K^(-1)``, where ``[D]``
is the class of the different, with
``log(|d| / (N(a) N(b))) >= F_{r1+r2, r2}(gamma) + n log pi`` for every
``gamma > 0``.  Hence ``K`` or ``[D] K^(-1)`` contains an integral ideal of
norm at most ``sqrt|d| exp(-(F + n log pi)/2)``.  Silex evaluates ``F_{a,b}`` with a certified enclosure, using the theorem
GB-zimmert-F-tail-bound of the silex-research repository,
``research/proofs/generation/GB-zimmert-F-tail-bound.md`` at commit
``06191ff``.  With ``a = r1 + r2``, ``b = r2``, ``c = 1 + 2 gamma`` and
``h = 2c``, its part (iii) gives, for an integer ``L > gamma/2`` and every
``gamma`` in ``(0, 2L)`` that is not an integer, ``F = S_L + a sum_{l>L}
T(l) + b sum_{l>L} T(l + 1/2)``, where ``S_L`` is a finite sum of digamma
values at positive arguments and ``T`` is the term of Zimmert's series.  Its
part (i) bounds each tail ``sum_{l>L} T(l + delta)``, ``delta`` in
``{0, 1/2}``, by an explicit main term ``mu(N, K)`` built from exact
rational coefficients ``Phi_k`` (polynomials in ``gamma`` given by the
theorem's recurrences) and an explicit error ``E(N, K)``, for any admissible
``(L, delta, K)``; the bound holds for every real ``gamma > 0``, integers
included, and part (iii) shows that ``F`` extends continuously to integer
``gamma``.  The evaluation follows the theorem's procedure "Evaluation with a
certified enclosure" with Arb at 128 bits, every digamma argument being an
exact positive rational, and ``L`` and ``K`` chosen as in "Choosing L and
K" (``L`` between 190 and 294 and ``K`` between 32 and 33 for the table
below), with the admissibility conditions rechecked in exact arithmetic
and the size of ``E`` rechecked through the upper endpoint of an Arb ball.  The enclosure is used only
offline: the constant depends on the signature alone, so Silex stores a precomputed, test-verified table.
For each signature with ``3 <= n <= 20``, the generator
``tools/zimmert_twin_class_table.cpp`` (target
``silex-zimmert-twin-class-table``) takes the upper endpoint of the Arb
enclosure of ``exp(-(F + n log pi)/2)`` and rounds it up to an exact decimal
rational ``E`` with 30 significant digits, written to
``src/factor_base/zimmert_twin_class_table.inc``; to regenerate, build that
target and redirect its output to that file.  At run time the twin-class
bound ``B`` is ``ceil(E sqrt|d|)``, computed exactly with integers as
``ceil(ceil(s sqrt|d|) / 10^k)`` for ``E = s / 10^k``.
``test/t-generation-bound.cpp`` recomputes every entry with the Arb
evaluation and checks that it is on the safe side (``E`` at least the upper
endpoint ``U``, so ``B`` is at least Zimmert's ``sqrt|d| exp(-(F + n log pi)/2)``) and tight (``E <= U (1 + 10^-25)``).  PARI's
``zimmertbound`` (below) likewise hard-codes a constant ``c`` per
``(n, r2)``, but as a C ``double`` given to about nine digits with no stated
rounding direction, and evaluates ``exp(-c) sqrt|d|`` in floating point.
Every ``gamma > 0`` gives a valid bound, so ``gamma`` affects only its size.
For each signature with ``3 <= n <= 20`` Silex fixes the ``gamma`` in
hundredths, ``0 < gamma < 3``, that maximizes ``F``
(``test/zimmert_twin_class_oracle.py --gammas``); integers are excluded
from that search in the oracle, which cannot evaluate integer ``gamma``.
The integer case was checked once, outside the repository, with
silex-research's ``zimmert_F``: for all 117 signatures, ``F`` at
``gamma = 1`` and ``2`` never exceeds the tabulated value.  Relative to the earlier
finite-``m`` evaluation, no table entry is larger and every entry with ``gamma != 1/2``
is smaller, by at most about ``1.3e-4`` relative.
``test/t-generation-bound.cpp`` checks the constant
``exp((F + n log pi)/2)`` against all 16 rows of Tabelle 3 (p. 377) with
``3 <= n <= 20`` (the printed value is a lower bound within one unit of its
last digit) and pins ``B`` at ``|d| = 10^30``;
``test/zimmert_twin_class_oracle.py`` is the independent mpmath evaluation
those values come from.

The twin-class bound is a generation bound with no hypothesis on the class
``[D]`` of the different.  Zimmert's Korollar 1 alone gives generation only
when ``[D]`` lies in the subgroup ``H`` generated by the prime ideals of
norm at most the bound, since ``K`` or ``[D] K^(-1)`` contains such an
ideal.  The theorem GB-kor1-generation of the silex-research repository,
``research/proofs/generation/GB-kor1-generation.md`` at commit
``8926120``, removes that side condition: for every number field of degree
``n = r1 + 2 r2`` with absolute discriminant ``d`` and every real
``gamma > 0``, the classes of the prime ideals of norm at most
``B(gamma) = sqrt(d) exp(-(F_{r1+r2, r2}(gamma) + n log pi)/2)`` generate
the class group (non-strict inequality).  Its proof combines Korollar 1
with a twin-class generation lemma resting on Hecke's theorem that the
class of the different is a square.  The proof file also states that any
certified upper bound ``B' >= B(gamma)`` at a fixed ``gamma`` may replace
``B(gamma)``.  Silex's bound is such a ``B'``: every entry ``E`` is at
least the upper endpoint of the certified enclosure of
``exp(-(F + n log pi)/2)`` at the tabulated ``gamma`` described above, so
``ceil(E sqrt|d|) >= B(gamma)``.  As an independent cross-check,
``tools/check_zimmert_twin_class_table.py`` (an offline tool that needs Sage
and silex-research commit ``06191ff``) compares every entry with
``c_up(r1, r2, gamma)``, the certified upper bound computed by
silex-research's ``src/silex_research/zimmert.py`` with Arb at 128 bits,
using exact rational comparisons; for all 117 signatures with
``3 <= n <= 20`` it finds ``E >= c_up``, with equality to the printed
precision at ``gamma = 1/2``.

Silex uses the twin-class route only when its bound is strictly below
``factor_base_class_group_bound``, for any defining polynomial: monic or
not, and whatever the index ``[O_K : Z[theta]]``.  Otherwise, and whenever
the degree is outside ``3..20`` or the discriminant or signature cannot be
computed, the requirement is ``factor_base_class_group_bound`` (Satz 2,
Minkowski or the integer form above) and the generation basis is
``minkowski_type``.  With the twin-class route the generation basis is
``zimmert_twin_class`` and the generation certification bound is the
twin-class bound; the detail log names the route ``kor1_generation`` (no
check of the different), and ``silex-class-unit-instance`` prints it as
``generation_different_route`` in its ``class_group`` object, null for any
other basis.  The same requirement applies wherever unconditional
generation is recorded, including by a ``grh`` run whose base reaches it,
and in the relation-search honesty check.

PARI 2.17.3 ``src/basemath/buch3.c:zimmertbound``, the bound of
``bnfcertify``, uses a table of constants that are larger than the optimum
of Satz 2 for every signature.  The table follows Zimmert's Korollar 1,
and ``bnfcertify0`` accordingly expresses the class of the different over
the computed class group, through ``bnfisprincipal0(bnf, D, nf_FORCE)``,
whenever the polynomial order is not maximal; it discards the result, so
this is not a principality test.  Earlier releases make the same call (for
example 2.7.6 ``src/basemath/buch2.c:testprimes``); it moved to
``bnfcertify0`` in 2.9.  Silex does not copy the table: for every
signature with ``5 <= n <= 20`` except ``(n, r2) = (5, 1)``, ``(5, 2)`` and
``(6, 3)``, its constant exceeds the optimum of Korollar 1 over ``gamma``,
so PARI's bound is smaller than any bound Korollar 1 proves, by up to about
0.33% of the bound at ``n = 20``.  This comparison was computed with
non-interval mpmath at 30 digits, not with Arb, so the small excesses for
``5 <= n <= 7`` are not certified; from ``n = 8`` up the excess is clearly
beyond floating-point error.

The analytic index bound is the ceiling of the rigorous upper endpoint of the
quotient ``h_cand R_cand / hR``.  When the analytic ``hR`` is correct and the
factor base generates the class group, this quotient is the combined
class/unit index, a positive integer.  If the upper endpoint is below one, the
enclosure contains no positive integer: the analytic value or the candidate is
wrong, or the factor base does not generate the class group (in general the
quotient is ``[Lambda_S : L] / [Cl : <S>]``, which can lie below one when the
factor base ``S`` does not generate).  In every such case the bound fails
closed, and the check reports the analytic value as unavailable instead of
reporting index one.  The public accessor
``OrderUnitGroup::class_regulator_index_bound`` does not itself check
generation, so it fails closed for any upper endpoint below one.  Only once
factor-base generation is proven is the quotient a positive integer.

This is a deliberate deviation from Hecke v0.38.6
``src/NumFieldOrd/NfOrd/Clgp.jl:_validate_class_unit_group``, which in this
case returns index one (through ``abs_upper_bound`` of a value in ``(0, 1)``)
and so accepts.  Silex fails closed instead (a user decision, 2026-09-26).
PARI 2.17.3 ``src/basemath/buch2.c:bad_check`` also rejects a quotient below
0.75, treating it as a precision failure, though it then retries with more
precision where Silex fails.

The exact imaginary-quadratic ``proven`` route uses the same index argument
with the exact class number ``h = h(D)`` in place of ``ell``-local tests.
Here ``D`` is the fundamental discriminant of the maximal order (the route
applies to maximal orders only).  For ``|D| < 2^54`` ``h(D)`` is the number
of reduced forms of discriminant ``D`` (Cohen, GTM 138, Proposition 5.3.3);
every form of a fundamental discriminant is primitive (Cohen, pp. 225 and
232), so no primitivity test is needed.  Silex counts the reduced forms
without building them, in ``src/class_group/reduced_form_count.cpp``:

- every reduced form ``(a, b, c)`` has ``a <= sqrt(|D| / 3)`` (Cohen,
  Lemma 5.3.4(1)), and its ``b`` is a root of ``b^2 = D mod 4a``, with
  ``c = (b^2 - D) / (4a)``;
- ``b`` is defined modulo ``2a`` (Cohen, p. 253, the text of Lemma 5.5.1), and
  ``b`` and ``b + 2a`` are both roots modulo ``4a``, so the window
  ``-a < b <= a`` holds exactly half of the ``R(4a)`` roots, where ``R(m)`` is
  the number of roots of ``x^2 = D mod m``;
- when ``4a^2 < |D|``, every such ``b`` gives a reduced form with ``c > a``
  (Cohen, Lemma 5.3.4(2)), so the boundary cases ``a = c`` and ``b = -a`` do
  not occur and ``a`` contributes ``R(4a) / 2``;
- ``R(4a)`` is the product of ``R(p^e)`` over the prime powers ``p^e``
  exactly dividing ``4a`` (the Chinese remainder theorem, Cohen, Theorem 1.3.9
  and Corollary 1.3.10), computed by a sieve over the primes up to
  ``sqrt(|D| / 3)``, with each ``R(p^e)`` the root count of FLINT
  ``n_sqrtmod_primepow``, called once per pair ``(p, e)``;
- when ``4a^2 >= |D|``, the roots ``b`` modulo ``4a`` are the
  Chinese-remainder combinations (Cohen, Theorem 1.3.9) of the roots modulo
  the prime powers exactly dividing ``4a``, kept from the
  ``n_sqrtmod_primepow`` calls of the sieve, with ``4a`` factored by a second
  sieve over these ``a``; a root is counted when ``(a, b, c)`` is reduced:
  ``|b| <= a <= c``, and ``b >= 0`` when ``|b| = a`` or ``a = c`` (Cohen,
  Definition 5.3.2).  The count fails closed if the factorisation does not
  rebuild ``a``, the number of combined roots differs from the product
  ``R(4a)``, or FLINT returns a root set that a fundamental ``D`` does not
  allow.

FLINT is called only as a library; no FLINT code is ported.  FLINT 3.6.0
``qfb_reduced_forms`` (``qfb/reduced_forms.c``), which lists the forms, is
the test oracle: the count equals its number of forms on every fundamental
``|D| <= 2e5`` and on fixed rows up to ``|D| = 2^44 - 1``.  Above that, a
fixed row at ``|D| = 2^44 + 3`` checks it against an independent value, and
slow tests (``ctest -L slow``) at ``|D| = 2^44 + 3`` and ``2^50 + 3`` against the class number
formula below.  The sum also
counts imprimitive forms when ``D`` is not fundamental, so the count is
gated on ``D`` being fundamental (``D = 1 mod 4`` with ``|D|`` squarefree, or
``D = 4m`` with ``m = 2, 3 mod 4`` squarefree; Cohen, GTM 138, Definition 5.1.2); any other ``D`` keeps
the listing of ``qfb_reduced_forms``, which returns the primitive forms, for
``|D| < 2^44`` and gets no ``h(D)`` from ``2^44`` on: the ``L(1, chi_D)``
enclosure below takes ``chi_D`` to be primitive modulo ``|D|`` with root
number 1, which holds only for a fundamental ``D``.  No maximal order has
such a ``D``.  The count needs about 5 bytes per ``a <= sqrt(|D| / 3)``
(about 390 MB just below ``2^54``) and time growing like ``sqrt(|D|)``; the
cutoff ``2^54`` bounds that memory (see
:doc:`../development/class_number_route_cutoff`).  For a fundamental ``D``
with ``|D| >= 2^54`` ``h(D)`` comes instead from Dirichlet's class number formula
``h(D) = w sqrt(|D|) L(1, chi_D) / (2 pi)``, with ``w = 2`` for ``D < -4``
(Davenport, *Multiplicative Number Theory*, 3rd ed., Chapter 6), evaluated
in ball arithmetic from the rigorous ``L(1, chi_D)`` enclosure described
below.  The ball contains ``h(D)``, and ``h(D)`` is taken only when the ball
contains exactly one integer, which must be positive.  The enclosure is
computed in up to three steps, each tried only when the previous one gives
no such integer:

#. ``L(1, chi_D)`` to an absolute tolerance sized for ``h(D)`` (below);
#. FLINT's precision mapping at the bit length of ``|D|`` plus 32 bits;
#. the same at twice that precision.

Any failure of the first step moves on to the second.  From the second step
on, a non-finite or non-positive enclosure fails closed, and so does a ball
that still holds more than one integer after the third step.  So the
computation succeeds wherever the last two steps alone succeed, with the
same ``h(D)``.

The first step sizes the work for ``rad(h) <= 1/16`` instead of for a target
precision of ``L(1, chi_D)``.  Since ``h = sqrt(q) L(1, chi_D) / pi`` with
``q = |D|``, this needs ``rad L <= pi / (16 sqrt(q))``.  The tolerance of the
first sum is ``2^t`` with ``t = floor(log2(pi / (16 sqrt(q))) - log2(N / 16 +
2) - 2)``.  The term ``N / 16 + 2`` allows for the per-term errors of the
``N`` terms (each about ``tol / 32`` under FLINT's per-term precision) and for
the two tails, and the last 2 bits are a margin.  ``N = sqrt(q z / pi) + 2``
estimates the truncation index, where ``z = max(1, (1 - t) ln 2 + ln(1 + q /
pi))`` is about where FLINT's tail bound falls below ``2^t``; ``t`` and ``N``
are iterated four times from ``N = sqrt(60 q / pi)``.  The second sum keeps
FLINT's tolerance relative to the first, about ``2^t sqrt(q / pi)``.  Both
sums are accumulated at ``-t + log2 sqrt(q) + 8`` bits, at least 32.  FLINT's
tail bound and per-term working precisions are unchanged, so the enclosure
stays rigorous; the tolerance and precisions are cost parameters only.  This
step deviates from FLINT's mapping of a target precision ``p`` to the
tolerance ``2^(mmax - p')`` with ``p' = 1.001 p + 2 bits(q)`` (FLINT 3.6.0
``src/acb_dirichlet/l_fmpq_afe.c``, ``acb_dirichlet_l_fmpq_afe``), which the
last two steps keep.  At ``|D| = 1e14 + 319`` that mapping targets
``2^-174``, while the first step needs about ``2^-49``; the estimated
truncation index falls from about ``6.9e7`` to about ``4.6e7``, and each term
is evaluated at about one limb of precision instead of three.  The sources
consulted select no such tolerance: PARI 2.17.4 ``classno2``
(``qfbclassno(D, 1)``) truncates the series of Cohen, *A Course in
Computational Algebraic Number Theory*, Prop. 5.3.14, at the index of
Cor. 5.3.16, works at 64 bits without a tail bound, and rounds.  The rule
is therefore a Silex cost parameter, adopted as an approved change of the
precision rule, and not a source's precision rule.

At ``|D| = 1e14 + 31`` a direct call of this function gives
``h = 14414435``, PARI's value.  A full proven run reaches this step only from
``|D| >= 2^54``, through the structure certificate route described below;
below ``2^54`` the reduced-form count above gives ``h(D)``.
With generation verified up to the Minkowski-type bound and ``h_cand = h``,
the computed relation lattice has index one in the full one, so it is
saturated at every prime.  The route stores a verified relation-saturation
record for every prime ``ell`` dividing ``h`` (none when ``h = 1``), backed
internally by a proof record that names the exact class number, not an
``ell``-local test, as its basis.  A prime that already carries a verified
``ell``-local proof keeps it.  Later gates, such as the Belabas--Friedman
audit, therefore see the same per-prime saturation records as for a
saturation-backed proof and can promote from them.

The relation modules of a class-group context keep dense ``n x n``
matrices modulo a word-size prime for a factor base of ``n`` generators
(three per context, 2 GiB each at ``n = 2^14``), and FLINT aborts the
process when such an allocation fails.  A factor base with more than
``2^14`` generators is therefore refused before anything is allocated:
building or installing it fails, and a class/unit transaction fails with
reason ``factor_base_size_limit_exceeded``, as ``silex-class-unit-instance``
prints in ``failure_reason``.  The limit is a fixed Silex choice with no
upstream source, so the same fields fail the same way on every machine.  The
proven base of the exact imaginary-quadratic route reaches the Minkowski-type
bound ``sqrt(|D| / 3)`` and passes the limit between ``|D| = 4e11`` and
``5e11``.  There a ``proven`` request keeps the compact relation base and is
certified by the structure certificate instead (next paragraphs); the
refusal reason stays for every other route that needs a base over the limit.

*Structure certificate (imaginary quadratic, ``proven``).*  When the base up
to the generation bound would exceed the limit, the route computes the class
group from the compact base (the staged relation rows with their exact
witnesses are the published relations; no relation outside the stage is
added) and then checks, in exact reduced binary quadratic form arithmetic,
that the published invariant generators ``g_j`` (products of factor-base
primes, with invariants ``d_j``) satisfy: the product of the ``d_j`` is the
exact class number ``h`` described above; each ``g_j^(d_j)`` is principal;
and for every prime ``ell`` dividing ``h`` no nonzero
``F_ell``-combination of the ``g_j^(d_j / ell)`` with ``ell | d_j`` is
principal.  The induced map from the direct sum of the ``Z/d_j`` to the
class group is then injective between groups of order ``h``, hence bijective,
so the ``g_j``, and with them the factor base, generate the class group.
The ideal-to-form isomorphism is Cohen, *A Course in Computational
Algebraic Number Theory*, GTM 138, Section 5.2.  The stopping rule, that
classes generating a subgroup of order exactly ``h`` generate the class
group, is Cohen, GTM 138, Algorithm 5.4.1 and its proof (pp. 240--242), and
Mosunov and Jacobson, *Math. Comp.* 85 (2016), Section 5; the class number
is the exact one above.  A relation lattice of index ``h`` alone
would not suffice, because the factor base may fail to generate the class
group (the ``Cl(-199)`` example of the route's design), which is why the
``ell``-step test is required.  The route publishes
``factor_base_generation_basis() == structure_certificate`` with
certification ``proven`` and no generation bound
(``factor_base_generation_certification_bound`` is false).  For
``x^2 + 1000000000039`` a ``proven`` request now succeeds in under a second
with ``h = 1113261`` (the factor base would have 23592 generators).  Proven
runs at ``|D|`` of order ``1e14`` and about ``1.8e16`` are tested;
``h(D)`` alone takes about a second at ``|D| = 1e14`` (by the count), and the
formula's cost, used from ``2^54``, grows like ``sqrt(|D|)``; ``fmpz_fits_si`` limits ``D`` to ``|D| < 2^63``.  When the
structure certificate fails, or the relation index is below ``h``, the run
fails closed with the generic reason ``class_unit_computation_failed``, with
no fallback.  A field of generic kind (a monic quadratic other than
``x^2 - d``) whose compact base stops short of the generation bound declines
the form route at plan time and uses the generic relation-base plan, as
before the route followed the family: the form plan would either lift the
base to the generation bound and witness every Hermite row (about 10 seconds
for ``x^2 - x + 25000008``, ``D = -100000031``, against milliseconds on the
generic route with its compact base) or need the structure certificate,
which is applied to radicand fields only.  So these fields take the form
route only for small ``|D|`` (``x^2 - x + 251``, ``D = -1003``, takes it;
``x^2 - x + 1007``, ``D = -4027``, does not).  A radicand field
(``x^2 - d``) in the same position, with ``|D| >= 2^17`` and a base up to
the generation bound within the limit, declines the form plan as well and
takes the generic relation-base plan and relation route, certified by the
factor-base honesty check like the ``x^2 - x + c`` field (basis
``minkowski_type``): lifting the base costs one witness per Hermite row of
the larger lattice, about 9 s against 5 to 10 ms for the generic route at
``D = -100000031``.  Below ``2^17`` the radicand field keeps the lifted
form route, which is the faster one there (the two routes cross between
``|D| = 7e4`` and ``1.4e5`` in single busy-machine runs, ``x^2 + d``
against ``x^2 - x + (d + 1) / 4``).  The bound ``2^17`` is a Silex cost
parameter with no upstream source; a radicand field whose base up to the
generation bound exceeds the limit keeps the structure certificate.  A proven request
on a field of generic kind (not the quadratic backend) that the form route attempts and
does not complete is retried once on the generic route (counter ``class_unit.imaginary_quadratic_family_fallback``),
with the plan, bound and audit fields reset as in the GRH small-field retry;
outputs are published only on success, and the proven label is unchanged.
Radicand fields have no such fallback.

The proven imaginary quadratic witness step needs, for each factor-base row,
the Hermite normal form of the row's ideal in the order basis ``(1, omega)``
of the maximal quadratic order.  On a field defined by ``x^2 + bx + c`` the
stored order basis need not be that basis: Silex builds ``omega`` from the
discriminant ``D`` and the field generator ``theta`` (``sqrt(D) = (2 theta -
Tr(theta)) / s`` for the integer ``s`` with ``Tr(theta)^2 - 4 N(theta) = s^2
D``), checks that it has trace ``t`` and norm ``(t - D) / 4``, and moves
Hermite rows and witness coordinates between the two bases by the unimodular
change of basis (determinant plus or minus one).  Silex builds it directly instead of
multiplying ideals, following Cohen (GTM 138): a prime above ``p`` is
``p Z + (omega - r) Z`` with its conjugate (Prop. 5.1.4); the product of
ideals of coprime norm is the primitive ideal ``A Z + (omega - s) Z`` (Lemma
5.4.5 with ``d = 1`` and Lemma 5.5.1), and an ideal ``m`` times a primitive
ideal of norm ``A`` has norm ``m^2 A`` (Prop. 5.2.1).  The root ``s`` is the
Chinese remainder combination of the roots of the individual prime powers,
each obtained from the stored root modulo ``p`` by the quadratic Hensel lift
(Thm. 3.5.3, Alg. 3.5.5 and 3.5.6).  The builder relies on one contract:
the factor-base prime of each column is ``p Z + (omega - r) Z`` for a root
``r`` (the stored root on a radicand field), and the conjugate column is
``p Z + (omega - (t - r)) Z``.  On fields of generic kind there is no cached
root: each prime is identified by comparing its Hermite normal form with
``p Z + (omega - r) Z`` for the two candidate roots, which determines it
exactly.  Once per prime the code checks this by comparing the prime's Hermite normal
form with that of ``p Z + (omega - r) Z``; a row that needs the root of a
prime failing the check is built by the ideal route.  Before the result is
used the code checks that ``A`` divides ``N(omega - s)`` and that ``s`` is
the selected root modulo every ``p`` dividing ``A``; with the norm ``A`` this
identifies the lattice with the product.  If the builder declines or a check
fails, the witness step uses the earlier ideal-arithmetic route, so the
proven statement is unchanged.

The relation search over the oriented imaginary quadratic base keeps one
prime ``P`` of each split ``p`` and omits its conjugate ``P'``.  On a maximal
order of degree 2, a prime ``P`` over ``p`` with ``e = f = 1`` leaves
``e f = 1`` for the rest, since the ``e f`` over ``p`` sum to the degree
(Cohen, GTM 138, Section 4.8), so ``p O = P P'`` with ``P' != P`` (Cohen,
GTM 138, Proposition 5.1.4 for quadratic fields).  A candidate ``alpha``
whose only ``p``-valuation the base cannot carry is ``k = v_{P'}(alpha) > 0``
is accepted as ``alpha / p^k``: since ``(p^k) = P^k P'^k`` and ``p`` is prime
to every other base prime, ``(alpha / p^k) = P^(v_P(alpha) - k)`` times the
other base primes unchanged, so the row has exponent ``v_P(alpha) - k`` at
``P`` and the stored generator is ``alpha / p^k``.  The valuation
``v_P(alpha)`` comes from the exact residue test.  The negative exponent
at the kept prime follows the reference ``buch1.c:sub_fact/add_fact``, where
the omitted conjugate is the negative exponent of the kept prime.  The row
is the factorization of the fractional principal ideal of the stored
generator, so the existing fractional-ideal relation checks apply
unchanged.  Elements that are not smooth are still rejected.

The reduction of the very large binary quadratic forms that the proven
imaginary quadratic witness step produces (forms of more than 9000 bits)
is a port of the recursive fast reduction of PARI 2.17.3
``src/basemath/Qfb.c`` (``pqfbred_1`` through ``pqfbred_rec``, lines
655--843, which implement Schönhage, "Fast reduction and composition of
binary quadratic forms", ISSAC 1991, pp. 128--133), with the switch to it
taken from ``qfbred_imag_av`` (lines 991--1002) and ``qfbredsl2_imag``
(lines 886--907).  Below the switch the earlier basecase reduction runs
unchanged.  The port deviates from PARI in one place: for a form with
``b < 0`` PARI negates the second row of the transformation matrix, which
gives determinant ``-1`` and the reduced form of the wrong class; Silex
conjugates the matrix by ``diag(1, -1)`` instead, so the determinant stays
``1``.  If a step of the fast path meets the condition where PARI raises
its internal error, the basecase reduction of a step fails, or the input
form does not take the reduced minimum at the computed vector, the
reduction falls back to the full basecase reduction.  Reduced forms, and so
class-relation rows, norms and labels, are those of the basecase; the
generator of a relation can differ from it by sign above the switch (by a
unit when ``D = -3`` or ``-4``).

An analytic ``hR`` proves a class/unit pair only when it is unconditional.
Silex has two unconditional routes: degree one, where the residue is exactly
one, and maximal orders of explicit quadratic-backend fields whose
discriminant satisfies ``|D| < 2^44`` (about ``1.76e13``), where the residue
comes from ``L(1, chi_D)``.  The size cap bounds the cost of the
evaluation, whose number of terms grows like ``sqrt(|D| prec)``.  The cap
itself does not depend on the precision, and fields with ``|D| >= 2^44`` use
the Belabas--Friedman fallback.  Silex evaluates ``L(1, chi_D)`` for the
primitive real character ``chi_D(n) = (D/n)`` (Kronecker symbol) of the
fundamental discriminant ``D`` with the approximate functional equation of FLINT
``acb_dirichlet_l_fmpq_afe`` (FLINT 3.6.0 ``src/acb_dirichlet/l_fmpq_afe.c``,
copyright (C) 2021 Fredrik Johansson, LGPL-3.0-or-later; the adapted code is
in ``src/zeta/zeta.cpp``).  It keeps FLINT's two sums, truncation rule, tail
bound, tolerances, and working precisions, and the result is a rigorous ball
enclosure.  It deviates from FLINT in three places: ``chi_D(n)`` is the
Kronecker symbol instead of a Dirichlet-group discrete logarithm, so no
Dirichlet group is built and the work grows like ``sqrt(|D| prec)``; the root
number is ``W(chi_D) = 1``, because the Gauss sum of a primitive real
character is ``sqrt(q)`` for even and ``i sqrt(q)`` for odd characters
(Davenport, *Multiplicative Number Theory*, Chapters 2 and 9); and the
incomplete gamma values are the closed forms ``Gamma(1, z) = exp(-z)``,
``Gamma(1/2, z) = sqrt(pi) erfc(sqrt(z))`` and ``Gamma(0, z) = E_1(z)``
(DLMF 6.2 and 8.4), evaluated with arb ball functions at block anchors and
obtained by Taylor stepping between them, where FLINT evaluates each term
from scratch.  The analytic imaginary-quadratic class number above also
evaluates the same sums with a tolerance sized for ``h(D)`` instead of
FLINT's precision mapping (first step of its ladder).

A ``proven`` class/unit computation of a real quadratic field uses this
``hR`` only in the index-one test: the quotient of the candidate ``hR`` by
the analytic ``hR`` must contain 1 and have its upper endpoint below 2.
That needs a relative radius well below 1/2, not the ``2^-(prec + 64)``
of the default evaluation, so the analytic ``hR`` for that test follows
the rule of the imaginary-quadratic ladder above: the accuracy is sized for
the test that consumes the ball, with a fallback that keeps every success
of the default.  It is computed in up to three steps:

#. ``L(1, chi_D)`` by FLINT's precision mapping at 16 bits; this ball is
   used when the index-one test passes on it;
#. the default evaluation, FLINT's mapping at ``max(prec + 64, 128)``
   bits, which is the evaluation made before the ladder;
#. the same at twice that precision, only while the test is undecided at
   the second step (the quotient contains 1 but its upper endpoint is not
   below 2).

Any failure of the first step moves on to the second, so the test
succeeds wherever the default evaluation alone succeeds.  At ``p`` bits
FLINT's mapping takes the tolerances ``2^(mmax - 1.001 p - 2 bits(q))``,
with ``mmax <= (1/2) log2(q/pi) + 1``, which the ``2 bits(q)`` term
absorbs, and rounds the value to ``p`` bits (the second tolerance enters
``L`` scaled by ``sqrt(pi/q)``).  Since ``L(1, chi_D) = 2 h R / sqrt(D)`` with ``h >= 1`` and
``R >= 0.2052`` (Friedman 1989, Theorem B), the tolerances lie below
``2^-p L(1, chi_D)`` and the relative radius of ``hR`` is a small multiple
of ``2^-p``, so at 16 bits the quotient ball for index one is about
``2^-14`` wide.  The tail bound and per-term precisions are FLINT's, so
every step gives a rigorous enclosure; the 16 bits are a cost parameter
only, adopted as an approved change of the precision rule, as for the
imaginary-quadratic ladder.  Other callers of the residue
(``zeta_residue``, ``zeta_log_residue``, ``zeta_class_regulator_product``
and the analytic finish) keep the default evaluation.

The stepping is Silex's own evaluator and uses no FLINT code.  Its closest
upstream analogue is in the same FLINT file: the term loop there has a
disabled branch that would continue each incomplete gamma value from the
previous term with ``_arb_gamma_upper_fmpq_step_bsplit`` (a source comment
says evaluating from scratch "seems to be faster"), and FLINT uses that
routine for the bit-burst refinement within each term.  That routine takes a
single step between two points, with its own number of terms, and sums the
Taylor series by binary splitting.  Silex instead fixes one polynomial per
block of consecutive indices: the coefficients are computed once at the
block anchor, each value in the block is a Horner evaluation, and one
truncation bound at the largest step covers the whole block.  Write
``a = (s + parity) / 2`` in ``{0, 1/2, 1}``, ``z_n = pi n^2 / q``, and for an
anchor ``z = z_{n0}`` put ``K = exp(-z) z^(a-1)`` and ``v = z_n - z =
(pi / q) (n - n0) (n + n0) >= 0``.  Substituting ``u = z + w`` in
``Gamma(a, z) - Gamma(a, z + v) = int_z^(z+v) u^(a-1) exp(-u) du`` and
expanding ``exp(-w) (1 + w / z)^(a-1)`` with the binomial series (DLMF 4.6.7,
absolutely convergent for ``0 <= w < z``) gives, for ``0 <= v < z`` (any
``v >= 0`` when ``a = 1``)::

    Gamma(a, z + v) = Gamma(a, z) + K sum_{m >= 0} p_m (-v)^(m+1) / (m + 1),
    p_m = sum_{j=0..m} |binom(a - 1, j)| z^(-j) / (m - j)!,

because ``binom(a - 1, j)`` is ``(-1)^j`` for ``a = 0``, ``(-1)^j binom(2j, j)
/ 4^j`` for ``a = 1/2``, and zero for ``j >= 1`` when ``a = 1``.  This is the
Taylor series ``sum_k c_k(z) v^k`` of ``Gamma(a, z + v)`` at ``z``.  Its
truncation is bounded by F. Johansson, "Rapid computation of special values
of Dirichlet L-functions", arXiv:2110.10583v1 (2021), section 3.2.2, Lemma 5
with ``j = 0``: for ``a`` complex, ``u > 0``, ``n >= 1`` and ``0 < R < u``,
``|c_n(u)| <= M_R(u) / (n R^(n-1))`` with ``M_R(u) = max_{|t-u|=R}
|t^(a-1) exp(-t)|``, and so for ``N >= 1`` and ``|x| < R``, with ``C = |x| /
R``, ``|sum_{n >= N} c_n(u) x^n| <= R M_R(u) C^N / (N (1 - C))``.  As in
FLINT ``arb_hypgeom/gamma_upper_fmpq_step_bsplit.c``, ``M_R`` is bounded by
``(u - R)^(a-1) exp(R - u)``, since on ``|t - u| = R < u`` one has
``Re t >= u - R > 0`` and ``a - 1 <= 0``.  A block keeps the terms with
``n = m + 1 <= M``, so its error is the tail from ``N = M + 1``, with ``R``
an exact power of two.  A block anchored at ``n0`` covers ``n0 <= n <= n0 +
B``, so ``v <= v_max = (pi / q) B (2 n0 + B)``.  Within it each value is the
anchor ball plus the degree-``M`` polynomial in ``-v`` evaluated in ball
arithmetic, with the bound at ``v_max`` added to the radius; the bound
increases with ``|x|``, so it covers every value of the block.  It is
computed in upward-rounded ``mag`` arithmetic from an upper bound of
``v_max``, the exact ``R`` and an upper bound of ``(z_{n0} - R)^(a-1)
exp(R - z_{n0})``.  A block is used only after checking ``R < z_{n0}``
against a lower bound of ``z_{n0}`` and ``v_max < R`` against an upper bound
of ``v_max``, so the lemma's hypotheses hold for the exact values, including
for ``a = 1`` (where ``Gamma(1, .)`` is entire but the stepper still never
uses ``R >= z_{n0}``).  The first anchor is a direct evaluation and each
later anchor is the stepped value at the end of the previous block, so by
induction every value is a ball containing the exact ``Gamma(a, z_n)``.

The coefficients ``p_0, ..., p_{M-1}`` of a block are computed in ``O(M)``
ball operations by recurrences whose operands are all positive, so they
involve no cancellation.  The ``p_m`` are the coefficients of
``f(w) = exp(w) (1 - w / z)^(a-1)``.  For ``a = 1``, ``p_m = 1 / m!``.  For
``a = 0``, splitting off ``j = 0`` in the sum above gives ``p_m = 1 / m! +
p_{m-1} / z`` with ``p_0 = 1``.  For ``a = 1/2``, comparing coefficients in
``f'(w) = f(w) (1 + (1 - a) / (z - w))`` gives ``(m + 1) p_{m+1} = p_m +
(1 - a) S_m / z`` with ``S_m = p_m + S_{m-1} / z`` and ``S_{-1} = 0``.
Eliminating ``S_m`` gives ``z (m + 1) p_{m+1} = (z + m + 1 - a) p_m -
p_{m-1}``, which is Johansson's recurrence (section 3.2.2, eq. (22))
``u (n + 1) (n + 2) c_{n+2} + (n + 1) (n + 1 + u - a) c_{n+1} + n c_n = 0``
for the Taylor coefficients ``c_{m+1} = (-1)^(m+1) K p_m / (m + 1)``,
derived from the differential equation ``u y'' + (u + 1 - a) y' = 0`` of
``y = Gamma(a, u)`` (the paper prints ``y`` for ``y'`` in this equation;
only the corrected form yields eq. (22)).  FLINT uses that recurrence in matrix form in
``gamma_upper_taylor_bsplit``.  The rounding errors of the recurrences are
carried in the balls, so the coefficients are enclosures of the exact
``K p_m / (m + 1)`` at any precision.

The block plan is chosen in floating point and affects only the width and the
cost, not the validity, of the enclosure.  ``R`` is a power of two below
``z``, as in FLINT ``arb_hypgeom_gamma_upper_taylor_choose``.  For each
number of terms ``M`` up to a cap of 48, the longest ``B`` for which some
such ``R`` meets the anchor tolerance with ``C <= 1/2`` gives an estimated
cost per value, and the ``M`` of least cost is kept; for its ``B``, ``R`` is
the power of two that needs the fewest terms, with ``M`` chosen as in FLINT
``mag_geom_choose_N``.  The anchors carry extra guard bits (an estimate of
the binary length of the number of chained anchors) and the coefficients
carry extra bits for the cancellation in the Horner sum, which also affect
only the width.  Costs are in units of one Horner step (an ``arb_mul`` and
an ``arb_add``, about 35 to 70 ns from 64 to 512 bits).  A block costs 64
(setup) plus ``M (M + 1) / 2`` for its coefficients, and each value in it
``M + 4``.  The ``M (M + 1) / 2`` is the cost of the earlier dot-product
coefficient setup, which the plan was tuned with; the recurrences take
about ``2 M`` steps, and the plan has not been retuned for them.  A block is used only when that cost per value is below the
estimated cost of a direct evaluation, a lower envelope of FLINT timings at
64 to 512 bits: about 8 for ``exp(-z)`` (``a = 1``), ``50 + 4 z`` for
``sqrt(pi) erfc(sqrt(z))`` (``a = 1/2``) and ``100 + 30 z`` for ``E_1(z)``
(``a = 0``), dropping to the constant once FLINT can use the asymptotic
expansion.  These constants, the cap of 48 terms (caps from 32 to 96 were
timed on ``D = 31333`` at the precision of its proven class-unit
computation, with the earlier plan that used the longest block at the cap
and no cost test; 48 was the fastest there, and the sweep was not repeated
with the cost-based plan), and the minimum block of four steps
are measured speed thresholds, not proof parameters: they decide only where
blocks are used.  Without the cost test, cheap direct evaluations
(``exp(-z)``, and ``erfc`` at small ``|D|``) were measured to get slower with
stepping.  An index where even the shortest block would need more than the
cap is evaluated directly.

When the ``L``-value ball is not finite and positive, the quadratic route
falls back to Belabas--Friedman, and the value is then GRH-conditional like
any other; certification uses the route that actually produced the value, not
the field type.  Every other ``hR`` comes from the Belabas--Friedman
evaluation (K. Belabas and E. Friedman, "Computing the residue of the
Dedekind zeta function", *Math. Comp.* 84 (2015), 357--369, Theorem 1), whose
truncation-error bound assumes GRH.  Such an ``hR`` is therefore at most
``grh`` evidence: the analytic check is recorded with
``analytic_class_regulator_certification() == grh``, it never
marks units, the regulator, or relation saturation as proven, and it never
promotes a result to ``proven``.  For degree three and higher a ``proven``
request succeeds only through the saturation route above (generation, proven
units, and saturation at every ``p | h_cand``, following Hecke's
``_class_group_proof``) and otherwise fails closed.  Silex deviates from
Hecke's routine in two documented, conservative ways: it proves the unit
group first (as Hecke's ``_unit_group_proof`` does) and then runs the class
saturation against the proven units, instead of saturating relations and
unproven units jointly; and when an ``ell``-local test finds a missing root it
fails closed instead of enlarging the relations as Hecke's ``saturate!``
does.  Inside the paired transaction a Belabas--Friedman index-one check only
selects the candidate pair to prove; the unit group is then proven from the
regulator lower bound and unit saturation, and the class group by
saturation.  A failed saturation proof leaves the candidate units and class
group unchanged.

A Belabas--Friedman check recorded after an unconditional one (for example a
BF audit of a quadratic field already proven through ``L(1, chi_D)``) keeps
the unconditional label.  A Belabas--Friedman evaluation never serves as a
proof component; in degree one the Belabas--Friedman entry points use the exact
value ``hR = 1`` and evaluate no Belabas--Friedman series.  Outside degree one
a Belabas--Friedman check is recorded against unproven units only as the
``grh``-mode acceptance record described below.  Because the Belabas--Friedman
value no longer contributes to a degree-three-or-higher ``proven`` result, such
results report ``analytic_class_regulator_status()`` and
``zeta_bf_proof_status()`` as ``not_checked`` unless an audit is requested
separately; these statuses are audit records, not proof components.

A ``grh`` request for a paired class/unit transaction sizes the factor base
with the GRH bound, the minimum of the Belabas--Diaz y Diaz--Friedman
criterion and Bach's bound, as Hecke v0.38.6
``src/NumFieldOrd/NfOrd/FactorBaseBound.jl:factor_base_bound_grh`` does.
The Belabas--Diaz y Diaz--Friedman bound is a cutoff at which an Arb
comparison proves the criterion of Belabas--Diaz y Diaz--Friedman 2008,
Section 3; it is the smallest such integer cutoff unless a near-tie that
Arb cannot decide at a bisection midpoint leaves a larger proven one.  Silex finds it as PARI 2.17.3
``src/basemath/buch2.c:Buchall_param`` (lines 3810-3817) finds its
``LIMC2``: doubling the cutoff from 2 until the criterion holds, then an
exact bisection on the integers.  Unlike PARI, which compares doubles with a
small slack, every comparison is an interval comparison, and a cutoff where
the bisection cannot decide the comparison counts as one where the criterion
is not proven, so the result is always a proven cutoff.  Hecke's search
instead doubles from 100 and stops its dichotomy at a step below 100, so its
bound is never below about 50.  When the Belabas--Diaz y Diaz--Friedman
criterion cannot be computed or decided, the GRH bound is Bach's bound
alone, and the generation record names Bach's theorem.  This happens for a
non-monic defining polynomial, since the criterion's residue-degree route
needs a monic integral one, for a residue-degree failure, when an interval
comparison in the doubling, or in the bisection at a cutoff at or above
Bach's bound, cannot be decided, and when the doubling passes ``2^52``.  (In
the bisection case the search would otherwise return a bound above Bach's,
so the GRH bound is Bach's either way.)  The factor base is then built to that GRH bound, doubled until
the base has more than 20 prime ideals.  Bach's theorem
does not depend on the criterion, and Belabas--Diaz y Diaz--Friedman 2008,
Section 3, itself takes Bach's bound once its search passes it.  The search also
stops, as an intentional deviation from that rule, once the criterion fails
at a cutoff at or above Bach's bound; since the search statistic is
non-decreasing in the cutoff, this leaves the minimum unchanged.  A ``grh``
request on a non-monic presentation still fails closed today, because prime
decomposition, and so the factor base, also needs a monic integral defining
polynomial.

On a maximal order of degree two to twenty, a ``grh`` transaction first runs
on a smaller factor base, sized as PARI 2.17.3
``src/basemath/buch2.c:Buchall_param`` (lines 3810-3823) sizes its own: with
the default Bach constant ``LIMC`` is the GRH bound ``LIMC2``, raised to
``nthideal(N)`` for the degree ``N`` (lines 603-637), with no minimum number
of prime ideals.  PARI also caps ``LIMC2`` at ``LIMCMAX = 4 log^2 |D|``
(lines 3774 and 3818); that cap is not a bound under which GRH gives
generation, and Silex does not apply it.  ``nthideal`` scans the rational primes that are not inert
and updates a list of ``N`` norms in place, one residue-degree group at a
time; the update overwrites entries, so the result is not in general the
norm of the ``N``-th smallest non-inert prime ideal (for ``x^3 - 2`` it is
17, where that norm is 5).  Silex computes it with the routine its
``proven`` factor-base plan uses, which reproduces that update.  Through
degree eight the bound is that one, as in the reference.  A result on a base
below the proven generation requirement then records unconditional
generation as unavailable and GRH generation at the GRH bound (basis
``bdf`` or ``bach``), where the minimum-size base might have verified
generation to the requirement.  Above degree eight Silex adds one floor:
when the proven generation requirement is at most the
minimum-size bound below, the bound is at least that requirement, so the
generation record is the one the minimum-size base would give.  When the
requirement is above the minimum-size bound, neither base reaches it: both
record unconditional generation as unavailable and GRH generation at the
GRH bound, so the floor is not applied.  Above degree eight the smaller base
is not tried when the requirement cannot be computed.  The smaller base is
tried only when its bound, the largest of the GRH bound, ``nthideal(N)`` and
the requirement where the floor applies, is below the minimum-size bound (the GRH bound
doubled until the base has more than 20 prime ideals); it contains every
prime ideal of norm at most that bound.  At degree 13 to 20 it is also not
tried on a field that looks Galois and whose discriminant has two or more
distinct prime factors (for an abelian field, a conductor with two or more distinct prime
factors): on the
measured rows of that kind the attempt refilled its relations for several
rounds at an unchanged index bound and cost more than the smaller base
saved.  The field looks Galois when, at each of four primes ``p`` from 101
up at which the defining polynomial is squarefree, its irreducible factors
modulo ``p`` all have one degree, as they must in a Galois field (the Galois
group permutes the prime ideals above ``p`` transitively, and by
Dedekind-Kummer their residue degrees are those factor degrees).  The
discriminant test takes roots of ``|D|`` until it is no perfect power and
tests the root for primality.  Both tests are necessary conditions only; a
misclassified field runs on the other base, which changes the cost, not the
result contract.  The degree limit and this test are Silex's, not the
reference's: PARI sizes its base this way at every degree.  The attempt may use
at most ``max(L, 2 KC + 2 RU + RELSUP)`` relations, where ``KC`` and ``L``
are the numbers of prime ideals in the smaller and the minimum-size base,
``RU = r1 + r2`` and ``RELSUP = 5``.  ``2 KC + 2 RU + RELSUP`` is the
relation count at which PARI 2.17.3 ``buch2.c:Buchall_param`` stops its
small-norm relation search (line 3905, with ``RELSUP`` at line 28 and
``RU`` at line 3785); Silex's ``small_norm_relation_cap`` uses the same
count.  PARI uses that count only to stop its small-norm search, and it
counts every stored relation there (``cache.last - cache.base``), including
the rank-neutral ones ``add_rel_i`` keeps through ``relsup`` or as random
relations (``m && in_rnd_rel``, lines 2349-2356).  It then keeps adding
random relations until ``need`` is 0: full relation rank (line 4047), full
unit rank (``RU-1-zc``, line 4061), and the ``compute_R`` check, since
``need`` is set back to 1 when a pass adds no relation (line 4112) or when
``compute_R`` returns ``fupb_RELAT`` (line 4125).  Using the count, with
the floor ``L``, as the relation cap of the attempt is a Silex choice, not
a reference rule.  The cap counts every stored relation
except Galois images and the relations stored while the relation matrix has
less than full rank that do not raise its rank: those are left out of the
cap, so the budget is spent on relations that raise the rank or come at
full rank.  Leaving them out is also a Silex choice; PARI's count includes
them.  At most twice the budget of them is left out (a Silex bound,
so the attempt stores at most about three times its budget of relations
other than Galois images); on the measured corpus rows the most left out
was 1.15 times the budget.  Counting them, the first slice of
``x^8 - 2`` spent its 39 relations at rank 10 of 12, 29 of them
rank-neutral, and the transaction fell back to the minimum-size base.
The floor ``L`` keeps the earlier budget, which left the relation
matrix rank-deficient on some fields (``x^3 - 11x^2 - 5x + 16``: rank 12
of 17 after 22 relations).  The attempt may also test at most eight
candidates per budgeted relation; this candidate cap bounds the main
relation search and each LLL slice.  It is a measured Silex budget, not a
reference rule: the largest use measured on the corpus rows in an LLL slice
was about four candidates per budgeted relation (the main search was
checked only against a five-times cap, which gave equal output).  Each budget is
lowered to the requested ``max_relations`` or ``max_candidates`` when that
is smaller.  If the attempt does not
publish, for any reason, it is discarded and the transaction runs on the
minimum-size base exactly as it would without the attempt; only that run's
outcome is reported, but after a fallback the stage timings and the profile
counters include the discarded attempt.  PARI instead enlarges ``LIMC`` and retries; the
fallback to the minimum-size base is Silex's.  The analytic index-one
validation that accepts a ``grh`` result is the same on both bases.  On the
measured degree-one to degree-twenty rows the published class group, unit
rank, regulator, certification and generation records are the same as
with the minimum-size base alone, the regulator up to the radius of its
enclosure; class-group generators and unit representatives come from a
different base and were not compared.
Before that fallback, once the attempt's relation search can add nothing
more (an extension slice fails or appends no relation, for example because
the relation budget is spent) and its last validation of a full-rank
candidate failed with an index bound ``idx``, ``1 < idx < 20``, the attempt
saturates its units at the primes ``p < 2 idx``, in increasing order until
one saturates (``saturate!`` with ``stable = 3.5``, see the unconditional
unit proof below), rebuilds the presentation and runs the same ``grh``
validation again, repeating while the index bound decreases.  This is the
small-index loop of Hecke v0.38.6
``src/NumFieldOrd/NfOrd/Clgp.jl:_class_unit_group`` (lines 267-281), which
``unknown`` requests already run in ``src/order_unit/compute.cpp``.  The
reference runs it after every failed validation and asserts that some prime
saturates and that the index bound decreases; Silex runs it in ``grh`` mode
only at that stall of the smaller-base attempt, where the attempt would
otherwise be discarded, and stops the loop, and so falls back, where the
reference asserts.  Run after every failed validation, it made 12 of 112
measured ``grh`` rows that publish on the smaller base without it 1.3 to 5
times slower in callgrind Ir.  Saturation only proposes units and class
relations; the validation that accepts is unchanged.  On
``x^3 - 12x^2 - 15x - 1`` the attempt (bound 13) stops at its relation
budget with candidate ``hR = 2R`` and index bound 3; saturation at 2 adds
the missing unit and the attempt publishes, where it fell back to the
minimum-size bound 144 before.
In degree three and higher and for real quadratic fields, factor-base
generation may rest on GRH.  The grh base contains every prime ideal of norm
at most its build bound, inert primes and both primes of a split pair
included, and that build bound is at least the undoubled GRH bound.  Under
GRH such a base generates the class group: Belabas--Diaz y Diaz--Friedman
2008, Corollary 2.2, assumes the Riemann hypothesis for the ``L``-functions
of the nontrivial class-group characters; Bach 1990, Theorem 4 (with
conductor one, ``12 log^2 |D|``) and the remark following it (p. 376,
``6 log^2 |D|`` in degree two), assumes it for ``zeta_K`` as well.  Silex
records this as a separate GRH generation record on the factor base, written
only when the grh policy builds the base.  It never sets
``factor_base_generation_status()`` to ``verified`` and is not the
relation-search honesty receipt, so public generation readers and every
``proven`` route still see only unconditional generation, and a ``proven``
promotion still requires generation verified up to the proven generation
requirement (``factor_base_class_group_bound``, or Zimmert's twin-class
bound where it applies).  When the GRH-sized base reaches that
requirement anyway, generation is recorded unconditionally as before.  If the
GRH generation record cannot be written, the ``grh`` transaction fails
closed.  As in PARI 2.17.3
``src/basemath/buch2.c:Buchall_param``, where the primes up to the
``GRHchk`` bound generate the class group under GRH, and Hecke v0.38.6
``src/NumFieldOrd/NfOrd/Clgp.jl:_class_unit_group``, fields such as
``x^3 + x + 200`` and ``x^2 - 100003``, whose Minkowski-type bound is far
above the GRH bound, are therefore accepted in ``grh`` mode.  Relation and
unit completeness then rest on the analytic index-one test: an enclosure of
``h_cand R_cand / hR`` whose upper endpoint is below two, as in Hecke
``_validate_class_unit_group`` and PARI's ``bad_check``.  With a
Belabas--Friedman ``hR`` that test holds under GRH (Belabas--Friedman 2015,
Theorem 1).  In ``grh`` mode the test first evaluates ``hR`` coarsely: the
Euler-product cutoff is the smallest one whose Theorem 7 error bound
(Belabas--Friedman 2015, Theorem 7, with ``beta`` from equation (16) and
``sigma = 1 + 1/sqrt(log D)``) is below 1/4 - 2^-20, an absolute error on
``log hR`` that is enough to decide an index below two (footnote 1 of the
paper; PARI ``buch2.c:primeneeded`` uses the same 0.25).  The margin 2^-20
is reserved for numerical error.  When the coarse value shows an index
above one, the validation index bound applies a single-integer rule to an
enclosure of ``h_cand R_cand / hR``: the enclosure must hold a single
integer ``k`` (the ceiling of the lower endpoint equals the floor of the
upper one) and factor-base generation must hold under GRH, so that the
quotient is the class/unit index and equals ``k``; the bound is then the
ceiling of the upper endpoint, as with the default value, which gives the
same integer whenever its own enclosure has its upper endpoint in
``(k, k + 1)``.  The rule is applied first to the coarse enclosure, which
then gives the bound itself.  When the coarse enclosure instead has least
integer at least two, the index is at least two under GRH, no narrower value
can show index one, and the coarse bound ``B`` (the ceiling of the upper
endpoint) is kept where the refined value would need a scan, for ``B``
below ``2^19``.  ``B`` bounds the index from above because the coarse value
encloses ``hR`` (Belabas--Friedman 2015, Theorem 7) and the quotient is the
integer index under the generation prerequisites; every consumer of the bound
needs only an upper bound.  Hecke ``_validate_class_unit_group`` likewise
feeds its ``idx < 20`` test from a residue at tolerance ``log(2)/2``, which
is coarser than the 1/4 used here.  Only a coarse enclosure with no integer,
non-finite ends, or failed GRH prerequisites, or ``B`` at least ``2^19``,
reaches the next step (in degree two the default value that decides after
the refined step is the same coarse value, with the same bound, so the
default route's value is computed only if the coarse value gave no bound): with coarse
index bound ``B``, the validation index bound tries a refined value of
the same route, whose Theorem 7 bound is below ``1/q - 2^-20`` with
``q = max(8, 2B)``, under the same rule, and only then when ``B`` is below
``2^19``.  Under GRH those cases do not arise from a consistent
enclosure, so the refined value is in practice reached only when GRH or the
prerequisites are inconsistent with the computed data.  ``q`` only schedules the work: with the index ``k <= B`` and a relative width about ``2/q``,
the enclosure is at most about one unit wide.  It is Silex's choice,
measured on the ``grh`` corpus, not taken from a source.  If the scan finds no cutoff up to 20007, the refined value finds none for
``1/q``, or its enclosure holds two or more integers or none, the default
zeta route computes the value (so such fields pay up to part of one or two
extra analytic evaluations).  A field whose default route fails can
therefore be accepted under GRH when the coarse value shows index one.
In degree two the default value of a ``grh`` request takes the cutoff of
the validation target of Hecke v0.38.6
``src/NumFieldOrd/NfOrd/Clgp.jl:_validate_class_unit_group``, which takes
its residue at tolerance ``0.6931/2`` in every degree including two, with
``2^-20`` of it reserved for the numerical radius as in
``Zeta.jl:_residue_approx_bf``.  The cutoff is the least multiple of 9
whose Theorem 1 error bound (Belabas--Friedman 2015) is below
``0.6931/2 - 2^-20``, found by doubling from 72 and bisecting, the search of
the ``proven`` validation enclosure in degree three and higher.  The
default route's own target, ``2^-b`` with ``b`` the precision divided by 32
and clamped to ``[2, 20]`` (``2^-4`` at precision 128), is not reached
below 20007 on large real quadratic discriminants, which then ran to that
maximum.  The validation target is enough for the index-one test: an error
below ``(1/2) log 2`` keeps the enclosure of ``h_cand R_cand / hR`` below
two at index one (footnote 1 of the paper).  For
``x^2 - x - 250000000002`` (``D = 1000000000009``) the cutoff is 3852,
error bound 0.346, instead of 20007, error bound 0.118.  The value is
wider, so an index bound above one taken from it can be larger; every
consumer of that bound needs only an upper bound.  When no cutoff up to
20007 reaches the validation target, the precision-target route is taken
as before.  When the coarse index-one value is already computed at the
request's precision, the default value is that coarse value instead of a
second evaluation: its Theorem 7 error bound plus numerical radius is
below ``1/4``, inside the validation target ``0.6931/2``, and it encloses
``hR`` under GRH like the Theorem 1 value.  Where the coarse value gives
no index bound, the default route's value is computed and decides, so
every remaining failure still comes from that value; a degree-two request
whose default route would have failed numerically can now get its bound
from the coarse enclosure, which meets the same validation target.  The recorded audit is then the
coarse one; for ``D = 1000000000009`` it has cutoff 3465, error bound
0.2496 and work precision 64.  The
``proven`` validation enclosure itself excludes degree two, where a
``proven`` request has the unconditional ``L(1, chi_D)`` value, and stays
off for ``grh``, where it would also turn off the coarse and refined
values.  This is a user decision of 2026-10-31.
A ``grh`` request takes the coarse value, then (when the coarse bound is not
kept as above) the refined value, and the default route's Belabas--Friedman ``hR`` when neither decides, in
every degree above one, including a quadratic field written as ``x^2 - d``,
which also has the unconditional ``L(1, chi_D)`` route.  A ``proven``
request on a real quadratic field tries the relation-saturation proof at
every prime dividing ``h_cand`` first, as PARI 2.17.3 ``bnfcertify``
proves the class group (``src/basemath/buch3.c:primecertify``), and runs the
``L(1, chi_D)`` index-one test only when saturation does not decide (user
decision of 2026-11-09); such a result then records no analytic check.
Other ``proven`` requests and the public zeta gates keep the
``L(1, chi_D)`` route first.  Hecke v0.38.6
``src/NumFieldOrd/NfOrd/Clgp.jl:_class_unit_group`` takes the
Belabas--Friedman residue (``zeta_log_residue``, ``Zeta.jl``) for every
degree including two.  PARI 2.17.3 ``quadclassunit``, which is
GRH-conditional, approximates ``hR`` by a truncated Euler product with no
explicit error bound (``src/basemath/buch1.c:compute_invresquad``).
Neither has an unconditional evaluation on this path.  A ``grh`` result
does not use the unconditionality of ``L(1, chi_D)``, whose cost grows like
``sqrt(|D|)``, while the Belabas--Friedman cutoff is set by the precision:
on the real quadratic benchmark rows from ``|D| = 840`` to ``4e5`` the
coarse value took under about 1 ms, against 35 to 120 ms for
``L(1, chi_D)`` at ``|D| = 4e4`` to ``4e5``.  Silex has no ``|D|``
crossover, so the recorded completeness basis of a ``grh`` result does not
depend on ``|D|`` or on how the field is presented.  Such an acceptance is not a
relation-saturation proof: ``relation_saturation_status()`` is not set to
``verified`` by it.
The pair is published with both labels ``grh``, and the analytic check that
accepted it is recorded on the published class group with its own
conditionality.  ``analytic_class_regulator_certification()`` is ``grh``,
since the accepting ``hR`` is a Belabas--Friedman value (the coarse value
when it shows index one, the refined value when its enclosure holds the
single integer one, or else the default zeta route's Belabas--Friedman
evaluation), and the BF audit data of that evaluation is recorded as well: its error bound, cutoff, maximum cutoff, and
precisions (``zeta_bf_proof_record()``).  The record is
informational.  The ``grh`` transaction never changes or promotes the
class-group or unit labels, and the record does not change the public zeta
and BF gates, which still fail closed in degree three and higher unless
saturation is proven.  A later explicit
``try_certify_with_units(units, proven)`` with proven units can still promote
a real-quadratic ``grh`` class group to ``proven``: it first tries the
relation-saturation proof at every prime dividing ``h_cand``, and when that
does not decide it evaluates the unconditional ``L(1, chi_D)`` value itself,
and the index-one test against it, with generation verified up to the
Minkowski-type bound, gives ``h_cand = h`` and ``R_cand = R_K``
unconditionally.  A ``grh`` run whose
base covers only the GRH bound has no unconditional generation, so that
promotion fails for it.  For an
imaginary quadratic field with ``|D| < 2^34`` the ``grh`` route uses an exact
class number, counted from the reduced forms as on the ``proven`` route
above, instead of an analytic value.  Its GRH dependence is in
factor-base generation, which is checked only up to the GRH bound, and it
records no analytic check.  Counting the reduced forms takes time growing
like ``sqrt(|D|)``, so from
``|D| >= 2^34`` an imaginary-quadratic ``grh`` request takes ``h`` from the
GRH relation lattice and the analytic index-one test, like every other degree;
there the test uses a Belabas--Friedman ``hR``.  The cutoff ``2^34`` was
measured on an idle machine over ``|D|`` from about ``2^30`` to ``2^44``
(:doc:`../development/class_number_route_cutoff`).  The
degree-one ``grh`` route uses the exact degree-one route described below and
records none either.

A ``grh`` request on a maximal imaginary quadratic order takes the
imaginary quadratic form relation search, with the factor-base bound of the
``grh`` policy; the earlier LLL route is kept only as a fallback.  The form
base does not contain every prime ideal up to the GRH bound.  The GRH
generation record is written by proof targets instead: for each prime
``p`` up to the bound, one prime of a split pair (the other is its inverse
class), no inert prime ``p`` with ``p^2`` up to the bound (``pO`` is
principal), and every ramified prime; this is the per-prime test of the
unconditional generation check, and the record needs the build bound to reach
the GRH bound.  When the form base also reaches the unconditional bound,
generation is recorded as unconditional, so a ``grh`` result can report
generation basis ``minkowski_type`` with certification ``proven``; the
class/unit labels stay ``grh``.  Staged rows are admitted with an exact
principal generator each, without the structure certificate.  For
``|D| >= 2^34`` the search stops at a checkpoint once the candidate lattice
passes the index-one test (the validation's own test, with a
Belabas--Friedman ``hR``), as PARI's ``buch1.c`` ``get_R`` continues the
search while the index test fails; the validation then repeats the test
independently.  If the form route fails at run time the request is rerun
once on the LLL route (counter
``class_unit.imaginary_quadratic_grh_form_fallback``); the published class
group generators and presentation can differ between the two routes.

Each published class group reports where GRH entered, component by
component, through ``factor_base_generation_certification()``,
``factor_base_generation_basis()``,
``factor_base_generation_certification_bound()``,
``class_unit_completeness_certification()`` and
``class_unit_completeness_basis()``; ``silex-class-unit-instance`` prints the
same values in its ``class_group`` object.  Generation is ``proven``, with
basis ``minkowski_type`` or ``zimmert_twin_class`` and the proven generation
requirement, when ``factor_base_generation_status()`` is ``verified``, or
with basis ``structure_certificate`` and no generation bound on the
imaginary quadratic structure certificate route above, where the status is
not ``verified``; it is ``grh`` when only
the GRH generation record above holds, with basis ``bdf`` or ``bach`` for the
theorem that gave the GRH bound and that bound before the factor-base size
doubling.  A ``grh`` generation basis ``bdf`` assumes the Riemann hypothesis
for the ``L``-functions of the nontrivial class-group characters
(Belabas--Diaz y Diaz--Friedman 2008, Corollary 2.2); ``bach`` assumes it for
``zeta_K`` as well (Bach 1990, Theorem 4).  Completeness of the relations and
units is stated relative to generation, because the index argument needs a
generating factor base.  It is ``grh``, basis ``belabas_friedman``, when the
pair was accepted against a Belabas--Friedman ``hR``, whose error bound
assumes the Riemann hypothesis for ``zeta_K`` and for ``zeta_Q``
(Belabas--Friedman 2015, Theorem 1).  It is ``proven`` when the pair was
accepted against an unconditional ``hR`` (``unconditional_analytic``, which no
public transaction reaches now that a ``grh`` request takes the
Belabas--Friedman value) or the exact imaginary-quadratic
class number
(``exact_class_number``; reported only by a ``grh`` request on an imaginary quadratic field with ``|D| < 2^34``), and for a ``proven`` class group or
the exact
degree-one route (``unconditional_certification``).
``certification_status()`` stays the requested label: a ``grh`` result whose
two components are both ``proven`` still reads ``grh``.  Per route:

.. list-table::
   :header-rows: 1

   * - ``grh`` route
     - Generation
     - Completeness
   * - Degree one
     - ``proven`` (``minkowski_type``)
     - ``proven`` (``unconditional_certification``)
   * - Imaginary quadratic, ``|D| < 2^34``, exact class number
     - ``grh``, or ``proven`` when the base reaches the proven bound
     - ``proven`` (``exact_class_number``)
   * - Imaginary quadratic, ``|D| >= 2^34``, Belabas--Friedman
     - ``grh`` or ``proven``
     - ``grh`` (``belabas_friedman``)
   * - Real quadratic, Belabas--Friedman (any presentation and ``|D|``)
     - ``grh`` or ``proven``
     - ``grh`` (``belabas_friedman``)
   * - Degree three and higher
     - ``grh`` or ``proven``
     - ``grh`` (``belabas_friedman``)

The ``ell``-local test takes the Smith-invariant ``beta`` rows (compact power
witnesses of invariant generators whose invariant ``ell`` divides), the free
units, and the torsion generator when ``ell`` divides the torsion order, and
requires their ``ell``-th-power characters at degree-one primes ``q`` with
``ell | q - 1`` to reach full rank modulo ``ell``.  This row choice follows
PARI 2.17.3 ``src/basemath/buch3.c:check_prime`` and ``primecertify`` (the
``bnfcertify`` local check); the torsion row matches Hecke v0.38.6
``src/NumFieldOrd/NfOrd/Clgp/Saturate.jl:compute_candidates_for_saturate``,
which adds the torsion generator when ``ell`` divides the torsion order.
Where Hecke would enlarge the relations with ``saturate!`` and repeat, Silex
fails closed: an ``ell`` whose local test does not reach full rank within the
auxiliary-prime bound is recorded as ``unavailable`` and does not promote.
A caller of ``try_prove_relation_saturation_with_units`` chooses that bound.
Inside a ``proven`` paired class/unit transaction, the saturation proof run at
analytic index one has no fixed bound: as
in ``primecertify``, which walks every prime ``q = 1 mod p`` up to
``ULONG_MAX`` until the matrix has full rank (2.17.3 ``buch3.c`` lines
1086--1146), the test runs over the whole machine-word range of ``q``.  The
pair it proves passed the Belabas--Friedman index-one test, so under GRH its
relations are saturated and the scan stops at full rank.  Every auxiliary
prime it uses is checked as before.  Silex has no time limit of its own: a
request whose scan runs longer is stopped only by the caller's time or memory
limit, and a stopped request publishes nothing, so no result is labelled
``proven``.  For example, ``Q(sqrt(1575029))`` (``h = 89``) needs
``q = 2671``: the only ``q = 1 mod 89`` below 1000 is 179, which is inert.
Each certification entry point is transactional; a failed call restores all
class-group certification metadata, including the unit and regulator proof
statuses.  A successful ``try_prove_relation_saturation_with_units`` call
means only that its ``ell`` verified; the relation-saturation status becomes
``verified`` only once every ``p | h_cand`` is covered.

The ``beta`` row of an invariant generator ``g_i`` is formed from its
relation coefficients: a vector ``c_i`` for which ``c_i R``, with ``R`` the
relation matrix, is the factor-base exponent vector of ``g_i^{d_i}``, so the
product of the relation generators to the powers ``c_i`` generates
``g_i^{d_i}``.  The presentation's ``c_i`` comes
from the Smith transform and can exceed the reduced size by orders of
magnitude (figures below), which makes the
compact witness, and its images at the auxiliary primes, too large to use.
Measured on commit 49dfe1d with a temporary, uncommitted print of the
maximum coefficient bit size, on a busy machine: over the 11 beta rows
reduced in ``t-silex-class-unit-matrix``, the raw coefficients are at most
414 bits (286 to 414 bits for the rows with 42 relations) and the reduced
ones at most 12 bits (2 to 12 bits for those rows).  Larger presentations
were not measured.
Silex size-reduces ``c_i`` against an LLL-reduced basis of the relation
kernel, or of a sublattice of it on the row-subset attempt described below,
before forming the witness.  If the basis that yields the unit
candidates is already built, it is reused.  Otherwise a kernel with at least
two rows over a presentation with more than 32 generators takes the
extension route first: the reduction of ``[c*A | I]`` for the
presentation's relation matrix ``A`` as for the small-kernel helper of the
``proven`` analytic finish above, with the same two exact checks, accepted
only when ``fmpz_mat_is_reduced`` certifies the kernel rows with FLINT's
default parameters.  The route relies on that certificate, not on FLINT's
final reducedness check of the whole reduced matrix, so it first takes the
rows of the double-precision phase of the finish's variant
(``fmpz_lll_d_with_removal_knapsack`` for entries of at most 250 bits)
without that check; when the phase is not run or returns ``-1``, or its
rows fail a check or the certificate, it reduces the unchanged input with
``fmpz_lll`` under the same checks and certificate.  Where FLINT's check
would accept the phase output, ``fmpz_lll`` returns that same output, so
the kernel and image rows are those of ``fmpz_lll``; otherwise the kernel
rows can be another certified LLL-reduced basis of the same kernel lattice,
and the image rows another basis of the row lattice of the relation matrix
(without a certificate of their own; each beta row derived from them is
checked exactly), with the
consequences for the proof record described below for a change of route.
Its kernel rows are the basis, and the remaining rows of the reduced matrix
are kept as image rows.  For these presentations this
replaces the earlier route, which read the kernel from the left transform
of the presentation's Hermite normal form; the HNF transform behind that
left transform dominated the ``proven`` running time on real quadratic
fields with large discriminant.  The cutoff of 32 generators is a measured
size crossover, not a sourced rule: the extra LLL reduction of
``[c*A | I]`` costs more than the left transform on small presentations
(busy-machine measurement on the ``proven`` corpus: the left transform
built the kernel faster on every presentation with at most 31 generators,
for ``real_quadratic_d100000001``, with 23, in 20 ms against 78 ms; the two
routes were level at 37 generators; from 57 generators the extension route
was faster by a factor of 8 or more, for ``real_quadratic_d10000000005``,
with 64, in 0.11 s against 3.8 s).  When the extension route fails a
check or its certificate, or the kernel has one row, or the presentation
has at most 32 generators, the kernel is read from the left transform of
the presentation, and for entries of at most 250 bits it is then reduced by
the certified first LLL phase described with ``Lat::lll_reduce`` above
(``fmpz_lll_d_with_removal_knapsack``, accepted only when the exact
certificate holds with FLINT's default parameters), with ``fmpz_lll`` (whose
result is also kept for the unit candidates) when the reducer fails or the
certificate fails.  For larger entries, where ``fmpz_lll`` of the kernel
itself can take minutes, the basis comes from the extension route unless it
already ran (without keeping its image rows, so the beta coefficients come
from the left transform), and from ``fmpz_lll`` when that route fails.  The
reducer's row operations are unimodular and the checked rows of
``[c*A | I]`` are a kernel basis, so the result is a basis of the kernel on
every route except the row-subset attempt described below, whose result is a
basis of a sublattice of the kernel.  With FLINT's default routing a certified first phase is
exactly the basis ``fmpz_lll`` returns for that kernel (``fmpz_lll`` keeps
it when ``fmpz_lll_is_reduced`` holds), but the extension route returns an
LLL-reduced basis of the same lattice that need not equal it.

When the extension route runs first, the beta coefficients are also read
from the reduced matrix, not from the presentation's Smith transform.  Write the reduced
rows as ``U [c*A | I]`` with ``U`` unimodular and ``image`` the
identity parts of the rows with nonzero ``A`` part; then ``B = image * A``
is a basis of the row lattice of ``A``.  The argument is elementary.  The
rows of ``U A`` span the row lattice of ``A`` because ``U`` is unimodular.
When all ``n`` rows are reduced, Silex accepts the route only when exactly
``n - g`` reduced rows have zero ``A`` part, so the other ``g`` rows, whose ``A`` parts are the rows of
``B``, span that lattice, which has rank ``g``; hence they are independent
and ``B`` is a basis.  If ``x A = 0``, write ``x = y U`` with ``y``
integral; then ``x A`` is the combination of the rows of ``B`` with the
coefficients of ``y`` at the image rows, so those coefficients vanish and
``x`` is an integer combination of the identity parts of the zero-part rows,
which are therefore a kernel basis.  The analogous construction is that of
Havas, Majewski and Matthews, "Extended gcd and Hermite normal form
algorithms via lattice basis reduction", *Experimental Mathematics* 7
(1998), section 6: for their LLL-based Hermite normal form algorithm
(Algorithm 4) applied to an input matrix ``G``, with ``PG = H`` in Hermite
normal form and ``P = [Q; R]``, they state ``QG = C`` (the nonzero rows of
``H``) and ``RG = 0``, with the rows of ``R`` a ``Z`` basis of ``N(G)``.
Their result concerns that algorithm, not plain ``fmpz_lll`` on
``[c*A | I]`` with a fixed ``c``, so Silex relies on the argument above, not
on their theorem.  Cohen, GTM 138, section 2.7, treats the kernel and image
of an integer matrix.  The vector ``d_i (V^-1)_i``, where ``(V^-1)_i`` is the
matching row of the invariant generator matrix, lies in the row lattice of
``A``, so ``x * B`` equal to it has a unique rational solution ``x``, which
is integral, and ``c_i = x * image`` satisfies ``c_i A =`` the exponent row
of ``g_i^{d_i}``.  Silex solves for ``x`` with ``fmpz_mat_solve``, accepts it
only when the denominator divides every entry and ``c * A`` equals the
target rows exactly, and otherwise reads the presentation's row.  The solved row and the
presentation's row differ by a relation-kernel vector, so the size reduction
below and its soundness argument apply to either.  Since multi-row kernels
over presentations above the crossover now take this route, the reduced
``c_i`` below can differ by a kernel vector from those of the earlier
routes.  As shown below, this does
not change the rank modulo ``ell`` at any set of auxiliary primes usable on
both routes.  Whether an auxiliary prime ``q`` is usable also depends on
which relation generators occur in ``beta_i`` (a generator that vanishes at
the prime, or whose denominator is divisible by ``q``, makes Silex skip it),
so the number of primes the proof uses is not shown to be route-independent.
Within the auxiliary-prime bound, the proof's status (verified, or
unavailable within the bound) and the relations appended after it can then
also differ.  The extension route runs only when the ``fmpz_lll`` basis has
not been built yet; when the unit candidates were requested first, that
basis is reused, so the proof record can depend on whether kernel units were
requested before the saturation proof.  Soundness and the published labels
do not depend on the route.  On ``real_quadratic_d1000000000009`` the proof records were identical to those
of the ``fmpz_lll`` route.  With the integral Gram--Schmidt data of that
basis, Silex subtracts
``round(mu)`` times each basis row, last row first, as in sub-algorithm RED
of Cohen, *A Course in Computational Algebraic Number Theory*, GTM 138,
Algorithm 2.6.7, so that every Gram--Schmidt coefficient of the result has
absolute value at most ``1/2``.  This changes ``c_i`` by a kernel vector,
which multiplies ``beta_i`` by a unit ``u`` and keeps
``(beta_i) = g_i^{d_i}``.  PARI 2.17.3 ``buch3.c:check_prime``
(lines 1159-1180) fixes its ``beta`` list (``cycgen``) only by that ideal
identity, so ``beta_i`` is determined up to a unit there as well.  The
reduction is sound only when ``u`` lies in the group generated by the rows
in the local system together with ``ell``-th powers.  With proven units,
``u = zeta^a prod eps_j^{b_j}`` for the free-unit rows ``eps_j``.  Then
``zeta^a`` is either covered by the torsion row (``ell | w``) or is an
``ell``-th power with character zero, so the character row of ``beta_i``
changes by a unimodular row operation modulo ``ell``, and the rank modulo
``ell`` is unchanged.  Silex therefore applies the reduction only after the
units are proven, and refuses it otherwise.

On the extension-first route (more than 32 generators), when the
presentation has ``n > g + t`` relations of rank ``g`` with ``t = 8``, Silex
first reduces only a subset ``S`` of ``g + t`` rows of ``A``: the ``g`` pivot
rows modulo a word-size prime (the first rows in order independent modulo
that prime) and the first ``t`` other rows.  It reduces ``[c*A_S | I]`` as
above, with the same checks and certificate, and pads the kernel and image
rows with zeros outside ``S``.  Each padded kernel row ``v`` satisfies
``v A = 0`` exactly, since its restriction passed the exact check
``v_S A_S = 0``, so it is a relation-kernel vector; the rows are a basis of
the kernel of ``A_S``, a sublattice of the relation kernel.  The image rows
are kept only when ``|det(image * A)|`` equals the order of the
presentation, that is the product of its Smith invariants, which is the
index of the row lattice ``L(A)`` in ``Z^g`` because ``A`` has rank ``g``.
Since ``image`` is integral, ``image * A`` lies in ``L(A)``; a full-rank
sublattice with the same index is the whole lattice, so ``image * A`` is a
basis of ``L(A)``.  This check does not rely on the unimodularity of FLINT's
reduction.  Otherwise the first row of ``A`` outside ``L(A_S)`` is added to
``S`` and the attempt repeats, for at most ``t`` added rows and while ``S``
stays smaller than ``A``; when no such ``S`` is found or a check fails,
Silex reduces all ``n`` rows as above.  With the subset image kept, the
targets ``d_i (V^-1)_i`` lie in ``L(A)`` and ``image * A`` is a nonsingular
basis of it, so the solve for the beta coefficients has an exact integral
solution; the fallback to the presentation's row is reached only through a
test seam.  The beta rows are then size-reduced against the basis of a
sublattice of the kernel.  The soundness argument above needs only that
``c_i`` changes by integer combinations of relation-kernel vectors, not a
basis of the whole kernel, so it still holds; the reduction is only weaker.
For a fixed set of usable auxiliary primes the rank modulo ``ell`` does not
depend on the representative ``beta_i``, but which primes are usable and
the size of the witnesses can change, as for a change of route above, and a
failure fails closed.  The attempt is limited to presentations above the
32-generator crossover, where the image rows are kept and the beta rows are
solved from them.  At or below it, the beta rows come from the left
transform, and a basis supported on ``S`` size-reduces only the coordinates
in ``S``: on ``real_quadratic_d100000001`` (23 generators) the subset basis
left the beta rows too large to build, the first attempt failed, and a
retry published 34 relations in place of 41.  The value ``t = 8`` is a cost
choice, not from a source; correctness does not depend on it, since every
failure falls back.

The order-unit saturation proofs build degree-one primes ``(q, theta - r)``
from roots ``r`` of the defining polynomial ``f`` modulo ``q`` with an
internal constructor.  It accepts a root when ``f(r) = 0 mod q`` and ``f``
is squarefree modulo ``q``.  This is a sufficient condition for
``(q, theta - r)`` to be a prime of residue degree and ramification index one:
``q`` then does not divide the index of ``Z[theta]``, so the Dedekind-Kummer
theorem applies (Cohen, *A Course in Computational Algebraic Number Theory*,
GTM 138, Theorem 4.8.13).  It is not a necessary condition, and the
constructor refuses every root that fails it, even when ``(q, theta - r)`` is
still such a prime.  For example, ``f = x^3 - 3x^2 + 2x - 8`` has
discriminant ``-1724``, field discriminant ``-431`` and
``[O_K : Z[theta]] = 2``.  Modulo 2, ``f = x^2 (x + 1)`` is not squarefree,
yet ``r = 1`` is a simple root mod 2 (2 does not divide ``f'(1)``), which
by itself makes ``(2, theta - 1) O_K`` a prime with ``e = f = 1``, one that
the constructor refuses.  (Hensel's lemma lifts ``r`` to a root of ``f`` in
``Z_2``, so ``f`` has a linear factor over ``Q_2``, which gives a prime above
2 with ``e = f = 1``.)  The constructor's squarefree condition is the same
condition as the degree-one fast path of ``decompose_prime`` uses.

The unconditional unit proof ``OrderUnitGroup::prove_index_bound`` bounds the
index of the supplied full-rank subgroup from a regulator lower bound, then
proves ``ell``-saturation for every prime ``ell`` up to that index bound.  An
``ell`` is verified only when the ``ell``-th-power characters at degree-one
primes ``q = 1 mod ell``, not dividing the order discriminant, have an empty
common kernel.  The auxiliary-prime search follows Hecke v0.38.6
``src/NumFieldOrd/NfOrd/Clgp/Saturate.jl``: ``compute_candidates_for_saturate``
iterates the primes ``q = 1 mod ell`` (``PrimesSet`` with no upper end) and
stops when the kernel is empty or its dimension has stayed the same for more
than ``stable`` times the number of input elements; ``saturate!`` starts at
``stable = 3.5``, adjoins candidates that are ``ell``-th powers and repeats,
and doubles ``stable`` after a candidate that is not.  Silex multiplies
``stable`` by the current kernel dimension instead of the number of input
elements.  This is an accepted deviation: the stopping rule decides only when
candidates are tested, never whether ``ell`` is verified.  The same constant
``3.5`` is used for the initial ``ell = 2`` pass and for the small-index
saturation loop in ``src/order_unit/compute.cpp``.  Silex first scans the
primes ``q <= aux_bound`` (the caller's bound; 1000 in class/unit
validation) and continues with the Hecke scan when that pre-scan selects no usable prime,
when it leaves a nonempty kernel without adjoining a root, or when
``ell >= aux_bound``.  The pre-scan, its root attempts and the bound are a
Silex addition; ``saturate!`` has no pre-scan and tests candidates only after
its own scan.  In ``prove_index_bound``, when the pre-scan leaves a nonempty
kernel that it has not certified, Silex first runs the first scan of the Hecke
loop (``stable = 3.5``) on the same group, before testing any pre-scan row for
a root.  If that kernel is empty, ``ell`` is verified with that scan's local
primes: the group is then ``ell``-saturated, so no pre-scan row has a root to
adjoin, and the path below would end in the same scan.  Otherwise the
pre-scan rows are tested and the Hecke loop runs as before.  A kernel row whose ``ell``-th root Silex cannot
decide (the compact root and the factored root both leave it undecided, for
example because the root tests of these proofs do not lift in degree 10 and
higher, see Element powers and roots, and decide there only by residue
disproof, never by a root) is treated like a row
that is not an ``ell``-th power: the scan doubles ``stable`` and continues.
This follows ``saturate!`` (Hecke v0.38.6 ``Saturate.jl``, lines 396-411),
whose ``is_power`` reports ``false`` whenever it finds no root, and it does
not change the certification rule: ``ell`` is verified only by an empty
character kernel, and the group grows only by an exactly verified root.  A
row that is an ``ell``-th power whose root Silex cannot compute stays in
every kernel, so its proof fails closed as ``unavailable`` only at the
resource guard below.  For ``ell >= 3`` in degree 10 and higher
(``kKernelRowRootDeferralDegree``), the proof's root test finds a root only
of a rational constant or of a formal ``ell``-th power, so a root
attempt on any other row can end only in a non-power, undecided (the scan doubles
``stable`` after either), or with the root of a true ``ell``-th power.
Until the first doubling of ``stable`` for such an ``ell``, the scan
therefore does not attempt a row that is not a formal ``ell``-th power of
its factored generators; it treats the row as undecided and rescans with
the doubled ``stable`` at once.  Rows of later scans are attempted as
usual.  The rows that can be rooted are the same: Hecke tests each
candidate before doubling, but a true ``ell``-th power stays in every later
kernel, so it still reaches the root test at a later scan.  Such a root is
then accepted at a larger ``stable``, possibly from another kernel row, so
the published unit generators and the ``local_primes`` of the unit proof
record may differ from those of an attempt in the first scan; the
certification rule is unchanged.  When the scan has used the whole prime
range, rows are attempted at once, as before.  The auxiliary bound is therefore not a proof
parameter; a unit proof record stores it as the pre-scan bound of the call,
not as the largest prime used.  Hecke starts its scan at
``next_prime(2^60)``; Silex starts at ``q = ell + 1``, which changes only
which valid characters are used.  Roots are adjoined only after the exact
order-unit check described below.

Each auxiliary prime contributes one column of ``ell``-th-power residue
characters, the quotient logarithms of the unit images, following Hecke
``Saturate.jl:mod_p`` (lines 6-46).  Hecke fills a table of all generator
powers when ``nbits(pp) < 19`` (line 32) and otherwise takes each logarithm by
``baby_step_giant_step`` (``ResidueRingMultGrp.jl``, lines 716-738, line 43 of
``mod_p``).  Silex works in the order-``ell`` quotient on word-size
degree-one primes, where its shared linear walk costs up to ``ell`` steps
against Hecke's ``pp`` table entries.  As an intentional deviation from the
19-bit cutoff (``Saturate.jl`` line 32), Silex takes the logarithms by
baby-step giant-step once ``ell`` has 7 or more bits and keeps the walk only
for smaller ``ell``: on the measured proven unit saturation rows, where
``ell`` ran up to 16 bits, baby-step giant-step was cheaper from 7 bits
on (busy-machine probe data, not a controlled measurement).  This is a cost choice
only: baby-step giant-step runs only when ``ell`` is prime and the quotient
generator has order ``ell``, so both routes return the unique logarithm in
``[0, ell)`` and the columns are the same.  The baby steps
``zeta^0, ..., zeta^m`` (``m = isqrt(ell) + 1``) are kept, like Hecke's
``cache`` ``Dict``, in a hash table (open addressing, at most half full), and
the fixed baby and giant step factors are applied with FLINT's
``n_mulmod_shoup`` when ``p < 2^(FLINT_BITS - 1)``.  Neither choice changes a
logarithm.  As a resource cap with no Hecke counterpart, baby-step giant-step
is taken only while its table has at most ``2^24`` slots (256 MiB, ``ell``
below about ``2^46``); a larger ``ell`` keeps the shared walk, which returns
the same logarithm without the table.  The walk takes up to ``ell`` steps, so
such an ``ell`` is a time cost, not a crash.  Below the cap the table is
allocated without throwing, and when that allocation fails the same walk is
taken.

``ResidueFieldQuotientLog::apply`` returns, for ``x`` in ``F_q^*`` with
``q = p^f``, the ``i`` in ``[0, ell)`` with ``zeta^i = x^((q - 1)/ell)``,
where ``zeta`` is the stored element of order ``ell``.  At residue degree
``f > 1`` with ``ell | p - 1`` it computes the same ``i`` through the norm
``N`` from ``F_q`` to ``F_p``: the conjugates of ``x`` are ``x^(p^j)`` for
``0 <= j < f``, so ``N(x) = x^((q - 1)/(p - 1))`` and
``N(x)^((p - 1)/ell) = x^((q - 1)/ell)``; the ``ell``-th roots of unity lie
in ``F_p``, so ``zeta`` is a constant and the degree-one walk applies.  For
``x = a(theta)`` with monic irreducible modulus ``m``, ``N(x) = Res(m, a)``,
taken with FLINT ``fmpz_mod_poly_resultant``.  The route follows PARI 2.17.4
``src/basemath/FpX.c``: ``FpXQ_issquare`` (lines 2490-2497) reduces the
``ell = 2`` test to a Kronecker symbol of ``FpXQ_norm(x, T, p)``, with the
comment ``Ng = g^((q-1)/(p-1))``, and ``FpXQ_norm`` (lines 2770-2778) is
``FpX_resultant(T, x, p)`` divided by ``lc(T)^deg x``.  Cohen, GTM 138,
Proposition 4.3.4 gives the resultant formula for the norm (stated over
``Z``; its proof uses only the conjugates of ``a(theta)`` and so carries
over to ``F_p``).  This is a cost choice only: it
replaces a power in ``F_q`` by a resultant and a power in ``F_p``, and
returns the same logarithm.  Other ``ell`` keep the power in ``F_q``.

``ResidueFieldQuotientLog::set_ell`` stores as generator the ``ell``-free
power ``g = x^c`` (``c`` the ``ell``-free part of ``q - 1``) of the first
candidate ``x`` in its fixed scan with ``g^(ell^(v - 1)) != 1``, where
``ell^v`` exactly divides ``q - 1``, and stores that power as the quotient
generator; it is ``x^((q - 1)/ell)``.  When ``ell | p - 1`` each candidate is
first screened by the same identity as above:
``N(x)^((p - 1)/ell) = x^((q - 1)/ell)``, with ``N(x) = Res(m, a)``, so a
candidate whose norm gives ``1`` is skipped without the two powers in
``F_q``.  For ``ell = 2`` the screen is the Legendre symbol of the norm
(FLINT ``fmpz_jacobi``), which is the PARI ``FpXQ_issquare`` route cited
above; for odd ``ell`` it is a power in ``F_p``.  The scan visits the same
candidates in the same order and stops at the same one, whose powers in
``F_q`` are still taken, so the stored generator and quotient generator are
unchanged.  This is a cost choice only.  Other ``ell`` scan without the
screen.

When ``ell`` divides the torsion order, the candidates include the torsion
generator ``zeta``, as in Hecke v0.38.6
``src/NumFieldOrd/NfOrd/Clgp/Saturate.jl``: ``compute_candidates_for_saturate``
(lines 130--137) appends ``zeta`` to the input units, and ``saturate!``
(lines 380--395) tests ``prod u_j^(e_j) * zeta^(e_t)`` for every candidate
kernel vector.  Silex tests the same products from the torsion-extended
character kernel, so a unit that is an ``ell``-th power only up to torsion,
such as ``-(3 + 2 sqrt2) = -(1 + sqrt2)^2`` at ``ell = 2``, is enlarged
instead of failing closed.  An exact root ``r`` with
``r^ell = prod u_j^(e_j) * zeta^(e_t)`` satisfies ``r^ell = prod u_j^(e_j)``
modulo torsion, so the new free basis uses only the free exponents.
Silex's ``zeta`` is ``group.torsion_generator``, the generator of the
*order's* unit group's torsion subgroup ``mu(O)``, not of ``mu(K)`` as in
Hecke's ``torsion_units_gen_order(K)``; ``mu(O)`` is the group that matters
for ``[O^x : G]`` when ``O`` is non-maximal, and this is a pre-existing Silex
choice, not one introduced with the torsion-extended candidates.  The
pre-scan tests the free-exponent kernel first and then, only if that leaves
the group unchanged, the kernel vectors with ``e_t != 0 mod ell``; this
ordering has no Hecke counterpart (``saturate!`` tests every candidate from
one combined kernel) and only affects which valid root a pre-scan pass finds
first, never whether ``ell`` is verified, since verification still requires
an empty torsion-extended kernel.

The non-proof saturation routines use the same torsion-extended candidates.
``OrderUnitGroup::residue_dlog_kernel`` returns the kernel of the
``ell``-th-power residue characters on the free generators and, when ``ell``
divides the torsion order ``w``, on ``zeta``: its rows have
``free_rank() + 1`` columns, the last one the exponent of ``zeta``, when
``ell | w`` and ``free_rank()`` columns otherwise, one row per candidate
exponent vector of ``compute_candidates_for_saturate`` (which returns the
candidates as the columns of its matrix).  ``saturate_row`` takes a row of
that width and tests ``prod u_j^(e_j) * zeta^(e_t)``, as in ``saturate!``;
``saturate_local_once``, ``saturate_bounded``, and the index-bounded passes
built on them test every row of that kernel.  As in the proof routes, a
root is adjoined only after the exact order-unit check, and these routines
never record a verified proof status.

The class-relation saturation with units
(``ClassGroupContext::saturate_relations_bounded_with_units`` and the
index-bounded pass of class/unit validation) scans the residue-character
kernels at one prime at a time over the relation generators, the free units
and, when ``ell`` divides ``w``, the torsion generator, and appends the first
kernel row whose product is an ``ell``-th power.  In each append round
it keeps a stack of the ``ell``-th-power residue characters of the same
inputs at degree-one primes ``q = 1 mod ell`` from ``next_prime(2^60)`` up,
and grows it lazily: a candidate that passes the divisibility check and that
the current stack does not rule out first adds one more prime, and is tested
only if the common kernel including that prime does not rule it out either.
The stack therefore never holds more primes than the unfiltered scan would
run power tests, and no clock enters.  The stack starts only after the
round has run as many power tests as there are inputs; until then every
candidate that passes the divisibility check is power tested.  This count
gate is a Silex heuristic, not in Hecke, whose ``saturate!`` stacks every
prime before its first power test: on small fields a failed power test costs
less than the degree-one prime the stack adds for it, and the count was
chosen by measurement on the native class-group benchmark rows.  Like the
stopping rule, it changes only how many power tests are skipped.  Stacking
stops by the rule of Hecke
v0.38.6 ``src/NumFieldOrd/NfOrd/Clgp/Saturate.jl``,
``compute_candidates_for_saturate`` (lines 130--203): when the common kernel
is empty or its dimension has stayed the same for more than ``stable`` times
the number of inputs.  ``stable`` starts at 1.5, the default of that
routine; ``saturate!`` (lines 419--509) calls it with ``stable = 3.5``, so
1.5 is a Silex choice.  ``stable`` doubles after a failed power test, as in
``saturate!`` (line 503), but only after a failed test on a row that the
stack let through once it had stopped with a nonempty common kernel; a
failure while the stack is still growing leaves ``stable`` unchanged.  The
doubling lets the stopped stack grow again.  Each append round builds a new
stack with ``stable`` back at 1.5, whereas the doubled ``stable`` of
``saturate!`` carries over to its later rounds.  These departures change
only how many power tests are skipped.  A row outside the common
kernel modulo ``ell`` is skipped without a power test, and an empty common
kernel ends the round.  Every character vanishes on ``ell``-th powers, so a
skipped row would have failed its power test, and a stack that stops at any
point is sound: the appended relations, and with them the published class
group, generators and units, are those of the unfiltered scan.  Hecke
instead tests the basis of the stacked kernel; Silex keeps its own candidate
order, so the stopping rule decides only how many power tests are skipped.
The filter is not used for non-maximal orders,
for a defining polynomial that is not monic with integer coefficients (Hecke
applies the index check that keeps the auxiliary primes regular only to such
polynomials), or for an ``ell`` that does not fit a machine word, and the
scan tests every row when the filter cannot be computed.

Within one round the per-prime kernels often repeat a row (the same
exponent vector of the relation generators, free units and torsion
generator).  Whether a row gives an appended relation depends only on that
vector and on the relations, units and factor base, which do not change
before the round appends: the divisibility check, the product, its power
test (deterministic) and the refinement check.  The filter only removes
tests of non-powers.  So the round records each row it has run without an
appended relation, by its exact entries, and skips that row at later primes
(a Silex memo, not in Hecke, whose candidates are the basis of the stacked
kernel).  This applies to undecided power tests too, such as the square
tests of degree-16 leftovers: from degree 10 (``kSaturationLiftDegree``)
these square tests do not lift and can only disprove a power, so a true
power there fails the test and is recorded as settled.
The appended relations are those of the full scan.  A skipped row is not
counted as a power test, so the filter's count gate opens later or not at
all; like the stopping rule, that changes only which non-powers are tested.
The scan still visits every auxiliary prime up to the bound; it does not
stop early when only settled rows recur.

The class-relation saturation candidate search reads the degree-one primes
over an auxiliary prime ``q`` from the roots of the defining polynomial ``f``
modulo ``q``.  For a monic integral ``f`` it rejects index and discriminant
primes, so each simple root ``r`` gives the prime ``(q, theta - r)``.  For any
other ``f`` that check does not apply, and a root modulo ``q | lc(F) *
disc(F)`` (``F`` the integer numerator of ``f``, which keeps its content) need not give a
degree-one prime, so its character could rule out a true ``ell``-th power.
Hecke ``compute_candidates_for_saturate`` takes
``prime_decomposition(OK, q, 1)`` in that case.  Silex skips every such ``q``:
for ``q`` not dividing ``lc(F) * disc(F)``, ``theta`` is ``q``-integral and
``Z_(q)[theta]`` is ``q``-maximal, so the Dedekind-Kummer theorem applies.
Skipping an auxiliary prime only leaves the candidate space larger.  Monic
integral polynomials are unaffected.  The roots are those of ``F`` modulo
``q``, so ``f`` need not have integer coefficients: ``theta`` is a root of
``F``, and for ``q`` not dividing ``lc(F) * disc(F)`` the content of ``F`` is a
unit modulo ``q``, so ``F`` modulo ``q`` keeps its degree and has the roots of
the primitive part of ``F``.

Unit candidates from the relation kernel are formed from an LLL-reduced
basis of the saturated kernel, following Hecke.jl ``find_candidates``
(commit 44b5409, ``FindUnits.jl:53-58``: ``solve_dixon_sf``, then
``saturate``, then ``lll!``).  Silex deviates in the input to the reduction:
it reduces the full saturated Smith kernel, whereas Hecke reduces the
saturated kernel of a random subset of the relations.

The batch loop of the class-relation unit search
(``set_class_relation_units`` in ``src/order_unit/compute.cpp``) follows
Hecke.jl ``_unit_group_find_units`` (commit 44b5409,
``FindUnits.jl:129-259``).  Each batch takes kernel candidates from a larger
random subset of the extra relations.  ``not_larger`` counts the candidates
since the last one that enlarged the unit lattice.  The loop stops when the
index check passes (``R < 2 R_expected``).  Hecke resets ``not_larger`` when
it exceeds ``not_larger_bound = min(20, #extra relations, r)`` and relations
are still unused (lines 257-258).  Otherwise Hecke leaves the loop once
``not_larger`` reaches the bound (line 129), so Hecke also stops on this
count, not on the index alone.

Silex follows Hecke's exit only in the batch loop of
``set_class_relation_units``, and only at full rank: a batch that ends with
``not_larger`` at the bound leaves that loop even when relations are unused.
The caller then validates the full-rank units, which are ready as before,
and refills relations.  A later extraction, if one runs, draws from the
unused relations.  Two loops still leave only when every relation has been
used, which departs from Hecke: the batch loop below full rank, and the
full-rank improvement loop (``improve_full_rank_class_relation_units``).
Before this rule, Silex kept drawing batches at full rank until every
relation was used.  On ``x^4 - 3`` (``grh``), the first full-rank batch ends
at the bound.  The candidate class order of 2 means no unit set passes the
index check in that extraction.  The two further batches the old loop drew
improved no unit.  The exit changes no certification check: whatever units
the search returns are validated as before.

After a refill that leaves the class order unchanged, at full rank on
``grh``, Silex first reads the kernel units of only the relations no batch
has read, instead of rerunning the search as Hecke does (``FindUnits.jl:129-260``,
called at ``Clgp.jl:230-231`` after the refill at ``Clgp.jl:295-305``,
all in commit 44b5409).
This is a departure from Hecke.  It applies only when every unread relation
lies in the lattice spanned by the relations already read, so that the unit
lattice of all relations is the product of the lattice already searched and
the lattice of the unread rows; the argument is in the comment on
``unread_relation_unit_candidates`` in ``src/order_unit/compute.cpp``.  If
no candidate changes the units the extraction ends, otherwise the batch loop
runs as before, and in every other case the previous path is taken.  The
rows already read were searched earlier, as in Hecke, which gives no
completeness guarantee for them either.  Publication still rests on the
``grh`` validation index check, which is unchanged.

The linear solve behind this step uses a Dixon lifting loop adapted from
FLINT 3.6.0 ``src/fmpq_mat/solve_dixon.c`` (``_fmpq_mat_solve_dixon``; bound,
prime, schedule and exact check unchanged).  Silex keeps the prime and the
inverse across calls while the unit basis is unchanged; the result is the
same unique rational solution.  Silex also checks the final reconstruction
past the modulus bound exactly, which FLINT returns unchecked, so a wrong
cached inverse makes the solve fail instead of returning a wrong solution.

A ``proven`` unit computation from a class-group context runs its
relation-kernel units through the index-bounded saturation pass
(``set_relation_kernel_units_index_bounded_saturated``) before
``prove_index_bound``, so that pass now also considers torsion-twisted
candidates when ``ell | w``.  It can therefore hand the proof a larger
subgroup, or a different generator of the same subgroup, than before.  The
proof routine and its rule are unchanged: every adjoined root is an exact
unit of the order, and ``ell`` is verified only when the torsion-extended
kernel is empty.

The index bound comes from ``unit_lower_regulator_bound``.  For a subgroup
``G`` of full rank in ``O^x``, with ``O`` an order of the field ``K``,
``[O^x : G] = R_G / Reg(O) <= R_G / R_K``.  So any proven lower bound
``R_lower <= R_K`` gives ``[O^x : G] <= floor(R_G / R_lower)``.
``OrderUnitGroup::regulator_index_bound`` takes the floor of the rigorous
upper endpoint of the Arb quotient, following Hecke v0.38.6
``src/NumFieldOrd/NfOrd/Clgp/Proof.jl:_unit_group_proof``
(``floor(tent_reg / low_reg)``).  If that upper endpoint is below one, the
inputs contradict ``R_K >= R_lower``, and the bound fails closed instead of
reporting index one.  ``R_lower`` is the largest lower endpoint of the
following proven bounds.  ``r1`` and ``r2`` are the numbers of real and
complex places, ``n = r1 + 2 r2``, and ``w`` is the number of roots of unity
of ``K``:

* E. Friedman, "Analytic formulas for the regulator of a number field",
  *Invent. Math.* 98 (1989), 599--622, Theorem B (p. 599): ``R >= 0.2052``
  for every number field.  The minimum is the regulator 0.20521... of the
  sextic field of discriminant ``-10051``.
* H. Zimmert, "Ideale kleiner Norm in Idealklassen und eine
  Regulatorabschätzung", *Invent. Math.* 62 (1981), 367--380, Korollar (i)
  (p. 375): ``2R/w >= 0.04 exp(0.46 r1 + 0.1 r2)``, used as
  ``R >= 0.02 w exp(0.46 r1 + 0.1 r2)``.
* Friedman 1989, Corollary on p. 620:
  ``R/w > 0.0031 exp(0.241 n + 0.497 r1)``.
* Zimmert 1981, Satz 3 (p. 374), which holds for every ``gamma > 0``:
  ``R/w >= (1+gamma)(1+2 gamma)/2 * Gamma(1+gamma)^(r1+r2) *
  Gamma(3/2+gamma)^r2 * 2^(-r1-r2) * pi^(-r2/2) *
  exp{(-1-gamma)[(r1+r2) psi((1+gamma)/2) + r2 psi(1+gamma/2) + 2/gamma +
  1/(1+gamma)]}``.  Silex evaluates it with Arb at 15 fixed rational values
  of ``gamma`` between 1/10 and 3.  For every signature of degree at most 20,
  the best of these is within 6% of the optimum over ``gamma``.
* Friedman 1989, Table 6 (p. 621): per-signature lower bounds for the
  signatures of positive unit rank that it lists, transcribed exactly.  The
  ``(r1, r2) = (0, 3)`` entry 0.27 excludes three fields (note b:
  ``D_K = -10051, -10571, -12167``).  Theorem B gives their regulators
  0.2052, 0.2132 and 0.2372, so Silex uses 0.2052 for ``(0, 3)``.

In prime degree ``n``, ``OrderUnitGroup::regulator_index_bound`` also uses a
bound that depends on the field discriminant ``d_K``.  It raises ``R_lower`` to
the larger of the bounds above and this one:

* M. Pohst and H. Zassenhaus, *Algorithmic Algebraic Number Theory*,
  Cambridge University Press, 1989, Chapter 5, (6.22) (p. 366), excerpted
  there from M. Pohst, *J. Number Theory* 9 (1977), 459--492, and
  *Abh. Math. Sem. Univ. Hamburg* 47 (1978), 221--231, after R. Remak, *J.
  Reine Angew. Math.* 167 (1932), 360--378: if ``K`` has no proper subfield
  other than ``Q`` and ``|d_K| > c``, then with unit rank ``r = r1 + r2 - 1``
  ``R >= ((3 log^2(|d_K|/c) / ((n-1) n (n+1) - 6 r2))^r 2^r2 /
  (n gamma_r^r))^(1/2)``.  Here ``c = n^n``, replaced by ``4^floor(n/2)`` for
  totally real fields with ``n <= 11`` (the remark after (6.22)).
  ``gamma_r^r`` is Hermite's constant to the power ``r``: the exact values
  ``1, 4/3, 2, 4, 8, 64/3, 64, 256`` for ``r <= 8`` (3.35a, p. 198), and
  Blichfeldt's upper bound ``(2/pi)^r Gamma(2 + r/2)^2`` (3.35b, p. 199)
  beyond, which only lowers the bound.

Silex certifies that ``K`` has no proper subfield other than ``Q`` only by
``n`` being prime, so the bound is never used in composite degree, even for
primitive fields.  ``d_K`` is the discriminant of the maximal order, so the
bound is used only when the unit group's order is known to be maximal; for
any other order, and whenever ``r = 0`` or ``|d_K| <= c``, the signature
bounds above are used unchanged.  The bound is evaluated with Arb from the
exact integers ``|d_K|`` and ``c`` and its lower endpoint is used, at the same
precision cap as the other terms.  The public ``unit_lower_regulator_bound``,
which takes only the field, does not use it.  PARI
(``src/basemath/buch3.c``, ``regulatorbound``) evaluates the same bound in
floating point and also applies it in composite degree after a primitivity test on a
partial factorization of ``d_K``; Silex does neither.  On the prime-degree
fields of ``test_field_lower_regulator_bound`` in ``test/t-unit.cpp`` (14 fields)
the bound never exceeds the regulator, which the test checks against certified
PARI regulators.  For
example, the index bound for the quintic of discriminant ``-401370255`` falls
from 1184 to 236.

All of these bounds are non-decreasing in ``w``.  For an order ``O``, ``O^x``
has finite index in ``O_K^x``, so ``Reg(O) >= R_K``, and the field's ``w`` is
the right value to use.  If ``w`` cannot be computed, Silex uses ``w = 2``.  The
terms are evaluated at a working precision of at most 64 bits; the result is
an exact lower endpoint, so this only weakens the bound.  The floor in
``regulator_index_bound`` is taken of a rigorous upper endpoint, whereas Hecke
floors a floating-point quotient, so Silex follows Hecke's rule but,
unlike a floating-point floor, can never report a bound below the true
index.  The Zimmert Korollar and the Friedman Corollary are
dominated by the Satz 3 values at ``gamma = 1`` and ``gamma = 3/5``; they are
kept as documented cross-checks.  Silex first evaluates each Satz 3 term at 16
bits and skips a term at full precision when its 16-bit upper endpoint cannot
exceed the running maximum, so the result is the same as evaluating all terms.

Hecke's ``lower_regulator_bound``
(``src/NumFieldOrd/NfOrd/Unit/Regulator.jl``) uses
``max(0.054, 0.04 w exp(0.46 r1 + 0.01 r2))``.  That does not match
Zimmert's Korollar: it keeps Zimmert's 0.04 for ``2R/w`` and also multiplies
by ``w``, and it uses ``0.01 r2`` where Zimmert has ``0.1 r2``.  No source
proves the Hecke value, so Silex does not use it.

For an order known to be maximal and of unit rank at least one, the proven
unit-index scan (``prove_index_bound``) also uses a second lower bound on
``Reg(O)`` when the regulator index bound above is greater than one, and takes
the smaller of the two index bounds.  The bound is
``REG-t2min-regulator-bound`` of silex-research
(``research/proofs/regulator/REG-t2min-regulator-bound.md``, silex-research
commit ``e17e554``), run as its Evaluation procedure (around line 152)
prescribes.  Step 2 certifies a rational ``B > n`` with ``T2(e) >= B`` for
every non-torsion unit ``e`` of the order: a Fincke-Pohst enumeration of the
order lattice under ``T2`` (Arb Gram matrix of an LLL-reduced basis, branches
pruned only when certainly at least the radius), at the radii
``n (11/10)^k`` up to ``60 n``, where every point reached is shown in exact
arithmetic to have ``|N| != 1`` or to be a root of unity, or else lowers the
radius.  The radii and the work caps are cost choices; any ``B`` the search
returns is certified, and a smaller ``B`` only weakens the bound (the proof's
Monotonicity section).  Steps 3 to 5 give
``Reg(O) >= (l^r 2^t / (n G_r))^(1/2)`` with ``l`` the dyadic lower value of
``REG-t2min-relaxation`` at ``(n, B)``, checked exactly to be positive, and
``G_r >= gamma_r^r`` as in the Pohst-Zassenhaus bound above (``r = r1 + r2 -
1``, ``t = r2``).  The index bound ``floor(R_G / R_low)`` from the lower
endpoint is the consumer step the proof leaves outside its claim; it is the
same Arb quotient as for the other bounds, and a quotient with upper endpoint
below one fails closed as ``unavailable``.  The enumeration is skipped when
the largest radius could not lower the index bound.  A smaller index bound
only shortens the scan below: the root step, the residue characters and the
``proven`` rule are unchanged.

When the first regulator index bound above one is at most ``256`` (and below
the auxiliary-prime bound of the scan), the evaluation is deferred: the scan
runs to the regulator index bound, and the bound is evaluated only when a pass
would end the scan ``unavailable``.  If that pass is at an ``ell`` above the
index bound from the new bound, the group before the pass is published as
``proven``; otherwise the scan ends ``unavailable`` as before.  The result is
the one of evaluating the bound before the scan, except when the enclosures
contradict ``Reg(O) >= R_low`` (the quotient ``R_G / R_low`` has upper
endpoint below one): evaluating first then ends ``unavailable``, while a
deferred scan that ends verified never forms that quotient and is published
as ``proven`` on the regulator index bound alone, and one in which a pass
would end the scan ``unavailable`` forms the quotient and ends
``unavailable``.  Otherwise
both scans agree: a pass that adjoins a root
at ``ell`` shows that ``ell`` divides ``[O^x : U]``, which is at most that
index bound, so both scans make the same passes and changes up to it, and
above it a pass that verifies changes only its record.  Only the proof records
of the primes between the two index bounds differ.  The cutoff is a cost
choice: on the class/unit benchmark rows the evaluation costs more than the
primes it skips at regulator index bounds of ``138`` and below and less at
``284`` and above.

Otherwise, when the index bound at the largest radius (from the ceiling
above) is at most ``256`` and below the auxiliary-prime bound, the radius
schedule may stop early.  After a complete pass at radius ``R_k`` that finds
no unit, the dyadic point at or below ``R_k`` that the stop at the work caps
also uses is a certified ``B`` (Evaluation procedure, step 2, and the
Monotonicity section).  The index bound ``floor(R_G / R_low)`` is evaluated
at two points of the schedule, not at every pass.  It is evaluated at the
first pass whose work, the lattice points and enumeration steps it reached,
is at least ``32`` times the number of primes up to the index bound at the
largest radius; if that index bound is above ``256`` or the
auxiliary-prime bound, the cut is given up.  Otherwise the schedule stops
there when that work is also at least ``32`` times the number of primes up
to that index bound.  If it does not stop, the index bound is evaluated once
more at the first pass whose work reaches ``32`` times the number of primes
up to the index bound just evaluated; the cut is given up there too when
that index bound is above ``256`` or the auxiliary-prime bound, and
otherwise the schedule stops when the work is at least ``32`` times the
number of primes up to that index bound.  So typically at most two
evaluations are added.  For the exact values
the index bound of the cut is at least the one of the full schedule, since
the cut ``B`` is at most the full ``B`` and a later pass can only remove
primes up to the index bound from the scan.  The computed values are not
claimed monotone in ``B`` at fixed working precision (Monotonicity section),
so neither is the index bound.  The scan runs to the index bound of the cut,
and a pass that would end it ``unavailable`` evaluates the full schedule as
in the deferral above.  When the computed index bound of the cut is below
the one of the full schedule, a scan that ends verified may publish
``proven`` where the full evaluation would have ended ``unavailable`` at a
prime between the two; the result is still certified by the ``B`` of the
cut.  The constant ``32`` is a cost choice: on the class/unit benchmark rows
``pure_x6_plus_5`` and ``random_d6_h8_s64_proven`` a prime of the scan costs
about 40 to 45 times as many instructions as a point or step of the
enumeration.

Orders not known to be maximal keep the regulator index bound alone, so their
scans and labels are as before.  On a maximal order whose scan used to end
``unavailable`` at an ``ell`` above the new index bound (for example at the
resource guard below, at the end of the prime range, or on a pass that did
not verify), the proof is now complete and the result is ``proven``, backed by
``REG-t2min-regulator-bound``.

Termination needs only that the supplied subgroup ``U`` has full rank, so
that ``[O^x : U]`` is finite; it does not depend on the index bound being
correct.  For ``ell`` not dividing the torsion order ``w``, a kernel element
that is not an ``ell``-th power in ``K`` is cut by a positive density of the
primes ``q`` by the Chebotarev density theorem, and each adjoined root
multiplies the index of the subgroup by ``ell``, which can happen only
finitely often.  For a non-maximal order the scan may instead stop at a root
outside the order, as described below.  When ``ell`` divides ``w`` (always
for ``ell = 2``, since ``w`` is even), the characters also cover the torsion
generator, so the kernel has one column more than the free rank.  The root
step accepts only kernel rows over the free generators, so it cannot adjoin a
root of a torsion-twisted row: when such a scan stops at its stability
threshold with a nonempty kernel, the ``ell``-local proof fails closed as
``unavailable`` rather than continuing.

Silex adds one resource guard: a single scan examines at most ``2^16``
rational primes ``q``, and reaching it records the ``ell``-local proof as
``unavailable``.  The guard now also bounds the scans for
``ell >= aux_bound``, which previously ran until the machine-word range of
``q`` was exhausted.  A scan counts at most ``d`` degree-one primes per
``q`` in a field of degree ``d``, so once the doubled stability threshold
exceeds ``d * 2^16`` a scan can end only with an empty kernel or at the
guard.  One ``ell`` therefore runs at most ``17 + log2 d`` scans that end
without adjoining a root, plus one scan per adjoined root, and adjoined roots
are bounded by the ``ell``-part of the finite index ``[O^x : U]`` (and by the
caller's restart limit).  In total one ``ell`` examines at most about
``(17 + log2 d + log_ell [O^x : U]) * 2^16`` primes ``q``.
The same bound covers kernel rows with an undecided root, which end a scan
without adjoining a root.  If a scan ever ends because no prime ``q`` is left
in the machine-word range, a row that is not an ``ell``-th power and a row
with an undecided root both fail closed at once, since a rescan would return
the same kernel.

Residue-character ``ell``-saturation of unit subgroups of a non-maximal order
``O`` is a Silex extension; neither primary source applies this proof to
non-maximal orders.  Its soundness argument: for a maximal ideal ``P`` of
``O`` with ``O/P = F_q`` and ``q = 1 mod ell``, reduction ``O -> O/P`` is a
ring homomorphism, so an ``ell``-th power in ``O^x`` maps to an ``ell``-th
power in ``F_q^x``.  An empty character kernel for a subgroup ``U`` whose
torsion lies in ``U`` therefore gives ``U ∩ (O^x)^ell = U^ell``.  An
``ell``-th root found for a kernel row is computed in the field and is
adjoined only after an exact ``O``-unit check.  When the root lies in
``O_K \ O``, the step fails closed with status ``unavailable``: the root still
reduces into ``O/P`` at the primes the proof uses, so such a row never leaves
the kernel, and the characters cannot distinguish it from a row whose root
lies in ``O``.  The source-backed alternative is the exact sequence
``1 -> O^x -> O_K^x -> (O_K/f)^x / (O/f)^x`` for the conductor ``f``, so
that ``O^x`` is the kernel of the map from ``O_K^x``, used by Hecke v0.38.6
``_unit_group_non_maximal`` (``PicardGroup.jl`` under
``src/NumFieldOrd/NfOrd``).  Silex implements that sequence as
``OrderUnitGroup::compute_from_maximal_order_units`` (see Unit groups of
non-maximal orders below); the saturation step described here does not call
it.

The legacy factor-base honesty search tests principal witnesses directly in
order coordinates.  PARI 2.17.3
``src/basemath/buch2.c:divide_p_elt`` and ``can_factor`` supply the exact
norm-accounting criterion: the required prime has valuation one, and
residue-degree-weighted valuations over that prime and the factor base
account for the entire absolute norm.  Missing primes, including other
primes above the required prime's rational prime, cannot be discarded, with
one exception.  A witness may also carry a positive valuation at a prime
ideal ``Q`` above a rational prime ``q`` that differs from the required
prime's, when ``Q`` is unramified (``e = 1``), the factor base holds at
least one prime ideal above ``q``, and ``Q`` is the only prime ideal above
``q`` outside the factor base.  The argument is the step used above for the
proof targets: ``qO_K = Q_1^e_1 ... Q_g^e_g`` with ``e_g = 1`` puts
``[Q_g]`` in the subgroup generated by the other ideals above ``q``, so the
witness still places the required class in the subgroup generated by the
factor base (Silex ``select_factor_base_proof_targets``; PARI 2.17.3
``buch2.c:be_honest`` and ``buch2.c:bnftestprimes`` skip the last
unramified ideal above a rational prime; Cohen, GTM 138, Section 4.8, for
``sum e_i f_i = n``).  Accepting such a witness is a Silex extension: the
cited PARI step only skips testing the last unramified ideal, PARI's factor
base keeps every prime ideal above its rational primes, and
``buch2.c:can_factor`` does not accept a witness through a prime ideal
outside the factor base.  An inert ``q``, with no prime ideal above it in the
factor base, is not accepted, as in ``buch2.c:can_factor``.  A completed
negative classification is final; unsupported or failed direct evaluation
falls back to the existing full ideal factorization predicate.

On the maximal order of a quadratic field the scan classifies each
rational prime ``p`` by the Kronecker symbol ``(D/p)`` of the field
discriminant and skips an inert ``p`` (symbol ``-1``), whose only prime ideal
``pO_K`` is never a proof target (Cohen, GTM 138, Proposition 5.1.4;
PARI 2.17.3 ``buch1.c:nthidealquad``).

This routing change preserves Silex's scalar/lattice candidate search,
random draws, bounds, proof-target selection, and certification labels.
It does not select the separate T2 witness search.  The relation-search
honesty checkpoint, however, searches witnesses with that T2 route, as the
reference does: ``buch2.c:Fincke_Pohst_ideal`` enumerates small elements
of the required prime ideal by T2 norm and stops after ``maxtry_FACT`` =
500 factored candidates, and ``be_honest`` retries with at most
``maxtry_HONEST`` = 50 random sub-factor-base twists.  The scalar/lattice
search has no candidate cap: in high degree it could run on one prime with
no smooth element until the caller's time limit.  Every T2 candidate passes
the same exact norm-accounting check, so a witness proves the same thing on
either route.  The T2 route also keeps the scalar/lattice route's fallbacks:
a candidate the direct test cannot evaluate is classified by the full ideal
factorization, and a missing sub-factor-base schedule, or a schedule entry
outside the factor base, ends the random twists without a witness rather
than failing the scan.  The noninstalled
reference selector and scan audit support differential tests without a
public option or persistent cache.  Frozen quartic and quintic benchmark
batches contain 672 and 3937 candidates respectively; each classification
was checked against PARI/GP 2.17.4 full ideal factorization using exact
prime-ideal lattices in a common polynomial power basis.  The executable
oracle version is distinct from the algorithm-source version above.

The noninstalled integral-scalar predicate additionally follows
``src/basemath/base4.c:Q_nffactor`` and ``prV_e_muls`` from PARI 2.17.3:
``v_P(m) = e_P v_p(m)`` for a nonzero integer ``m``.  Factoring ``abs(m)``
suffices; at each rational prime dividing it, the sum of ``e_P f_P`` over
the retained ideals and the required ideal must equal the field degree.
The required ideal must have valuation exactly one.  This is exact support
accounting, not a norm-only comparison of arbitrary ideals.  The predicate
requires a known maximal order and reports unsupported evaluations separately
from negative classifications.  The legacy search uses it only for candidates
already known to be integral scalars.  Failed evaluations fall back through
the general order-element predicate and its full-factorization fallback;
completed negative classifications do not fall back.  The scalar helper's
arbitrary-precision input does not enlarge the search: the initial rational
prime retains its machine-integer eligibility check, and the scalar loop,
candidate order, bounds, random draws, and non-scalar path are unchanged.

For degrees 2 to 4 the direct honesty path rejects most candidates by the
norm-accounting criterion above, so the lattice searches apply that rejection
from the order-basis coordinates before any element is built.  The absolute
norm of ``a = sum c_i w_i`` is the determinant of the multiplication-by-``a``
matrix on the order basis (Cohen, *A Course in Computational Algebraic Number
Theory*, GTM 138, section 4.3, ``N(a) = det(x -> a x)``, and the determinant
is independent of the Q-basis, so the order basis may be used), assembled from
the precomputed table of ``w_i w_j`` coordinates; the layout follows PARI 2.17.3
``src/basemath/base3.c:zk_multable``.  The smoothness test is the one of
``buch2.c:can_factor`` and ``base4.c:Z_ppo``: dividing out the part of the
norm supported on the product of the factor-base rational primes and the
required prime's rational prime must leave a unit, and a nonzero norm with a
larger cofactor cannot be a smooth witness.  In degree 2, when the table
entries and coordinates are at most ``2^31 - 1`` in absolute value (on 64-bit
words) and the norm is below ``2^64``, the same determinant and cofactor loop
run exactly in machine words, using ``gcd(N, P) = gcd(N, P mod N)`` for the
first step; any other input takes the multiprecision path, so the decision is
the same.  The prefilter only rejects a
candidate that the direct path rejects by that same cofactor test; every
other candidate, every unsupported or unreadable case, and degree 5 and above
continue through the direct path unchanged, so accepted witnesses, search
order, bounds, random draws and labels are unchanged.

The honesty witness search for each required prime starts at fixed caps:
lattice radius 8, 16 twists, 50 random sub-factor-base tries (PARI 2.17.3
``src/basemath/buch2.c:be_honest``, ``maxtry_HONEST``), and, on the T2 route,
500 factored candidates and a 1e6-node enumeration step limit per ideal.
PARI's ``be_honest`` gives up at those caps and ``bnfinit`` enlarges the
factor base.  Silex keeps that flow wherever a factor-base restart or the
imaginary quadratic fallback route is available.  Where an unwitnessed prime
is a final failure, Silex instead doubles every one of these caps at each of
at most three further stages (the step limit doubles with the candidate cap
rather than growing quadratically, and the T2 enumeration bound targets four
times the candidate cap as before), and only then reports the prime
unwitnessed.  The doubling, the caps it applies to, and the three stages are
Silex's own bounded choices with no upstream source.  The nearest reference
schedule, ``SPLIT`` (used by ``bnftestprimes`` and ``isprincipal`` once the
class group is known), keeps a fixed set of twisting directions and instead
widens the number of ``Vbase`` primes in each random product, doubling its
try limit as that number grows and then removing the limit; the Silex random
tries keep the sub-factor base fixed.  The class-group detail log records the
caps of the last stage searched, and on the T2 route how many ideals stopped
at the candidate cap or the step limit.  When such a final failure ends the
last candidate attempt of a class/unit transaction, the transaction fails
with reason ``factor_base_honesty_unwitnessed`` instead of
``class_unit_computation_failed``, as ``silex-class-unit-instance`` prints in
``failure_reason``; the failure itself and every label are unchanged.  A
factor base over the fixed size limit of ``2^14`` generators is refused
before any matrix is allocated, and the transaction then reports
``factor_base_size_limit_exceeded``.  A ``grh`` computation that fails
because a search cap stopped its LLL relation search reports
``relation_search_budget_exhausted``: the tentative search spent its
candidate cap (``ClassGroupComputeOptions::max_candidates``, counted per call
of the relation route) or reached the relation cap (``max_relations``,
counted over all relations of the candidate) before it had a presentation,
the relation cap refused a continuation slice, or a continuation slice spent
its candidate cap without adding a relation.  A ``proven`` computation
reports the same reason when it gives up after a cap was reached by one of
its relation searches (the relation-production prepass, the relation-search
driver, the imaginary-quadratic relation backend, or the LLL relation route
and its continuation slices, which the relation cap refuses once the
relation count has reached it), counting a search that ended at its goal
with a cap reached, or after the relation cap alone refused it a larger
relation-kernel target.  The rule is broad on purpose: a cap can leave a
search with too few relations for a later step, which then fails for its
own reason (``x^4 - 10x^2 + 1`` with ``--max-relations 12`` ends in a unit
rank defect and succeeds with 13), so a ``proven`` run that reached a cap
names it even when its final failure has another cause, and
``failure_detail`` then keeps that cause next to the cap.  Both caps are unlimited by
default; ``silex-class-unit-instance`` sets them.  The caps and these stops
are Silex's own bounds: Hecke v0.38.6
``src/NumFieldOrd/NfOrd/Clgp.jl:_class_unit_group`` and
``src/NumFieldOrd/NfOrd/Clgp/Main_LLL.jl:class_group_new_relations_via_lll``
keep searching at these points, and PARI 2.17.3
``src/basemath/buch2.c:Buchall_param`` enlarges its factor base instead of
failing.  Only the reason is new; the failure itself is unchanged.  Any other
computation failure reports ``class_unit_computation_failed``.  Every
candidate at every stage passes the same exact witness check.  For the
relation-search checkpoint, stage 0 is the capped T2 search, not the previous
search; the unchanged results of the 65 succeeding ``proven`` benchmark rows
were established by measurement, not by construction.

Within one class/unit transaction, Silex keeps a passed honesty scan and
reuses it, with the same receipt, for a later candidate whose factor base is
equal (``FactorBase::equal``) and whose active and required bounds are equal;
only passed scans are kept.  PARI's ``be_honest`` has no such reuse: it runs
once per ``bnfinit`` pass.

When a ``grh`` class/unit computation does not yet validate, it adds
relations and validates again, as Hecke v0.38.6
``src/NumFieldOrd/NfOrd/Clgp.jl:_class_unit_group`` (line 293) does with
``src/NumFieldOrd/NfOrd/Clgp/Main_LLL.jl:class_group_new_relations_via_lll``.
That slice collects 2 relations (lines 154 and 172, once the tentative class
number is known).  Silex starts each refill at the same 2.  A validation
repeats when it ends with the same index bound above one as before the
previous refill and that refill left the class order unchanged.  After a
single repeat the next refill is still 2; from the second consecutive repeat
on, each refill doubles the previous one (4, 8, ...).  Any round that does
not repeat starts again at 2.  This rule is Silex's own, not in Hecke or
PARI: a long stall of 2-relation rounds becomes a few larger refills, each
followed by one validation.  Growing after a single repeat only added
relations on the release corpus, where the next 2-relation refill usually
ends a one-round stall.  The relation cap ``max_relations`` still bounds
every refill.
A second Silex rule, also not in Hecke or PARI, counts the refill rounds that
end without a full-rank unit candidate, including rounds that skip unit
extraction (unit rank above zero).
From the fourth such round on, the next refill asks for at least twice the
previous refill target (at least 4), up to 8 relations; a larger target from
the repeat rule stays.  On the release corpus most rows reach full unit rank
within three such rounds and keep the 2-relation refills.  Starting at the
third round, or stopping at 4 or 6 relations, made rows a few refills from
full rank run into the small-field attempt's relation budget and redo the
computation.
Proven and unknown requests keep the 2-relation refill.

The ``grh`` pivot relation search combines the two sources.  It keeps
Hecke's pivot set, random-walk ideal R and pivot power P^rand_exp
(``Main_LLL.jl:class_group_new_relations_via_lll``, lines 156-161, which
call ``random_get`` inside the pivot loop and multiply by
``c.FB.ideals[p]^rand_exp``).  On fields of degree 30 or more it takes from
PARI 2.17.3 ``src/basemath/buch2.c:rnd_rel`` (lines 2648-2672) only the rule
of one random ideal per pass: the first pivot of a pass draws R and the
later pivots of that pass reuse it.  PARI itself draws R as a
``get_random_ideal`` product over ``subFB`` and multiplies by P to the first
power, which Silex does not adopt.  Below degree 30 each pivot draws its own
R, as in Hecke.  The degree-30 threshold is Silex's own, set by measurement
on the ``grh`` release corpus: applying the reuse at every degree slowed the
quadratic rows (busy machine, geomean 1.2x to 1.4x, single rows to 4.6x), and
a degree-5 gate still left 25 rows more than 10% slower, while the gain was
consistent only on the degree-32 and degree-40 cyclotomic rows.

A ``grh`` computation does not run the bounded ``ell = 2`` class-relation
saturation before the first relation-extension slice.  Hecke v0.38.6
``Clgp.jl:_class_unit_group`` (lines 248-258) saturates at 2 only when
``improved`` is one and no saturation was done yet; ``improved`` is the
factor by which the unit search of that round (``FindUnits.jl``, lines 98
and 276) lowered the index, measured from the index after the previous
round's new relations, and the first round returns 0 (``FindUnits.jl`` line
278), so it goes straight to new relations.  Hecke's finishing loop
(``Clgp.jl`` lines 267-281) also saturates at each prime below twice the
index in every round, the first included, whenever the index is between 1
and 20 (without ``use_aut``).  Silex does not follow either rule exactly:
it defers the bounded pass for every index while the index bound is above
one, which departs from Hecke's finishing loop at small indices (except
in the small-field attempt at its stall, described above); and it has no per-round
unit-search measure like Hecke's: the deferred pass stays pending while
extension slices append relations, and runs only when an extension slice
fails or appends no relation (it then continues if the pass appended
relations, and otherwise fails as before).  When a
user-set ``max_relations`` stops extension at the relation limit, the
deferred pass returns at once, so it may never run before the search reports
that its relation budget is exhausted; the default limit is unaffected.  When validation reaches index one on the same relations
as a deferred pass (no relation appended since, for example after unit
refinement alone), the deferred pass ends without running: the accepted
index-one bound on those relations leaves it nothing to find under the
generation bound that acceptance assumes (GRH for ``grh``), and ``grh``
acceptance does not read the status it would leave.  ``relation_saturation_status()``
and the per-ell records then stay as they were at the deferral.  When an extension slice appends
relations, the status is ``not_checked`` until a later pass, as after any
relation append.  The deferral is set for ``grh`` requests only; ``proven``
and ``unknown`` requests run the bounded pass at every validation as before.

In the ``silex-class-unit-instance`` JSON, the top-level ``failure_detail``
object is the one place for structured failure detail; its keys depend on
``failure_reason``, and it is null for every reason other than
``factor_base_honesty_unwitnessed``, ``class_unit_computation_failed`` and
``relation_search_budget_exhausted``.  For ``class_unit_computation_failed``
it is an object with one key,
``cause``, free text naming the last unit-group validation outcome the
computation reached (for example ``index_one_publication_failed``); it is
null when the computation failed before validation ran.  For
``relation_search_budget_exhausted`` it is an object with the key ``cap``,
the option name of the cap that stopped the search (``max_candidates`` or
``max_relations``), preceded by the same ``cause`` key when a validation
ran.  For ``factor_base_honesty_unwitnessed`` it gives the
unwitnessed prime as ``p``, a decimal string such as ``"3"`` like every big
integer in this JSON, and ``residue_degree``, the route as ``search``
(``lattice`` or ``t2``), the last stage searched and the last stage allowed
as ``stage`` and ``max_stage``, and that stage's caps under the detail log's
names: ``radius``, ``twists`` and ``random_tries`` on the lattice route, or
``random_tries``, ``factor_attempts`` and ``element_steps`` on the T2 route.
The residue degree, stages and caps are JSON numbers.

After each small-norm pass, the relation-production prepass drops the
outstanding relation surplus.  PARI 2.17.3
``src/basemath/buch2.c:Buchall_param`` (lines 3938-3946) runs ``small_norm``
and then sets ``cache.end = cache.last``, so the surplus
(``RELSUP + RU-1``, passed to ``init_rel`` at line 3871 and included in the
initial request recorded at line 3872) is not demanded again; the next
request is the recomputed ``need`` from the current rank and unit deficits
(lines 4047-4061).  Silex sets
``cache.target_relation_count`` to the current relation count after each of
its small-norm passes in ``src/class_group/relation_production.cpp``.

Two exact edge routes have narrower routine-level anchors.  PARI 2.17.3
``src/basemath/buch2.c:Buchall_deg1`` and the degree-at-most-one branch in
``Buchall_param`` publish the trivial class group, regulator one, torsion
order two, and no free units for ``QQ``.  Hecke v0.38.6
``src/NumFieldOrd/NfOrd/Clgp.jl:_validate_class_unit_group`` likewise
short-circuits degree-one validation only when the tentative class number and
regulator are both one.  Silex uses its exact degree-one route for either
paired request, while retaining the caller's requested public ``grh`` label
when that was the request.

For negative fundamental discriminants of absolute value at most 12, PARI
2.17.3 ``src/basemath/quad.c:classno`` and ``classno2`` return exact class
number one before their general algorithms.  Silex's discriminant ``-3``
route independently counts the reduced forms of discriminant ``-3`` (the
count of the exact imaginary-quadratic route above), requires exact class
order one, reconstructs and
verifies a principal generator for every factor-base ideal, and only then
publishes the identity relation lattice.  The exceptional route does not
change the generic restart policy, certification labels, or failure-atomic
publication contract.

Galois images of accepted units on cyclic cubic fields
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``src/order_unit/unit_galois_images.cpp`` and
``src/order_unit/unit_galois_images_internal.hpp`` apply an automorphism of
the field to units accepted by the unit search and offer the images to the
unit lattice.  Hecke.jl, commit ``44b5409``, is the reference for the method:
``src/NumFieldOrd/NfOrd/Unit/FindUnits.jl`` lines 115-127 and 205-213 (the
``add_orbit`` path, which passes the image of every unit that improves a
full-rank unit context under each generator of the automorphism group to
``add_unit!``; it is switched off at line 65 there), lines 285-315
(``compute_galois_closure!``, which does the same for every stored unit until
the lattice is stable), and ``src/NumFieldOrd/NfOrd/Unit/UnitGrpCtx.jl``
lines 307-310 (``apply_automorphism`` on a factored element, which maps each
factor and keeps its exponent).  No Hecke code is copied.

The images are offered at every unit-acceptance site of the class-relation
unit step (``set_class_relation_units`` and
``improve_full_rank_class_relation_units`` in
``src/order_unit/compute.cpp``).  These sites do not check the certification
mode, so the images apply in ``grh`` runs and in any ``proven`` run that
reaches that step.  This is sound in either mode: an image is a unit of the
same order, and the certification checks below do not depend on where a unit
came from.

Silex restricts the method to a field of degree 3 with a monic integral
defining polynomial ``f`` of square discriminant.  Then ``Gal(f)`` is ``A_3``,
the field is Galois over ``Q``, and any automorphism other than the identity
generates the group.  The automorphism ``sigma`` is obtained from the stored
roots ``r_0, r_1, r_2`` in the order ``EmbeddingContext`` keeps them: with the
3-cycle ``i -> i + 1 mod 3``, ``sigma(theta) = h(theta) / f'(theta)`` where
``h(x) = sum_i r_(i+1) f(x) / (x - r_i)``.  For ``f = x^3 + a_2 x^2 + a_1 x +
a_0`` this is ``h = -a_2 x^2 + (a_1 - a_2^2) x + s`` with ``s = r_1 r_0^2 +
r_2 r_1^2 + r_0 r_2^2``.  Only ``s`` is not symmetric; it is an algebraic
integer invariant under ``A_3``, hence a rational integer, and the root balls
give it by rounding to a unique integer.  The result is used only after exact
checks: ``f(beta) = 0`` in the field for ``beta = h(theta) / f'(theta)``
(``FieldHom::set_generator_image``), ``beta != theta``, and ``sigma`` maps the
order into itself with integral coordinates (``OrderHom::image_matrix``).  A
failed check, or a ball that does not round to a unique integer within the
precision cap, leaves the images unavailable and the unit search runs without
them.

Silex-own addition: Hecke adds images only once the unit context has full
rank; Silex also adds the image of each unit accepted below full rank.  The
orbit of a lattice closes after one image of each generator, because on
``U / torsion`` the map ``sigma`` satisfies ``1 + sigma + sigma^2 = 0`` (the
norm of a unit is ``+-1``), so ``L + sigma L`` is ``sigma``-stable for every
sublattice ``L``.  The images never decide anything by themselves:
``add_independent_unit`` and ``add_dependent_unit`` test every image as they
test any candidate, and class group, regulator and certification statuses are
published by the unchanged class and unit paths.
``test/t-order-unit-galois-images.cpp`` checks the automorphism (order 3,
unavailable on a non-Galois cubic, on a quartic, with a perturbed root sum,
and on an order ``sigma`` does not map into itself) and compares ``grh`` and
``proven`` results with the images on and off, and ``grh`` results with the
perturbed root sum and with the images off.

Unit groups of non-maximal orders
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``OrderUnitGroup::compute_from_maximal_order_units`` in
``src/order_unit/non_maximal.cpp`` computes the unit group of an order ``O``
from a ``proven`` unit group of the maximal order ``O_K`` of the same field,
in any degree.  It uses the exact sequence
``1 -> O^x -> O_K^x -> (O_K/F)^x / (O/F)^x`` for the conductor ``F`` of ``O``
in ``O_K``, so ``O^x`` is the kernel of the map from ``O_K^x``.  The input
must be set, ``proven``, on an ``is_maximal()`` order of the same field that
contains ``O``; any other input fails.  Every later step is exact integer or
ideal arithmetic with verified residue discrete logarithms, and the result is
published ``proven``.  ``OrderUnitGroup::compute`` uses this route for orders
of real quadratic fields that are not known to be maximal.  Failure leaves
the output unchanged.

Source.  Hecke v0.38.6 ``src/NumFieldOrd/NfOrd/PicardGroup.jl``:
``unit_group_non_maximal`` (line 24), ``OO_mod_F_mod_O_mod_F`` (line 55) and
``_unit_group_non_maximal`` (line 133); Kluners and Pauli, *Computing residue
class rings and Picard groups of orders*, Algorithm 8.1.  The quotient
``(O_K/F)^x / (O/F)^x`` is the direct sum over the primes ``p`` of ``O``
containing ``F`` of ``prod_{q | p} (O_K/q^(v_q(F O_K)))^x`` modulo the image
of ``(O/p^m)^x``, where ``m = max ceil(v_q(F O_K) / v_q(p O_K))`` over those
``q`` (``PicardGroup.jl`` lines 85-93).  The generators of ``(O/p^m)^x`` are
those of Hecke ``_multgrp_mod_pv(p, m, p^m; method = :quadratic)``
(``ResidueRingMultGrp.jl`` line 116): a primitive element of ``O/p``
(``_primitive_element_mod_p``, line 209) and the generators of
``(1 + p)/(1 + p^m)`` from the quadratic steps
``(1 + p^k)/(1 + p^min(2k, m))``, ``k = 1, 2, 4, ...``
(``_iterative_method``, lines 263-330; ``_quadratic_method``, line 437).  The
groups ``(O_K/q^e)^x`` and their discrete logarithms are the port of
``ResidueRingMultGrp.jl`` in ``src/residue_ring/unit_group.cpp``, whose header
lists its lineage and deviations.

Deviations from Hecke in ``non_maximal.cpp``:

* Residue field of ``O`` at ``p``.  As in Hecke, ``O/p`` is the quotient of
  ``O`` by the HNF basis of ``p`` (``quo(O, p)``).  The primitive element is
  the first in a fixed order (``SmallDigitVectors`` on the coordinates where
  the HNF of ``p`` has the pivot ``p``) instead of a random draw, with Hecke's
  test ``x^((N(p) - 1)/l) != 1`` for every prime ``l | N(p) - 1``.  The order
  covers every residue class and never yields the zero vector, so the search
  ends.
* Generators of ``(1 + p^k)/(1 + p^min(2k, m))``.  Hecke takes the Smith
  generators ``1 + x`` of ``p^k/p^min(2k, m)``; Silex takes ``1 + b`` for the
  HNF basis ``b`` of ``p^k``.  Both sets generate the same subgroup, which is
  all ``OO_mod_F_mod_O_mod_F`` uses, and the tame generator is not raised to
  the exponent of ``(1 + p)/(1 + p^m)``, a power of the rational prime under
  ``p`` and so coprime to ``N(p) - 1``.  The quotient group, and so the
  kernel, is the same.
* Kernel.  Hecke forms each local quotient, the map from ``O_K^x`` to their
  direct sum, its kernel and the kernel's Smith form.  Silex takes one HNF of
  the stacked lattice ``[U | I; S | 0]``, with ``U`` the discrete logarithms
  of the ``O_K`` units (free generators, then the torsion generator) and
  ``S`` the discrete logarithms of the ``(O/p^m)^x`` generators together with
  the relations of each ``(O_K/F_p)^x``.  The rows whose left block vanishes
  are the exponent vectors of ``O^x``.  The published free generators are the
  HNF rows of that kernel, ``prod u_j^(e_j) zeta^t`` with ``t`` reduced
  modulo ``d``, kept in factored form without lattice reduction.  The torsion
  of ``O`` is computed again by ``set_units`` and must have the order ``w/d``
  that the kernel's last pivot ``d`` predicts.
* Units of ``O_K``.  Hecke uses the explicit unit group of ``O_K``.  Silex
  evaluates each factored free generator once to an element of ``O_K`` for
  its discrete logarithms.
* Fail closed.  Every step returns false, leaving the output unchanged, where
  Hecke would raise.  This includes a prime ``q`` of ``O_K`` over ``F``
  without a residue polynomial (``q`` over an index divisor of a
  polynomial-defined field, as for every prime over the conductor of a
  non-maximal equation order), where Hecke's ``ResidueField(O_K, q)`` also
  covers index divisors.

Deviations in ``src/residue_ring/unit_group.cpp`` that this route reaches:

* Primitive root.  Hecke ``_primitive_element_mod_p`` draws random elements
  of ``O/p``.  Silex tries order elements in the ``SmallDigitVectors`` order
  (the nonzero vectors of ``[0, p)^n`` by increasing largest digit) with the
  same primitivity test, so results are reproducible.  Small vectors such as
  ``1 + w_1`` come early, where counting in base ``p`` would first try the
  ``p - 1`` rational integers, none of them primitive when the residue degree
  is above one.  The order covers all of ``[0, p)^n``, so the search ends.
* Discrete logarithm in ``(O/p)^x``.  Hecke scans powers when ``q - 1 < 11``
  and otherwise runs Pohlig-Hellman with ``baby_step_giant_step``
  (``ResidueRingMultGrp.jl`` line 716) in each subgroup of prime order
  ``l``.  Silex always runs Pohlig-Hellman, with ``m = isqrt(l) + 1``, baby
  steps ``g^0, ..., g^m`` and giant factor ``g^(-m)`` as in Hecke.  The
  baby-step table is built once per ``l`` and kept for every digit of that
  ``l``, as Hecke's ``big_step_cache`` does within one call; it is a sorted
  array searched by bisection instead of a hash map, and it is held only for
  one discrete logarithm.  A lookup miss fails closed, and equal keys are
  equal residues, so a false match cannot occur.  As a memory bound with no
  Hecke counterpart, when the table would hold more than ``2^22`` residue
  coefficients (``kMaxBabyStepCoefficients``, about ``sqrt(l) * f > 2^22``
  for residue degree ``f``) the digit is found by a scan of the ``l`` powers
  instead, at cost ``O(l)``.  Every route returns the same logarithm, the
  unique digit in ``[0, l)``.

Relative class number diagnostic.  Under debug checks
(``SILEX_ENABLE_DEBUG_CHECKS`` and an ``expensive`` class-group level in the
``DiagnosticsContext``), after a class/unit transaction publishes the class
group of a maximal order recorded as ``Q(zeta_n)``, Silex checks that the
exact relative class number ``h^- = h / h^+`` divides the published class
number (``h = h^- h^+``); a failure goes to the debug-failure callback.  The
check reads the published objects only and never changes a result or a
label, and Silex has no public ``h^-`` accessor.  ``h^-`` is computed as
PARI 2.17.3 ``subcyclohminus`` does for ``H = {1}`` (``pclgp.c:4081``,
``rel_class_num`` line 3903, ``unit_index`` line 3888, and its
documentation): ``h^- = Q w prod_K N(-B_{1,chi}/2)`` over the imaginary
cyclic subfields ``K`` (Washington, *Introduction to Cyclotomic Fields*,
GTM 83, Theorem 4.17, 1st edition, 1982), with ``f`` the conductor of
``Q(zeta_n)``,
``w = lcm(2, f)`` and ``Q = 1`` exactly when ``f`` is a prime power, else
``Q = 2`` (Washington, Corollary 4.13, 1st edition, applied to the conductor ``f``
because Washington's ``n`` is not ``2 mod 4``).  Silex enumerates the odd Dirichlet characters modulo ``f``
with
FLINT ``dirichlet``, one per Galois orbit, takes
``B_{1,chi} = (1/f_chi) sum_{a <= f_chi} a chi(a)`` of the primitive
character, and evaluates the norm as the resultant with ``Phi_d``,
``d = ord chi``.  PARI evaluates ``B_{1,chi}`` by the half sum
``-(2 - conj(chi)(2))^{-1} sum_{a <= f_chi/2} chi(a)`` from the same
documentation.  The diagnostic makes no check for conductors above 10000, a
resource bound only.  ``test/t-cyclotomic-relative-class-number.cpp``
compares ``h^-`` and ``Q`` with ``subcyclohminus`` from PARI/GP 2.17.4 for
every ``n <= 200``.

Factored elements and analytic products
---------------------------------------

``src/factored_element`` implements formal products and compact elements,
structural roots, explicit evaluation, logarithmic embeddings, and compact
base representations.  PARI ``famat`` behavior and Hecke
``src/Misc/FactoredElem.jl`` and ``CompactRepresentation.jl`` supply the
formal-product and compact-power baselines.  Exact expansion is explicit and
is not a hidden side effect of structural operations.  Expansion follows
Hecke's ``evaluate(FacElem)`` (``_ev`` in ``src/Misc/FactoredElem.jl``),
which halves exponents of absolute value at least 10 and squares the
recursive part; the small powers, odd residual factors, and that square at
each level are multiplied with a balanced product tree, as PARI's
``gen_product`` (``src/basemath/bb_group.c``) does for ``gen_factorback`` and
``nffactorback``, rather than into one running accumulator.  Field products
are exact and canonical, so the expanded value does not depend on the
multiplication order.  The reduced power and square tests expand only the
leftover factors whose exponents are not multiples of the root degree.  In
degree 10 and higher, the reduced power test for ``n >= 3`` first runs the
first admissible prime of the residue disproof of degree 10 and higher
(above) on the leftover ``r = prod g_i^(e_i)`` without expanding it.  It
reduces each factor modulo ``p`` and multiplies the residues modulo
``f mod p``.  This is valid because reduction from ``Z_(p)[x]`` is a ring
homomorphism and ``f`` is monic integral.  The screen walks the same primes
with the same admissibility as the scan of the expanded ``r``.  At a prime
where some factor is not ``p``-integral, it stops without deciding, since
the admissibility of ``r`` there is unknown.  It therefore answers ``false``
only where the scan of the expanded leftover would.  There, the only other step of
``Element::is_power`` that answers "not a power" is the residue disproof
of the Hensel prime search, which is also an exact residue disproof, and
a non-power cannot verify, so every answer is
unchanged, except that a non-power the screen decides now returns "not a
power" where expanding the leftover would have failed for lack of
resources.  When it decides nothing, the leftover is expanded and tested as
before, with the full scan.  The one-prime limit is a resource bound only:
each prime costs a pass over all factors, which a true power pays without
benefit.

The compact power test of a factored unit or relation-saturation candidate
follows Hecke's ``is_power(::FacElem, n)`` (Hecke.jl commit 44b5409,
``src/NumField/NfAbs/CompactRepresentation.jl``, lines 370-432).  It removes
the formal exponent quotient, writing the input as ``a = s^n * r``.  When the
conjugate-log bound of ``r`` is at most the integer square root of that of
``a``, Hecke tests ``r`` with ``_ispower(r, n)``; that call drops the ideal
decomposition, so ``compact_presentation`` recomputes the factorization of
``r`` with ``factor_coprime`` (lines 18-20).  Otherwise Hecke tests ``a`` with
its decomposition.  Silex has no port of ``factor_coprime``: its test of
``r`` reduces from the unit ideal, which is valid only when ``r`` is a unit.
Silex therefore takes that branch only for a unit ``r``.  A saturation
candidate with a nonzero factor-base row always takes the branch for ``a``
with that row.  For a unit input, ``r`` is a unit when ``s`` is empty
(``r = a``).  Otherwise an ``r`` whose factored norm, the product of
``N(f)^e`` over its factors, is not ``+-1`` is not a unit, since units have
norm ``+-1``, and is rejected without being expanded; any other ``r`` is
expanded and checked to generate the unit ideal of the order.  When the
check fails, Silex tests ``a``.  This is a recorded deviation.  Both
branches decide the same question, since ``a = s^n * r``, so only the cost
differs.
Whether to port ``factor_coprime`` is a separate decision.

The split of each exponent ``v`` into ``v = q*n + e`` also differs.  Hecke
uses Julia's ``divrem`` (line 390), which truncates, so on the path with the
conjugate-log comparison (``easy = false``) ``e`` has the sign of ``v`` and
lies in ``(-n, n)``.  Silex floors (``compact_floor_divrem_positive`` in
``src/class_group/class_group.cpp``, used by ``compact_split_power``), so
``e`` lies in ``[0, n)``.  For a negative ``v`` that ``n`` does not divide,
the two leftovers ``r`` differ, and so can the conjugate-log comparison that
chooses between the branches.  The answer does not change, since both
branches decide whether ``a = s^n * r`` is an ``n``-th power.  This is an
existing deviation.

The split also applies to different entries.  Hecke iterates over the
``FacElem`` dictionary (lines 383-389), whose equal bases are already merged
into one entry with the summed exponent, and skips bases equal to one.
``compact_split_power`` splits each stored entry of the factored element on
its own, merging no equal bases and keeping bases equal to one.  For
example, ``f^1 * f^1`` with ``n = 2`` leaves ``r = 1`` in Hecke and
``r = f * f`` in Silex.  The leftover and its conjugate-log bound can
therefore differ, and so can the branch chosen.  When both sides decide, the
answer is the same, for the same reason as above.  Not merging has two
further consequences, neither of which affects a label.  In the ``f * f``
case Silex skips the structural-power shortcut that Hecke takes at once, so
it can fail where ``Element::is_power`` is unsupported while Hecke returns.
The root returned can also differ from Hecke's by an ``n``-th root of unity.
This is an existing deviation.

The logarithmic embedding follows Hecke's ``conjugates_arb_log`` for
``FacElem`` (``src/NumFieldOrd/NfOrd/FacElem.jl``): equal bases are merged
into one dictionary entry with summed exponents, each base is evaluated with
guard bits, and the sum is widened by Hecke's ``expand!``
(``src/Misc/acb_root_ctx.jl``) as the final rounding.  The published radius
of each logarithm is at most ``2^-precision``, but it is not monotone in the
working precision, so it may be larger or smaller than before merging while
remaining a rigorous enclosure.

``src/zeta`` follows the PARI analytic class-regulator and
Belabas--Friedman-style bounds used by the class/unit proof consumers.  The
Belabas--Friedman error bound assumes GRH; see "Class groups and order units"
for how certification consumes it.  Arb
balls preserve explicit precision and error information; an inconclusive
interval does not become a proof by heuristic rounding.

S-class and S-unit publication
------------------------------

``src/sunit`` publishes proven S-class and S-unit data from proven ordinary
class/unit inputs.  PARI 2.17.3 ``src/basemath/bnfunits.c:119-235`` supplies
selected-prime class rows, HNF/kernel construction, valuation bases, and
nonunit generators.  The S-regulator is the S-unit lattice regulator
``R h^(S) prod log N(P)`` of Bernard and Roux-Langlois (ASIACRYPT 2020,
Prop. 2.2), with ``h^(S) = h / h_S`` taken exactly as the index of the
nonunit valuation HNF; PARI's ``bnfsunit`` reports ``R h_S prod log N(P)``
instead (``bnfunits.c:217-233``), which is ``h_S^2 / h`` times it.  See
:doc:`sunit_groups`.  Hecke 0.39.19
``src/NumFieldOrd/NfOrd/Clgp/Sunits.jl:1-265`` supplies the corresponding
class-group quotient, valuation-HNF, compact-generator, and combined-group
maps.  Silex deliberately orders coordinates as torsion, ordinary free, then
nonunit and exposes owned result objects rather than a reference-system
container layout.

The published witnesses are factored products whose exponents come from HNF
transforms and can be very large, so Silex does not verify them by expanding
the product.  For each class-relation HNF row, the witness is
``w_i = prod_j g_j^C[i,j]``, a product of stored relation generators.
For every generator ``g_j`` that some witness uses, Silex proves once
that its principal ideal equals the ideal of its stored factor-base row,
``(g_j) = prod_P P^R[j,P]``.  This is an exact fractional-ideal
equality, so it also rejects a generator that carries a prime outside the
factor base.  This check is required because some relation rows are installed
from known data without being factored again.  The ideal map
``v -> prod_P P^v[P]`` is a homomorphism, so the exact matrix
identities already checked give the claimed principal ideals:

- the HNF transform identity ``C * stored == rows``;
- the S-class identity ``coef * augmented == d * generator_rows``;
- the two relation-kernel products that must be zero;
- the valuation transform identity ``transform * raw == valuation_rows``.

The ideal relation of each selected prime is still checked by expansion when
it is found; its multiplier has only a few small factors.  Each S-class
invariant witness and each S-unit generator is also checked against its
factored valuations at every selected prime.  Where a selected prime equals a
factor-base prime, the expected valuation adds the contributions from both.
Correctness therefore rests on three things: the per-generator ideal proofs,
the checked matrix identities, and exact factored-element arithmetic.
Hecke's FacElem S-unit code places the same trust in factored arithmetic.
Silex's check is stricter than the upstream S-unit routine: Hecke 0.39.19
``Sunits.jl`` leaves both its ideal-relation check and its final generator
check commented out and trusts the relation rows.  A composition coefficient
that does not fit in ``slong`` is not refused: ``compact_multiply_power_fmpz``
evaluates the factored base and raises it to the ``fmpz`` power, which is exact
but may be expensive.  Factored exponent products that overflow ``slong`` in
``FactoredElement::pow_si``, and factored valuations that overflow ``slong``,
fail the build at the failing stage instead of wrapping.  A failed proof never
falls back to another check.

Maintenance requirements
------------------------

A mathematically significant change must identify the upstream version and
file or routine when one exists, state the behavior being preserved or
changed, add focused invariant or differential tests, and update this page
when lineage changes.  Temporary range-level investigation belongs with task
evidence, not in the public repository.  Do not introduce a proof rule,
normalization, stopping condition, certification label, or performance
heuristic merely to make a fixture pass.

The tracked-tree source-name gate allows source-project names in documentation
and legal attribution.  It rejects retired project identities and upstream
project-name tokens in active source paths and contents, public headers,
identifiers, tests, fixtures, examples, native benchmarks, tools, diagnostics,
protocol fields, and build labels.  Cross-engine corpora and campaign
orchestrators are not part of the Silex source tree.  See
:doc:`../development/source_fidelity` for the contributor-facing procedure.

Cyclotomic embedding roots
--------------------------

The complex roots of ``Phi_n`` for the embeddings of ``Q(zeta_n)`` are computed
as ``cos(2 pi k / n) + i sin(2 pi k / n)`` with FLINT ``arb_sin_cos_pi_fmpq``
(rigorous enclosures) instead of isolating the roots of ``Phi_n``, as Hecke
v0.39.19 ``src/Hecke.jl`` lines 318-364 (the cyclotomic branch of
``conjugate_data_arb_roots``; the ``sincospi`` loop is lines 340-363)
computes them with ``sincospi``.  Silex deviates on purpose in three ways:
it requires each ball to have relative accuracy of the requested precision,
where Hecke requires an absolute radius below ``2^-p``; it keeps the place
order of the generic route (FLINT ``_acb_vec_sort_pretty`` on the first
roots, the stored order on later refinements), where Hecke orders the places
by ``k``; and it starts 32 guard bits above the requested precision and
doubles the working precision up to 8 times that start, then falls back to
the generic route, where Hecke raises the precision by a factor of 1.3
without a cap.
