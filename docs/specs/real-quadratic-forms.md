# Real quadratic orders on the grh path: an indefinite-form backend

Status: design, not implemented. No code depends on this document.
Base: Silex `38757bf4`. Every `file:line` below refers to that commit.

## 1. Scope and fixed decisions

This spec describes a class/unit backend for **maximal orders of real
quadratic fields** under a `grh` request of the paired class/unit
transaction. It replaces the generic relation search, relation-kernel unit
extraction and the class-relation unit recomputation in validation with a
route built on reduced indefinite binary quadratic forms that carry a
certified distance (Buchmann's subexponential method in the form of
Cohen, GTM 138, Section 5.9, and Jacobson-Williams 2009, Algorithm 13.3).

Fixed by earlier decisions (not reopened here):

- The route of Jacobson-Williams 2009 Algorithm 13.3 together with Cohen
  GTM 138 Algorithms 5.9.2 and 5.9.3 is accepted as proof input for the
  `grh` real quadratic result: the regulator is taken as a real gcd of
  relation distances with certified error tracking.
- At publication Silex also checks, exactly, that the explicit fundamental
  unit built from the relations is a unit (Section 6).
- Units are published as a `FactoredElement` power product of the relation
  multipliers, the current `OrderUnitGroup::set_units` contract
  (`include/silex/order_unit.hpp:184-191`). A compact representation
  (Jacobson-Williams 2009, Chapter 12) is added only if the factor count
  proves costly.
- Maximal orders first. Non-maximal orders keep the existing
  maximal-to-order path (Section 9).
- The GRH factor-base bound, the Belabas-Friedman (BF) index-one test and
  the `grh` labels stay as today (Section 7).
- Any change to labels or proof-record fields is a question for the user
  (Section 12), not a decision of this spec.

Out of scope: `proven` requests, imaginary quadratic orders (they have their
own backend), degree three and up, public API changes.

## 2. Today's path for a grh real quadratic order

1. Policy. A `grh` request in degree `!= 1` takes the GRH branch of the
   policy selector before any quadratic special case:
   `src/order_unit/class_unit_transaction.cpp:258-281` sets the GRH
   factor-base bound (`grh_factor_base_bound`), a `norm_bounded` factor
   base, `lll` relations, `class_relation` units and `lll` continuation.
   The `quadratic_rank_one` / `relation_completion_table` branch at
   `class_unit_transaction.cpp:291-295` and the generic plan call at
   `class_unit_transaction.cpp:302-317` are reached only by `proven`
   requests. The comment at
   `src/class_group/relation_factor_base_plan.cpp:880-886` ("Silex routes
   real quadratic orders through the generic plan", the PARI floor applied
   to imaginary orders only) therefore describes the proven path; on the grh
   path a real quadratic order uses the GRH norm-bounded base and the LLL
   relation route.
2. Dispatch. `compute.cpp:6072-6075` sends the `lll` relation policy to
   `OrderUnitGroup::compute_with_relation_class_group_`
   (`src/order_unit/compute.cpp:5151`).
3. Relations. `compute_tentative_candidate_` builds the class relations
   (`compute.cpp:5197-5208`); the relation-production route first offers
   the order to the imaginary form backend
   (`src/class_group/relation_production.cpp:68-85`), which declines real
   orders (signature and discriminant-sign checks,
   `src/class_group/maximal_imaginary_quadratic_relation_backend.cpp:1280-1295`).
   For rank one the relation target is the rank plus a surplus of five
   (`relation_production.cpp:47-53`).
4. Units. Because `transaction && rank > 0`, the refresh options set
   `use_class_relation_units` and `require_source_units`
   (`compute.cpp:5306-5317`); units come from `set_class_relation_units`
   (relation-kernel linear algebra). The continued-fraction shortcut for
   degree two is excluded on the transaction path
   (`compute.cpp:5394-5396`, `!transaction`).
5. Validation. `validation_uses_class_relation_units`
   (`src/order_unit/validation.cpp:1473-1480`) is true for
   `require_source_units && rank > 0`, so every validation recompute
   rebuilds the units from class relations
   (`validation.cpp:1507-1530`, and the loop at `validation.cpp:1997-2010`).
   A unit supplied from outside the class relations is recomputed away.
   This is why a continued-fraction unit inside the transaction could not be
   used by control flow alone.
6. Acceptance. The BF index-one test (`grh_validation_index_one_test`,
   `validation.cpp:503-526`; analytic index bound
   `validation.cpp:530-600`, Belabas-Friedman 2015, p. 1, footnote 1, and
   Theorem 7) accepts the candidate pair; `publish_grh_labels`
   (`src/class_group/class_group.cpp:7031-7053`) sets both labels to `grh`
   after checking computed torsion, called from
   `compute.cpp:5727-5745`.

## 3. Sources

The route uses only published methods. Reference implementations are read
for behavior, never copied as certificates.

- [C] H. Cohen, *A Course in Computational Algebraic Number Theory*,
  GTM 138, Springer. Section 5.2 (ideals and quadratic forms), Section
  5.6.1 (reduced indefinite forms and the reduction operator rho; the
  reduction criterion is on p. 257), Section 5.8 (Shanks' infrastructure and
  the distance function), Section 5.9 (Buchmann's subexponential
  algorithm): Algorithm 5.9.1 (composition of forms with distance),
  Algorithm 5.9.2 (the real quadratic class group and regulator; step 9 is
  the "be honest" check, step 11 the kernel and real gcd), Algorithm 5.9.3
  (real gcd with a regulator lower bound) and its remark (2) (track absolute
  errors).
- [JW] M. J. Jacobson Jr. and H. C. Williams, *Solving the Pell Equation*,
  CMS Books in Mathematics, Springer 2009. Section 13.4 (pp. 322-331):
  Proposition 13.13 (the determinant of the extended relation lattice is
  hR), Algorithm 13.3 (p. 324: relation matrix, HNF, kernel, R as a real gcd
  of the kernel distances, acceptance when hR < 2h*), p. 324 (a compact
  representation of the fundamental unit from R, Chapter 12; the real gcd
  precision can be fixed in advance when the multipliers are explicit),
  p. 325 (each multiplier stored explicitly or in compact form), p. 329 (the
  result is conditional on GRH for factor-base generation and on ERH-type
  assumptions for lattice generation). Chapter 12 (compact representations,
  Section 12.3 for their arithmetic).
- [BF] K. Belabas and E. Friedman, 2015, as Silex already cites it for the
  index-one test (`src/order_unit/validation.cpp:539-563`, p. 1, footnote 1,
  and Theorem 7).
- [PARI] PARI/GP 2.17.3, `src/basemath/buch1.c`: `dist` (715),
  `real_relations` (724-880), `real_be_honest` (882), `gcdreal` (913),
  `get_R` (931), `Buchquad_i` (969-1162). Reference behavior only: PARI
  never builds the unit, and its acceptance test `0.8 <= h R invhr <= 1.3`
  (`get_R`) is a heuristic, not a certificate.
- [FLINT] FLINT 3.6.0 `qfb` documents positive definite forms only
  ("Indefinite forms are not supported"), so the indefinite reduction,
  rho step and composition are new Silex code; `qfb_nucomp`/`qfb_reduce`
  cannot be reused for D > 0.

Citation status. The algorithm and proposition numbers of [C] and [JW]
above come from a source reading in which Cohen's PDF text was partly
garbled. The numbers are believed correct, but every formula this spec
quotes from [C] Sections 5.6, 5.8 and 5.9 must be checked against the page
images during math review (MR-1). Where this spec names a result by section
only, the exact theorem number is open and is listed as a question (Q-S1 to
Q-S4 in Section 12).

## 4. Forms, reduction and distances

### 4.1 Form-ideal correspondence

Let D > 0 be the discriminant of the maximal order O_K (fundamental, not a
square). A primitive form f = (a, b, c) with b^2 - 4ac = D corresponds to
the O_K-ideal a Z + ((-b + sqrt D)/2) Z (scaled by sign of a), and
composition of forms corresponds to ideal multiplication ([C] Section 5.2).
Silex's imaginary backend already uses the same lattice for prime ideals in
the order basis (1, omega)
(`maximal_imaginary_quadratic_relation_backend.cpp:361-381`, citing [C]
Proposition 5.1.4, Proposition 5.2.1, Lemmas 5.4.5 and 5.5.1); those
statements are made for both signs of D, which the math review confirms
(MR-2).

Wide versus narrow. Classes of forms under SL2(Z) give the narrow class
group. Silex publishes the ordinary (wide) class group of O_K, so the route
identifies (a, b, c) with (-a, b, -c) as [C] Section 5.9.1 prescribes; gp's
`quadclassunit` returns the wide group too (its h equals `bnfinit`'s h,
including fields where the narrow and wide class numbers differ, such as
D = 12 and D = 60). (MR-3.)

Orientation. Each factor-base prime p = p Z + (omega - r) Z keeps the
orientation check of the imaginary backend
(`quadratic_form_prime_orientation_matches`,
`maximal_imaginary_quadratic_relation_backend.cpp:623`, and
`identify_quadratic_form_primes`, `:682`), generalized to D > 0.

### 4.2 Reduced indefinite forms and the cycle

A form of discriminant D > 0 is reduced when |sqrt D - 2|a|| < b < sqrt D
([C] Section 5.6.1, p. 257). The reduction operator is
rho(a, b, c) = (c, r(-b, c), (r^2 - D)/(4c)), where r(-b, c) is the
representative of -b modulo 2c chosen as in [C] Section 5.6.1. Iterating
rho reduces any form; on reduced forms rho is a permutation whose orbits
(cycles) are exactly the reduced forms of one class ([C] Section 5.6.1;
exact statement to confirm, Q-S1).

All comparisons with sqrt D are decided exactly: D is not a square, so
b < sqrt D is b <= isqrt(D), and |sqrt D - 2|a|| < b reduces to integer
comparisons of squares. No floating-point value decides reducedness or a
rho step.

### 4.3 Multipliers and distance

Each rho step maps the ideal of f to the ideal of rho(f) times an explicit
element psi of K ([C] Section 5.8; the multiplier of a rho step is
(b + sqrt D)/(2c) up to the sign convention fixed in [C] Section 5.8.1,
to confirm, Q-S2). Composition followed by reduction likewise has an
explicit multiplier ([C] Algorithm 5.9.1). The route keeps:

- the **exact** multiplier of every step, as an `Element` of the parent
  field (a factor of a `FactoredElement`);
- the **distance** delta = log|sigma_1(psi)| as an Arb ball, where sigma_1 is
  the real embedding fixed by the parent field's `EmbeddingContext` (the one
  `set_units` uses for the regulator, MR-4).

The distance of a product of steps is the sum of the step distances
([C] Section 5.8). Because each multiplier is exact and of height O(log D)
(the coefficients of a reduced form are below sqrt D), the only error is
the Arb radius of each logarithm; summing L steps adds L radii, which is the
absolute-error bookkeeping of [C] Algorithm 5.9.3, remark (2). Arb
arithmetic rounds outward, so every distance ball contains the true value.
