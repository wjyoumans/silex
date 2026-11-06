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

## 5. Relations and the class group

### 5.1 Factor base

The factor base is today's GRH factor base: every prime ideal of norm at
most the GRH bound min(BDF, Bach), built and recorded by
`grh_factor_base_bound` (`class_unit_transaction.cpp:258-269`) and checked
fail-closed at `compute.cpp:5212-5241`. The route does not change the bound,
the base or its generation record (Section 7). A sub-factor-base of small
split primes drives the random products, chosen as the imaginary backend
chooses it (`build_quadratic_subfactor_base`,
`maximal_imaginary_quadratic_relation_backend.cpp:846`); for D > 0 that
choice follows [PARI] `Buchquad_i`/`real_relations` behavior and is not a
new heuristic (Q-S3 asks for the exact source lines before implementation).

### 5.2 Relation generation ([C] Algorithm 5.9.2; [JW] Algorithm 13.3, steps 1-3)

1. Rational relations, as in the imaginary backend
   (`maximal_imaginary_quadratic_relation_backend.cpp:1510-1537`): for a
   split p, p p' = (p); for a ramified p, p^2 = (p). Multiplier: the
   rational integer p, exact.
2. Random relations. Form f = prod_i p_i^(e_i) over the sub-factor-base
   with random exponents, times one target prime form, by composition with
   distance ([C] Algorithm 5.9.1). Reduce, then walk the cycle with rho
   ([C] Algorithm 5.9.2; [PARI] `real_relations`). At each reduced form
   g = (a, b, c), try to factor |a| over the factor base with orientation
   from b modulo 2p (the imaginary backend's `factor_quadratic_form`,
   `:979`, and `add_form_factorization_row`, `:1039`, generalized to signed
   a). A smooth g gives the relation
   prod_i p_i^(e_i) = (gamma) prod_j q_j^(v_j), so the row
   x = e - v has (gamma) = prod p^(x), where gamma is the exact product of the
   composition and rho multipliers of this candidate.
3. Large-prime partial relations are optional, as in the imaginary backend
   (`matching_large_prime_partial`, `:1231`).

The walk length per candidate and the random-exponent ranges follow
[PARI] `real_relations` (724-880); they are taken from that source, with
line references, in the implementation task (Q-S3), not chosen here.

Each relation carries the explicit `Element` gamma (needed by Section 6
and by the published relation record, `include/silex/relation.hpp:48-66`,
which stores an explicit generator) and its distance ball
delta = log|sigma_1(gamma)|. Its height grows with the distance walked, so
the walk cap also bounds generator size.

Each published relation is checked exactly against its generator through
`RelationAccess::set_relation_from_known_row`
(`src/relation/relation_internal.hpp:28`), as the imaginary backend does
(`maximal_imaginary_quadratic_relation_backend.cpp:1498-1508`). This keeps
the class-group record exact independently of the form algebra.

### 5.3 Class group

The relation rows form the matrix A over the factor base. Its HNF and SNF
are computed with Silex's existing tools: the staged modular HNF context
(`fmpz_smat::HnfContext`, as at
`maximal_imaginary_quadratic_relation_backend.cpp:1469-1478`) to detect full
rank, and `publish_presentation` for the SNF with Silex's own generator
normalization (not PARI's `get_clgp`). SNF generators are products of
factor-base prime ideals and so are Silex ideals directly; no form is
published. The class group is h_cand = det(HNF(A)) when A has full rank
([JW] Proposition 13.13, with the regulator factor of Section 6). Its
correctness rests, as today, on factor-base generation under GRH and on the
BF index-one test (Section 7); [JW] Algorithm 13.3's acceptance hR < 2h* is
not used, the BF test takes its place.

## 6. Regulator and fundamental unit

### 6.1 Kernel

Compute an integer basis x^(1), ..., x^(k) of the left kernel of A
(integer vectors with x A = 0), by HNF with transformation over Z
([JW] Algorithm 13.3, step 5; [C] Algorithm 5.9.2, step 11). For each,
prod_i gamma_i^(x_i) generates the unit ideal, so it is a unit, and its
distance d_j = sum_i x_i delta_i equals k_j R for an integer k_j, where R is
the regulator of O_K ([JW] Proposition 13.13). This is exact algebra; only
the balls d_j carry error.

### 6.2 Real gcd with error bounds ([C] Algorithm 5.9.3; [JW] p. 324)

Run Euclid's algorithm on the balls |d_j|, carrying the integer Bezout
coefficients c_j alongside:

- At each step the integer quotient q = round(u / v) must be the same for
  every point of the balls; when the balls do not decide it, raise the Arb
  precision (all distances are recomputed from the exact multipliers) and
  restart. A precision cap ends the attempt (failure semantics: Q-U3).
- Every remainder is an integer multiple of R. Every real quadratic order
  has regulator at least R_min = log((1 + sqrt 5)/2) ([JW] p. 324; [C]
  Algorithm 5.9.3's regulator lower bound). A remainder ball whose upper
  bound is below R_min is therefore exactly zero, and Euclid stops.
- The result is R_cand = |sum_j c_j d_j| = g R with g = gcd(k_j), and the
  unit exponent vector y = sum_j c_j x^(j) (exact integers).

[JW] p. 324 notes that the needed precision can be fixed in advance when the
multipliers are explicit (Maurer's analysis, cited there; Q-S4 asks for
that bound's exact statement). The adaptive rule above needs no such bound
for soundness; the a-priori bound only sets the starting precision.

Soundness note for the review (MR-5): the published regulator is not this
ball. `set_units` recomputes the regulator of the published unit from its
own certified logarithmic embedding, and the BF test checks the index of
the pair. A wrong real gcd could only give a unit of index g > 1, which the
BF test rejects under GRH. The real-gcd error analysis is needed for the
route to *reach* index one, not for the soundness of what it publishes.

### 6.3 The unit

epsilon = prod_i gamma_i^(y_i), published as one `FactoredElement`
(`include/silex/factored_element.hpp:31-62`; factors pushed with
`push(gamma_i, y_i)`) through `set_units`
(`include/silex/order_unit.hpp:188-191`), with torsion {+1, -1}. The number
of factors is the number of relations with y_i != 0, at most the relation
count. `push` takes `slong` exponents; a y_i outside `slong` makes the
route decline (Q-U3). The sign of N(epsilon) is not tracked separately: the
exact check of Section 6.4 computes it.

A compact representation ([JW] Chapter 12) is not built. It becomes a
follow-up only if timing (Section 11) shows that the factor count or the
evaluation in Section 6.4 dominates.

### 6.4 Publish-time unit check (decided: check that epsilon is a unit)

Before publication Silex checks exactly that epsilon is a unit of O_K.
Two exact checks exist or can be built; the choice is Q-U1:

- (A) Expand and test. The public, untrusted `set_units` path already does
  this: `copy_and_validate_generators`
  (`src/order_unit/order_unit.cpp:566-595`) evaluates each factored
  generator and calls `evaluated_is_order_unit` (`order_unit.cpp:552-559`:
  the principal ideal of the value is the unit ideal). Exact and independent
  of the relation records, but the expanded epsilon has about R / log 2 bits
  (about 260k bits at D = 1000000000009, R about 1.8e5), so its cost grows
  with R.
- (B) Factored test. Compute v_P(epsilon) = sum_i y_i v_P(gamma_i) for every
  prime ideal P dividing some N(gamma_i), with v_P(gamma_i) computed from the
  element gamma_i (not read from the stored row), and accept when every
  valuation is zero; then (epsilon) = O_K and epsilon is a unit ([C]
  Section 4.8, prime-ideal valuations; exact algorithm number to confirm in
  review, MR-6). Cost O(relations x primes), independent of R, and still
  independent of the relation rows.

Recommendation: (B) as the publish check, with (A) used in tests as an
oracle on small-R rows.
