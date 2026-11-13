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
   `class_unit_transaction.cpp:292-295` and the generic plan call at
   `class_unit_transaction.cpp:303-318` are reached only by `proven`
   requests. The comment at
   `src/class_group/relation_factor_base_plan.cpp:881-887` ("Silex routes
   real quadratic orders through the generic plan", the PARI floor applied
   to imaginary orders only) therefore describes the proven path; on the grh
   path a real quadratic order uses the GRH norm-bounded base and the LLL
   relation route. (`quadratic_working_bound_floor` follows the comment, at
   `relation_factor_base_plan.cpp:888`.)
2. Dispatch. `compute.cpp:6073-6077` sends the `lll` relation policy to
   `OrderUnitGroup::compute_with_relation_class_group_`
   (`src/order_unit/compute.cpp:5151`).
3. Relations. `compute_tentative_candidate_`
   (`src/class_group/lll_relation_search.cpp:2054`, called at
   `compute.cpp:5200-5211`) runs the LLL relation route
   (`run_lll_relation_route_`, `lll_relation_search.cpp:1545`). The
   imaginary form backend is not on this path: it is reached only under the
   `relation_completion_table` policy
   (`src/class_group/native_relation_search.cpp:1343-1351`, then
   `src/class_group/relation_production.cpp:68-85`), and its guard declines
   real orders anyway (signature and discriminant-sign checks,
   `src/class_group/maximal_imaginary_quadratic_relation_backend.cpp:1280-1295`).
4. Units. Because `transaction && rank > 0`, the refresh options set
   `use_class_relation_units` and `require_source_units`
   (`compute.cpp:5307-5317`); units come from `set_class_relation_units`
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
   `compute.cpp:5728-5745`.

## 3. Sources

The route uses only published methods. Reference implementations are read
for behavior, never copied as certificates.

- [C] H. Cohen, *A Course in Computational Algebraic Number Theory*,
  GTM 138, Springer. Section 4.8.3 (p. 201 ff.; Algorithm 4.8.17,
  prime-ideal valuations), Section 5.2 (ideals and quadratic forms;
  Theorem 5.2.9, the form-ideal correspondence for D > 0), Lemma 5.4.5
  (composition of ideals; the content d), Section 5.6.1 (reduced
  indefinite forms and the reduction operator rho; Definition 5.6.2 and
  Proposition 5.6.3 (3), the reduction criterion, p. 262), Section 5.8
  (Shanks' infrastructure; Definition 5.8.1, the distance, pp. 279-280;
  Proposition 5.8.3, the rho step, p. 281), Section 5.9 (Buchmann's
  subexponential algorithm): Algorithm 5.9.1 (composition of forms with
  distance; it tracks the distance only and outputs no element),
  Algorithm 5.9.2 (the real quadratic class group and regulator; step 6
  orients each prime, step 7 recomputes the distance, step 9 is the "be
  honest" check, step 11 the kernel and real gcd), Algorithm 5.9.3 (real
  gcd, p. 294, with the stop bound 0.2 and floor quotients) and the remark
  (2) after it (track absolute errors).
- [JW] M. J. Jacobson Jr. and H. C. Williams, *Solving the Pell Equation*,
  CMS Books in Mathematics, Springer 2009. Section 13.4 (pp. 322-331):
  Proposition 13.13 (p. 323: the extended relation lattice of pairs
  (v, log|gamma|), whose determinant is hR), Algorithm 13.3 (p. 324:
  relation matrix, HNF, kernel, R as a real gcd of the kernel distances,
  acceptance when hR < 2h*), p. 324 (the real-gcd stop bound
  log((1 + sqrt 5)/2), the least possible regulator, after Cohen, Diaz y
  Diaz and Olivier), p. 324 (a compact
  representation of the fundamental unit from R, Chapter 12; the real gcd
  precision can be fixed in advance when the multipliers are explicit),
  p. 325 (the relation generator is gamma/d, d the denominator of the
  factored ideal; each generator stored explicitly or in compact form),
  p. 329 (the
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
composition of forms corresponds to ideal multiplication. For D > 0 this
is [C] Theorem 5.2.9: a correspondence of narrow classes, with the
scaling element alpha chosen so that sign N(alpha) = sign a. Silex's
imaginary backend already uses the same lattice for prime ideals in
the order basis (1, omega)
(`maximal_imaginary_quadratic_relation_backend.cpp:361-381`, citing [C]
Proposition 5.1.4, Proposition 5.2.1, Lemmas 5.4.5 and 5.5.1). Lemma 5.5.1
is stated only for positive definite forms (D < 0); for D > 0 the route
cites Theorem 5.2.9 instead. The backend's lattice checks do not use the
sign of D, so they carry over once omega is built as in Section 8 (MR-2).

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
`identify_quadratic_form_primes`, `:682`), generalized to D > 0. For
D > 0 the orientation rule is [C] Algorithm 5.9.2 step 6 (the sign
epsilon_p of a prime form is fixed by b mod 2p).

### 4.2 Reduced indefinite forms and the cycle

A form of discriminant D > 0 is reduced when |sqrt D - 2|a|| < b < sqrt D
([C] Definition 5.6.2 and Proposition 5.6.3 (3), p. 262). The reduction
operator is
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
element psi of K. For f = (a, b, c) the multiplier is
psi = (b + sqrt D)/(2a) ([C] Proposition 5.8.3 and the derivation before
it, p. 281): psi (a Z + ((-b + sqrt D)/2) Z) = c Z + ((b + sqrt D)/2) Z,
which is the lattice of rho(f) because r(-b, c) = -b mod 2c. The inverse
step has multiplier -(-b + sqrt D)/(2c). Composition followed by reduction
likewise has an exact multiplier: the composed ideal is d times the
ideal of the composed primitive form, d the content of [C] Lemma 5.4.5,
and each following rho step contributes its Proposition 5.8.3 multiplier.
([C] Algorithm 5.9.1 tracks only the distance and outputs no element, so
it is cited for the distance, not the multiplier.) The route keeps:

- the **exact** product of all step multipliers (the rho multipliers psi
  and the rational factors 1/d of compositions), as one `Element` of the
  parent field per form; individual step multipliers are not kept, so the
  relation generator gamma of Section 5.2 is that product, read off when
  the form is smooth (the first implementation kept the factors in a
  `FactoredElement` and expanded it per relation; the product is the same
  element and the factor list cost more than the search it served,
  Section 11.3 (1));
- the **distance** delta = log|sigma_1(psi)| as an Arb ball, where sigma_1 is
  the real embedding fixed by the parent field's `EmbeddingContext` (the one
  `set_units` uses for the regulator, MR-4).

This distance is the coordinate of [JW]'s extended relation lattice
(Proposition 13.13, p. 323, pairs (v, log|gamma|)), not Cohen's distance
(1/2) ln|psi / psi'| ([C] Definition 5.8.1, pp. 279-280; Algorithm 5.9.2
step 7 halves the sum accordingly), which is defined modulo Q* and ignores
rational factors. The two agree on units, so the kernel distances d_j of
Section 6.1 are the same under either. Under log|sigma_1| the rational
factors change the distance, so they must be carried exactly in the
multiplier: the content d of [C] Lemma 5.4.5 at each composition, and the
denominator d of [JW] p. 325, where the relation generator is gamma/d.
[C] p. 282 (Important Remark, on the distance ln|psi|) says the same:
"we must subtract ln(d)".
The same remark goes on: "It also introduces extra factors when one
computes the inverse of a form." So if the route uses inverse forms
(negative exponents in the random relations of Section 5.2, whose ranges
follow [PARI] under Q-S3), each inverse carries its exact rational factor
in the multiplier, like the content d of a composition, and its distance
includes the logarithm of that factor. [C] p. 282 does not state the
factor; its exact value is an open point for the implementation task
that introduces inverses, to be derived from the correspondence of
Section 4.1 and checked in math review.

The distance of a product of steps is the sum of the step distances
(log|sigma_1| of a product). Because each multiplier is exact and of
height O(log D) (by the reduction criterion of [C] Section 5.6.1, |a|, b and |c| of a
reduced form are below sqrt D), the only error is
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

When the GRH base has fewer unramified prime forms than the
sub-factor-base needs (2, or 3 when D has more than 16 bits; for example
D = 5, 12, 40, 60, 840, 4620 and 120120), the route declines
(`unavailable`, Q-U3) and the LLL route runs the order from scratch. The base
is not grown to make the route applicable, although [PARI] would raise its
bound. This case is decided at policy selection, before the route runs:
a precheck counts the split primes of D up to the first attempt's
factor-base bound and selects the LLL route directly when there are too few,
so the LLL route takes over the norm-bounded base already built. The run-time
`unavailable` path stays for the other reasons the setup can decline. This is
internal routing with identical published results.

### 5.2 Relation generation ([C] Algorithm 5.9.2; [JW] Algorithm 13.3, steps 1-3)

1. Rational relations, as in the imaginary backend
   (`maximal_imaginary_quadratic_relation_backend.cpp:1510-1537`): for a
   split p, p p' = (p); for a ramified p, p^2 = (p). Multiplier: the
   rational integer p, exact.
2. Random relations. Form f = prod_i p_i^(e_i) over the sub-factor-base
   with random exponents, times one target prime form, by composition with
   distance ([C] Algorithm 5.9.1 for the distance; the multiplier as in
   Section 4.3, [C] Lemma 5.4.5 and Proposition 5.8.3). Reduce, then walk
   the cycle with rho
   ([C] Algorithm 5.9.2; [PARI] `real_relations`). At each reduced form
   g = (a, b, c), try to factor |a| over the factor base with orientation
   from b modulo 2p (the imaginary backend's `factor_quadratic_form`,
   `:979`, and `add_form_factorization_row`, `:1039`, generalized to signed
   a). A smooth g gives the relation
   prod_i p_i^(e_i) = (gamma) prod_j q_j^(v_j), so the row
   x = e - v has (gamma) = prod p^(x), where gamma is the exact product of the
   composition and rho multipliers of this candidate, rational factors
   included ([JW] p. 325: the generator is gamma/d). gamma need not be
   integral.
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

Each published relation is checked exactly against its generator: the
generator is factored again over the factor base with
`Relation::set_generator` (`include/silex/relation.hpp:48`), and that row
must equal the row the walk produced
(`real_quadratic_form_relation_matches`,
`maximal_real_quadratic_relation_route.cpp:450`). This is an independent
factorization, at least as strong as the imaginary backend's
`RelationAccess::set_relation_from_known_row` check
(`maximal_imaginary_quadratic_relation_backend.cpp:1498-1508`), and keeps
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
([C] Algorithm 5.9.2; [JW] Proposition 13.13, with the regulator factor of
Section 6). Its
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

Every d_j and every remainder below is an integer multiple of R, and every
real quadratic order has regulator at least R_min = log((1 + sqrt 5)/2)
([JW] p. 324, which attributes the Euclid-style real gcd with this stop
bound to Cohen, Diaz y Diaz and Olivier; [C] Algorithm 5.9.3, p. 294, uses
the cruder bound 0.2 and remarks there that R >= 1 for D > 8). So a ball
whose upper bound in absolute value is below R_min is exactly zero.

Signs and zero distances, before Euclid:

- A d_j whose |d_j| ball lies below R_min is zero: prod gamma_i^(x_i) is
  a torsion unit (+1 or -1), and the kernel vector x^(j) is dropped.
- Otherwise, if the ball still contains 0, raise the precision (below).
- Otherwise the sign of d_j is decided; when d_j < 0, replace x^(j) by
  -x^(j) and d_j by -d_j. All remaining d_j are then positive, so the
  Bezout combination of the d_j and that of the x^(j) below match.
- If every d_j was dropped, the relations have not yet produced a unit of
  infinite order (epsilon would be +-1, with R(epsilon) = 0). The route
  builds no epsilon and adds relations, as for index g > 1 (Section 7.2).

Euclid on the positive balls, carrying for each ball the integer vector of
coefficients c_j that expresses it as sum_j c_j d_j:

- Step on a pair u >= v > 0: take q = the integer nearest to the midpoint
  of the ball u / v. Accept the step when the upper bound of |u - q v| is
  below the lower bound of v; then replace (u, v) by (v, |u - q v|),
  negating the coefficient vector of the remainder when u - q v < 0 (its
  sign is decided by its ball, or the remainder is zero by the R_min rule).
  A remainder ball that contains 0 but whose upper bound is at least R_min
  is neither: raise the precision, as for the d_j above.
  When the progress test fails, raise the Arb precision (all distances
  are recomputed from the exact multipliers) and restart. A precision cap
  ends the attempt: the route declines (failure semantics, Q-U3, decided;
  Section 12.1).
- Soundness needs only that q is an integer: u - q v is then again an
  integer multiple of R. q need not be the same for every point of the
  balls. Requiring a ball-uniform round(u/v) would never decide an exact
  half-integer ratio (u = 3R, v = 2R), and [C] Algorithm 5.9.3's
  floor(u/v) (p. 294) would never decide an exact integer ratio; with the
  rule above both cases pass at finite precision, because once the ball
  of u / v has radius below 1/4 the true |u - q v| is below 3v/4.
- The remainders are strictly decreasing nonnegative integer multiples of
  R, so Euclid ends; a remainder ball below R_min is zero and stops it.
- The result is R_cand = sum_j c_j d_j = g R > 0 with g = gcd(k_j), and the
  unit exponent vector y = sum_j c_j x^(j) (exact integers).

[JW] p. 324 notes that the needed precision can be fixed in advance when the
multipliers are explicit (Maurer's analysis, cited there; Q-S4 asks for
that bound's exact statement). The adaptive rule above needs no such bound
for soundness; the a-priori bound only sets the starting precision.

Soundness note for the review (MR-5): the published regulator is not this
ball. `set_units` recomputes the regulator of the published unit from its
own certified logarithmic embedding, and the BF test checks the index of
the pair. A wrong real gcd could only give a unit of index g > 1, which the
BF test rejects under GRH. The other degenerate result, epsilon = +-1 when
every d_j is zero (R(epsilon) = 0), is never published: the route checks
it before building epsilon (above) and does not rely on `set_units` to
reject a torsion generator. The real-gcd error analysis is needed for the
route to *reach* index one, not for the soundness of what it publishes.

### 6.3 The unit

epsilon = prod_i gamma_i^(y_i), published as one `FactoredElement`
(`include/silex/factored_element.hpp:31-62`; factors pushed with
`push(gamma_i, y_i)`) through `set_units`
(`include/silex/order_unit.hpp:188-191`), with torsion {+1, -1}. The number
of factors is the number of relations with y_i != 0, at most the relation
count. `push` takes `slong` exponents; a y_i outside `slong` makes the
route decline (Q-U3, decided; Section 12.1). The sign of N(epsilon) is
not tracked separately: the exact check of Section 6.4 computes it.

A compact representation ([JW] Chapter 12) is not built. It becomes a
follow-up only if timing (Section 11) shows that the factor count or the
evaluation in Section 6.4 dominates.

### 6.4 Publish-time unit check (decided: check that epsilon is a unit)

Before publication Silex checks exactly that epsilon is a unit of O_K.
Two exact checks exist or can be built. Which one is the rule was Q-U1,
now decided (Section 12.1): (B) is the publish-time check, and (A) stays
as a test oracle.

- (A) Expand and test (test oracle, not the publish check). The public, untrusted `set_units` path already does
  this: `copy_and_validate_generators`
  (`src/order_unit/order_unit.cpp:566-595`) evaluates each factored
  generator and calls `evaluated_is_order_unit` (`order_unit.cpp:552-559`:
  the principal ideal of the value is the unit ideal). Exact and independent
  of the relation records, but the expanded epsilon has about R / log 2 bits
  (about 260k bits at D = 1000000000009, R about 1.8e5), so its cost grows
  with R.
- (B) Factored test (the publish-time check). Compute v_P(epsilon) = sum_i y_i v_P(gamma_i) for every
  prime ideal P in the support of some gamma_i, with v_P(gamma_i) computed
  from the element gamma_i (not read from the stored row), and accept when
  every valuation is zero; then (epsilon) = O_K and epsilon is a unit ([C]
  Section 4.8.3, p. 201 ff., Algorithm 4.8.17, prime-ideal valuations;
  MR-6). The gamma_i need not be integral (Section 5.2, [JW] p. 325), so
  the support is taken from both sides: write gamma_i = alpha_i / m_i with
  alpha_i in O_K and m_i a positive integer, and take every P above a
  rational prime dividing N(alpha_i) or m_i. Primes dividing N(gamma_i)
  alone can miss some: for a split p, v_P(gamma_i) = 1 and
  v_P'(gamma_i) = -1 leave p out of N(gamma_i). Cost O(relations x primes), independent of R, and still
  independent of the relation rows.

Decision (Q-U1, user): (B), the valuation check computed from the
multipliers, is the publish-time check; its cost does not grow with the
regulator. (A), expand and test, stays as a test oracle, used in tests on
small-R rows.

## 7. Certification, labels and validation

### 7.1 What stays as today

- Factor-base generation under GRH: the base holds every prime ideal of
  norm at most min(BDF, Bach) (`grh_factor_base_bound`; documented in
  `docs/reference/algorithms_and_sources.rst:2767-2795`).
- The index-one test: the analytic index bound of a grh request
  (`analytic_index_bound_for_validation`, `validation.cpp:530-600`; coarse
  BF value first, `grh_validation_index_one_test`, `validation.cpp:503-526`).
  For a real quadratic order the exact-class-number shortcut does not apply
  (`rank_zero_quadratic_class_index_bound`, called at
  `validation.cpp:1771-1777`, is the rank-zero route), so acceptance is the
  BF test, as today.
- The acceptance record: `record_grh_acceptance_bf_audit`
  (`class_group.cpp:7056`, called at `validation.cpp:1870-1880`), basis
  `ClassUnitCompletenessBasis::belabas_friedman`
  (`include/silex/class_group.hpp:119-125`).
- Labels: `publish_grh_labels` (`class_group.cpp:7031-7053`) sets both
  labels to `grh` after checking computed torsion. `regulator_proof_status`
  (`include/silex/class_group.hpp:421`) stays `not_checked`, as on today's
  grh path.

What the route adds to the proof is only the exact unit check of Section
6.4 (decided), which today's grh path does not need because its units come
from verified class relations.

### 7.2 How validation treats the form route's unit

The earlier attempt to supply a continued-fraction unit inside the grh
transaction failed because validation recomputes the units from class
relations whenever `require_source_units && rank > 0`
(`validation_uses_class_relation_units`, `validation.cpp:1473-1480`; the
recompute at `validation.cpp:1507-1530` and in the loop at
`validation.cpp:1997-2010`).

The form route keeps validation's **acceptance** and drops its **unit
refinement**:

- The route's unit is the unit validation checks. Validation never
  recomputes it from class relations: the route's refresh options do not
  set `use_class_relation_units` or `require_source_units`, so
  `validation_uses_class_relation_units` is false.
- When the BF test shows index above one, the route does not take
  validation's refinement step (`recompute_units_from_class_context`,
  `validation.cpp:1483`, which would rebuild the units from the
  relation kernel by the generic algebra). It returns to the form route,
  which adds relations, recomputes the kernel and real gcd (Section 6),
  rebuilds epsilon and checks it again, as [JW] Algorithm 13.3 loops while
  hR >= 2h*. The class-relation saturation passes of the generic loop are
  likewise not run; more random relations play their role, as in [JW]
  Algorithm 13.3 and [C] Algorithm 5.9.2.
- Implementation choice (for the implementation task, no behavior
  difference): either factor the acceptance block of
  `try_validate_refine_loop` (`validation.cpp:1726`; index bound at
  `:1771-1784`, acceptance and audit record at `:1832-1892`) into a helper
  that both routes call, or add one refresh option that makes the loop
  return `no_progress` instead of refining. Either way the acceptance code
  and its records are the same code as today.

### 7.3 Soundness chain (for the math review)

A published grh pair (Cl, <-1, epsilon>) is correct under GRH because:

1. epsilon is a unit of O_K: exact check, Section 6.4.
2. The relations are exact: each row is checked against its explicit
   generator (Section 5.2).
3. The factor base generates Cl under GRH (unchanged record).
4. h_cand R(epsilon) / hR has index one by the BF test under GRH, with
   R(epsilon) computed by `set_units` from epsilon itself (unchanged test).

Steps 2-4 are the argument today's grh path already uses; step 1 replaces
"the unit comes from verified relations". Neither the real-gcd error
analysis nor PARI's heuristic test enters the chain (MR-5).

## 8. Where the backend plugs in

All paths at `38757bf4`.

| Place | Today | Change |
|---|---|---|
| `src/order_unit/class_unit_transaction.cpp:258-281` | grh policy: GRH bound, `norm_bounded` base, `lll` relations, `class_relation` units | For degree 2, rank 1, maximal order: keep the GRH bound and base; select a new relation/unit strategy for the form route (new values in `NativeRelationStrategy` / `NativeUnitStrategy`, `src/order_unit/class_unit_transaction_internal.hpp:54-68`; new audit names, Q-L2, decided, Section 12.1) |
| `src/order_unit/compute.cpp:6073-6077` | `lll` relations go to `compute_with_relation_class_group_` | The new relation strategy is sent to the same method; no separate dispatch (structure below) |
| new `src/class_group/maximal_real_quadratic_relation_backend.cpp` | none | Indefinite reduction, rho with multipliers and Arb distances, composition with distance, cycle-walk relation search, kernel and real gcd, epsilon |
| `src/class_group/maximal_imaginary_quadratic_relation_backend.cpp:574-1062` | prime forms, orientation, sub-factor-base, random forms, form factorization (definite) | Share the helpers (orientation `:623`, prime identification `:682`, sub-factor-base `:846`, factorization `:979`, row building `:1039`) by moving them to an internal header, with omega, its trace and norm passed in as parameters instead of read from `NumberField::quadratic_radicand` (`:694-701`) or a prime's cached residue root (`:630`), and with the D < 0 guard of `quadratic_order_trace_and_norm` (`:135-156`) moved to the imaginary caller (its formulas hold for both signs). The imaginary backend passes the omega it builds today, so its behavior is unchanged. The definite reduction and generator reconstruction (`principal_generator_from_factor_base_row`, `:1064`) stay imaginary-only |
| `src/class_group/quadratic_form_reduction.cpp:464-474` | `quadratic_form_reduce` rejects a <= 0 or c <= 0 (definite only) | unchanged; the indefinite reduction is new code |
| `src/order_unit/order_unit.cpp:1228` | `OrderUnitGroupAccess::set_units`, trusted or validated copy | the route publishes epsilon through the trusted path after the Section 6.4 valuation check (Q-U1, decided: (B)) |
| `src/order_unit/validation.cpp:1726`, `:1771-1892` | acceptance inside the refine loop | shared acceptance helper or no-refine option (Section 7.2) |
| `src/order_unit/compute.cpp:5728-5745` | `publish_certified` with `publish_grh_labels` | unchanged; the form route's branches run inside this method and publish through this lambda |
| `src/class_group/relation_factor_base_plan.cpp:881-887` | comment on the PARI floor, proven path | unchanged by this spec; the grh route uses the GRH base, not this plan |

Structure (decided here). The form route is a set of branches inside
`compute_with_relation_class_group_` (`compute.cpp:5151`), keyed on the
new relation strategy, not a sibling method dispatched before
`compute.cpp:6073`:

- relations: the tentative-candidate step (`compute.cpp:5205`) runs the
  form route's relation search and class group (Section 5) instead of
  `compute_tentative_candidate_`; the refine loop's relation extension
  calls the same search;
- the GRH base hand-off and the fail-closed generation guard
  (`compute.cpp:5212-5241`) run after it unchanged;
- refresh options (`compute.cpp:5307-5317`): for the form route they do
  not set `use_class_relation_units` or `require_source_units`
  (Section 7.2);
- units: the unit-extraction chain (scope at `compute.cpp:5382-5385`, the
  transaction exclusion of the degree-two shortcut at `:5394-5396`) gets a
  form-route branch that runs Section 6;
- publication: the local `publish_certified` lambda (`compute.cpp:5728`)
  unchanged.

Reason: a sibling method would need the GRH base hand-off, the
generation guard and the publish lambda factored out of a method shared
with the proven path, while branches reuse them as they are, and they
match implementation step 2 (Section 13), which runs the form relations
with today's relation-kernel units before the unit part exists. Orders
that do not take the new strategy run exactly today's code. Neither
option changes public behavior.

Eligibility is decided from the order, not from the field's backend
kind: degree 2, maximal (`Order::is_maximal`), signature (2, 0),
discriminant D = disc(O_K) > 0 (`Order::discriminant`) that fits the
route's integer types, positive candidate and relation caps. An order
outside these conditions keeps today's route. The imaginary backend's
guard (`maximal_imaginary_quadratic_relation_backend.cpp:1280-1295`) also
requires `NumberFieldBackendKind::quadratic` and reads the conductor from
`Order::quadratic_conductor`; the form route must not, because:

- `NumberField::by_polynomial` sets the quadratic backend
  (`set_quadratic_backend`, `src/number_field/number_field.cpp:114-118`)
  only for x^2 - d with d a squarefree integer
  (`canonical_quadratic_radicand`, `number_field.cpp:71-95`, applied at
  `:190-193`), and the suite builds every field with `by_polynomial`
  (`tools/class_unit_instance.cpp:1530`);
- so six of the 11 rows of Section 11.2 (disc416012, x^2 + 2x - 104002,
  and the five d-rows, x^2 - x - c), including the gate rows
  d1000000000009, d10000000005 and d100000001, have the generic kind;
  for them `NumberField::quadratic_radicand` returns false
  (`number_field.cpp:248-254`), `Order::quadratic_conductor` has no
  quadratic specialization to read (`src/order/order.cpp:1730-1740`; it is
  set from the radicand at `:1033-1048`), and prime residue roots are not
  stored in omega
  (`residue_polynomial_uses_quadratic_integral_generator`,
  `src/prime_ideal/prime_ideal.cpp:4762-4785`, requires the quadratic
  kind).

Setting the quadratic backend for every quadratic polynomial in field
construction would change which backend kind `by_polynomial` reports,
which is public behavior; this spec does not take that option.

Integral generator and prime lattices for any quadratic field. The route
builds omega of the basis (1, omega) from the order's discriminant and
the field's defining polynomial, never from the radicand:

- sqrt D as an exact element: with the defining polynomial made monic,
  x^2 + b x + c with root theta (b, c rational), (2 theta + b)^2 =
  b^2 - 4c = s^2 D for a positive rational s, since both square roots
  generate K. s is the exact rational square root of (b^2 - 4c)/D (the
  route declines if it is not one, which cannot happen for a maximal
  order of discriminant D), and sqrt D = +-(2 theta + b)/s, with the sign
  chosen so that sigma_1(sqrt D) > 0 (an Arb ball that excludes 0), the
  convention of [C] Proposition 5.8.3, where sqrt D is the positive
  real root.
- omega = (t + sqrt D)/2 with t = D mod 2, so trace t and norm
  (t - D)/4: the formulas of `quadratic_order_trace_and_norm`
  (`:135-156`). For a quadratic-kind field this is the omega the
  imaginary backend builds from the radicand
  (`quadratic_integral_generator`, `:559`), up to the sign of sqrt D.
- Prime columns: each factor-base prime above p is identified as
  p Z + (omega - r) Z by comparing Silex ideals built from this omega (as
  `quadratic_form_prime_ideal`, `:591`, builds them from an explicit
  omega), not by reading the prime's cached residue root. The column check
  (`quadratic_prime_column_has_root`, `:657`) and the row HNF builder
  (`quadratic_factor_base_row_hnf`, `:382`) form their HNFs in the basis
  (1, omega); when the order's basis is not (1, omega) (for x^2 + 2x - 104002,
  omega = theta + 1, so a basis (1, theta) differs) the route maps
  them to the order's basis by the exact unimodular change of basis
  between the two Z-bases of O_K before comparing. When the bases agree
  the map is the identity.

## 9. Non-maximal orders

Unchanged. A non-maximal real quadratic order keeps the maximal-to-order
path: the units of the maximal order, then the non-maximal unit index
(`compute.cpp:5105-5114`, reference `PicardGroup.jl:24`). On the transaction
path the policy selector rejects non-maximal orders
(`class_unit_transaction.cpp:234-239`), so the form route is never offered
one.

## 10. Math-review points

Each claim the implementation relies on, with the source location the
reviewer checks.

| Id | Claim | Source |
|---|---|---|
| MR-1 | The formulas quoted from Cohen Sections 5.6, 5.8 and 5.9 (reduction criterion, rho, multipliers, composition with distance) are read correctly; the source text used for this spec was partly garbled. | [C] Definition 5.6.2 and Proposition 5.6.3 (3) (p. 262), Proposition 5.8.3 (p. 281), Lemma 5.4.5, Algorithms 5.9.1-5.9.3, against the page images |
| MR-2 | The form-ideal map, prime orientation and the prime-ideal lattices used by the imaginary backend hold for D > 0 with omega built as in Section 8; parent identity of the published ideals is that of the factor base. | [C] Theorem 5.2.9 (D > 0, narrow, sign N(alpha) = sign a) and Algorithm 5.9.2 step 6 (orientation from b mod 2p); Proposition 5.1.4, Proposition 5.2.1 and Lemma 5.4.5 as cited at `maximal_imaginary_quadratic_relation_backend.cpp:361-381` (Lemma 5.5.1 there is D < 0 only) |
| MR-3 | Identifying (a, b, c) with (-a, b, -c) yields the ordinary (wide) class group that Silex publishes. | [C] Section 5.9.1 |
| MR-4 | Distances are logarithms of absolute values under sigma_1, the real embedding that `set_units` uses for the regulator, with the rational factors of the multipliers carried exactly; the rho multiplier is (b + sqrt D)/(2a). | [JW] Proposition 13.13 (p. 323) and p. 325 (gamma/d); [C] Lemma 5.4.5 (content d), Proposition 5.8.3 (p. 281); Cohen's own distance, Definition 5.8.1 (pp. 279-280), differs off units |
| MR-5 | Soundness does not depend on the real-gcd error analysis or on PARI's `0.8 <= hR invhr <= 1.3` test: the chain is Section 7.3. The zero-remainder stop rule is sound because every remainder is an integer multiple of R and R >= log((1 + sqrt 5)/2); any integer quotient keeps that property (Section 6.2). A wrong real gcd gives index g > 1 (BF test) or epsilon = +-1 (rejected before epsilon is built). | [JW] p. 324 (the bound, after Cohen, Diaz y Diaz and Olivier); [C] Algorithm 5.9.3 (p. 294, bound 0.2) and remark (2) |
| MR-6 | The publish-time check proves epsilon is a unit: (A) principal ideal of the expanded value is O_K, or (B) all valuations of the factored product vanish. | (A) existing `order_unit.cpp:552-595`; (B) [C] Section 4.8.3, Algorithm 4.8.17 (p. 201 ff.), over the primes dividing the norms of the numerators and the denominators of the gamma_i |
| MR-7 | For exact relation rows, prod gamma_i^(x_i) is a unit exactly when x A = 0, and its distance is an integer multiple of R. | [JW] Proposition 13.13, Algorithm 13.3 step 5; [C] Algorithm 5.9.2 step 11 |
| MR-8 | SNF generators are published as products of factor-base ideals through `publish_presentation`, with Silex's normalization, not PARI's `get_clgp` generators. | Existing behavior; [PARI] `get_clgp` is not used |
| MR-9 | [JW] p. 329 states two conditions (GRH for factor-base generation, an ERH-type condition for the relations generating the lattice). Silex keeps the first as its GRH generation record and replaces the second by the BF index-one test, which bounds the joint index of class relations and units. | [JW] p. 329; [BF] p. 1, footnote 1, Theorem 7 |
| MR-10 | Composition with distance gives an exact multiplier whose ideal equation the tests check. | [C] Lemma 5.4.5 (composition and content d) with Proposition 5.8.3 (rho steps); Algorithm 5.9.1 for the distance only |

## 11. Test plan and timing plan

### 11.1 Tests (smallest first; each lands with the code it covers)

1. Indefinite reduction and rho (new unit test file): the exact
   reducedness criterion against a brute-force list of reduced forms for
   every fundamental D < 2000; rho permutes reduced forms; the number of
   cycles in the wide sense equals the class number from Silex's existing
   proven quadratic route.
2. Multipliers: for random forms, ideal(f) * psi = ideal(rho f) checked with
   `Ideal` arithmetic; composition with distance checked the same way.
3. Distance: the distance once around the principal cycle encloses
   log(epsilon_0), where epsilon_0 is the proven continued-fraction unit
   (`quadratic_fundamental_unit`, `src/unit/unit.cpp:211`).
4. Relations: each relation row equals the row `Relation::set_generator`
   computes from its generator; a corrupted row is rejected.
5. Real gcd: synthetic distance balls with known integer multiples;
   undecided quotients raise precision; the stop rule at R_min; the Bezout
   identity sum c_j k_j = g holds exactly.
6. Unit check: on rows with small R, epsilon equals +-epsilon_0^(+-1) (oracle
   (A)); a perturbed exponent vector fails the check.
7. End to end, grh transaction: the real quadratic cases already in
   `test/t-class-unit-matrix.cpp` (`:1548-1562`, `:2043-2070`) and the 11
   rows of Section 11.2 give the same class order, SNF invariants, unit rank,
   labels `grh`, completeness basis `belabas_friedman`, and a regulator that
   overlaps today's and epsilon_0's; fields with narrow class number
   different from the wide one (D = 12, D = 60) give the wide group.
8. Route assertions (diagnostics preset, `SILEX_ENABLE_PROFILING`): the
   form route runs, and the event
   `unit_group.validation_recompute.class_relation_units`
   (`validation.cpp:1510`) is not emitted for these orders.
9. Decline and failure: an ineligible order keeps today's route; a cap
   exhausted follows the decided failure semantics (Q-U3, Section 12.1):
   the route declines for an exponent outside `slong`, the real-gcd
   precision cap or the generator size cap, and fails as today for
   exhausted candidate or relation caps.
10. Presets: `default`, `werror`, `asan-ubsan`, `diagnostics`.

### 11.2 Rows

The 11 real quadratic rows of the class-unit suite, all run in grh mode
(field ids as in the suite; ratio = Silex grh transaction / PARI
`bnfinit(nf,1)` in the last head-to-head, busy machine):

| Row | Polynomial | h | ratio |
|---|---|---|---|
| real_quadratic_5_proven | x^2 - 5 | 1 | 1.33 |
| real_quadratic_210_proven | x^2 - 210 | 4 | 1.53 |
| real_quadratic_10007_grh | x^2 - 10007 | 1 | 2.07 |
| real_quadratic_31333_grh | x^2 - 31333 | 19 | 2.61 |
| real_quadratic_100003_grh | x^2 - 100003 | 1 | 2.12 |
| real_quadratic_disc416012_proven | x^2 + 2x - 104002 | 1 | 1.19 |
| real_quadratic_d100000001 | x^2 - x - 25000000 | 720 | 1.76 |
| real_quadratic_d100000005 | x^2 - x - 25000001 | 212 | 1.26 |
| real_quadratic_d10000000005 | x^2 - x - 2500000001 | 1134 | 1.47 |
| real_quadratic_d1000000000009 | x^2 - x - 250000000002 | 8 | 2.26 |
| real_quadratic_d100000000000009 | x^2 - x - 25000000000002 | 120 | 1.21 |

Controls: one imaginary quadratic row (imaginary_quadratic_d100000031) and
one cubic row, which the change must not move.

### 11.3 Timing plan

The change is a runtime change with a performance claim on a routing path,
so it takes the full comparison of `docs/development/benchmarking.rst`.

1. Value check before the unit work lands: after relations and class group
   exist (implementation step 2, Section 13), callgrind on the four rows
   d1000000000009, d10000000005, 31333 and d100000001 in grh mode, Ir only.
   Stop bar: the route's relation and class-group phase must cost less Ir
   than today's relation search alone on the summed rows; otherwise stop
   and report before building the unit part. Today's relation-kernel unit
   work is not counted on today's side: it stays as the budget for the
   route's unit phase (kernel, real gcd, the Section 6.4 check and the
   `set_units` regulator), which this check does not yet measure.
2. Semantic gate: each of the 11 rows once with
   `tools/bench/run-class-unit-instance.py --mode grh` and the expected class
   order and unit rank; results agree with the baseline (h, invariants,
   rank, regulator overlap).
3. Full comparison (silex-perf, idle machine): separate fresh Release build
   trees for baseline (`main`) and candidate, identical settings; at least
   nine repetitions of the 11 rows and both controls; raw rows and metadata
   preserved. Reported: per-row ratio, the 11-row geometric mean, and the
   G1 real quadratic family column against `quadclassunit` (labelled
   "no unit").
4. Unit-check and factor-count cost: the Section 6.4 check and the
   `set_units` regulator evaluation get their own profile scopes; their
   share on d1000000000009 and d100000000000009 measures the cost of the
   decided check (Q-U1, Section 12.1) and decides whether the compact
   representation follow-up is opened.

Expected effect, from the source-reading split of today's cost (Ir, not
timing): the replaced part is about 67% of summed Ir on the four gate rows,
so the per-row ceiling is 1.66x to 3.46x faster and a realistic
gain about 1.4x to 2.1x on those rows. This is an estimate to test, not a
claim.

## 12. Questions

### 12.1 For the user (labels, records, proof rules, failure semantics)

This spec proposes **no change to the `grh` labels**, to
`class_unit_completeness_basis`, or to `regulator_proof_status`. The
questions below were the record and rule changes the route cannot avoid or
must choose. All four are decided: Q-U1 by the user; Q-L1, Q-L2 and Q-U3 by
the orchestrator, revisable by the user. Each entry keeps the question and
records the decision.

- **Q-L1 · Relation record (decided).** The published class relations
  change for these orders: different count, relations from cycle walks
  with explicit generators gamma_i instead of LLL-route relations, and a
  source value for them (`ClassGroupRelationSource::Search` as the
  imaginary backend uses, or `RandomProduct`;
  `include/silex/class_group.hpp:146-154`). Changes like these were
  treated as user-visible before.
  Decision (orchestrator): accept the new relation set for real quadratic
  maximal orders on the grh route, with source value
  `ClassGroupRelationSource::Search`, as the imaginary backend uses. The
  relations are equally valid published relations, the enum value
  already exists, and the release notes name the change.
- **Q-L2 · Transaction audit names (decided).** The route adds a relation
  strategy and a unit strategy to the transaction policy
  (`class_unit_transaction_internal.hpp:54-68`) and new profile scope and
  event names.
  Decision (orchestrator): new relation and unit strategy names and new
  profile and event names appear in the audit output; they are internal
  names. The route does not report under today's `lll` /
  `class_relation` names.
- **Q-U1 · Publish-time unit check (decided).** The choice was between
  (A) expand epsilon and test that its principal ideal is O_K (existing
  code, cost grows with R; about 260k bits at D = 1000000000009), and
  (B) zero valuations of the factored product, computed from the
  multipliers (cost independent of R).
  Decision (user): (B). The valuation check computes from the multipliers
  that every prime valuation of the factored product is zero. Its cost
  does not grow with the regulator; the math review found it sound once
  all primes of numerators and denominators are covered (Section 6.4).
  The expand-and-test check (A) stays as a test oracle.
- **Q-U3 · Failure semantics (decided).** The choice was, when the route
  cannot finish before publication (an exponent outside `slong`, the
  real-gcd precision cap, or generators above a size cap): (a) decline,
  and today's route runs the order from scratch, or (b) fail the
  transaction; and, when the candidate or relation caps are exhausted,
  whether to fail as today.
  Decision (orchestrator): (a). In the first case the route declines and
  today's route runs the order from scratch, as
  `SpecializedRelationBackendStatus::unavailable` does for the imaginary
  backend. Exhausted candidate or relation caps fail as today (the
  imaginary backend's `failed`). A rare resource failure thus becomes a
  correct answer, and the published failure reasons are unchanged.

### 12.2 Source questions (settled in math review, not by the user)

- **Q-S1.** The exact statement and number in [C] Section 5.6.1 that the
  reduced forms of a class form one rho cycle.
- **Q-S2.** The rho multiplier and its sign convention in [C] Section 5.8.1.
  Answered in math review: (b + sqrt D)/(2a), [C] Proposition 5.8.3,
  p. 281 (Section 4.3).
- **Q-S3.** [PARI] `real_relations` (724-880) and `Buchquad_i`: the walk
  length per candidate, the random exponent ranges and the
  sub-factor-base choice, with line numbers, before they are implemented.
- **Q-S4.** The a-priori real-gcd precision bound (Maurer, cited by [JW]
  p. 324): exact reference and statement.

No unresolved disagreement between the sources was found: [C], [JW] and
[PARI] agree on the route; they differ only in that PARI does not build the
unit and accepts R by a heuristic test, which this spec does not use.

## 13. Implementation order

Each step is one task, validated and committed before the next.

1. Indefinite forms: exact reduction, rho with exact multipliers and Arb
   distances, composition with distance; tests 1-3. No route change.
2. Relation search and class group for the form route, as branches inside
   `compute_with_relation_class_group_` (Section 8) behind the policy
   switch, but with today's units; tests 4 and 7 (class part). Value check
   11.3 (1) here; stop if it fails its bar.
3. Kernel, real gcd, epsilon, the publish-time check, validation treatment
   (Section 7.2) and publication; tests 5-9; semantic gate 11.3 (2).
4. Full timing comparison 11.3 (3) and (4) by silex-perf; the compact
   representation only if (4) shows the factor count dominates.
