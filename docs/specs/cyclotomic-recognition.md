---
status: draft
---
# Cyclotomic recognition up to isomorphism

Status: design, not implemented. Nothing is built before the user answers
the questions in Section 8. Base: Silex `34b83bce`; every Silex
`file:line` below refers to that commit unless it names an upstream
system or a book.

This note plans how a field given by a polynomial that is not Phi_n, but
defines Q(zeta_n), is proved isomorphic to Q(zeta_n), and how the proof
(a stored image of zeta_n in the field) seeds the internal routes that
today fire only when the defining polynomial is exactly Phi_n.

Report paths below are relative to the private development workspace
(`silex-dev/notes/...`); they are evidence for the design and are not
needed to read it. All instruction counts (Ir) are per repeat
transaction of `silex-class-unit-instance --mode grh`, from callgrind,
in millions (M).

## 1. Inputs and fixed decisions

Fixed decisions (not reopened here; all by the user except where marked):

- **Field-family spec** (decision 2026-11-06, T-1269 a, re-approved as
  T-1475): `docs/specs/field-families.md` Section 3.2 says recognition is
  by exact inspection of the defining polynomial (exactly Phi_n, FLINT
  `fmpz_poly_is_cyclotomic`) and, in so many words, "No isomorphism test:
  a polynomial defining Q(zeta_n) that is not Phi_n (for example a reduced
  polynomial) is not recognized and takes the generic route." This note
  proposes to change the second half of that sentence for internal routes.
  That is a change to an approved spec, so it is question Q1, not a
  decision here.
- **Reduced cyclotomic rows** (decision 2026-11-13, T-1471 b and T-1474):
  the corpus holds Q(zeta_m) for m = 15, 21, 24, 33, 36 under the least-T2
  non-cyclotomic generator, family `cyclotomic_reduced`.
- **Failure semantics of new routes** (F1 a, a user decision; T-1338 Q3,
  an orchestrator decision applying F1 a): an added route that fails at
  run time falls back to today's route and adds no new failure reason. This note follows that pattern and asks
  (Q4) whether it applies here as well.

Evidence (private notes):

- `notes/reviews/T-1493-perf.md`: the reduced rows lose every route keyed
  on the exact Phi_n identity. On `cyclotomic_33_phi20_reduced` (33r)
  the transaction is 4433M against 175M on the plain row; roots_of_unity
  612M (`cyclotomic_root_hensel` 372M plus `rational_constant_is_square`
  205M), the automorphism finder 1611M, units 928M, collection about
  830M, `grh_factor_base_bound` 172M against 2M.
- `notes/reviews/T-1495-gate.md` points 1-2: nothing detects Q(zeta_n)
  except exact Phi_n matching; the generic `roots_of_unity` route is the
  only path to zeta_n and costs the full 612M; the consumers of
  `cyclotomic_index` are listed.
- `notes/reviews/T-1497-perf.md` lead 1: of the unit stage's 611M
  rebuild, 480M is the generic split test (197 powmod tests at about 2.4M
  each, to find 6 split primes) and 52M is `nmod_poly_roots`; the grh
  bound misses its closed form (172M against 2M).
- T-1496 (merged at `bc26a07a`, `82fb4fb1`): finder 1608M to 656M,
  transaction 4434M to 3481M on 33r (`backlog-done.md`).
- PARI reference on 33r: 62 ms against Silex 386.7 ms (6.24x, T-1490);
  T-1495 converts at 0.087 ms per M Ir (386.7 ms / 4433M).

## 2. What is lost today, and what can be recovered

`NumberFieldData::cyclotomic_index` is set from
`fmpz_poly_is_cyclotomic` on the defining polynomial
(`src/number_field/number_field.cpp:208`), and the unit, zeta and class
group code re-derives the same exact test through
`cyclotomic_defining_polynomial_index`
(`src/unit/roots_of_unity.cpp:908-916`). A reduced polynomial of
Q(zeta_33) gives 0 in both, so every closed form keyed on n is skipped.

The closed forms fall into three kinds by what they need:

- **n only.** Statements about how primes split in Q(zeta_n) depend
  only on the field, not on the generator. They hold for any defining
  polynomial f once n is proven, at the primes where f's factorization
  mirrors the prime's (p not dividing the index [O_K : Z[theta]], the
  Dedekind-Kummer theorem: Cohen, *A Course in Computational Algebraic
  Number Theory*, GTM 138, Theorem 4.8.13). The split test and the grh
  bound are of this kind.
- **zeta_n as an element.** The Galois images sigma_k : zeta -> zeta^k
  need an element zeta of exact order n in the field's own coordinates.
- **theta in terms of zeta.** Closed forms that build roots of f modulo p
  from powers of a root of unity modulo p need theta = P(zeta), the
  inverse expression. P follows from zeta by one exact linear solve.

## 3. Recognition procedure and its certificate

### 3.1 The certificate

A field K of degree d is isomorphic to Q(zeta_w) exactly when it contains
an element zeta of exact multiplicative order w with phi(w) = d:
Q(zeta) is a subfield of K of degree phi(w), since Phi_w is irreducible
over Q (Washington, *Introduction to Cyclotomic Fields*, 2nd ed., 1997,
Theorem 2.5; theorem number unverified, see Section 10), and equal
degree gives Q(zeta) = K.

`roots_of_unity` supplies the candidate, but recognition does not rely
on how it certifies. Its generic path
(`src/unit/roots_of_unity.cpp:701-757`) computes a proven multiple w of
the torsion order (`proven_root_bound`, :576-580), searches a root of
each prime-power part (`search_roots_for_bound`, :620), and checks
`has_exact_order(result, bound)` on the product (:694; the fail-closed
rule is stated at :610-614). Other paths return without that final
check: the translate path certifies inside `cyclotomic_translate_root`
(:466-470), the radicand -1 and -3 cases and x^4 + 1 return closed-form
generators (:715-731, :59-80), and memo hits return the stored entry
(:810-819). So recognition checks the certificate itself: it calls
`has_exact_order(zeta_n, n)` (`src/element/hensel.cpp:4420-4444`: z^n = 1
and z^(n/p) != 1 for each prime p dividing n) on the record it builds,
a few powerings in degree d. When that holds and phi(n) = d, K =
Q(zeta_n), whatever path `roots_of_unity` took. Nothing is added to
what proves w today.

The automorphism finder (`prepare_field_automorphism_images`,
`src/class_group/cyclotomic_galois_images.cpp:600-764`) is not
a certificate: finding d automorphisms proves K Galois, and an abelian
group, but many abelian fields of degree d are not cyclotomic. It is also
the cost this note wants to avoid, so it is not used for recognition.

**Lineage.** Neither upstream system recognizes Q(zeta_n) up to
isomorphism. Hecke's `is_cyclotomic_type` (v0.39.17
`src/NumField/Field.jl:282-288`) only reads the `:cyclo` attribute set
when the field is built as a cyclotomic field, and PARI's shortcut in
`nfrootsof1` (2.17.3 `src/basemath/nffactor.c:2155-2166`) tests whether
the defining polynomial is a translate of polcyclo, a test on the exact
polynomial. The torsion computation follows PARI `nfrootsof1`, as today;
the rule that phi(w) = d identifies K with Q(zeta_w) is a local
derivation from the irreducibility of Phi_w (Washington, above), with no
upstream counterpart.

Since w is even, w = 2n with n odd when w = 2 (mod 4) (Q(zeta_33) =
Q(zeta_66) has w = 66). Which of n and w the record carries as its index
is a convention for internal consumers; whether it is ever public is
question Q2.

### 3.2 The procedure

1. **Necessary-condition filter (no proof).** Only a totally complex
   field (r1 = 0) of even degree d can be cyclotomic of degree above 2.
   For each n with phi(n) = d and n != 2 (mod 4) (a finite list; for
   d = 20, phi(n) = 20 gives {25, 33, 44, 50, 66}, and 50 and 66 define
   the same fields as 25 and 33, so the candidates are {25, 33, 44}), the
   discriminant of Q(zeta_n) is
   (-1)^(phi(n)/2) n^phi(n) / prod_{p | n} p^(phi(n)/(p-1))
   (Washington, Proposition 2.7), and disc(f) = [O_K : Z[theta]]^2
   disc(K) for the monic integral model f (Cohen GTM 138, Proposition 4.4.4).
   A candidate n survives when disc(f) / disc(Q(zeta_n)) is a nonzero
   integer square. The filter only decides whether step 2 runs; it
   proves nothing.
2. **Proof.** Call `roots_of_unity` (memoized,
   `src/unit/roots_of_unity.cpp:802-835`). Recognition succeeds when
   d >= 2, the returned w has phi(w) = d, and `has_exact_order(zeta_n, n)`
   holds (Section 3.1). (Q has w = 2 and phi(2) = 1 = d; step 1's r1 = 0
   filter already excludes it, and the d >= 2 condition makes step 2
   exclude it on its own.) The record is (n, zeta_n) in the field's
   own power coordinates: n = w and zeta_n the returned generator, or,
   when w = 2 (mod 4), n = w / 2 and zeta_n = -(the generator)
   (Section 4).
3. **Inverse expression, on demand.** For consumers of the third kind,
   form Z, the d x d rational matrix whose row j holds the coordinates of
   zeta^j, j < d. Z is invertible because 1, zeta, ..., zeta^(d-1) is a
   basis of K; an exact inverse that fails means the record is wrong and
   the field keeps today's routes. Row 1 of Z^(-1) gives P with
   theta = P(zeta).

A field whose torsion computation fails, or whose w has phi(w) != d,
keeps today's routes unchanged.

### 3.3 Cost on cyclotomic_33_phi20_reduced

- Step 1: one discriminant of a degree-20 integral polynomial and at
  most four exact divisions and square tests. Unmeasured; the same
  discriminant is already computed in `good_prime_reduced_root_bound`
  (`src/unit/roots_of_unity.cpp:527-530`), and the implementation task
  measures it (expected well below 1M).
- Step 2: the torsion computation, 612M (T-1493), which the transaction
  pays today anyway: the class and unit code asks for w (for example
  `src/class_group/class_group.cpp:2290`,
  `src/order_unit/compute.cpp:932`,
  `src/class_group/lll_relation_search.cpp:367`), and the memo
  (`kRootsOfUnityCacheCapacity` 8, :778) returns the same (w, zeta) to
  every later caller. Recognition therefore adds no torsion cost on a
  field that computes w in the same request; it moves the first call
  earlier, to the first consumer (the grh bound, Section 5).
- Step 3: one 20 x 20 rational inverse; unmeasured, expected a few M.

So recognition costs about 612M on 33r, all of it already in today's
3481M. It does not remove the 612M; the earlier lead 1 ceilings
(T-1493, T-1497) counted roots_of_unity as removable, which this design
does not achieve. Making the torsion search itself cheaper needs a
source and is listed as an open lead (Section 7).

## 4. The stored record and where it lives

The record is internal:

```
struct CyclotomicRecognition {      // detail, not installed
    ulong index = 0;                // n, 0 when not recognized
    flint::FmpqPoly zeta;           // exact order n, power coordinates
    // Filled by step 3 on first use by a consumer that needs it:
    flint::FmpqMat zeta_powers_inverse;   // Z^(-1), d x d
};
```

`index` is n with n != 2 (mod 4) (from w = 2n take zeta_n = -zeta_w, as
`src/unit/cyclotomic_units.cpp:86-91` already does for Phi_m fields), so
a recognized field and the field of Phi_n, n != 2 (mod 4), use the same
n. (A field given by Phi_66 records 66 today; it is the same field as
Q(zeta_33), and the n-only closed forms give the same answer for 33 and
66 at every odd prime.) The choice of zeta among the primitive n-th roots does not
matter to any consumer: sigma_k(zeta^a) = (zeta^a)^k, so the automorphism
sigma_k is the same for every choice, and the n-only closed forms do not
read zeta.

Where it lives is a determinism question. A route must be a function of
the request, never of cache state. The `roots_of_unity` memo is
thread-local with 8 entries (`src/unit/roots_of_unity.cpp:778`) and is
cleared between repeats by the instance tool
(`tools/class_unit_instance.cpp:1758`), so a consumer that only peeks the
memo would choose its route by history. Two placements avoid that:

- **(a) Owned by the class-unit transaction (recommended).** The
  transaction runs the procedure once, before
  `grh_factor_base_bound` (`src/order_unit/class_unit_transaction.cpp:465`,
  the first consumer), and hands a const pointer to the consumers below.
  Most of them take no argument that can carry it today, so I1 and I2
  add a parameter along each path: from `grh_factor_base_bound` into
  `grh_factor_base_bound_with_diagnostics(out, order, diagnostics,
  bach_selected)` (`src/zeta/zeta_internal.hpp:181`, `src/zeta/zeta.cpp:6140`,
  called at `class_unit_transaction.cpp:484-485`) and on to the residue
  degree context; and from `run_class_unit_attempt`
  (`class_unit_transaction.cpp:904`, unit call at :955) through
  `OrderUnitGroup::compute_with_class_group` (`src/order_unit/compute.cpp:6462`),
  `set_class_relation_units` (:4811), `reduce_stored_relation_units`
  (:3164), `reduce_stored_units_vector` (:3053), and
  `transform_factored_units_wide` (:2910) or `rebuild_large_stored_units`
  (:3019), to `rebuild_wide_unit_generators` (:2829), whose
  `bounded_compact_reconstruct` call (:2844-2846) passes no
  `BoundedCompactReconstructionOptions` today. The record carries its
  field, and each consumer checks that the record's field is its own
  parent (the order's field) before using it; a record for another
  parent is treated as absent. A consumer with a null or foreign record
  keeps today's exact Phi_n test. Requests outside the transaction (a bare zeta bound, a public
  unit call) are unchanged and pay nothing.
- **(b) Set once on the shared field data, computed on demand.** Every
  consumer would call the procedure itself, so a zeta-only or
  unit-only request on a filter-passing field would pay the torsion
  computation it does not pay today (612M on 33r). Placing a derived
  cache on `NumberFieldData` also touches parent identity (shared data of
  every handle). Not recommended.

## 5. Consumers

Seeded by this design (each falls back to today's code when the record
is absent):

| consumer | file:line | needs | why the closed form transfers | 33r saving |
|---|---|---|---|---|
| split test in compact reconstruction | `src/factored_element/compact_reconstruction.cpp:1091-1111` (`defining_polynomial_splits`), recognized at :1230-1237, generic test :700-728 | n | for monic integral f and p not dividing disc(f): f mod p is squarefree and p does not divide the index, so f mod p factors as p does in O_K (Dedekind-Kummer, Cohen GTM 138, Theorem 4.8.13); p is unramified, so it splits completely exactly when p = 1 (mod n) (Washington, Theorem 2.13). For p dividing disc(f), f mod p is not squarefree, so it is not a product of distinct linear factors. So: splits exactly when p = 1 (mod n) and disc(f) mod p != 0. disc(f) is computed once per reconstruction; the per-prime test is two word remainders. Rational or non-monic f keeps the generic test. | 480M ceiling (T-1497, 197 powmod tests); `nmod_poly_roots` (52M, :462-475) stays |
| grh factor-base bound: residue degrees | `src/zeta/zeta.cpp:2727-2756` (`bf_cyclotomic_residue_degrees_ui`), index set at :2641-2647 | n | these forms are reached only through `bf_residue_degree_context_uses_defining_polynomial` (:2681-2694), which excludes p dividing disc(O) and, on a non-equation order (:2657-2666), p dividing [O : Z[theta]]; at the remaining primes f mod p factors as p does (Dedekind-Kummer), and p not dividing n has residue degree the order of p modulo n (Washington, Theorem 2.13). The present comment derives the form from Phi_n mod p (Lidl and Niederreiter, Theorem 2.47(ii)); the recognized case needs the field-level argument instead, stated in the code. | with the next row: 172M to about 2M, the plain row's cost (T-1497) |
| grh factor-base bound: linear counts | `src/zeta/zeta.cpp:2990-3002`; the batch fill skips such fields at :3087-3088 | n | as above, f = 1 count of the same factorization | (in the row above) |
| Galois images | selection `src/class_group/relation_candidate.cpp:2061-2071`, setup `src/class_group/cyclotomic_galois_images.cpp:239-275`, index-permutation images :46-151 | zeta | The matrix of sigma_k on the order basis B is computed today as B P_k B^(-1) with P_k the index permutation x^i -> x^(ik mod n) reduced mod Phi_n (:46-55, Hecke `Map/automorphisms.jl:29-35`). With the order basis written in zeta-power coordinates, B' = B Z^(-1), the same routine gives B' P_k B'^(-1), the matrix of sigma_k on the same basis: sigma_k : zeta -> zeta^k is an automorphism of K = Q(zeta) because Phi_n is irreducible (Washington, Theorem 2.5, number unverified; Section 10). The existing integrality check (:52-55) keeps its failure meaning. The routine needs Phi_n and B' as inputs instead of reading the defining polynomial (:68-70). The automorphism finder (:600-764) then does not run. | finder 656M after T-1496, less the image setup (unmeasured; the plain row's whole transaction is 175M) |

Not seeded, kept on the exact Phi_n test:

| consumer | file:line | why kept |
|---|---|---|
| field family | `src/number_field/number_field.cpp:208-213` | public (`NumberField::family()`); Q1 |
| `CyclotomicField::from_field`, `is_defined`, `order` | `src/number_field/cyclotomic_field.cpp:23-39` | public; Q1, Q2 |
| `CyclotomicOrderData` | `src/order/order.cpp:124-134` | requires the order basis to be the Phi_n power basis (:125-127); feeds the relative class number diagnostic (C7) |
| cyclotomic embeddings | `src/embedding/embedding.cpp:587-593` | needs theta = P(zeta) and the embedding route of C5; not planned here |
| cyclotomic units | `src/unit/cyclotomic_units.cpp:79-90` | the units 1 - zeta^a are polynomials in zeta, so the record could feed them, but this is component C6's scope (`docs/specs/field-families.md`, C6), parked pending its gate; not planned here |
| split-prime resultant closed form | `src/class_group/relation_candidate.cpp:493-512` | builds the roots of f mod p from a primitive root of unity mod p, so a recognized field needs theta = P(zeta) (step 3); its cost on 33r is unmeasured; a later task if a profile shows it |
| zeta reference contexts | `src/zeta/zeta.cpp:6499-6500`, :6558-6561, :6621-6624 | zero the indices on purpose to compare against the generic route |
| psi_n fields up to isomorphism | `src/unit/roots_of_unity.cpp:954-964` | a real field has w = 2, so the torsion certificate does not exist; out of scope |
| conjugate T2 basis reuse | `src/class_group/factor_base_honesty.cpp:1727` (`prepare_cyclotomic_galois_images`) | I3 changes that function's inputs; this caller passes a null record and keeps today's Phi_n-only images; its cost on 33r is unmeasured |
| small-field finder sites | `src/order_unit/class_unit_transaction.cpp:629`, :1273, :1339 (`prepare_field_automorphism_images`) | the small-field paths (degree 4 to 20, `kSmallFieldGaloisImageMinDegree` = 4, `src/class_group/class_group_storage_internal.hpp:65`; `kGrhSmallFieldMaxDegree` = 20, `src/order_unit/class_unit_transaction_internal.hpp:406`) cover all five reduced rows, but they are not in the 33r projection (T-1493 places that row's finder in the `relation_candidate` branch); kept on the finder, a later task if a profile shows them |
| degree-4 Galois prepass | `src/class_group/relation_production.cpp:79` (`activate_proven_galois_images`) | runs the finder only for proven degree-4 Galois orders; no reduced row has degree 4 |
| Phi_n torsion bound | `src/unit/roots_of_unity.cpp:147-149` (`cyclotomic_polynomial_index`, used by `cyclotomic_root_bound` at :563) | feeds the torsion computation that recognition calls, so seeding it from the record would be circular |

## 6. Public behavior

This design changes no public accessor if Q1 is answered (a): the family
field, `CyclotomicField::from_field` and `CyclotomicField::order` keep the
exact Phi_n test (`src/number_field/number_field.cpp:208-213`,
`src/number_field/cyclotomic_field.cpp:23-39`). What existing requests can
see, per seeded consumer:

- **Split test**: none. It decides only which primes the reconstruction
  uses, the closed form gives the same answer as the generic test at
  every prime, and every prime gives the same reconstruction
  (`src/factored_element/compact_reconstruction.cpp:1217-1218`).
- **grh bound**: none. The closed forms return the same residue degrees
  and linear counts as the generic factorization, so the bound is equal.
- **Galois images**: the published class group presentation can change.
  A recognized field takes the Phi_n image rule instead of the finder's,
  including at degrees below `kCappedFieldAutomorphismImageMinDegree` = 9
  (`src/class_group/class_group_storage_internal.hpp:99`), where today a
  non-Phi_n field gets no images at all (`src/class_group/relation_candidate.cpp:2067-2070`).
  So `cyclotomic_15_phi8_reduced` and `cyclotomic_24_phi8_reduced` would
  get image relations they lack today, and their relation sets and
  published generators can differ, invariants equal. On degree >= 9 rows
  the finder and the index route should give the same automorphism set
  (unchecked: whether the finder's bound reaches d on every reduced row).
  This is question Q3.

None of this adds a failure: every step that cannot complete falls back
to today's route (Q4).

## 7. Projected Ir on cyclotomic_33_phi20_reduced

Starting point: 3481M, the latest measured transaction (T-1496). T-1483
merged after it (`cab6914a`); its effect on 33r is unmeasured and is not
counted. Savings are ceilings from the cited attributions. T-1497 says
its ceilings overlap and gives them only as a bound; this note infers
that the four used here do not, because they sit in disjoint call trees
(the split test under `rebuild_wide_unit_generators` in the unit stage,
the grh bound, the finder, the ideal Gram LLL). That inference is not
measured.

| step | change (M) | evidence |
|---|---|---|
| today, after T-1496 | 3481 | T-1496 record |
| split test closed form | -480 | T-1497, checked ceiling (197 tests x 2.4M) |
| grh bound closed form | -170 | T-1497: 172M against 2M on the plain row |
| finder replaced by recognized images | -656 + X | T-1496: finder 656M; X = image setup, unmeasured |
| recognition itself | about +1 | filter only; the 612M torsion is already in the 3481M |
| after recognition | 2175 + X | |
| T-1498 LLL basis cache | -430 | ceiling (T-1497 lead 3: 527M less one order LLL), unchecked |
| after recognition and T-1498 | 1745 + X | |

Taking X at most 50M (the plain row's whole transaction is 175M, and the
recognized route adds one 20 x 20 rational inverse and one basis product
to the plain row's image work), the projection is about 2200M after
recognition and about 1800M with T-1498.

Ratio to PARI, at T-1495's conversion of 0.087 ms per M Ir (constant
instructions per cycle assumed, which the basis-size change may not
keep), against PARI's 62 ms (T-1490):

| state | Ir (M) | est. ms | ratio to PARI |
|---|---|---|---|
| today (after T-1496) | 3481 | 304 | 4.9x |
| with recognition | about 2200 | about 192 | about 3.1x |
| with recognition and T-1498 | about 1800 | about 157 | about 2.5x |

The T-1497 target of 1400M is not reached. The remaining gap (about
400M) is in parts this design does not touch: roots_of_unity 612M
(`cyclotomic_root_hensel` 372M, `rational_constant_is_square` 205M), the
rest of the unit stage (about 130M of rebuild outside the split test,
129M of embeddings and LLL, T-1497 lead 4) and collection outside the
Gram LLL. The torsion search is the largest; making it cheaper for a
field whose candidate n is already known (for example lifting one root
of Phi_n instead of one per prime-power part) has no source checked
here and needs a researcher scouting run (PARI `nfrootsof1`, Hecke
`_torsion_units_gen`) before any task.

## 8. Questions for the user

- **Q1 (scope; amends an approved spec).** `docs/specs/field-families.md`
  Section 3.2 says no isomorphism test is done and a reduced polynomial of
  Q(zeta_n) takes the generic route. May internal routes recognize
  Q(zeta_n) up to isomorphism?
  - (a) Yes, internal routes only (recommended): the split test, the grh
    bound and the Galois images use the recognition; `family()`,
    `CyclotomicField::from_field`, `CyclotomicField::order` and the other
    accessors keep the exact Phi_n test; Section 3.2 gains one sentence
    saying so.
  - (b) Yes, and public too: `family()` reports cyclotomic and
    `from_field` succeeds for every field isomorphic to Q(zeta_n). This
    needs Q2 and a cost decision, since `family()` would then compute the
    torsion (612M on 33r) at construction or lazily on first call.
  - (c) No: the reduced rows stay on the generic route.
- **Q2 (public behavior, only under Q1 b).** For a recognized field:
  which n does `CyclotomicField::order()` report when w = 2 (mod 4) (this
  note uses n != 2 mod 4 internally); what do `apply_automorphism(out, x,
  k)` and the order accessors mean when the defining polynomial is not
  Phi_n; and is `family()` allowed to fail or to depend on a torsion
  computation that can fail?
- **Q3 (published outputs).** Accept that a recognized field takes the
  Phi_n image rule, so its relation set and published class group
  generators can differ (invariants equal), including the degree-8
  reduced rows that get images for the first time? This is the kind of
  change your T-1269 R1 answer accepted for the form backend.
- **Q4 (failure semantics).** When recognition, the inverse Z^(-1) or
  the recognized image setup fails, the field takes today's route
  (finder or generic), with no new failure reason. Confirm, as for
  T-1338 Q3.

## 9. Implementation tasks

Each is one reviewable branch, after Q1 (a) and Q3/Q4. I1 comes first;
I2 and I3 depend only on I1. Each is an optimization on shared paths, so
each needs a silex-perf full comparison; I3 also needs a math review.

- **I1 · Recognition record and the grh bound seed.** New internal
  `CyclotomicRecognition` (Section 4) computed by the procedure of
  Section 3.2 at the start of the class-unit transaction, before
  `src/order_unit/class_unit_transaction.cpp:465`; `bf_init_residue_degree_context`
  (`src/zeta/zeta.cpp:2620`) takes it and sets its index for the closed
  forms at :2727-2756 and :2990-3002, with the field-level argument of
  Section 5 in the comment; `docs/specs/field-families.md` Section 3.2
  sentence per Q1 (a). Tests: the record on reduced polynomials of
  Q(zeta_m), m = 15, 21, 24, 33, 36, equals (n, an element of exact order
  n); a degree-20 abelian non-cyclotomic field and a filter-passing
  non-cyclotomic field (if one is found) give no record; residue degrees
  and the bound equal the generic route's. Acceptance: grh bound Ir on
  33r near the plain row's 2M; filter cost measured; outputs identical on
  the grh corpus.
- **I2 · Split test seed.** The record reaches
  `bounded_compact_reconstruct` through
  `BoundedCompactReconstructionOptions`
  (`src/factored_element/compact_reconstruction_internal.hpp:26-30`) from
  the unit stage (`src/order_unit/compute.cpp:2844`);
  `defining_polynomial_splits` (:1091-1111) takes the n and disc(f) form
  for monic integral f. Test: closed form equals
  `splits_into_distinct_linear_factors` on the reduced rows over a prime
  range including primes dividing disc(f) (lowered `prime_search_start`).
  Acceptance: unit-stage Ir on 33r falls by up to 480M; outputs identical.
- **I3 · Galois images from the stored zeta.** `prepare_cyclotomic_galois_images`
  and the selection at `src/class_group/relation_candidate.cpp:2061-2071`
  take the record (the selection passes it; the other caller,
  `src/class_group/factor_base_honesty.cpp:1727`, passes null; the
  small-field finder sites and the degree-4 prepass of Section 5 are
  unchanged); `append_index_permutation_images` takes Phi_n and the
  basis B Z^(-1) as inputs. Tests: on 21r, 33r, 36r the image matrices
  equal the finder's as a set; on a Phi_n field the refactored routine
  gives today's matrices. Value check first (stop bar): image setup Ir on
  33r well below the finder's 656M; stop if not. Acceptance: class
  groups, labels and failures identical, regulator enclosures overlap on
  the grh corpus; relation sets may differ per Q3, named in
  `docs/releases/unreleased.rst`.

## 10. Sources

- Washington, *Introduction to Cyclotomic Fields*, 2nd ed., 1997:
  Theorem 2.13 (splitting of p not dividing n in Q(zeta_n); already cited
  at `src/class_group/relation_candidate.cpp:482-483` and
  `src/unit/roots_of_unity.cpp:999`); Proposition 2.7 (discriminant of
  Q(zeta_n); formula checked in review against PARI `nfdisc(polcyclo(n))`
  for n = 15, 25, 33, 36, 44); Theorem 2.5 (irreducibility of Phi_n,
  degree phi(n)): theorem number unverified, no copy of the book was
  checked. The fact itself is standard; a checked citation (for example
  Lang, *Cyclotomic Fields I and II*) should replace it before I3.
- Hecke v0.39.17 `src/NumField/Field.jl:282-288` (`is_cyclotomic_type`,
  attribute only) and PARI 2.17.3 `src/basemath/nffactor.c:2155-2166`
  (`nfrootsof1` translate test): the upstream checks Section 3.1 compares
  against; neither recognizes up to isomorphism.
- Cohen, *A Course in Computational Algebraic Number Theory*, GTM 138:
  Theorem 4.8.13 (Dedekind-Kummer) and Proposition 4.4.4
  (disc(f) = [O_K : Z[theta]]^2 disc(K)), both already cited in the tree
  (for example `src/zeta/zeta.cpp:2511`).
- Lidl and Niederreiter, *Finite Fields*, 2nd ed., 1997, Theorem 2.47(ii)
  (Phi_n modulo p), the existing source of the Phi_n closed forms.
- Hecke v0.39.19 `src/Map/automorphisms.jl:29-35` (index permutation
  images), the existing source at
  `src/class_group/cyclotomic_galois_images.cpp:46-55`.
- PARI 2.17.3 `src/basemath/nffactor.c` `nfrootsof1`, the existing source
  of the torsion certificate (`src/unit/roots_of_unity.cpp:733-737`).
