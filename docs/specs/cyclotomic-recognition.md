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

Fixed by the user (not reopened here):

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
- **Failure semantics of new routes** (decisions on T-1338 Q3 and F1 a):
  an added route that fails at run time falls back to today's route and
  adds no new failure reason. This note follows that pattern and asks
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
  Number Theory*, GTM 138, Section 4.8.2). The split test and the grh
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
Theorem 2.5), and equal degree gives Q(zeta) = K.

`roots_of_unity` already produces exactly this certificate. Its generic
path (`src/unit/roots_of_unity.cpp:701-757`) computes a proven multiple
w of the torsion order (`proven_root_bound`, :576-580), searches a root
of each prime-power part (`search_roots_for_bound`, :620), and succeeds
only after `has_exact_order(result, bound)` certifies the product
(:691-694; the fail-closed rule is stated at :610-614). So when it
returns (w, zeta) with phi(w) = d, zeta is a certified primitive w-th
root of unity and K = Q(zeta_w). Nothing is added to what proves w today.

The automorphism finder (`prepare_field_automorphism_images`,
`src/class_group/cyclotomic_galois_images.cpp:600-764`) is not
a certificate: finding d automorphisms proves K Galois, and an abelian
group, but many abelian fields of degree d are not cyclotomic. It is also
the cost this note wants to avoid, so it is not used for recognition.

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
   disc(K) for the monic integral model f (Cohen GTM 138, Section 4.4).
   A candidate n survives when disc(f) / disc(Q(zeta_n)) is a nonzero
   integer square. The filter only decides whether step 2 runs; it
   proves nothing.
2. **Proof.** Call `roots_of_unity` (memoized,
   `src/unit/roots_of_unity.cpp:802-835`). Recognition succeeds when the
   returned w has phi(w) = d. The record is (w, zeta) with zeta the
   returned generator, in the field's own power coordinates.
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
`src/unit/cyclotomic_units.cpp:84-89` already does for Phi_m fields), so
that a recognized field and the Phi_n field of the same Q(zeta_n) use the
same n, the value `fmpz_poly_is_cyclotomic` returns for the Phi_n with
n != 2 (mod 4). The choice of zeta among the primitive n-th roots does not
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
  the first consumer), where it is about to need w anyway, and hands a
  const pointer to the consumers below through the internal contexts they
  already take. A consumer with a null pointer keeps today's exact Phi_n
  test. Requests outside the transaction (a bare zeta bound, a public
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
| split test in compact reconstruction | `src/factored_element/compact_reconstruction.cpp:1093-1111` (`defining_polynomial_splits`), recognized at :1231-1238, generic test :700-728 | n | for monic integral f and p not dividing disc(f): f mod p is squarefree and p does not divide the index, so f mod p factors as p does in O_K (Dedekind-Kummer, Cohen GTM 138, Section 4.8.2); p is unramified, so it splits completely exactly when p = 1 (mod n) (Washington, Theorem 2.13). For p dividing disc(f), f mod p is not squarefree, so it is not a product of distinct linear factors. So: splits exactly when p = 1 (mod n) and disc(f) mod p != 0. disc(f) is computed once per reconstruction; the per-prime test is two word remainders. Rational or non-monic f keeps the generic test. | 480M ceiling (T-1497, 197 powmod tests); `nmod_poly_roots` (52M, :462-475) stays |
| grh factor-base bound: residue degrees | `src/zeta/zeta.cpp:2729-2756` (`bf_cyclotomic_residue_degrees_ui`), index set at :2641-2647 | n | these forms are reached only through `bf_residue_degree_context_uses_defining_polynomial` (:2680-2695), which excludes p dividing disc(O) and, on a non-equation order (:2657-2666), p dividing [O : Z[theta]]; at the remaining primes f mod p factors as p does (Dedekind-Kummer), and p not dividing n has residue degree the order of p modulo n (Washington, Theorem 2.13). The present comment derives the form from Phi_n mod p (Lidl and Niederreiter, Theorem 2.47(ii)); the recognized case needs the field-level argument instead, stated in the code. | with the next row: 172M to about 2M, the plain row's cost (T-1497) |
| grh factor-base bound: linear counts | `src/zeta/zeta.cpp:2990-3002`; the batch fill skips such fields at :3087-3088 | n | as above, f = 1 count of the same factorization | (in the row above) |
| Galois images | selection `src/class_group/relation_candidate.cpp:2061-2071`, setup `src/class_group/cyclotomic_galois_images.cpp:239-275`, index-permutation images :46-151 | zeta | Row j of the matrix of sigma_k on the order basis B is computed today as B P_k B^(-1) with P_k the index permutation x^i -> x^(ik mod n) reduced mod Phi_n (:46-55, Hecke `Map/automorphisms.jl:29-35`). With the order basis written in zeta-power coordinates, B' = B Z^(-1), the same routine gives B' P_k B'^(-1), the matrix of sigma_k on the same basis: sigma_k : zeta -> zeta^k is an automorphism of K = Q(zeta) because Phi_n is irreducible (Washington, Theorem 2.5). The existing integrality check (:52-55) keeps its failure meaning. The routine needs Phi_n and B' as inputs instead of reading the defining polynomial (:68-70). The automorphism finder (:600-764) then does not run. | finder 656M after T-1496, less the image setup (unmeasured; the plain row's whole transaction is 175M) |

Not seeded, kept on the exact Phi_n test:

| consumer | file:line | why kept |
|---|---|---|
| field family | `src/number_field/number_field.cpp:208-213` | public (`NumberField::family()`); Q1 |
| `CyclotomicField::from_field`, `is_defined`, `order` | `src/number_field/cyclotomic_field.cpp:23-39` | public; Q1, Q2 |
| `CyclotomicOrderData` | `src/order/order.cpp:124-134` | requires the order basis to be the Phi_n power basis (:125-127); feeds the relative class number diagnostic (C7) |
| cyclotomic embeddings | `src/embedding/embedding.cpp:586-593` | needs theta = P(zeta) and the embedding route of C5; not planned here |
| cyclotomic units | `src/unit/cyclotomic_units.cpp:79-90` | the units 1 - zeta^a are polynomials in zeta, so the record could feed them, but this is component C6's scope (`docs/specs/field-families.md`, C6), parked pending its gate; not planned here |
| split-prime resultant closed form | `src/class_group/relation_candidate.cpp:493-512` | builds the roots of f mod p from a primitive root of unity mod p, so a recognized field needs theta = P(zeta) (step 3); its cost on 33r is unmeasured; a later task if a profile shows it |
| zeta reference contexts | `src/zeta/zeta.cpp:6499-6500`, :6558-6561, :6621-6624 | zero the indices on purpose to compare against the generic route |
| psi_n fields up to isomorphism | `src/unit/roots_of_unity.cpp:954-964` | a real field has w = 2, so the torsion certificate does not exist; out of scope |
