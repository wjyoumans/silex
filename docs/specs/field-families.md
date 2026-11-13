---
status: draft
---
# Specialized field families

Status: design, not implemented. Nothing public is built before the user
approves this spec. Base: Silex `38757bf4`; every Silex `file:line` below
refers to that commit (those taken from T-1266, written at `c642bb47`, were
spot-checked there) unless it names an upstream system.

This spec plans goal G3 (specialized field families): public field types
that carry family metadata, and routes specialized by family from element
arithmetic up to class and unit groups, each compared against the fastest
reference that computes the same thing for that family.

Report paths below are relative to the private development workspace
(`silex-dev/notes/...`); they are evidence for the design and are not
needed to read it.

## 1. Inputs and fixed decisions

Fixed by the user (not reopened here):

- **G3 direction** (decision 2026-11-06, "Field families: per-family
  references and specialized implementations (G3)"): where PARI, Hecke or
  Magma has a faster function computing the same thing for a family,
  Silex is compared against it and its source is searched; Silex gets
  per-family implementations with public classes carrying family metadata
  ("a CyclotomicField constructor, for example"). Which families, the API
  and the timing comparison are left to this spec.
- **Timing reference** (decision on T-1265, 2026-11-06): `bnfinit` stays
  the G1/G2 headline; each run adds per-family sub-columns against family
  references (imaginary quadratic `quadclassunit`, exact; real quadratic
  `quadclassunit` labelled "no unit"; cyclotomic K+ route labelled
  partial). These sub-columns are G3's targets.
- **Real quadratic route** (decisions on T-1260, 2026-11-06): the
  Jacobson-Williams 2009 Algorithm 13.3 / Cohen GTM 138 Algorithms
  5.9.2-5.9.3 regulator route is accepted as proof input for `grh` real
  quadratic results, with a publish-time check that the explicit unit is a
  unit. Its design is the separate spec `docs/specs/real-quadratic-forms.md`
  (task T-1292, under review); this spec cited it as component C4, which
  is retired (decision on T-1260, 2026-11-13; see Retired components), and
  does not redesign it.
- G3 target (goals file): every component of the approved spec merged, and
  each family's route faster than that family's reference on its rows.

Surveys this design rests on (taken as given, not re-derived):

| report | subject |
|---|---|
| `notes/reviews/T-1263-research.md` | PARI 2.17 family functions, hypotheses, busy-machine ratios to `bnfinit` |
| `notes/reviews/T-1264-research.md` | Hecke and Magma family methods and timings |
| `notes/reviews/T-1265-research.md`, `T-1265-run2-research.md` | per-family geomeans of G1/G2 rows and the reference options |
| `notes/reviews/T-1266-research.md` | family methods Silex lacks (lists 1-2, design questions) |
| `notes/reviews/T-1267-research.md` | norm relations (BFHP 2022): sources, coverage, proof status |
| `notes/reviews/T-1268-research.md` | Hecke's norm-relation route, timed |

What Silex has today (checked at `38757bf4`):

- `NumberField::quadratic(radicand)` and `by_polynomial`; an exact monic
  `x^2-d` input gets `NumberFieldBackendKind::quadratic`
  (`include/silex/number_field.hpp:19-63`, `src/number_field/number_field.cpp:66-95`).
  `x^2-x+c` and every other quadratic stay `generic` (T-1266 list 1).
- Parent identity is shared field data: `Element::has_parent` compares
  `NumberField::has_same_data` (`src/element/element.cpp:90-97`), so two
  fields built from the same polynomial are different parents.
- `OrderSpecialization` already holds `QuadraticOrderData` and an unused
  `CyclotomicOrderData { slong n; }` (`include/silex/order.hpp:60-67`;
  never set or read, T-1266 list 1).
- Phi_n and psi_n defining polynomials are recognized exactly inside the
  unit and automorphism code (`src/unit/roots_of_unity.cpp:115-119, 916-980`,
  `src/class_group/cyclotomic_galois_images.cpp:44`); no public type
  exposes that.
- The paired class/unit transaction is
  `OrderUnitGroup::compute_with_class_group` (`include/silex/order_unit.hpp:178-183`).

## 2. Which families come first, and why

### 2.1 The evidence per family

Silex/PARI geomeans are per-row ratios on the G1 (grh, vs `bnfinit(nf,1)`)
and G2 (proven, vs `bnfinit`+`bnfcertify`) rows, from
`notes/reviews/T-1265-run2-research.md` (per-family table). Reference
ratios are the family function's time over `bnfinit(nf,1)`, busy-machine,
from `notes/reviews/T-1263-research.md` section (2)+(3).

| family | rows | G1 Silex/`bnfinit` | G2 Silex/proven ref | family reference | reference / `bnfinit` | what the reference omits |
|---|---|---|---|---|---|---|
| imaginary quadratic | 13 | 1.09 | 0.45 | `quadclassunit` | 0.12-0.23 (family factor 0.168, T-1265) | nothing judged by G1 (forms, not ideals, as generators; no discrete-log data) |
| real quadratic | 11 | 1.65 | 1.85 | `quadclassunit` | 0.25-0.46 | the unit ("no unit") |
| cyclotomic | 37 | 0.715 | 0.32 (29 of 37) | K+ route: `galoissubcyclo`+`bnfinit(K+,1)`+`subcyclohminus` | 0.07-0.29 (factor 0.156, T-1265) | class group structure and generators of K; one unit when Q=2 |
| cyclotomic_real | 9 | 0.69 (8 of 9) | 0.011 (5 of 9) | none found | - | - |
| other abelian | 33 | 1.54 | 1.43 | none found | - | - |
| generic | 81 | 1.38 | 0.90 | `bnfinit` | 1 | - |

Hecke and Magma have no family method faster than PARI for any family
(`notes/reviews/T-1264-research.md`, table in (2): Magma's binary-form class
group is the closest at 1.0-4.8x PARI on imaginary quadratic fields, class
group only). So every family reference is a PARI function.

Implied distance to the family reference (not a measurement): imaginary
quadratic about 1.09/0.168 = 6.5x (the per-row recomputation,
`notes/research/T-1265/est.out:3`, gives 6.44 without PARI's 1 ms floor);
cyclotomic 2.4-3.2x on G1, per row (`notes/research/T-1265/est.out:8-11`:
2.44 with the 1 ms floor, 3.16 without). T-1265 marks the factors
themselves as estimates (busy-machine ratios, PARI's 1 ms floor on small
rows, single-process ordering).

### 2.2 Order

1. **Quadratic fields, real and imaginary as separate routes.** Both have an
   exact or near-exact family reference that is 2-8x faster than `bnfinit`,
   PARI's `quadclassunit` (`buch1.c` `Buchquad_i` 969-1161,
   T-1263 (1)), and both have a sourced Silex lever:
   - Real quadratic first: it is Silex's worst family against `bnfinit`
     on both goals (G1 1.65x, G2 1.85x; G1's largest pinned gap,
     d1000000000009 2.67x, is in it), and its route is already designed
     and decided (T-1260, T-1292).
   - Imaginary quadratic second: Silex is near `bnfinit` (1.09x) but about
     6.5x from `quadclassunit`, and the grh path never reaches the form
     backend Silex already has for proven requests
     (`notes/reviews/T-1266-research.md` list 1: grh sets `relations = lll`
     at `class_unit_transaction.cpp:257-276`; the backend is reached only
     with `relation_completion_table`, `native_relation_search.cpp:1346-1350`).
     The gain is unprofiled (T-1266, question 1).
2. **Cyclotomic fields Q(zeta_n).** Silex already beats `bnfinit` (0.715x
   G1, 0.32x G2), but the K+ route is faster still (2.4-3.2x on G1,
   estimate), and 37 rows is the largest family after generic. The levers
   are cheaper element operations (Hecke computes conjugates as roots of
   unity, automorphisms as x -> x^k, torsion directly: `Hecke.jl:306-318`,
   `Map/automorphisms.jl:29-35`, `TorsionUnits.jl:416-424`, T-1266 list 1),
   an exact h^- (PARI `pclgp.c` `subcyclohminus` 4081) and the family's
   cyclotomic units. None has a Silex profile yet.
3. **Not first:** cyclotomic_real, other abelian and generic have no family
   function in PARI 2.17, Hecke or Magma (T-1263 (1); T-1264 (2)), so G3 has
   no family target for them; their reference stays `bnfinit`. Other
   abelian (1.54x over 33 rows) is a G1 lever and belongs to the G1
   strategy, not to this spec.
4. **Norm relations (abelian fields via subfields) are not planned.** The
   method is sourced (BFHP 2022, Thms 2.11, 2.28, Props 3.7, 4.28;
   `notes/reviews/T-1267-research.md`), but on every timed row Hecke's
   implementation is 1.0-14x slower than Hecke's generic route and 2-95x
   slower than PARI, and Silex already leads PARI on the covered large
   rows (cyc84 49 ms vs PARI 281 ms; real136 435 vs 1962; both from
   `notes/reviews/T-1268-research.md` table in 2). It needs about four
   absent components (Aut(K) subgroups and fixed fields, relative ideal
   norms, ideal extension, Q[G] relation search; T-1267 "What Silex has").
   Both surveys recommend deferring (T-1267 question c, T-1268
   recommendation c); that question is listed in Section 9.

No gain below is a measured Silex speedup: the measured numbers are the
references' ratios. Each route component therefore starts with a value
check (Section 7): profile its family rows and state the share of time the
component replaces, before writing the route.

## 3. Public API

Everything in this section is public and is the user's to approve
(Section 9). Names follow the existing factory style of `NumberField`
(`include/silex/number_field.hpp:39-50`): static factories, `noexcept`,
invalid input returns an undefined object, `is_defined()` reports it.

### 3.1 Relation to the generic type

- `NumberField` stays the one parent type. Elements, orders, ideals, class
  groups and unit groups keep taking `const NumberField&` / `const Order&`;
  no algorithm gets a family overload.
- Family metadata lives in the field's shared data
  (`detail::NumberFieldData`), set once at construction. A family class is
  a typed handle over a `NumberField`: it holds one, exposes it by
  `field()`, and adds family accessors. Copying a handle shares the data,
  as copying a `NumberField` does today.
- No subclassing of `NumberField`: the core has no RTTI and passes fields
  by value and reference, so a derived class would slice on copy.
- Parent identity is unchanged: the handle's `field()` is the parent of
  everything built from it, and two handles built by two factory calls
  with the same input are two parents, as two `by_polynomial` calls are
  today (`src/element/element.cpp:90-97`). No interning.

### 3.2 Recognition: a generic field takes the family route

- `NumberField::by_polynomial` recognizes a family by exact inspection of
  the defining polynomial at construction, and records the same metadata
  the family factory records:
  - cyclotomic: the polynomial is exactly Phi_n (FLINT
    `fmpz_poly_is_cyclotomic`, already used at
    `src/unit/roots_of_unity.cpp:115-119`; degrees 1 and 2 per question
    N2);
  - quadratic: any monic integral quadratic with nonsquare discriminant
    (today only `x^2-d`; the extension is T-1266 list 2 b and T-1027).
- Routes read the metadata, never the constructor that set it, so a
  recognized `by_polynomial` field and a family-constructed field take the
  same route and give the same results.
- No isomorphism test: a polynomial defining Q(zeta_n) that is not Phi_n
  (for example a reduced polynomial) is not recognized and takes the
  generic route.
- Existing public accessors keep their present meaning for every field:
  `NumberField::backend_kind()` (quadratic only for the generator shape
  `x^2-d`), `NumberField::quadratic_radicand` (false unless the backend
  kind is quadratic, `src/number_field/number_field.cpp:248-251`) and
  `Order::quadratic_conductor` (set only under the quadratic backend kind,
  `src/order/order.cpp:847-858, 1155-1159`). An `x^2-x+c` field therefore
  has `family() == quadratic` while `backend_kind()` stays `generic` and
  `quadratic_radicand` stays false; its radicand is read through
  `QuadraticField::radicand`. The family is a separate accessor, so no
  existing accessor's return value changes. The internal consumers C2
  moves to the family are listed in C2; every other consumer of the
  backend kind keeps today's test and today's generic path for
  `x^2-x+c` fields.
- What can change for existing inputs is the published class group
  presentation, not an accessor: when C2 or C3 sends an existing request
  to the form backend, its relation set differs, so the published class
  group generators and presentation can differ while the invariants stay
  equal (C2, C3, question R1).

### 3.3 Declarations

```cpp
namespace silex {

enum class NumberFieldFamily {
    generic = 0,
    quadratic = 1,
    cyclotomic = 2,
};

class NumberField {
public:
    // ... existing members unchanged ...
    NumberFieldFamily family() const noexcept;  // generic if undefined
};

class QuadraticField {
public:
    QuadraticField() noexcept = default;      // undefined
    // d squarefree, d != 0, 1. Defining polynomial x^2 - d, generator
    // sqrt(d): the same field data NumberField::quadratic(d) builds today.
    static QuadraticField by_radicand(flint::FmpzConstRef d) noexcept;
    // D a fundamental discriminant != 1; same field as by_radicand of the
    // squarefree part of D (polynomial: Section 9, question N1).
    static QuadraticField by_discriminant(flint::FmpzConstRef D) noexcept;
    // A handle on `field` when field.family() == quadratic, else undefined.
    // The handle shares `field`'s data (same parent).
    static QuadraticField from_field(const NumberField& field) noexcept;

    bool is_defined() const noexcept;
    const NumberField& field() const noexcept;
    void radicand(flint::FmpzRef out) const noexcept;      // squarefree d
    void discriminant(flint::FmpzRef out) const noexcept;  // fundamental D
    bool is_imaginary() const noexcept;                   // D < 0
    // The defining polynomial's root in terms of sqrt(d):
    // generator = (u + v sqrt(d)) / w, with u, v, w integers, w > 0.
    void generator_in_radicand(flint::FmpzRef u, flint::FmpzRef v,
                               flint::FmpzRef w) const noexcept;
};

class CyclotomicField {
public:
    CyclotomicField() noexcept = default;     // undefined
    // n >= 1 (Section 9, question N2 for n <= 2 and n = 2 mod 4).
    // Defining polynomial Phi_n, generator zeta_n.  Under N2 a, n = 1, 2
    // return a defined handle on Q (Phi_1 = x - 1, Phi_2 = x + 1).
    static CyclotomicField by_order(ulong n) noexcept;
    // A handle on `field` when its defining polynomial is exactly Phi_n
    // (the field data records n, whatever family() reports), else
    // undefined.  The handle shares `field`'s data (same parent); order()
    // is the recorded n.  Under N2 b, undefined where by_order rejects.
    static CyclotomicField from_field(const NumberField& field) noexcept;

    bool is_defined() const noexcept;
    const NumberField& field() const noexcept;
    ulong order() const noexcept;           // n, the order of the generator
    ulong conductor() const noexcept;       // n/2 if n = 2 mod 4, else n
    slong degree() const noexcept;          // phi(n)
    ulong torsion_order() const noexcept;   // w = lcm(2, n)
    // sigma_k: zeta_n -> zeta_n^k for gcd(k, n) = 1; false otherwise.
    bool apply_automorphism(Element& out, const Element& x,
                            ulong k) const noexcept;
};

}  // namespace silex
```

Metadata per family:

| family | metadata | source of the fact |
|---|---|---|
| quadratic | d, D, sign, generator in terms of sqrt(d); maximal order Z[(D+sqrt(D))/2] | Cohen GTM 138, Prop 5.1.1 |
| cyclotomic | n, conductor, phi(n), w, Galois group (Z/n)^x acting by zeta -> zeta^k, maximal order Z[zeta_n], signature (0, phi(n)/2) for n > 2 | Washington GTM 83, Ch. 2 (Thm 2.6 ring of integers); citations to be checked in math review (T-1263 could not verify its Washington citations: scan without text layer) |

Orders: the maximal order of a cyclotomic field is its equation order, so
building it can set the existing `CyclotomicOrderData{n}`
(`include/silex/order.hpp:60-62`), which today is never set. Real
cyclotomic fields Q(zeta_n)^+ (psi_n, already recognized inside the unit
code) are not a public family in this spec (Section 2.2, item 3).

## 4. Algorithms per family, in order of expected gain

"Order of gain" is the order of the evidence in Section 2: the size of the
gap to the family reference, the rows it covers, and whether a profile
exists. Where no profile exists the order is a judgement and the value
check (Section 7) decides.

### 4.1 Quadratic

| layer | what changes | source | gain evidence | component |
|---|---|---|---|---|
| class group and units, real | indefinite-form route: relations from reduced forms with certified distances, regulator as a real gcd, unit checked at publish | Cohen GTM 138 Algs 5.9.2-5.9.3; Jacobson-Williams 2009 Alg 13.3; spec `docs/specs/real-quadratic-forms.md` | gate passed on the middle split, 67% of summed Ir replaced (decision on T-1260, `notes/reviews/T-1260-run2-research.md`) | C4 (retired 2026-11-13: real quadratic fields keep today's route) |
| class group, imaginary, grh | run the existing form backend on `grh` requests, under Silex's own GRH bound and index-one test (not PARI's 0.8-1.3 window, `buch1.c:950-952`, which rests on a truncated Euler product) | PARI `buch1.c` `Buchquad_i` 969-1161, `imag_relations` 625-692 (T-1266 list 1) | none; d10000000799 at 2.08x of `bnfinit` on G1 runs the generic LLL route (T-1266) | C3 |
| recognition | every monic quadratic gets quadratic metadata, so the imaginary form backend and the element fast paths reach `x^2-x+c` (C4, now retired, was to decide from the order and needed no recognition) | T-1266 list 2 b; T-1027 | small apart from routing (T-1266 list 2 b) | C2 |
| element arithmetic | the existing quadratic fast paths (`src/element/element.cpp:386, 505, 651, 680`) follow the family, not the generator shape | as above | small (T-1266) | C2 |
| ideals | none: no quadratic-specific ideal code upstream beyond forms (Hecke `QuadBin.jl` forms only, T-1266) | - | - | - |
| certification | none new: Silex already has the exact reduced-form count (`reduced_form_count.cpp:170`) and the sqrt(abs(d)/3) bound (Cohen GTM 138 Prop 5.3.3 and Lemma 5.3.4(1), `factor_base.cpp:2295`); PARI has no proven quadratic mode (T-1266) | - | - | - |

### 4.2 Cyclotomic

| layer | what changes | source | gain evidence | component |
|---|---|---|---|---|
| element arithmetic | embeddings as powers of roots of unity; automorphisms zeta -> zeta^k; torsion zeta_n directly | Hecke `Hecke.jl:306-318`, `Map/automorphisms.jl:29-35`, `TorsionUnits.jl:416-424` (T-1266 list 1); Silex has Phi_n Galois images (`src/class_group/cyclotomic_galois_images.cpp:30-73`) but no embedding shortcut (grep of `src/embedding`, T-1266) | none; profile first | C5 |
| units (seeds) | cyclotomic-unit seeds from the field's own roots of unity in any field with w > 6, not only Phi_m polynomials | PARI `buch2.c:3589-3594` (called at 3873), `nfcyclotomicunits`; Silex seeds only on Phi_m and psi_n (`src/unit/cyclotomic_units.cpp:79-85`, `compute.cpp:5318-5345`); T-1266 list 2 a, checked | none; profile first | C6 |
| class number | exact h^- of an abelian CM field from generalized Bernoulli numbers B_{1,chi}, as a cross-check of the computed h first | PARI `pclgp.c` `subcyclohminus` 4081 (doc `functions/number_fields/subcyclohminus`); GRH-conditional check: equals h/h^+ from uncertified `bnfinit` on 14 conductors n <= 64 (`notes/research/T-1266/hminus.out`) | diagnostic; no time gain at this stage | C7 |
| regulator | Hecke `cyclotomic_regulator` (`Cyclotomic.jl:144-175`) | T-1266 list 1 | unchecked; not planned until C5's profile shows the regulator matters | - |
| class and unit groups | not planned in this spec: see Section 4.3 | - | - | - |

### 4.3 Not planned (each needs a source, a check or a user decision first)

- **Proven units from cyclotomic units.** For prime-power n,
  [E^+ : C^+] = h^+ (Washington Thm 8.2). For general n, Sinnott 1978
  (Ann. of Math. 108, main theorem p. 107) gives [E^+ : C^+] = 2^b h^+,
  where g is the number of primes dividing n, b = 0 when g = 1 and
  b = 2^(g-2) + 1 - g when g >= 2, and C = P ∩ E with P generated by the
  1 - zeta^a. So with h^+ known, and the seeds shown to generate
  Sinnott's C^+, the index is known and the seeds give a proven unit system
  up to it (T-1266 list 1). Washington's theorem number is unverified (scan
  without text layer), and using either statement is a certification-rule
  change: question P1 in Section 9.
- **Using h^- as proof input** (an index aid in the proven route): a
  certification-rule change, question P1.
- **K+ seeding on CM fields** (Hecke `cm_field.jl:92-100`, experimental,
  unexported, fails on Q(zeta_5); T-1264 (1), T-1266 list 2 d, unchecked).
- **Norm relations** (Section 2.2 item 4): deferred; question S1.
- **Frobenius-based automorphisms for abelian fields** (Hecke
  `automorphisms.jl:411`, T-1266 list 2 c, unchecked): a G1 lever for other
  abelian fields, outside the families of this spec.
- **A compact unit representation** for the real quadratic route: only if
  the factor count proves costly (decision on T-1260; T-1292 Section 13).

## 5. Agreement with the generic route

Every family route is checked against the generic route on the same field
object, and against PARI. A family route that disagrees is a bug, not a
new answer.

- **Route override for tests.** An internal, test-only switch (a field of
  an internal options struct or a `DiagnosticsContext` setting, not a
  public API) forces the generic route on a field that has family
  metadata. Each family test computes both routes on one `NumberField`
  object, so parents are equal and results compare directly.
- **What is compared** (the quantities G1/G2 judge,
  `notes/perf/class-unit-baseline.md:15-16` via T-1265-run2):
  - class number h and the class group invariants (equal);
  - the family's class group generators: their coordinates in the generic
    class group (`ClassGroupContext::ideal_class_coordinates`,
    `include/silex/class_group.hpp:480`) generate it, and the induced map
    is an isomorphism of the published presentations;
  - unit rank and torsion order (equal); regulator to relative 1e-9; each
    published unit is a unit (exact check that it is integral, with
    integer coordinates in the power basis, and has norm +-1, as the seeds
    are checked, `docs/reference/algorithms_and_sources.rst:1080-1081`;
    norm +-1 alone does not prove a unit: (3+4i)/5 has norm 1) and the
    family unit
    group's regulator equals the generic one, so the two full-rank groups
    have index 1;
  - the certification mode and completeness basis the request asks for:
    the family route publishes the same labels as the generic route
    unless an approved decision changes them (question P2).
- **Element layer (C2, C5).** On random elements of each test field:
  family embeddings overlap the generic Arb embeddings (ball containment);
  family automorphism images equal the generic Galois images exactly;
  arithmetic results equal the generic results exactly.
- **Recognition (C1, C2).** A family-constructed field and
  `by_polynomial` on the same polynomial give equal metadata, take the
  same route (asserted with profiling counters under the diagnostics
  preset), and publish equal invariants.
- **Against PARI.** Unit tests carry small fixed PARI values
  (`quadclassunit` for h, invariants and R on quadratic fields;
  `bnfinit(nf,1)` otherwise; `subcyclohminus` for h^- in C7). The
  silex-bench class-unit runs check agreement on every row (G1 today: 0
  disagreements over 184 rows, goals file).
- **Test fields.** Small fields of each family with nontrivial class
  groups, every residue of d mod 4 and both signs for quadratic,
  composite and prime-power n (including n = 2 mod 4) for cyclotomic, plus
  the corpus rows of the family.

## 6. How timings are compared

- **Headline unchanged.** G1 (grh) and G2 (proven) stay Silex time over
  PARI `bnfinit(nf,1)` and `bnfinit`+`bnfcertify` on the whole class-unit
  suite (decision on T-1265).
- **Per-family sub-columns beside the headline** (same decision), in each
  G1/G2 report, with row count and geomean, labelled with what the
  reference omits:
  - imaginary quadratic vs `quadclassunit` (exact);
  - real quadratic vs `quadclassunit`, labelled "no unit";
  - cyclotomic vs the K+ route (`galoissubcyclo` + `nfinit` +
    `bnfinit(K+,1)` + `subcyclohminus`; proven: `subcyclohminus` +
    `bnfcertify(K+)`), labelled partial (h only, no structure or
    generators of K, one unit missing when Q = 2).
  The quadratic sub-columns are in silex-bench (T-1287, merged: PARI
  calls under 5 ms re-timed by repetition to 50 ms); the cyclotomic one is
  T-1288 (in progress).
- **G3 targets.** A family is met when its sub-column geomean is below 1.0
  on its rows (goals file, G3 target). The sub-column is the G3 measure;
  the headline is not.
- **Family membership by metadata, not row name.** Rows should be
  assigned to a family by Silex's recognition of the defining polynomial
  (Section 3.2), since name prefixes misfile rows: cyclotomic_3_phi2 and
  cyclotomic_4_phi2 are imaginary quadratic, quartic_x4_plus_1 is
  Q(zeta_8), cubic_disc81 is Q(zeta_9)^+ (T-1265 "Not verified";
  T-1265-run2). This is a silex-bench change outside this spec; it is
  listed as question T1.
- **Component timing.** Each route component (C3-C7) is a runtime change
  with a performance claim: silex-perf runs the full comparison of Silex
  `AGENTS.md` (fresh Release trees, at least nine repetitions, the
  family's rows plus a control row from another family), and the
  family's sub-column is re-read on the next G1/G2 run. Busy-machine
  timings are labelled so; controlled gates for small gains run on an
  idle machine.
- **Element layer.** C2 and C5 add native benchmark rows
  (`tools/bench/native-benchmark.py`) per operation and family: multiply,
  inverse, embeddings at fixed precision, automorphism image.

## 7. Value checks before each route

No gain in Section 4 is a measured Silex speedup. Each of C3, C5, C6 and
C7's later stages therefore opens with a value check before route code:
profile the family's corpus rows on the base commit, state the share of
row time the component would replace, and compare it with the bar the
planner sets for that component. Below the bar the component is parked
with its profile, not built. C4 is retired (decision on T-1260, 2026-11-13); its check had been done (decision on T-1260:
67% of summed Ir on the middle split) and its own spec repeats a value
check after its relation step (`docs/specs/real-quadratic-forms.md`
Section 13, step 2).

## Components

Upstream code named below is a source of algorithms; Silex is
GPL-3.0-or-later and records PARI/GP 2.17.3 and Hecke.jl as source
baselines (`docs/legal_and_provenance.rst:27-50`), so ports keep their
attribution there and in `docs/algorithms_and_sources.rst`.

### C1 · Family metadata, constructors and recognition
- after: none
- compare: pari
- interface: public: `NumberFieldFamily`, `NumberField::family()`,
  `QuadraticField` and `CyclotomicField` with the factories and accessors
  of Section 3.3. Internal: family fields in `detail::NumberFieldData`;
  `CyclotomicOrderData{n}` set on the maximal order of a cyclotomic field.
- algorithm: exact inspection of the defining polynomial at construction,
  no isomorphism test (Section 3.2): Phi_n by FLINT
  `fmpz_poly_is_cyclotomic` (as `src/unit/roots_of_unity.cpp:115-119`);
  a monic integral quadratic by the squarefree part of its discriminant
  (as `canonical_quadratic_radicand`,
  `src/number_field/number_field.cpp:71-95`, extended from `x^2-d`).
  Metadata facts: Cohen GTM 138 Section 5.1 (quadratic), Washington GTM 83
  Ch. 2 (cyclotomic). No route reads the family yet, so no result changes;
  `backend_kind()` is unchanged. `apply_automorphism` substitutes
  x -> x^k and reduces mod Phi_n (the generic Galois-image code,
  `src/class_group/cyclotomic_galois_images.cpp:30-73`).
- acceptance: unit tests of each factory and accessor, invalid inputs
  (undefined object), `from_field` on recognized and unrecognized fields,
  recognition by `by_polynomial`; metadata equal to PARI (`nfinit` disc
  and signature, `polcyclo`, `eulerphi`) for n <= 200 and |d| <= 1000;
  default, werror and asan-ubsan presets; docs built with warnings as
  errors (public reference pages for both classes); installed-consumer
  check (new public headers). No parity rows (no timed operation).
- guarantees: exact; changes no published class, unit or certification
  result; no GRH.

### C2 · Quadratic routes follow the family
- after: C1
- compare: pari
- interface: internal only. No public accessor changes meaning:
  `backend_kind()`, `NumberField::quadratic_radicand` and
  `Order::quadratic_conductor` keep today's values (Section 3.2). C2
  changes exactly these consumers so that they read the order and the
  family metadata instead:
  - the imaginary form backend's eligibility
    (`maximal_imaginary_quadratic_relation_backend.cpp:1280-1295`, today
    `backend_kind()` and `Order::quadratic_conductor`), which decides from
    the order as the retired C4's spec does for real fields
    (`docs/specs/real-quadratic-forms.md` Section 8: degree 2, maximal,
    discriminant from `Order::discriminant`), here with D < 0;
  - the backend's omega and prime identification (`:698`, today
    `NumberField::quadratic_radicand`; prime residue roots,
    `src/prime_ideal/prime_ideal.cpp:4762-4785`), which build omega from
    the order's discriminant and the defining polynomial and identify
    primes by comparing ideals, with the helpers taking omega as a
    parameter, the move the retired C4's spec Section 8 describes (C4 is
    retired, so C2 makes it);
  - the factor-base plan
    (`src/class_group/relation_factor_base_plan.cpp:1005, 1226`) and the
    transaction (`src/order_unit/class_unit_transaction.cpp:306-307`),
    which take the same order-based test;
  - the quadratic element fast paths
    (`src/element/element.cpp:386, 505, 651, 680`), which test
    `family() == quadratic` and read the radicand from the family
    metadata, translating through `generator_in_radicand` where they
    assume the generator sqrt(d).
  Unchanged (backend-kind test and generic path kept for `x^2-x+c`):
  `src/order/order.cpp:847-858, 1028-1060, 1155-1159, 1316`,
  `src/prime_ideal/prime_ideal.cpp:3672, 4777-4784, 5137, 5308, 5505`,
  `src/residue_field/degree_one_helpers.cpp:404`,
  `src/signature/signature.cpp:25`, `src/unit/unit.cpp:151`,
  `src/unit/roots_of_unity.cpp:686`, `src/zeta/zeta.cpp:1484`,
  `src/class_group/class_group.cpp:5804`,
  `src/class_group/class_group_internal.hpp:438`.
- algorithm: unchanged algorithms (PARI-style form backend, `buch1.c`
  Buchquad as already ported) reached from any monic quadratic; the
  change of generator is an exact Q-linear change of basis. Source:
  T-1266 list 2 b; T-1027 / T-983 proposal A (subsumes T-1027). First step:
  a read-only check that the backend's form/order mapping
  (`maximal_imaginary_quadratic_relation_backend.cpp:1360-1395`) assumes
  the canonical radicand only where translated.
- acceptance: proven requests on `x^2-x+c` imaginary fields take the form
  backend (profiling-counter assertions under the diagnostics preset);
  the existing accessors return today's values on `x^2-x+c` fields (unit
  tests); Section 5 differential tests against the generic route; native
  rows for quadratic element ops on `x^2-x+c` fields; math review
  (relation sets and generator change, T-1027); G2 imaginary rows timed
  by silex-perf.
- guarantees: proof rules and labels unchanged; proven results stay
  proven; class number, invariants, units and regulator unchanged. Public
  behavior change: existing proven requests on `by_polynomial(x^2-x+c)`
  imaginary fields move from the generic route to the form backend, so
  their published class group generators and presentation can change
  (the invariants stay equal); release notes name it (questions R1, A1).

### C3 · Imaginary quadratic form backend on grh requests
- after: C2
- compare: pari
- interface: internal only: the grh policy in
  `src/order_unit/class_unit_transaction.cpp:257-276` selects the form
  backend (`relation_completion_table`,
  `src/class_group/native_relation_search.cpp:1346-1350`) for maximal
  imaginary quadratic orders.
- algorithm: PARI `quadclassunit`'s relation search as Silex already ports
  it for proven requests (`buch1.c` `Buchquad_i` 969-1161,
  `imag_relations` 625-692, `factorquad` 216-258, large primes 263;
  T-1266 list 1), under Silex's GRH factor-base bound and the index-one
  acceptance grh requests on imaginary quadratic fields use today, kept
  as it is: the exact class number counted from reduced forms when
  |D| < 2^34 (completeness basis `exact_class_number`) and the
  Belabas-Friedman analytic index-one test (Belabas-Friedman 2015, Thm 1;
  basis `belabas_friedman`) at |D| >= 2^34
  (`include/silex/class_group.hpp:108-114`). PARI's 0.8-1.3 window
  (`buch1.c:950-952`) is not adopted: it rests on a truncated Euler
  product (`compute_invresquad` 338-361) and is heuristic (T-1266).
- acceptance: value check first (Section 7) on the 13 imaginary rows,
  d10000000799 included; Section 5 differential tests; G1 imaginary
  sub-column vs `quadclassunit` re-read; math review; blocked on question
  R1.
- guarantees: grh, conditional on GRH as today; labels per question P2
  (under P2 a, the `exact_class_number` / `belabas_friedman` split above).
  Public behavior change: every existing grh request on an imaginary
  quadratic field gets a new relation set, so its published class group
  generators and presentation can change (the invariants stay equal);
  release notes name it (question R1).

### C5 · Cyclotomic element layer
- after: C1
- compare: hecke, pari
- interface: internal only: embeddings, Galois images and torsion read
  `CyclotomicField` metadata; `CyclotomicField::apply_automorphism` (C1)
  gets the fast path.
- algorithm: Hecke's cyclotomic specializations (T-1266 list 1):
  conjugates of a power-basis element as polynomial values at the roots of
  unity zeta_n^k, gcd(k,n) = 1 (`Hecke.jl:306-318`); automorphisms
  zeta -> zeta^k as an index permutation before reduction mod Phi_n
  (`Map/automorphisms.jl:29-35`); torsion generated by +-zeta_n
  (`TorsionUnits.jl:416-424`). Contracts the family embeddings keep:
  - the roots of unity zeta_n^k are certified Arb balls, computed with
    certified error bounds as Hecke computes them with `sincospi`
    (`Hecke.jl:318-330`), never rounded floating values;
  - they are stored in `EmbeddingContext` order
    (`include/silex/embedding.hpp:43-47`): real places first, then each
    complex place as the root with positive imaginary part followed by
    its conjugate, and refinement keeps each root at its index.
- acceptance: value check first (Section 7): profile the 37 cyclotomic
  rows and report the share in embeddings, Galois images and torsion;
  Section 5 element-layer tests (ball overlap with the generic embeddings
  index by index, before and after refinement, exact Galois images); native rows per operation; cyclotomic sub-column
  re-read.
- guarantees: exact and Arb-ball results as today; no certification
  change.

### C6 · Cyclotomic-unit seeds from the field's roots of unity
- after: none
- compare: pari
- interface: internal only: `src/unit/cyclotomic_units.cpp:79-85` and the
  seeding at `src/order_unit/compute.cpp:5318-5345` take the field's
  torsion order w instead of requiring a Phi_m or psi_n polynomial.
- algorithm: PARI seeds cyclotomic units from the field's own zu
  (`buch2.c:3589-3594`, called at 3873, `nfcyclotomicunits`; T-1266
  list 2 a, checked). Seeds are candidate units; nothing about how units
  are verified changes.
- acceptance: value check first (Section 7) on fields with w > 6 that are
  not given by Phi_m (for example reduced polynomials of cyclotomic
  fields and the corpus's lmfdb rows that contain them); Section 5
  differential tests; silex-perf comparison.
- guarantees: certification unchanged (seeds enter the existing
  verification); no new proof input.

### C7 · Exact relative class number as a diagnostic
- after: C1
- compare: pari
- interface: internal only: a diagnostics check run after a cyclotomic
  class group is published, reported through the existing diagnostics
  context; no public accessor (question P1 for any use beyond this).
- algorithm: h^- of Q(zeta_n) from the generalized Bernoulli numbers
  B_{1,chi} of the odd characters mod n, as PARI `subcyclohminus`
  (`pclgp.c:4081`, doc `functions/number_fields/subcyclohminus`). The
  Hasse unit index Q is always known for Q(zeta_n): with f the conductor
  (f = n/2 when n = 2 mod 4, else n), Q = 1 if and only if f is a prime
  power, else Q = 2 (that doc), so n = 2p^a has Q = 1. The formula's
  statement (Washington GTM 83, Ch. 4) is to be checked in math review
  (T-1263, T-1266 could not verify it). The check is exact: the h^- so
  computed divides the computed h.
- acceptance: equals PARI `subcyclohminus` for n <= 200; the 14 conductors
  n <= 64 of `notes/research/T-1266/hminus.out` reproduced. That file
  compares `subcyclohminus` with h/h^+ from `bnfinit(.,1)` without
  certification (`hminus.gp`), so its agreement is GRH-conditional, not an
  exact check; diagnostics preset tests; math review.
- guarantees: diagnostic only; never changes a result or a label.

## Retired components

Retired by the user's decision of 2026-11-13 on T-1260 (`decisions.md`, 2026-11-13, T-1260): C4 is retired from G3's spec, and real quadratic fields keep today's route (forms for relations and the class group, today's unit step); G3 is met on its other components. The last measurement behind the decision is `notes/reviews/T-1467-perf.md` in the silex-dev repo. The section below is kept for the record and is not planned.

### Retired: C4 · Real quadratic indefinite-form route
- after: none
- compare: pari
- interface: internal only; as `docs/specs/real-quadratic-forms.md`
  Section 8 (new relation/unit strategy values, a new
  `maximal_real_quadratic_relation_backend.cpp`).
- algorithm: as that spec: Cohen GTM 138 Algs 5.9.2-5.9.3,
  Jacobson-Williams 2009 Alg 13.3, publish-time unit check (decisions on
  T-1260). Not redesigned here. Its eligibility is decided from the order
  (degree 2, maximal, signature (2, 0), D > 0 within the route's integer
  types; that spec, Section 8), not from the backend kind, so it covers
  `x^2-x+c` and every other monic quadratic real field by itself; it does
  not depend on C2.
- acceptance: that spec's Sections 11 and 13; the G1/G2 real quadratic
  sub-column vs `quadclassunit` (labelled "no unit") re-read after it
  merges.
- guarantees: grh as decided on T-1260; proven requests unchanged.

## 9. Questions for the user

Each is the user's under Silex `AGENTS.md` (public behavior or scope,
normalization, parent identity, proof or certification rules, failure
semantics). The spec as written follows the recommendation of each; a
different answer changes the named component before it is planned.

**A1 · Public API shape** (blocks C1). The approval question in Section 10.

**N1 · Defining polynomial of `QuadraticField::by_discriminant`** (blocks C1)
a. `x^2 - d` for every D, generator sqrt(d), the same field data as
   `by_radicand(d)` and `NumberField::quadratic(d)`.
b. PARI's `quadpoly(D)`: `x^2 - x + (1-D)/4` when D = 1 mod 4, else
   `x^2 - D/4`; generator (D + sqrt(D))/2 up to an integer shift, so the
   equation order is the maximal order.
Recommended: b, because it gives the two factories distinct uses and
matches PARI's convention for quadratic fields; `by_radicand` keeps today's
`x^2 - d`.

**N2 · Cyclotomic orders n <= 2, n = 2 mod 4, and degree 2** (blocks C1)
a. Keep n as given: Phi_n, generator zeta_n, `order()` = n, `conductor()`
   the conductor. `by_order(1)` and `by_order(2)` return defined handles
   on Q (degree 1, `conductor()` 1, `torsion_order()` 2) with `family()`
   generic. n = 3, 4, 6 give degree 2 (x^2+x+1, x^2+1, x^2-x+1): the
   field data stores both the quadratic metadata and the cyclotomic n,
   `family()` reports quadratic (quadratic routes apply), and
   `CyclotomicField::from_field` reads the stored n, so it accepts them
   (and `by_polynomial(x^2+1)` gets both, as both recognizers match). The
   Phi_n are pairwise distinct, so the recorded n is unique.
b. Normalize n = 2 mod 4 to n/2 (polynomial Phi_{n/2}), and reject n <= 2
   (`by_order` and `from_field` return undefined there); degree 2 as in a.
Recommended: a, because it never changes the user's generator and keeps
the stronger quadratic routes on degree 2.

**R1 · Imaginary quadratic form backend on grh requests** (blocks C3;
T-1266 question 1)
a. Run the form backend on grh requests under Silex's GRH bound and
   today's index-one acceptance (`exact_class_number` below |D| = 2^34,
   `belabas_friedman` above): relation sets and routes change for every
   imaginary row, so existing grh requests on imaginary quadratic fields
   can publish different class group generators and presentations (the
   invariants stay equal).
b. Keep it proven-only and only widen the polynomial gate (C2), which
   changes the published generators only for proven requests on
   `x^2-x+c` imaginary fields.
c. Both, C2 first.
Recommended: c, because the grh route is the larger lever for G1 and C2
is needed by it; C3's value check runs before any grh route code.

**P1 · Cyclotomic h^- and cyclotomic units as proof input** (blocks
nothing planned; T-1266 question 2)
a. Diagnostic only (C7 as written).
b. Also plan proven units from the index of the cyclotomic units:
   [E^+ : C^+] = h^+ for prime-power n (Washington Thm 8.2), and
   [E^+ : C^+] = 2^b h^+ with b = 2^(g-2) + 1 - g for g >= 2 primes
   dividing n (Sinnott 1978, main theorem), after a source check with
   exact hypotheses.
Recommended: a, because Washington's statement is unverified, the seeds
are not yet shown to generate Sinnott's C^+, and b is a new certification
rule.

**P2 · Labels of family routes** (blocks C2-C6)
a. A family route publishes the certification mode and completeness basis
   today's route publishes for the same request; a new label would be a
   new question.
b. Family routes get their own completeness basis values.
Recommended: a, because no family route here adds a proof step that the
existing labels do not describe.

**F1 · Failure of a family route** (blocks C2-C6)
a. An ineligible field keeps today's route (as the imaginary backend's
   guard does); a family route that fails at run time falls back to the
   generic route within the same request, so a family never adds a
   failure. The fallback discards all family-route state and the generic
   route runs from scratch, so publication stays atomic
   (`include/silex/order_unit.hpp:178`).
b. A family route failure fails the request as the generic route's
   failure does today.
Recommended: a, because it keeps every request's failure set no larger
than today's; the fallback is counted by profiling counters so it is
visible.

**S1 · Norm relations for abelian fields** (blocks nothing planned;
T-1267 and T-1268 questions)
a. Defer (Section 2.2 item 4).
b. Plan the route (about four absent components).
c. A class-group-only check (BFHP Alg 4.20/4.23).
Recommended: a, because Hecke's route is 1.0-14x slower than Hecke's
generic route and 2-95x slower than PARI, and Silex already leads on the covered large rows.

**T1 · Family of a bench row** (silex-bench, outside this spec)
a. Assign rows by Silex's recognition of the defining polynomial
   (Section 3.2), which moves cyclotomic_3_phi2 and cyclotomic_4_phi2 to
   imaginary quadratic and quartic_x4_plus_1 to cyclotomic.
b. Keep name prefixes.
Recommended: a, because the sub-columns should compare the rows the
family route actually runs on.

## 10. Approval

**T-1269 · Approve the field-family spec and its public API** (blocks C1, C2, C3, C5, C6, C7; C4 is retired)
Today Silex has one `NumberField` type with a quadratic backend only for `x^2-d` and no cyclotomic type; G3 needs family types and routes, and public API is yours: the spec adds `enum class NumberFieldFamily {generic, quadratic, cyclotomic}`, `NumberField::family()`, `QuadraticField::{by_radicand(d), by_discriminant(D), from_field(K), is_defined(), field(), radicand(out), discriminant(out), is_imaginary(), generator_in_radicand(u,v,w)}` and `CyclotomicField::{by_order(n), from_field(K), is_defined(), field(), order(), conductor(), degree(), torsion_order(), apply_automorphism(out,x,k)}`, as handles over a shared `NumberField` (no subclass, no interning), with exact-polynomial recognition (exactly Phi_n, and every monic integral quadratic) so `by_polynomial` fields take the same routes. `backend_kind()`, `NumberField::quadratic_radicand` and `Order::quadratic_conductor` keep today's values; what existing requests can see is a different published class group presentation (generators, relations; invariants equal) where C2 or C3 moves them to the form backend.
a. yes, approve it as written, with these recommendations; it merges as it is, and C1, C2, C5, C6, C7 are planned wave by wave, C3 after its value check:
   - N1 b: `QuadraticField::by_discriminant(D)` uses PARI's `quadpoly(D)` (`x^2-x+(1-D)/4` when D = 1 mod 4, else `x^2-D/4`); `by_radicand(d)` keeps `x^2-d`.
   - N2 a: `CyclotomicField::by_order(n)` keeps n as given (Phi_n); `by_order(1)`, `by_order(2)` are defined handles on Q with `family()` generic; n = 3, 4, 6 have `family()` quadratic and `from_field` still accepts them.
   - R1 c: the imaginary form backend reaches `x^2-x+c` fields on proven requests (C2), then grh requests (C3, after its value check, keeping `exact_class_number` below |D| = 2^34 and `belabas_friedman` above); those requests can publish different class group generators.
   - P1 a: the exact h^- of Q(zeta_n) is a diagnostic only (C7); no new proof input from h^- or cyclotomic units.
   - P2 a: family routes publish the certification mode and completeness basis today's route publishes for the same request.
   - F1 a: an ineligible field keeps today's route; a family route failing at run time falls back to the generic route from scratch in the same request, so no new failure.
   - S1 a: norm relations for abelian fields are deferred.
   - T1 a: silex-bench assigns rows to families by Silex's recognition of the defining polynomial, not by name prefix.
b. no, change it: the next round makes the changes you name (for example metadata accessors on `NumberField` only, with no family classes), then this is asked again.
Recommended: a, because the handles add family types without a second parent type, so every existing accessor keeps its values and recognized generic fields get the same routes; the one visible change for existing inputs is the class group presentation of the requests C2 and C3 move.
