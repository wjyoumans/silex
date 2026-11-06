---
status: draft
---
# Specialized field families

Status: design, not implemented. Nothing public is built before the user
approves this spec. Base: Silex `38757bf4`; every `file:line` below refers
to that commit unless it names an upstream system.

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
  (task T-1292, under review); this spec cites it as component C4 and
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
