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
