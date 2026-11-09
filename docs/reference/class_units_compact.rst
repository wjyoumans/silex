Class Groups and Unit Groups
============================

The higher-level number-field stack exposes native C++ APIs for finite
presentations, candidate class groups, order-unit subgroups, field-level unit
helpers, proof metadata, and saturation/proof-driver workflows.  Factored
elements, compact presentations, and zeta/class-regulator product audit APIs
are documented separately in :doc:`factored_zeta`.

Class Groups
------------

``silex::FiniteAbelianGroup`` is the finite row-relation quotient used by
relation matrices and class-group publication.  It exposes Smith-normal-form
invariants, class order, invariant-generator matrices, invariant-generator
relation combinations, row reduction, invariant coordinates, and Smith
left-kernel relation-dependency rows.  It is documented here as part of the
class/unit presentation layer rather than as a separate algebra hierarchy.

The relation-kernel rows, and the combination rows behind the invariant
generators, are witnesses of a unimodular left transform.  The kernel rows form
a basis of the integer left kernel of the relation matrix, but they are not
canonical: when there are more relations than generators the transform depends
on which branch FLINT's ``fmpz_mat_hnf_transform`` takes (chosen by a
random-prime rank test).  They are stable within one object, but two objects
with equal relations may return different, equally valid, rows.  Rely only on
properties that hold for every basis.

``silex::ClassGroupContext`` owns the native class-group candidate state and
stores its ``Order`` parent handle by value.  It manages copied factor bases,
relation rows, retained
relation generators, row-module HNF state, finite quotient presentations,
class-generator representatives, ideal-class coordinates, compact invariant
power witnesses, relation-kernel unit witnesses, and proof/certification
metadata.
Simple presentation exports such as relation rows, finite presentation,
invariants, class order, and invariant-generator matrices have owned-return
convenience helpers in addition to the explicit output-buffer APIs.

``ClassGroupCandidateOptions`` is the resource-only options object for
``compute_candidate``.  It exposes hard candidate/relation ceilings and an
optional diagnostics context.  Search radii, relation-kernel targets, and
post-finite schedules are deterministic library policy rather than public
algorithm selectors.  A successful call publishes an exact presentation of
the relation lattice that was found, always with
``CertificationMode::unknown``; it does not claim that this lattice is the
full relation lattice.  Invalid input or resource exhaustion leaves the
existing context unchanged.

``ClassGroupComputeOptions`` belongs to the paired class/unit transaction.  It
exposes hard resource ceilings, bounded relation-saturation resources, the BF
zeta cutoff, requested certification, and diagnostics.  Its proof request is
not accepted by ``compute_candidate``.  Proven status is published only by
the paired transaction or by a separate explicit source-backed proof gate.

The public proof gates certify only from data that Silex computes itself.
``try_certify_class_unit_with_zeta`` and
``try_certify_class_unit_with_zeta_bf`` evaluate the analytic
class-regulator product from the zeta function, and
``try_prove_relation_saturation_with_units`` runs its own ``ell``-local test.
The analytic product is unconditional only for degree one and for the
quadratic ``L(1, chi)`` route of ``try_certify_class_unit_with_zeta``, which
takes only quadratic fields with ``|D| < 2^44``.
Otherwise it is a Belabas-Friedman value whose error bound assumes GRH, and
these two gates then succeed only when the units are already proven and the
class group already has an unconditional proof component for this presentation:
relation saturation proven at every prime dividing the candidate class number,
or an unconditional analytic check recorded earlier (degree one or the
quadratic ``L(1, chi)`` route, which a ``grh`` run on ``x^2 - d`` no longer
stores); they never use that value to mark units proven.
``try_certify_with_units`` requires proven units and never evaluates a
Belabas-Friedman ``hR``, so its ``zeta_bf_max_cutoff`` argument is ignored.
A ``proven`` request uses the analytic product only when it is
unconditional, and otherwise runs the relation-saturation proof at every
prime dividing the candidate class order itself.  On a real quadratic
field it runs that saturation proof first and evaluates the unconditional
``L(1, chi)`` product only when saturation does not decide.
Gates that would trust caller-supplied proof data, such as an analytic
class-regulator product, a saturation index bound, or an exact generator
norm, are internal to the library and not part of the installed API.  The
same holds for the unit-group hooks that install trusted generators or cached
torsion and for the prime-ideal hooks that take a supplied residue root or
norm valuation.  Before a class/unit gate marks a unit group proven, it also
checks that the group's torsion is the torsion subgroup Silex computes for
the order, so the analytic test on the free part cannot certify wrong
torsion.  The unit proofs ``OrderUnitGroup::prove_index_bound``,
``saturate_index_bounded``, ``saturate_index_bounded_adaptive`` and
``prove_local_saturated`` make the same check on their input after their
argument checks and before any work, and otherwise return ``false`` with the
output unchanged, since their ``proven`` label and their ``ell``-local
records at primes dividing the torsion order depend on it.  A ``grh`` paired
transaction makes the check too before it publishes the ``grh`` labels, since
the torsion does not depend on GRH, and fails otherwise.  Every unit group
built through the installed API carries the computed torsion, so these
checks do not change a result there.

A caller who has an ``hR`` value of their own can compare it with
``OrderUnitGroup::class_regulator_index_bound``, which does not publish
certification.  It returns the ceiling of the upper endpoint of the
quotient ``h_cand R_cand / hR``.  That quotient equals the combined
class/unit index, and the value bounds that index, only when the analytic
value is correct and factor-base generation is proven; the accessor does not
check generation, so otherwise the value bounds only the quotient.  The
accessor returns ``false`` when the quotient has an upper endpoint below
one, since no positive integer then lies in the enclosure, instead of
reporting an index.

Six low-level ideal construction shortcuts live in the noninstalled
header ``src/ideal/ideal_access_internal.hpp``
(``multiply_integral_ideal_by_two_generator``,
``multiply_integral_ideal_by_element``, ``set_known_two_generator_ideal``,
``set_known_linear_two_generator_ideal``,
``set_known_factor_two_generator_ideal``, and
``set_integral_ideal_known_hnf``).  All six accept caller-supplied
generators or HNF data without re-deriving them.
They set no certification label and are not proof gates; they are not part of
the supported API.

The ``proven`` and ``grh`` labels assume that user code defines nothing in
namespace ``silex::detail``, since they rely on the internal helpers there
being the library's own.

Paired Class/Unit Transaction
-----------------------------

``OrderUnitGroup::compute_with_class_group`` is the single paired entry point.
It accepts requested ``grh`` or ``proven`` certification, fixes its private
source-backed execution policy before relation production, and computes into
temporary class/unit objects.  It publishes both objects atomically only after
the requested class, unit, and regulator contract succeeds.  Unsupported
``unknown`` or ``heuristic`` paired requests fail without modifying either
caller output.  Standalone class-group candidate computation remains available
through ``ClassGroupContext::compute_candidate``.  Completion is qualified
only for the presentations in :doc:`../support_matrix`; other quadratic and
higher-degree routes are fail-closed best effort.

Certification Metadata
----------------------

Class-group and order-unit objects expose certification as data, not as
implicit success.  A successful compute call means the object was constructed
for the supported path; it does not by itself mean the class group or full
unit group is proven.  Callers should read the coarse mode and then inspect
the relevant proof records when they need to explain or audit the result.

``CertificationMode`` records the strength of the published result:

- ``unknown``: a candidate was constructed, but no accepted proof gate has
  certified it;
- ``heuristic``: a future heuristic path may publish this mode, but current
  proof-oriented callers should not treat it as proven;
- ``grh``: the paired class/unit transaction completed under the current GRH
  route and retained the requested public label; its semantics and coverage
  are work in progress, and it is conditional and provisional rather than an
  unconditional component proof;
- ``proven``: a source-backed proof gate has certified the published state.

Detailed proof fields use ``ProofState``:

- ``not_checked``: the proof path was not attempted for the current object;
- ``unavailable``: the proof path was attempted or requested but its
  prerequisites were not available;
- ``verified``: the corresponding proof record verified the relevant
  condition.

These enums are intentionally small and serializable.  They are suitable for
Python/Sage bindings and for proof-driver logs because they do not encode
hidden global state or depend on raw parent pointer identity.

For ``ClassGroupContext``, use ``certification_status()`` for the coarse
published mode, and inspect the specific proof metadata when deciding why a
result is or is not proven.  The current API exposes checked factor-base
generation status, relation-saturation status and records, analytic
class-regulator proof status, Belabas-Friedman zeta proof records, and the
unit/regulator proof statuses used by paired class/unit certification.
Record-shaped metadata can be read through named result structs such as
``ClassGroupFactorBaseGenerationRecord``,
``ClassGroupRelationSaturationRecord``, and
``ClassGroupZetaBfProofRecord``.  The older explicit output-parameter methods
remain available for failure-preserving callers.

The class-group proof metadata is deliberately componentized:

- factor-base generation records audit rational primes against the stored
  build/generation bounds;
- relation-saturation records audit saturation at each prime ``ell``: the
  ``ell``-local saturation checks, or, for the exact imaginary-quadratic
  ``proven`` route, one verified record for each prime dividing the exact
  class number, whose index argument proves saturation at every prime;
- unit and regulator proof statuses record the paired class/unit inputs used
  by the certification gate;
- analytic class-regulator status records whether an analytic ``hR`` check
  passed for the finite presentation, and
  ``analytic_class_regulator_certification()`` reports whether that check was
  unconditional (``proven``) or used a Belabas-Friedman ``hR`` and so assumes
  GRH (``grh``); a ``grh`` check never contributes to a ``proven`` label.
  A ``grh`` paired transaction accepted by the analytic index-one test
  records that check too, as information only: its class-group and unit
  labels stay ``grh``, and a Belabas-Friedman check also stores its BF zeta
  audit record.  A ``grh`` request takes the Belabas-Friedman ``hR`` for a
  quadratic field written as ``x^2 - d`` too, so it records a ``grh`` check
  (``analytic_class_regulator_certification()`` ``grh``, completeness basis
  ``belabas_friedman``, ``zeta_bf_proof_status()`` ``verified``) and no
  ``proven`` one.  A later ``try_certify_with_units(units, proven)`` with
  proven units first tries the relation-saturation proof, and when that does
  not decide computes ``L(1, chi)`` itself at a usable precision; a
  ``proven`` check stored by another route can still promote; the
  transaction itself never promotes.  The exact imaginary-quadratic and degree-one ``grh`` routes
  record no analytic check;
- GRH provenance reports, for each published class group, whether
  factor-base generation (``factor_base_generation_certification()``,
  ``_basis()`` and ``_certification_bound()``) and relation and unit
  completeness (``class_unit_completeness_certification()`` and
  ``_basis()``) are ``proven`` or rest on GRH, and the theorem used, so a
  ``grh`` result whose generation was verified to the proven bound is told
  apart from one whose generation was assumed under GRH;
- BF zeta audit records keep the cutoff, maximum cutoff, requested precision,
  working precision, and error bound of a Belabas-Friedman evaluation.  The
  error bound is valid under GRH, so the record is GRH-conditional evidence.
  A record stored by ``try_certify_class_unit_with_zeta_bf`` or by a
  ``zeta_bf_max_cutoff`` BF audit comes from an evaluation that selects its
  cutoff so that the error bound meets the target for the requested
  precision, and fails otherwise.  A record stored by an accepted ``grh``
  paired transaction comes from the default-route evaluation behind the
  accepting ``hR``, which does not require that target: its error bound may
  exceed it, and its cutoff may equal its maximum cutoff.

The coarse class-group mode is promoted to ``proven`` only when the relevant
source-backed gate has verified the components it needs.  For example, a
bounded relation search may produce a usable finite presentation while still
reporting ``CertificationMode::unknown`` if the proof records are
``not_checked`` or ``unavailable``.  The saturation route needs verified
factor-base generation, proven units and regulator, and a verified
``ell``-local proof for every prime dividing the candidate class order; a
single verified ``ell`` does not complete it.  A failed certification call
leaves all class-group certification metadata unchanged, including the unit
and regulator proof statuses.  See :doc:`algorithms_and_sources` for the
source anchors.

For ``OrderUnitGroup``, use ``certification_status()`` for the coarse mode and
``unit_proof_record_count()``, ``unit_proof_record()``,
``unit_proof_verified()``, ``regulator_index_bound()``,
``class_regulator_product()``, and ``class_regulator_index_bound()`` for the
metadata produced by local saturation and analytic index-bound proof paths.
Single-value queries such as torsion order and regulator have owned-return
convenience helpers.  Multi-output proof records remain explicit output
parameters and also have the named ``OrderUnitProofRecord`` convenience form.

Order-unit proof records are per-prime records.  Each
``OrderUnitProofRecord`` stores the proof prime ``ell``, the proof state, the
auxiliary-prime bound used for local evidence, the number of local primes
selected, and whether the proof/saturation pass changed the subgroup.  A
positive regulator or a full-rank supplied subgroup is not the same thing as a
proven full unit group; the certification mode and proof records are the
public source of truth.

In ``OrderUnitGroup::compute`` (``src/order_unit/compute.cpp``) the rank-zero
torsion route and the rank-one quadratic route (the continued-fraction unit
validated through ``set_units``) each build a fresh candidate, set
``CertificationMode::proven`` directly by a theorem, and do not add any proof
record, so ``unit_proof_record_count()`` is ``0`` for them.  Other routes that
prove by an argument rather than per prime (an index bound of one, the
analytic hR route) can also publish ``proven`` without a record for each
prime; records they carry describe earlier saturation passes, not the argument
that made the group proven.  An empty record list therefore does not by itself
mean that the result is not proven; read the certification mode first.

The examples ``class_unit_computation.cpp``,
``relation_kernel_order_units.cpp``, and ``supplied_order_units.cpp`` show the
expected public pattern: compute with explicit options, query group data
through domain objects, and then read certification/proof metadata explicitly.

Order Units and Saturation
--------------------------

``silex::OrderUnitGroup`` stores its ``Order`` parent handle by value together
with torsion data, compact free generators, subgroup regulator metadata,
certification status, saturation status, and unit-proof records.  It covers
proven rank-zero torsion groups, caller-supplied compact full-rank subgroups,
relation-kernel unit subgroups, bounded dependent-relation refinement, local
saturation, index-bounded saturation, proof-prime selection, local proof
publication, restartable index-bound proof, and paired class/unit transactions.

Public ``parent()`` accessors on these objects are borrowed compatibility
views of the stored handles.  They are suitable for local access, but pointer
addresses should not be used as mathematical identity tokens.

The generic positive-rank paths remain bounded and source-backed.  They do
not claim full unit-group certification unless a documented proof slice
records the required proof status.

The standalone constructors have distinct fixed contracts:

- ``compute`` publishes a proven full group only when its exact standalone
  route succeeds; the presentations qualified for 0.1.1 are listed in
  :doc:`../support_matrix`.  For an order of a real quadratic field that is
  not known to be maximal it computes the maximal order's proven units and
  then calls ``compute_from_maximal_order_units``;
- ``compute_from_maximal_order_units`` publishes the proven unit group of an
  order ``O`` from a ``proven`` unit group of the maximal order ``O_K`` of the
  same field, in any degree, as the kernel of
  ``O_K^x -> (O_K/F)^x / (O/F)^x`` with ``F`` the conductor of ``O`` (Hecke
  ``_unit_group_non_maximal``; Kluners and Pauli, Algorithm 8.1).  It refuses
  ``grh`` and ``unknown`` inputs, a non-maximal parent, and units of another
  field.  It also fails closed when a prime of ``O_K`` over ``F`` has no
  residue polynomial, which today excludes primes over an index divisor of a
  polynomial-defined field (so every non-maximal equation order of such a
  field) but not the explicit quadratic backend.  The free generators are the
  Hermite-form kernel products of the given generators and torsion generator,
  without lattice reduction;
- ``set_units`` publishes the exact full-rank subgroup generated by the
  supplied units with unknown certification;
- ``set_relation_kernel_units`` delegates rank zero to the proven ``compute``
  path; in positive rank it publishes the exact full-rank subgroup found in
  the supplied relation kernel with unknown certification;
- ``set_relation_kernel_units_bounded`` applies its fixed bounded dependent-
  relation refinement and retains the last valid subgroup if no later
  refinement verifies;
- ``set_relation_kernel_units_index_bounded`` derives one regulator index
  bound, applies the bounded refinement when available, and otherwise retains
  the initial relation-kernel subgroup;
- ``set_relation_kernel_units_index_bounded_saturated`` applies the fixed
  index-bounded construction followed by the caller-bounded saturation pass;
  if that optional pass cannot complete, it publishes the index-bounded
  subgroup with ``changed=false`` and ``stable=false``.

All input/construction failures preserve the caller's existing group.  A
successful subgroup constructor is not proof of the full unit group unless
its returned certification status explicitly says so.

Benchmark Coverage
------------------

``bench/nf_clgp/b-class_group_pipeline.cpp`` contains the class/unit benchmark
surface.  The target includes class-group candidate rows, the paired
class/unit matrix, and public random-sweep/random-boundary rows.

Private diagnostic rows and counters are not part of the native public API.
Do not add private benchmark rows unless they can be expressed through the
native diagnostics/profiling surface without expanding the public API.

Source Lineage
--------------

PARI 2.17.3 ``src/basemath/buch2.c`` is the primary source for relation
completion, analytic finishing, saturation, HNF/regulator reconstruction, and
unit-log validation.  Hecke's class-group implementation supplies selected
LLL relation-search, unit-extraction, validation, and saturation control flow.
Silex owns the native presentation, options, proof records, request validation,
and transactional publication.  See :doc:`algorithms_and_sources` for the
file-level public map; update that map whenever mathematical lineage changes.

Examples
--------

The following examples exercise this layer:

- ``examples/class_unit_computation.cpp``
- ``examples/rank_zero_order_units.cpp``
- ``examples/real_quadratic_order_units.cpp``
- ``examples/relation_kernel_order_units.cpp``
- ``examples/supplied_order_units.cpp``

See :doc:`factored_zeta` for compact/factored examples and zeta/BF audit
examples used by the proof-driver layer.
