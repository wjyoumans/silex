Unreleased
==========

This page was built for Silex |silex-release| on the |docs-channel|
documentation channel.

It records user-visible changes since the development workflow moved to task
branches; earlier post-0.1.1 changes are not yet listed here.  Listed entries
are available on the ``dev`` channel and become the next release's notes when
that release is prepared.

Added
-----

- ``NumberField::family()`` reports ``NumberFieldFamily`` (``generic``,
  ``quadratic`` or ``cyclotomic``), and the new typed handles
  ``QuadraticField`` (``by_radicand``, ``by_discriminant``, ``from_field``;
  radicand, discriminant and generator accessors) and ``CyclotomicField``
  (``by_order``, ``from_field``; order, conductor, degree, torsion order and
  ``apply_automorphism``) expose that metadata.  Every field constructor
  records the family from the defining polynomial, so ``by_polynomial`` now
  also runs the cyclotomic-polynomial test and, for quadratic polynomials,
  factors the discriminant.  ``backend_kind()``, ``quadratic_radicand`` and
  ``Order::quadratic_conductor`` keep their meaning.  See
  :doc:`../reference/quadratic_fields` and
  :doc:`../reference/cyclotomic_fields`.

- ``OrderUnitGroup::compute_from_maximal_order_units(order,
  maximal_order_units)`` publishes the ``proven`` unit group of an order from
  a ``proven`` unit group of the maximal order of the same field, in any
  degree, as the kernel of ``O_K^x -> (O_K/F)^x / (O/F)^x`` with ``F`` the
  conductor (Hecke ``_unit_group_non_maximal``).  ``grh`` or ``unknown``
  inputs, a non-maximal parent, and units of another field are refused
  without changing the output.  ``OrderUnitGroup::compute`` now uses it for
  non-maximal orders of real quadratic fields, which it previously refused.
  Orders whose conductor lies over an index divisor of a polynomial-defined
  field, including every non-maximal equation order of such a field, still
  fail closed: the residue unit groups need a residue polynomial at each
  prime over the conductor.  See :doc:`../reference/class_units_compact`.

- ``compute_sunit_groups`` accepts ``grh`` class-group and ordinary-unit
  inputs.  The new option ``SUnitComputeOptions::requested_certification``
  (default ``proven``) states the accepted label: a ``proven`` request fails
  at ``SUnitComputeStage::input_validation`` for any ``grh`` input, a ``grh``
  request accepts ``grh`` or ``proven`` inputs, and any other request fails at
  ``input_validation``.  ``SClassGroup::certification_status()`` is the class
  label; ``SUnitGroup::certification_status()`` is the weaker of the class and
  unit labels; ``proven`` inputs give ``proven`` outputs.  ``proof_status()``
  and ``regulator_proof_status()`` are ``verified`` for every published group
  and mean exact verification relative to the inputs, not an unconditional
  result; the ``grh`` label is in ``certification_status()``.  With a ``grh``
  class group, ``SUnitGroup::preimage`` returns ``unknown`` (``success``
  false, stage ``valuation_solve``) where a ``proven`` class group gives
  ``not_sunit``; a residual that is not a unit stays ``not_sunit``, and
  ``grh`` ordinary units are accepted in the residual step.
  ``silex-class-unit-instance --compute-sunit`` now follows ``--mode``, so
  ``grh`` rows publish ``grh`` S-groups.  Default requests are unchanged.  See
  :doc:`../reference/sunit_groups`.

- ``ClassGroupContext`` reports where GRH entered a class/unit result:
  ``factor_base_generation_certification()``,
  ``factor_base_generation_basis()`` and
  ``factor_base_generation_certification_bound()`` say whether factor-base
  generation is ``proven`` (the proven generation bound) or ``grh`` (the
  Belabas-Diaz y Diaz-Friedman or Bach bound, whichever was used), and
  ``class_unit_completeness_certification()`` and
  ``class_unit_completeness_basis()`` say whether relation and unit
  completeness is ``proven`` (exact class number, unconditional
  ``L(1, chi)``, or a ``proven`` certification) or ``grh``
  (Belabas-Friedman ``hR``).  New enums ``ClassGroupGenerationBasis`` and
  ``ClassUnitCompletenessBasis`` name the theorems.  Labels are unchanged.
  ``silex-class-unit-instance`` adds the five values to its ``class_group``
  JSON object.  See "Class groups and order units" in
  :doc:`../reference/algorithms_and_sources`.
- ``silex-class-unit-instance`` adds ``generation_different_route`` to its
  ``class_group`` JSON object.  It names how the class of the different is
  handled for the ``zimmert_twin_class`` generation basis,
  ``kor1_generation`` (the spelling of the detail log: no hypothesis on the
  different is needed), and is null for every other basis.  Additive; the
  format is unchanged.
- ``silex-class-unit-instance`` adds ``zeta_bf_proof_record`` to its
  ``class_group`` JSON object: the ``cutoff``, ``max_cutoff``,
  ``requested_precision``, ``work_precision`` and ``error_bound`` of
  ``zeta_bf_proof_record()``, or null when no record is stored.  Additive;
  the format is unchanged.
- ``silex-class-unit-instance`` raises its default ``max_candidates`` for
  degree 3 and up from 5000 to ``max(5000, n^2 + 64)``, so degrees above 70
  are no longer stopped before the small-LLL phase finishes its ``n^2``
  candidates.  The slack of 64 is headroom after that phase for the later
  phases; it was chosen, not measured.  ``--max-candidates`` still overrides;
  smaller degrees are unchanged.
- ``silex-class-unit-instance`` reports ``failure_reason``
  ``factor_base_honesty_unwitnessed`` (``failure_stage`` ``total``) when a
  class/unit computation fails because the last candidate attempt stopped at
  a required prime that the factor-base honesty witness search could not
  witness at its final caps, with no factor-base restart left.  It reports
  ``factor_base_size_limit_exceeded`` when the factor base would exceed the
  size limit described below.  Other computation failures still report
  ``class_unit_computation_failed``, and
  results, labels and successful runs are unchanged.  A new top-level JSON
  field ``failure_detail`` holds structured detail about a failure, with keys
  that depend on ``failure_reason``.  For ``class_unit_computation_failed``
  it holds ``cause``, free text naming the last unit-group validation
  outcome reached (null when validation never ran).  For
  ``relation_search_budget_exhausted`` it holds ``cap`` (below).  It is null
  except for those reasons and ``factor_base_honesty_unwitnessed``, where it
  names the unwitnessed prime (``p``, a decimal string, and
  ``residue_degree``), the witness search route (``search``, ``lattice`` or
  ``t2``), the stage of its last search
  (``stage`` and ``max_stage``), and that stage's caps: ``radius``,
  ``twists`` and ``random_tries`` on the lattice route, or
  ``random_tries``, ``factor_attempts`` and ``element_steps`` on the T2
  route.  See "Class groups and order units" in
  :doc:`../reference/algorithms_and_sources`.
- ``silex-class-unit-instance`` reports the new ``failure_reason``
  ``relation_search_budget_exhausted`` (``failure_stage`` ``total``) when a
  ``grh`` class/unit computation fails because a search cap stopped its LLL
  relation search: the candidate cap (``--max-candidates``, option
  ``ClassGroupComputeOptions::max_candidates``) was spent, or the relation cap
  (``--max-relations``, option ``max_relations``) was reached, before the
  search found the relations it needed.  The tool's default caps for
  degree 3 and higher count too, so a ``grh`` run that exhausts them with no
  flag set also reports the new reason.  Such runs previously reported
  ``class_unit_computation_failed``.  Its ``failure_detail`` holds ``cap``,
  the option name of the cap that stopped the search (``max_candidates`` or
  ``max_relations``), preceded by the same ``cause`` key as for
  ``class_unit_computation_failed`` when a unit-group validation ran.
  ``proven`` runs report the same reason and detail when they fail after a
  cap was reached by one of their relation searches (even one that reached
  its goal) or after the relation cap alone refused a larger relation-kernel
  target; the detail keeps the final ``cause`` next to the cap, so a later
  failure with another cause stays visible.  For example
  ``x^3 - 6x^2 - 9x - 1`` with ``--max-relations 12`` now reports
  ``relation_search_budget_exhausted`` with ``cause`` and ``cap``
  ``max_relations``, and with ``--max-relations 1`` only ``cap``.  The tool's
  default caps count for ``proven`` runs as well.  Only failing runs
  change; successful runs, results and labels are unchanged.  See "Class
  groups and order units" in :doc:`../reference/algorithms_and_sources`.

- A ``proven`` request for a maximal imaginary quadratic order whose base up
  to the generation bound would exceed the factor-base size limit of 2^14
  generators no longer fails with ``factor_base_size_limit_exceeded`` (for
  example ``x^2 + 1000000000039``, ``h = 1113261``).  It keeps its compact
  base and is certified by a structure certificate, checked in exact reduced
  form arithmetic against the exact class number; the result is ``proven``
  with ``ClassGroupContext::factor_base_generation_basis()`` equal to the new
  value ``ClassGroupGenerationBasis::structure_certificate`` (printed as
  ``structure_certificate`` by ``silex-class-unit-instance``), and no
  generation bound is published
  (``factor_base_generation_certification_bound`` returns false).  On this
  route the published relations are the staged relation rows with exact
  witnesses.  When the certificate fails, or the relation index is below
  ``h``, the run fails closed with the generic reason
  ``class_unit_computation_failed``, with no fallback.  Results on other
  routes are unchanged; the refusal reason
  remains for other fields.  See
  :doc:`../reference/algorithms_and_sources`.

Changed
-------

- The cached equation-order index ``[O_K : Z[theta]]`` of a maximal order
  whose field has a monic integral defining polynomial ``f`` is now the exact
  square root of ``disc(f) / disc(O_K)`` (Cohen, GTM 138, Proposition 4.4.4)
  instead of an index computed against a freshly built equation order.  The
  Belabas-Friedman residue-degree context, prime decomposition and relation
  factoring read this value.  When the quotient is not an exact positive
  square, or the order is not known to be maximal, the basis comparison is
  used as before, and debug builds assert that both routes agree.  The
  value is unchanged: on every row of the class/unit corpus that reaches it
  (83 ``grh`` and ``proven`` runs), both routes give the same index.  All 171
  ``proven`` and 176 ``grh`` corpus rows that finish on both builds are
  identical with timing keys removed; six large cyclotomic ``proven`` rows
  and ``cyclotomic_real_163_deg81`` in ``grh`` time out at 300 s on both
  builds and were not compared.  Whole-run callgrind ``Ir``
  (``profile-release``, ``silex-class-unit-instance --repeat-until-ms 1``)
  falls on every measured row, from -0.002% to -0.88%;
  ``quartic_disc35019_proven`` ``grh`` drops 0.41M (-0.66%), 0.10M of it
  in each warm repeat, and ``multiquadratic_m23_m31_m47`` ``proven`` was not
  measured.  ``Ir`` only; no wall-clock claim.

- Class-group relation search on orders other than the equation order no
  longer converts every candidate to a field element before the norm
  prefilter.  The scalar check that came first now reads the candidate's
  coordinates: an element with coordinates ``a`` in the order basis is
  rational exactly when ``a`` is a rational multiple of the coordinates of
  1, the rule the factor-base honesty witness prefilter already uses.  The
  element is built only for candidates the prefilter accepts.  Scalar and
  prefilter decisions are unchanged.  On ``cyclotomic_33_phi20_reduced``
  (``proven``) the candidate, prefilter-reject and relation counts are
  unchanged, and conversions fall from 15,962 to 144.  ``proven`` and
  ``grh`` outputs are identical, with timing keys removed, on the 347
  class/unit corpus runs that finish within 120 s on both builds.  Seven runs
  time out on both builds and were not compared: ``proven`` and ``grh`` on
  ``cyclotomic_real_163_deg81``, and ``proven`` on
  ``cyclotomic_51_phi32``, ``cyclotomic_64_phi32``,
  ``cyclotomic_37_phi36``, ``cyclotomic_41_phi40`` and
  ``cyclotomic_real_136_deg32``.  Whole-run callgrind instruction counts
  (``silex-class-unit-instance --mode proven``, ``profile-release``
  preset) fall from 21.34G to 16.77G (-21.4%) on
  ``cyclotomic_33_phi20_reduced``.  Over 170 ``proven`` rows, the next
  largest falls are ``multiquadratic_m1_m3_p5`` (-5.0%) and
  ``cyclotomic_21_phi12_reduced`` (-4.3%).  No row rises by more than
  0.04%.  Instruction counts only; no wall-time claim.

- In the ``proven`` factor-base honesty witness search, the Arb T2 setup of a
  witness ideal now accepts a reduced basis only when the double
  Gram-Schmidt pivots of its Gram matrix reproduce the exact
  ``d = |disc| N(I)^2`` within ``2^-20`` in ``log2 d``.  The double-row
  route already applied this test to its own data.  A basis that fails it is
  reduced again from the next finer rounding scale.  On a badly conditioned
  maximal-order basis, a coarse rounding gave bases that met the loose LLL
  bounds but were far from reduced, so the stage-0 enumeration ran out of
  attempts and the search fell back to random twists.  Relation search is
  unchanged.  Every witness is still verified exactly, and certification is
  unchanged.  All 184 rows of the ``proven`` class/unit corpus that finish on
  both builds are identical with timing keys removed.  Six large cyclotomic
  rows time out at 300 s on both builds and were not compared.  Whole-run
  ``instructions:u`` (``silex-class-unit-instance --mode proven``,
  ``profile-release`` preset) falls from 203.77G to 21.60G (-89.4%) on
  ``cyclotomic_33_phi20_reduced``.  Every other row changes by at most
  0.04% in either direction.  ``grh`` outputs and instruction counts of
  ``cyclotomic_33_phi20_reduced`` and ``cyclotomic_33_phi20`` are
  unchanged.  Instruction counts only; no wall-time claim.

- The proven HNF unit route now builds the units once, from the zeta
  product, instead of first building them against the analytic-finish
  estimate and rebuilding after that build was rejected.  Outputs are
  unchanged: all 184 rows of the ``proven`` class/unit corpus that finish on
  both builds are identical with timing keys removed (six large cyclotomic
  rows time out on both builds and were not compared), and certification is
  unchanged.  Warm per-repeat callgrind ``Ir``
  (``silex-class-unit-instance --mode proven``, ``profile-release``
  preset) falls from 12.12M to 10.98M (-9.4%) on ``simplest_cubic_a12`` and
  from 7.99M to 7.14M (-10.6%) on ``simplest_cubic_a1``; rows that do not
  take the route are unchanged.  The event
  ``unit_group.hnf_units.route_product_index_gt_one`` is removed.  ``Ir``
  only; no wall-time claim.

- At full rank, the class-relation unit search now leaves its batch loop
  when a batch ends with ``not_larger`` at ``not_larger_bound``, even while
  relations remain unused.  This is the loop exit of Hecke
  ``_unit_group_find_units`` (``FindUnits.jl:129``).  Silex previously drew
  further batches until every relation had been used.  The caller validates
  the full-rank units and refills relations as before, and a later
  extraction, if one runs, draws from the unused relations.  This applies to the
  batch loop of ``set_class_relation_units`` only.  That loop below full rank
  and the full-rank improvement loop are unchanged: they still run until
  every relation is used, which departs from Hecke.
  Certification checks are unchanged.

  Outputs are identical to baseline commit ``a40b581b`` on every row of the
  ``grh`` and ``proven`` class/unit corpora, with timing keys removed from
  the JSON (rows that time out on both builds were not compared).  Measured
  by callgrind ``Ir`` of the last warm class and unit transaction
  (``silex-class-unit-instance --mode grh --repeat-until-ms 1``,
  ``profile-release`` preset), ``x^4 - 3`` falls from 11.74M to 8.35M
  (-28.9%).  The other measured rows are unchanged.  ``Ir`` only; no
  wall-time claim.

- After a refill that leaves the class order unchanged, the full-rank
  ``grh`` unit extraction now reads the kernel units of only the relations
  no batch has read, when every such relation lies in the lattice of the
  relations already read; it stops if none changes the units and otherwise
  runs the batch loop as before.  Other cases take the previous path.  This
  departs from Hecke, which reruns the whole search (see
  :doc:`../reference/algorithms_and_sources`).  On four rows of the ``grh``
  class/unit corpora the returned unit generators differ from before and are
  equally valid: the class group, labels and relation counts are equal and
  the regulator enclosures overlap (regulator decimal equal to 30 digits)
  (``x^10 - x - 1``, ``x^4 - x - 1``, ``x^5 - x - 1`` and ``random_d7_h4_s52``).  The
  other 185 compared rows are identical with timing keys removed, and one
  row (``cyclotomic_real_163_deg81``) times out on both builds.  Warm
  per-repeat callgrind ``Ir`` (``profile-release``, ``silex-class-unit-instance
  --mode grh``): ``t1`` falls from 21.89M to 18.00M (-17.8%); ``x^4 - 3``,
  ``x^4 - 7`` and ``simplest_cubic_a1`` are unchanged; the other eight rows
  that take the route fall 2% to 12%.  ``Ir`` only; no wall-time claim.

- The real quadratic form route of a ``grh`` class and unit request now
  computes the powers 1..15 of each sub-factor-base form on first use
  instead of all of them in route setup.  Each power comes from the same
  chain (P^(j+1) = P^j * P, reduced), so the values are unchanged and only
  powers no walk uses are skipped.  Outputs are identical on every real
  quadratic row of the ``grh`` and ``proven`` corpora (JSON compared after
  removing timing keys).  Against baseline commit ``82f9a3ac``, warm
  per-repeat callgrind ``Ir`` of the class and unit transaction
  (``silex-class-unit-instance --mode grh``, ``benchmarks`` preset) falls
  from 7.35M to 7.13M (-3.0%) on ``x^2 - 10007`` and from 8.60M to 8.46M
  (-1.6%) on ``x^2 - 31333``; most powers are still used by the walks.
  ``Ir`` only; no wall-time claim.

- A ``grh`` class and unit transaction on a maximal real quadratic order
  whose factor base has too few split primes for the binary-form route (for
  example discriminants 5 and 210) now takes the LLL relation route
  directly, instead of entering the form route, declining, and rebuilding
  the base.  The choice is made from the discriminant and the first
  attempt's bound by the same split-prime count the route's own decline
  used, so published results are identical (outputs compared on 12 rows
  against the base commit).  Callgrind ``Ir`` per warm class and unit
  transaction (``silex-class-unit-instance --mode grh``,
  ``profile-release``) falls from 3,434,140 to 3,071,654 (-10.6%) on
  ``x^2 - 5`` and from 5,646,507 to 5,242,687 (-7.1%) on ``x^2 - 210``.
  ``Ir`` only; no wall-time claim.

- ``PrimeIdeal::valuation`` of an ideal with no stored principal generator
  now reads the powers P^2, P^3, ... from the prime's power cache, which the
  element valuation already uses, instead of rebuilding them with
  ``Ideal::multiply`` on every call.  The cache holds the same HNF ideals
  (P^2 = P*P, P^k = P^(k-1)*P) and the containment tests and their bound are
  unchanged, so valuations are identical.  A power that cannot be built now
  makes the call return ``false``, as the element valuation does, instead
  of ending the scan at the count reached so far.  Outputs are identical on
  the rows measured.  Against baseline commit ``a33abea3``, callgrind
  ``Ir`` per class and unit transaction (``silex-class-unit-instance --mode
  grh``, ``profile-release``) on the real quadratic field of discriminant
  31333, where the relation check takes the fractional-ideal valuation
  route, falls from 13.75M to 10.17M (-26.0%) for one transaction and from
  12.35M to 8.76M (-29.0%) warm; the other rows measured (discriminants
  4 * 10007, 100000005 and 1000000000009, ``simplest_cubic_a12``,
  ``pure_x4_minus_3``, and the ``proven`` routes on 31333 and
  1000000000009) change by +0.023% or less.  ``Ir`` only; no wall-time
  claim.

- A ``proven`` ``ClassGroupContext::try_certify_with_units`` request on a
  real quadratic order now tries the relation-saturation proof at every
  prime dividing the candidate class number first, as PARI's ``bnfcertify``
  certifies the class group, and runs the unconditional ``L(1, chi)``
  index-one test only when saturation does not decide.  Before, the
  ``L(1, chi)`` test came first and saturation was the fallback.  Class
  numbers, invariants, unit rank, regulators and labels are unchanged on
  the ``proven`` corpus (185 rows; JSON outputs compared after removing
  timing keys).  The proof record of a field that saturation now decides
  changes: ``analytic_class_regulator_status()`` reads ``not_checked`` (was
  ``verified``) and ``analytic_class_regulator_certification()`` reads
  ``unknown`` (was ``proven``), since no analytic check runs;
  ``relation_saturation_status()`` stays ``verified``, now with one verified
  ``relation_saturation_record()`` per prime dividing ``h`` instead of none.
  On the corpus this applies to ``x^2 - 210`` and ``x^2 - 31333``; fields
  with ``h = 1`` were already certified before either test.  A later
  promotion of a ``grh`` real quadratic class group through this call keeps
  the ``grh`` analytic check that run recorded when saturation decides.
  Warm per-repeat callgrind ``Ir`` of the ``proven`` class and unit
  transaction falls by 63.8% on
  ``x^2 - 31333`` (36.68M to 13.27M) and 60.6% on ``x^2 - 210`` (12.72M to
  5.01M); ``x^2 - 5``, ``x^2 - 10007`` and ``x^2 - 100003`` change by at
  most 0.05%.  ``Ir`` only; no wall-time claim.
- On a quadratic order, the saturation proof that ends a ``proven``
  ``ClassGroupContext::try_certify_with_units`` request scans auxiliary
  primes up to 2048 instead of 31.  Class and unit validation reaches that
  call on a real quadratic ``x^2 - x - N`` before the Belabas-Friedman
  index-one selection;
  with the old bound the scan never reached the auxiliary primes that decide
  these fields (107 to 1061 on the ``proven`` rows), so validation went on to
  a Belabas-Friedman evaluation and repeated the saturation scan with no
  bound.  The proof now usually completes in the first call, with the same
  auxiliary primes and the same proof record (state, rank, target rank,
  column count).  The bound is a cutoff, not a proof parameter: a scan that
  reaches it fails, leaves the state unchanged, and validation continues
  exactly as before, so an unsaturated candidate still fails in finite time.
  Other degrees keep the bound 31.  The JSON outputs and saturation records
  of the 179 ``proven`` corpus rows are identical after removing timing keys.
  Warm per-repeat callgrind ``Ir`` of the ``proven`` class and unit
  transaction falls by 28.4% on ``real_quadratic_d100000001`` (115.01M to
  82.38M), 22.0% on ``real_quadratic_d100000005`` (148.29M to 115.65M) and
  5.4% on ``real_quadratic_d10000000005`` (606.48M to 574.02M); the
  ``x^2 - 31333`` control is unchanged.  A direct call on a quadratic
  candidate that is unsaturated now scans up to 2048 before it fails.
  ``Ir`` only; no wall-time claim.
- The relation-completion prepass of a ``proven`` class/unit computation on
  a Galois field of degree 4 switches, after four failed analytic finish
  checks, to the Galois-orbit search of PARI's ``Buchall_param``: its
  ``small_norm`` and random ideal lists keep one prime per Galois orbit
  (``trim_list``), every stored relation brings its Galois images
  (``add_rel``), a ``small_norm`` or random-product candidate is divided by its rational
  content before it is factored (``Fincke_Pohst_ideal``).  Silex also
  starts the ``small_norm`` schedule again at the switch; PARI does not.  The field automorphisms are found
  only then.  Class group, invariants, unit rank, regulator, certification
  and generation labels are unchanged on the 179 proven corpus rows; only
  ``simplest_quartic_t10`` and ``simplest_quartic_t6`` reach the switch, and
  they publish other relation sets (``t10``: 26 relations instead of 88).
  Warm callgrind ``Ir`` per transaction: ``simplest_quartic_t10`` -71.7%,
  ``simplest_quartic_t6`` -2.7%; the other 13 degree-4 Galois rows and the
  simplest cubics ``a1``, ``a4``, ``a10``, ``a12`` move by at most 0.1%.  No
  wall-time claim.

- ``ResidueFieldElement::quotient_log_mod_prime`` with ``ell = 2`` on a
  degree-one residue field returns the Legendre symbol of the residue (0 for
  a square, 1 otherwise, by Euler's criterion) without searching for a
  multiplicative generator; the value is the same as before.  The
  ``proven`` relation saturation proof uses it for its ``ell = 2`` columns,
  and for ``ell > 2`` takes each column from one ``ResidueFieldQuotientLog``
  per prime instead of a generator search per entry.  Those column values can
  differ from before by one unit mod ``ell`` per prime, which leaves every
  rank mod ``ell`` unchanged, so the same primes are walked and the same public
  saturation record (``ell`` and status) is published; the rank, target rank
  and column count are kept in a private record and are unchanged too.  The JSON
  outputs of the 179 ``proven`` corpus rows are identical after removing
  timing keys, in single and warm runs.  Warm per-repeat callgrind ``Ir`` of
  the ``proven`` class and unit transaction falls by 15.8% on
  ``random_d3_h16_s48_proven`` (20.10M to 16.92M), 16.0% on
  ``random_d3_h16_s42_proven`` (22.02M to 18.49M), 6.6% on
  ``cubic_disc1080004_proven`` (35.97M to 33.59M), 12.9% on
  ``pure_x4_minus_7`` (18.83M to 16.41M) and 3.3% on the ``ell = 3`` row
  ``pure_x3_minus_7`` (7.41M to 7.17M).  ``Ir`` only; no wall-time claim.

- The roots-of-unity search tests whether ``-1`` and ``-3`` are squares (for
  ``zeta_4`` and ``zeta_3``) with the Hensel lift alone first, without the
  Silex pre-lift residue disproof, and calls ``Element::is_square`` when the
  lift does not decide.  The disproof never fires on a square and the lift
  after it is the same, so a root that exists is the same exactly verified
  root.  Roots of unity (order and generator) are identical on the 170
  corpus fields compared, and the JSON outputs of 15 ``grh`` and ``proven``
  rows are identical after removing timing keys.  Warm per-repeat callgrind
  ``Ir`` of the ``grh`` class and unit transaction falls by 8.8% on
  ``multiquadratic_m1_m3_p5`` (69.32M to 63.23M), 7.9% on
  ``lmfdb_8_0_64000000_3`` (69.34M to 63.84M) and 5.7% on
  ``multiquadratic_m3_m5_m7`` (83.88M to 79.08M); in ``proven`` mode the
  same rows fall by 2.8%, 4.1% and 1.3%.  Rows that do not test these
  squares are unchanged.  A field where the tested root is absent, where the
  search fails closed as before, pays for one failed lift more: about 1M to
  2.3M ``Ir`` on biquadratic quartics, and about 30M (69.1M to 99.2M for the
  whole process) on the degree-8 field whose good-prime bound stalls at 30.
  ``Ir`` only; no wall-time claim.

- The ``grh`` and ``proven`` zeta stage now computes the residue degrees of
  primes of an equation order in word-size types for degrees 5 to 8, as it
  already did for degree 4, instead of building arbitrary-precision residue
  objects.  Outputs are unchanged.  Measured as warm callgrind instructions
  per transaction on the degree 5 to 8 class-unit rows against commit
  43cc201e, which predates later changes to main: ``grh`` rows (46)
  1573.2M to 1511.7M (-3.9%), ``proven`` rows (45) 4519.9M to 4197.6M (-7.1%), with identical results on every row.  The
  degree-4 rows are 0.01% higher in instructions (+1k per repeat), which is
  code layout and inlining noise in the shared residue-degree function and
  is accepted.  No wall-time claim is made.

- The ``grh`` relation search now adds Galois images of relations on fields
  of degree 9 and up whose automorphisms come from the automorphism finder,
  when the factor base is complete.  Silex rules, not taken from a source:
  when none of the 15 order-bound primes has a root, the finder takes the
  first of the next 8n unramified primes that has one (these primes do not
  change the bound), and the degree floor 9 and the complete-factor-base
  condition were chosen from measurements.  On ``q10_c11_deg10`` the
  callgrind ``Ir`` of the ``grh`` class and unit transaction falls from
  528,448,426 to 389,603,710 (-26.3%).  Rows without a finder-found
  automorphism, and rows with automorphisms under the floor or without a
  complete base, change by +0.001% to +0.018% in the transaction.  Outputs
  are identical on the 184 compared ``grh`` rows (class groups, labels, unit
  ranks and regulator values) except that ``q10_c11_deg10`` changes only its
  relation bookkeeping (relation count, kernel units, random products,
  skipped dependent relations) and ``regulator_radius``;
  ``cyclotomic_real_163_deg81`` timed out at 180 s on both builds and is not
  compared.  The lifting-prime search lives in the automorphism finder shared with the
  small-field early stall and retry, so it also applies there at degrees 4 to
  8: a field with automorphisms and no root at any of the 15 primes can now
  take that route.  No corpus row changes; published values stay equally
  valid, but the generators and relations may differ on such fields.
  ``Ir`` only; no wall-time claim.

- The ``grh`` relation candidates of an order that is not the equation order
  are screened by a coordinate norm prefilter before the exact norm, as
  already done for equation orders.  Outputs are unchanged: the JSON of 44
  benchmark rows is identical after removing timing keys.  The callgrind
  ``Ir`` of the LLL relation route on ``simplest_cubic_a12`` falls from
  7,595,334 to 6,366,050 per run (-1.229M, steady state; first run 7,683,431
  to 6,447,733); whole-process ``Ir`` of the other rows with a non-equation
  maximal order falls by 0.3% to 3.8%.  Equation-order rows change by about
  +0.1% in the route (about 4k ``Ir`` per run).  ``Ir`` only; no wall-time
  claim.

- The ``proven`` HNF unit witnesses reuse the analytic finish's kernel rows
  when a finish kernel was taken at the same relation count, as at the end of
  the relation search, instead of a second reduction of ``[c*A | I_n]``.  Both
  are accepted on the same exact kernel checks and the cached extension has a
  unimodular identity part, so they are bases of the same kernel lattice and
  the unit generators are equally valid generators of the same unit group.
  On the ``proven`` corpus (179 rows compared; the six large cyclotomic rows
  ``cyclotomic_37_phi36``, ``cyclotomic_41_phi40``, ``cyclotomic_51_phi32``,
  ``cyclotomic_64_phi32``, ``cyclotomic_real_136_deg32`` and
  ``cyclotomic_real_163_deg81`` timed out at 180 s on both builds and are not
  covered by these comparisons or instruction counts) class groups, labels,
  failure outcomes and the local primes of the unit and saturation proofs are
  unchanged and every regulator ball overlaps the previous one.  The
  published unit generators change on 10 rows: ``cyclotomic_19_phi18``,
  ``cyclotomic_23_phi22``, ``cyclotomic_real_41_deg20``, ``pure_x10_plus_5``,
  ``pure_x7_minus_2``, ``random_d6_h4_s11_proven``,
  ``random_d7_h4_s55_proven``, ``random_d9_h2_s8_proven``,
  ``random_d9_h4_s8_proven`` and ``simplest_quartic_t10``; on
  ``cyclotomic_19_phi18``, ``cyclotomic_real_41_deg20`` and
  ``simplest_quartic_t10`` ``unit_group.regulator_radius`` changes too (by
  at most 5%).  Callgrind instruction counts: ``simplest_quartic_t10``
  16.7% fewer (557M to 464M), ``cyclotomic_real_41_deg20`` 10.4% fewer,
  ``pure_x6_minus_2`` 5.9% fewer, and no checked row more (19 rows sampled).  See "Class
  groups and order units" in :doc:`../reference/algorithms_and_sources`.

- The proven unit-index scan of ``OrderUnitGroup`` on maximal orders of unit
  rank at least one now also bounds the index with a regulator lower bound
  from the minimum of the trace form ``T2`` over the non-torsion units
  (``REG-t2min-regulator-bound``), and takes the smaller index bound.  The
  scan therefore ends at a smaller prime ``ell`` and examines fewer
  auxiliary primes.  Results that were ``proven`` stay ``proven``.  One label
  changes: on a maximal order where the earlier scan ended ``unavailable``
  at an ``ell`` above the new index bound (for example at its resource guard
  of at most ``2^16`` rational primes per scan, at the end of the prime
  range, or on a pass that did not verify), the result is now ``proven``.
  Non-maximal
  orders are unchanged.  When the regulator index bound is at most ``256``,
  the new bound is evaluated only if the scan to that index bound would end
  ``unavailable``, with the same status, certification and group as above;
  such scans list proof records for every prime checked, up to the
  regulator index bound or to the guard stop, as they did before the new
  bound was added, so
  ``unit_proof_record_count`` on these rows is larger than with the new bound
  evaluated unconditionally (for example 33 instead of 3 for
  ``quartic_disc223479_proven``).  Callgrind instruction counts per warm
  repeat: ``quartic_disc223479_proven`` and ``pure_x4_minus_7`` return to
  their counts before the new bound.  Otherwise, when the index bound at the
  largest radius of the ``T2`` enumeration is at most ``256``, the
  enumeration is cut at one of two evaluation points: the index bound is
  evaluated at the first radius whose pass has reached ``32`` lattice points
  and enumeration steps per prime up to the index bound at the largest
  radius, and once more at the first pass that reaches that multiple for the
  index bound just evaluated; the cut is given up when an evaluated index
  bound is above ``256``.  The scan runs to the index bound of the cut, and
  the full enumeration runs only when a pass would end the scan
  ``unavailable``, with more proof records.  The computed index bound is not
  claimed monotone in the enumeration radius, so when the index bound of the
  cut is below the one of the full enumeration, a scan that ends verified may
  report ``proven`` where the full evaluation would have ended
  ``unavailable``; the result is certified by the radius of the cut.  Callgrind instruction counts per
  proven run: ``pure_x6_plus_5`` 430M to 84M and ``random_d6_h8_s64_proven`` 370M
  to 158M (89M and 203M before the new bound).  See
  :doc:`../reference/algorithms_and_sources`.

- ``grh`` class and unit requests on imaginary quadratic fields (maximal
  orders) now use the imaginary quadratic form relation search, with the
  factor-base bound of the ``grh`` policy, instead of the LLL relation
  search.  The class group invariants, the unit rank and the class/unit
  labels are unchanged, and the completeness basis is still
  ``exact_class_number`` below ``|D| = 2^34`` and ``belabas_friedman`` from
  there on.  On small discriminants the generation basis can now report
  unconditional generation (for example ``x^2 + 185`` reads
  ``minkowski_type`` and ``proven`` instead of ``bdf`` and ``grh``), because
  the form base reaches the unconditional bound; the class/unit labels stay
  ``grh``.  The factor base, the relation set and with them the published
  class group generators and presentation can differ from earlier releases.
  If the form route fails, the request is rerun once on the earlier ``grh``
  route.  ``proven`` requests are unchanged.

- A ``grh`` transaction that can take the small-field Galois-image retry
  now runs that retry at once, without the first small-field attempt, when
  the field has automorphisms but is not normal.  Normality is ruled out
  by the order bound on the automorphism group over the first three of the
  primes the automorphism search tests, which can only decline more often
  than the full bound and never fires on a normal field.  Outputs are
  identical on the 57 ``grh`` rows of degree four to six, relation counts
  included, and only ``pure_x4_minus_7`` takes the direct retry: its
  discarded first attempt is gone, and the warm transaction falls from
  32.70M to 17.54M callgrind instructions.  The check costs every other
  row that can take the retry 0.04M to 0.07M instructions (0.09% to 0.91%);
  ``pure_x4_minus_5``, which has automorphisms but publishes from its first
  attempt, is among them (+0.04M, +0.32%): the three-prime bound does not
  rule out normality there, and the full bound would have sent it through
  the retry at +1.09M (+8.1%).  ``Ir`` only; no wall-time claim.  A field
  whose first attempt would have published now pays for the retry and, if
  that does not publish, the minimum-size fallback, with the consequences
  described for the early stall below.

- The ``grh`` small-field attempt now stops as stalled after six unit
  extractions that leave the unit group below full rank, instead of eight,
  before the Galois-image retry.  Six is the lowest safe limit: on the
  measured ``grh`` corpus rows of degree four to eight the longest run of
  such extractions in an attempt that publishes is five
  (``simplest_quartic_t10``; at five it would pay the retry and its output
  would change).  Outputs are identical on the 80 ``grh`` rows of degree
  four to eight, and only ``pure_x4_minus_7`` takes the retry, as before.
  Its discarded first attempt is shorter, and the row falls from 46.3M to
  about 39.8M callgrind instructions (``Ir`` only; no wall-time claim).
  An input whose first attempt would have published after six or seven
  such extractions now runs the retry and, if that does not publish, the
  minimum-size fallback, as described for the stop below: the class group,
  regulator and unit rank are unchanged when either publishes, the
  generators, units and regulator radius may differ, and if both fail it
  reports the failure of a transaction without the small-field attempt.

- The proven real-quadratic class-group index test now evaluates L(1, chi)
  at 16 bits first, with the default-precision evaluation (and the doubled
  step when the quotient straddles 1) as the fallback, instead of always
  evaluating at the default precision.  ``zeta_residue``,
  ``zeta_log_residue`` and the analytic finish keep the default precision.
  Outputs are identical on 17 rows (x^2-31333, x^2-210 and 15 small-D rows,
  timing fields removed).  The callgrind instruction count of
  ``quadratic_l1_afe`` drops from 359.6M to 31.6M (11.4x) on x^2-31333 and
  from 34.3M to 9.73M (3.53x) on x^2-210.  See
  :doc:`../reference/algorithms_and_sources`.
- The proven factor-base honesty scan of fields defined by a cyclotomic
  polynomial ``Phi_n`` or a real-subfield polynomial ``psi_n`` now reduces the
  T2 basis of a prime ideal once and carries it to the Galois conjugates of
  that ideal through the exact automorphism matrices, instead of rebuilding
  and reducing a basis for each conjugate.  Every witness is still verified
  exactly.  The basis, the candidate order and the counts can differ from the
  target's own setup, so the witness found can differ, and no target that the
  own setup witnesses loses its witness; other fields take the previous path.
  See :doc:`../reference/algorithms_and_sources`.

- The ``benchmarks`` and ``profile-release`` CMake presets now build with
  link-time optimization (``CMAKE_INTERPROCEDURAL_OPTIMIZATION``); the
  ``default``, debug-based and ``docs`` presets leave it off.  Configure falls
  back to a normal build with a warning when the toolchain does not support it.
  On the 184-row corpus comparison the geometric-mean wall time with it was
  0.957 of the time without it (0.969 over the 74 rows of at least 5 ms), with
  identical outputs.  The presets compile with ``-fno-fat-lto-objects``, so a
  static ``libsilex.a`` built from them holds LTO bytecode only and needs the
  same compiler to link.
- ``Element::trace``, ``norm``, ``conjugate`` and ``is_square`` use the
  quadratic formulas on every field whose ``family()`` is ``quadratic``,
  including fields defined by ``x^2 - x + c`` or any other monic integral
  quadratic, through the exact change of basis to ``sqrt(d)`` given by
  ``QuadraticField::generator_in_radicand``.  ``Element::conjugate``, which
  returned ``false`` unless ``backend_kind()`` was ``quadratic``, now
  succeeds on those fields.  Traces and norms are unchanged.
  ``Element::is_square`` still verifies its root exactly, but on these fields
  it may return the other square root (the negative of the one the generic
  route returned); the root is not sign-normalized.  Consequently the
  generator of the roots of unity returned for a field defined by
  ``x^2 + bx + c`` may become its conjugate (for example ``x^2 + 4``:
  ``-t/2`` before, ``t/2`` now), and stored outputs on such fields change.
  See :doc:`../reference/quadratic_fields`.
- ``grh`` class/unit requests on maximal real quadratic orders now find their
  class-group relations by walking cycles of reduced indefinite binary
  quadratic forms (after PARI's ``buch1.c`` ``real_relations``), instead of
  the LLL relation search, when the GRH factor base holds enough unramified
  prime forms for the random products (two, or three when D has more than
  16 bits); fields whose GRH base holds fewer, for example D = 5, 12, 40, 60,
  840, 4620 and 120120, keep the LLL search.  The factor base, its GRH bound and generation record, the
  units (still from the relation kernel) and the labels are unchanged.  The
  published class relations change: their number and generators differ, each
  generator is the exact multiplier of its cycle walk, checked against its
  exponent row, and their source is ``ClassGroupRelationSource::Search``, as
  for the imaginary quadratic form backend.  Class group generators and the
  presentation can differ; the class number, invariants, regulator and labels
  (``grh``, completeness basis ``belabas_friedman``) agree with GP's
  ``bnfinit(f, 1)`` on the nine real quadratic rows of the class/unit suite
  that take the new search (x^2 - 10007 and larger).
- Proven ``by_polynomial(x^2-x+c)`` imaginary quadratic requests now take
  the form backend instead of the generic route when the backend's compact
  factor base already reaches the generation bound, which holds only for
  small ``|D|`` (``D = -1003`` but not ``D = -4027``); the others keep the
  generic route.  Their published class group
  generators and presentation can differ from before; the invariants stay
  equal.  Proof rules and labels are unchanged: proven results stay proven,
  and the class number, invariants, regulator and the unit group are
  unchanged (a root-of-unity generator may be its conjugate, see above).
- Fields defined by ``psi_n`` (the maximal real subfield of ``Q(zeta_n)``)
  now build the Galois image matrix through ``FieldHom``/``OrderHom`` only for
  generators of ``(Z/nZ)^* / {+-1}`` (one when the group is cyclic, two for
  ``n = 136``), and get the other matrices as exact integer products from
  ``sigma_a sigma_b = sigma_ab``.  Every image is still checked as a root of
  ``psi_n``.  This is an internal change: the image matrices are identical on
  all ``psi_n`` corpus rows, and the ``grh`` corpus outputs are unchanged.
  Image preparation takes 79-86% fewer instructions (callgrind ``Ir``) on
  ``cyclotomic_real_23`` to ``_37``, ``_64_deg16`` and ``_136_deg32``, and the
  whole ``grh`` rows 7-16% fewer; on ``cyclotomic_real_163_deg81``, whose
  ``grh`` run does not finish within 900 s on either build, preparation
  takes 91% fewer.  No wall-clock gain is claimed.
- Cyclotomic fields now build their Galois image matrices by index permutation
  (``x -> x^k`` reduced modulo the cyclotomic polynomial, as Hecke does) and
  take the Q(zeta_n) embedding roots from certified ``zeta_n^k`` values.  This
  is an internal change: outputs are identical on the 37 cyclotomic class
  group rows.  No performance gain is claimed until a timing comparison is
  run.
- Proven imaginary quadratic requests on radicand fields (``x^2 + d``) with
  ``|D| >= 2^17`` whose compact factor base stops short of the generation
  bound now take the generic route, as ``x^2 - x + c`` for the same field
  does, unless the base up to that bound exceeds the ``2^14``-generator
  limit (those keep the structure certificate).  The form route lifted the
  base to the generation bound and witnessed every Hermite row:
  ``x^2 + 100000031`` took about 9 s and now takes about 10 ms, and
  ``x^2 + 10000000799`` (``h = 202707``) about 60 ms (busy-machine
  measurements).  The class number, invariants, generation basis
  (``minkowski_type``), unit group and proof labels are unchanged; the
  published factor base, generators, presentation and relation counts are
  the generic route's (for ``D = -100000031``, 11 generators instead of
  386).  Fields with ``|D| < 2^17`` keep the form route; the bound is a
  Silex cost parameter, the measured crossover of the two routes.

- The gamma-dependent terms of two Zimmert bounds are memoized per thread
  instead of being recomputed on every call: the digamma, log Gamma and log
  terms of Satz 2 behind the proven generation bound (keyed by gamma and
  precision; the deterministic gamma search bypasses the memo), and the
  log Gamma and digamma values of the Satz 3 regulator lower bound (keyed
  by the rational gamma and the precision).  The balls are bit for bit
  those of recomputation, so every bound is unchanged, and outputs are
  identical on the rows measured.  Warm-repeat callgrind ``Ir`` per class
  and unit transaction (``silex-class-unit-instance --mode grh``,
  ``profile-release``) on ten rows of degree 3 to 5 falls from 145.2M to
  137.9M in total (-5.0%): about 0.56M per row from the Satz 2 terms, and
  another 0.56M to 0.58M on ``pure_x5_minus_3``, ``simplest_cubic_a8``
  and ``simplest_cubic_a12``, which evaluate Satz 3.  ``Ir`` only; no
  wall-time claim.

- The three digamma values Psi(sigma), Psi(sigma/2) and Psi((sigma+1)/2)
  of the Belabas-Friedman 2015, Theorem 7 error bound behind the grh
  index-one zeta route are memoized per thread, keyed by the sigma ball and
  the precision, instead of being recomputed for every bound.  The balls
  are bit for bit those of recomputation, so the bound is unchanged, and
  outputs are identical in ``grh`` and ``proven`` mode on the rows
  measured.  Against baseline commit ``2ce92448``, warm-repeat callgrind
  ``Ir`` per class and unit transaction (``silex-class-unit-instance --mode
  grh``, ``profile-release``) on the same ten rows of degree 3 to 5 falls
  from 136.7M to 135.3M in total (-1.06%), 0.13M to 0.16M per row; a
  single cold transaction costs about 3K ``Ir`` more.  ``Ir`` only; no
  wall-time claim.

- On the ``proven`` route in degree three and above, the Belabas-Friedman
  validation enclosure of hR is computed once per transaction instead of
  twice: a valid enclosure cached for the same order and cutoff at a higher
  precision (the hnf unit build asks at its work precision of at least 160
  bits) now serves the later requests at the transaction precision (the hnf
  analytic certification and the zeta certify step of the refine loop)
  instead of a second validation.  The cutoff, error bound and work
  precision of the enclosure do not depend on the requested precision,
  which enters only the final rounding and the log-radius check that the
  cached enclosure passed at its own precision; a failed entry is reused
  only at its own precision.  Outputs are identical on the 16 cubic and
  quartic rows measured.  Against baseline commit ``cb46e009``, warm-repeat
  callgrind ``Ir`` per class and unit transaction
  (``silex-class-unit-instance --mode proven``, ``profile-release``) falls
  from 218.7M to 201.7M in total (-7.8%), by 4.0% to 14.2% on the 15 cubic
  rows (``simplest_cubic_a4`` -14.2%, ``simplest_cubic_a10`` -13.9%,
  ``simplest_cubic_a8`` -13.8%, ``simplest_cubic_a1`` -13.1%,
  ``simplest_cubic_a12`` -7.9%), and is unchanged on ``pure_x4_minus_7``.
  ``Ir`` only; no wall-time claim.

- The ramification index of a prime above a ramified index divisor is now
  v_P(p) from the anti-uniformizer coordinate-divisibility valuation (PARI
  2.17.3 ``base2.c:get_pr`` computes it as 1 + v_P(t) for the
  anti-uniformizer t, which is the same number), with
  the ideal-power containment valuation kept as the fallback when that
  route does not apply (p beyond a word, no anti-uniformizer condition).
  Both give the largest k with p in P^k, so the indices are unchanged.  The
  Belabas-Friedman residue-degree context reads the cached equation-order
  index of the maximal order instead of rebuilding the equation order on
  every call.  On ``pure_x12_plus_7`` the timed region of ``grh``
  (``compute_class_unit_transaction``, ``profile-release``) drops by 13.6%
  Ir (callgrind, busy machine); the other 15 rows checked drop by 1.0% to
  8.9%, and all 16 have identical outputs.

- Relation admission copies the factor base less often.  Initializing the
  admission cache reuses one ``Relation`` for every complete rational-prime
  block instead of defining a new one, with its own copy of the factor
  base, per block.  The direct T2 relation search keeps its scratch
  ``Relation`` in the admission cache and redefines it only when the cache
  is asked for a different factor-base object, instead of defining a fresh
  one on every call; a copied or re-initialized cache starts without one.
  Results are unchanged: ``proven`` outputs (timing fields aside) are
  identical on 29 rows, 26 of them degree 2.  Instructions per class/unit
  transaction, ``proven`` mode (callgrind, no timing), fall 8.16% on
  ``real_quadratic_d10000000005`` and 3.60% on ``pure_x12_plus_7``.  Seven
  small imaginary quadratic rows (under 10 million instructions) move by
  -0.04% to +0.006%; three are slower by under 0.01%: ``x^2 + 34``
  (+67 instructions, +0.006%), ``x^2 + 100003`` (+81, +0.001%) and
  ``x^2 + 14`` (+18, +0.001%).  Neither changed routine runs on these
  rows, so the differences come from heap layout.  No wall-clock figure is
  claimed here.

- The class relation module's first checkpoint (no retained HNF) takes
  FLINT's classical HNF (``fmpz_mat_hnf_classical``) instead of
  ``fmpz_mat_hnf`` when the relation matrix has at most 200 rows, at most 128
  columns and entries of at most 6 bits, the range measured on the class/unit
  corpora; the HNF is unique, so the result is unchanged.  ``proven``
  transaction callgrind Ir drops by 15.13% on
  ``real_quadratic_d10000000005`` and by 9.29% on
  ``real_quadratic_d100000005``; ``pure_x12_plus_7``, ``random_d9_h4_s8``
  and ``random_d10_h2_s21`` are unchanged (within 0.001%).  On
  ``imaginary_quadratic_d100000000000319`` it rises by 0.39%, in libc
  allocation, though the HNF itself is cheaper.  ``grh`` totals over 184
  corpus rows are unchanged, from -2.08% to +0.02% per row.  Outputs with
  timing keys removed are identical on all 213 rows.  The column limit
  was first 96; it was raised to 128 because the real quadratic form
  relation search builds its first checkpoint from all its relations at
  once, and on ``real_quadratic_d100000000000009`` (``grh``) that matrix is
  121 x 97.  Whole-process callgrind Ir of that row drops from 559.1M to
  161.9M.  The only other ``grh`` corpus row the new limit admits,
  ``cyclotomic_37_phi36`` (a 2 x 109 matrix), rises by under 900 instructions
  (+0.00003%), from resolving the newly called FLINT symbol; the HNF costs
  the same.  No ``proven`` corpus matrix has more than 96 columns.

- A ``grh`` class/unit transaction on a maximal order of degree two to
  eight first runs on PARI's base (PARI 2.17.3 ``buch2.c:Buchall_param``,
  lines 3810-3823: the GRH bound raised to ``nthideal(N)``) with no floor at
  the proven generation requirement; above degree eight the floor stays.
  Where the floor raised the base, factor-base generation of the result is
  now recorded under GRH instead of unconditionally:
  ``factor_base_generation_certification()`` is ``grh`` instead of
  ``proven``, ``factor_base_generation_basis()`` is ``bdf`` instead of
  ``minkowski_type`` or ``zimmert_twin_class``,
  ``factor_base_generation_certification_bound()`` is the GRH bound,
  ``factor_base_generation_status()`` is ``unavailable`` instead of
  ``verified``, and ``generation_different_route`` is no longer
  ``kor1_generation``.  A later zeta promotion of such a result fails
  closed, as documented for any base that covers only the GRH bound.  Class
  groups, unit ranks, regulator values, certification labels and failure
  rules are unchanged.  On the 184 ``grh`` corpus and fixture rows, 24 rows
  change (all others are identical): ``imaginary_quadratic_185_grh``,
  ``real_quadratic_31333_grh``, ``real_quadratic_210_proven``,
  ``pure_x3_minus_7``, ``random_d3_h16_s48_proven``,
  ``quartic_disc1208000_grh``, ``random_d4_h8_s41_proven``,
  ``multiquadratic_m5_p13``, ``quartic_disc70640_proven``,
  ``pure_x4_minus_7``, ``quartic_disc223479_proven``,
  ``simplest_quartic_t12``, ``simplest_quartic_t7``,
  ``random_d4_h16_s59_proven``, ``pure_x5_minus_3``, ``pure_x5_minus_7``,
  ``pure_x6_minus_5``, ``pure_x6_minus_3``, ``lmfdb_6_6_49744125_1``,
  ``lmfdb_8_0_64000000_3``, ``pure_x8_minus_2``, ``pure_x8_minus_5``,
  ``lmfdb_8_8_73116160000_2`` and ``lmfdb_8_8_82944000000_1``.  Besides the
  generation record, ``factor_base_bound`` falls (for example 15 to 10 for
  ``x^2 + 185`` and 91 to 24 for ``quartic_disc1208000_grh``), the
  relation, generator and kernel counts and the ``relation_sources`` split
  change, and on 4 rows ``unit_group.regulator_radius`` changes (by at most
  2e-34).  Callgrind instruction counts of the transaction (busy machine, no
  wall-clock claim) fall from 23.6M to 13.6M on ``quartic_disc1208000_grh``
  and from 62.6M to 39.4M on ``pure_x8_minus_5``, and rise from 20.4M to
  34.2M on ``pure_x4_minus_7`` and from 15.3M to 17.1M on
  ``pure_x5_minus_3``.  See "Class groups and order units" in
  :doc:`../reference/algorithms_and_sources`.

- The residue-degree table behind ``nthideal(N)`` (the ``grh`` small-field
  base bound and the ``proven`` factor-base plan, and the analytic
  class-number finish that reads the same table through
  ``plan.residue_degrees``) is built with less work.
  At a word-size prime ``p`` not dividing the equation-order index it reads
  the residue degrees from FLINT's ``nmod_poly`` square-free and
  distinct-degree factorizations of the defining polynomial modulo ``p``
  instead of a full ``fmpz_mod_poly_factor``; the square-free step keeps a
  ramified prime that does not divide the index correct (Dedekind--Kummer,
  Cohen, GTM 138, Theorem 4.8.13).  The equation-order index itself is
  read from ``disc(f) = [O_K : Z[theta]]^2 disc(O_K)`` (Cohen, GTM 138,
  Proposition 4.4.4) for a monic integral defining polynomial ``f``,
  instead of building the equation order; ``order_index`` remains the
  route otherwise.  Outputs are identical on the 184 ``grh`` corpus and
  fixture rows (timing and profile fields aside).  Callgrind instruction
  counts of the class/unit transaction, ``grh`` mode, cold (instruction
  counts, not timing): degree 9 to 12 (20 rows) 2.2328e9 to 2.1698e9
  (-2.82%), degree 13 to 20 (22 rows) 4.4211e9 to 4.1488e9 (-6.16%),
  degree 6 to 8 -2.71%, degree 4 to 5 -1.43%, degree 1 to 3 -0.12%, all
  184 rows -1.43%; for example ``cyclotomic_19_phi18`` 21.4% fewer.  33
  rows count more instructions, by at most 367 each (at most 0.04%, on
  ``degree_one_proven``).
- The ``proven`` honesty witness search forms the T2 setup of each degree-2
  witness ideal with exact integer arithmetic (the integral trace-form Gram
  of the HNF basis, Gauss reduced) instead of Arb rows, LLL and double rows.
  A failed exact check fails the honesty check.  The search falls back to
  the previous setup when an entry of the reduced Gram is ``2^53`` or more,
  the enumeration bound cannot be formed, the reduction reaches its step
  cap, or the enumeration finds no witness.  Published class groups,
  regulators and units are unchanged on 179 of the 184 benchmark rows
  (proven); the other five (degree 32 to 40 cyclotomic fields) give no output
  within 300 s with either build.
  Instruction counts of the class and unit transaction (callgrind, ``proven``,
  machine loaded): ``real_quadratic_d10000000005``
  1,062,423,901 to 984,614,867 (-7.32%) and
  ``imaginary_quadratic_d10000000799`` 543,350,052 to 499,900,859 (-8.00%).
  The candidates enumerated change with the basis (26441 to 26415 and 12797
  to 12700 on those two rows; factor attempts unchanged at 2515 and 2930).
  Diagnostics counts and profile labels of the honesty search change.
- The certified first LLL phase decides its exact reducedness certificate
  with the integer Gram-Schmidt test up to 20 bits of reduced entries,
  instead of 16, and with ``fmpz_mat_is_reduced`` above.  Both tests decide
  the same predicate for the parameters every caller uses
  (``eta^2 < delta``), so every route, basis and published result is
  unchanged; on the 37 ``grh`` class/unit rows measured, outputs are
  identical.  The unit-candidate kernel bases of 17 to 20 bits of
  ``x^2 - x - 250000000002`` (``real_quadratic_d1000000000009``) now take
  the cheaper integer test, and its ``grh`` class/unit instruction count
  (callgrind) falls 6.66%; three other rows fall by at most 0.21%, and the
  others, including the cyclotomic rows of degree 24 to 36 and the
  ``Lat::lll_reduce`` benchmark rows, are unchanged.
- The default ``hR`` of a ``grh`` class/unit request in degree two, used
  when the coarse and refined index-one values do not decide, is the
  coarse index-one value itself when that value is already computed at the
  request's precision: its Belabas--Friedman Theorem 7 error bound plus
  numerical radius is below ``1/4``, inside the Hecke ``Clgp.jl``
  validation target ``0.6931/2`` that the analytic index-one test needs,
  so no second evaluation is made.  Otherwise it takes the cutoff of that
  validation target: the least cutoff whose Belabas--Friedman Theorem 1
  error bound is below ``0.6931/2 - 2^-20``, instead of the precision
  target (``2^-4`` at precision 128), which large real quadratic
  discriminants do not reach below the maximum cutoff 20007.  When no
  cutoff reaches the validation target the previous route is taken.  Where
  the coarse value gives no index bound, the default route's value is
  computed and decides, so every remaining failure still comes from it;
  in degree two a request whose default route would have failed
  numerically can now get its index bound from the coarse enclosure.  The
  ``cutoff``, ``error_bound`` and ``work_precision`` fields of
  ``zeta_bf_proof_record()`` can change; when the coarse value is taken
  they are its cutoff, its Theorem 7 error bound and its work precision.
  On the 184 ``grh`` benchmark rows one row changes,
  ``x^2 - x - 250000000002`` (``real_quadratic_d1000000000009``):
  ``cutoff`` 20007 to 3465, ``error_bound`` 0.11827 to 0.24959,
  ``work_precision`` 192 to 64; every other output field of every row,
  including class groups, units, regulators and statuses, is unchanged.
  Its cold class/unit instruction count falls 13.1% with the
  validation-target cutoff (3852), and its class/unit transaction instruction
  count falls a further 4.6% when the coarse value is taken instead (``real_quadratic_d10000000005`` is unchanged, decided
  by the coarse value at cutoff 3168).
- The signature lower bound for the regulator, used by the proven unit-index
  bound, evaluates Zimmert's Satz 3 at each of its 15 fixed gamma values at
  16-bit precision first, and at full precision only where that enclosure's
  upper endpoint could raise the maximum of the lower endpoints.  Friedman's
  Table 6 entry is now taken before Satz 3 so it can rule out more of them.
  The bound is unchanged: a skipped value's upper endpoint is at most the
  maximum, so it equals the maximum with every term at full precision.
  Outputs are unchanged on all 184 ``grh`` benchmark rows and on 179 of
  them in ``proven`` mode; the other five time out on both builds.  Cold
  class/unit instruction counts fall 6.0% summed over the 22 degree 3 rows
  (2.0% to 10.8% per row) and 1.5% over the 44 degree 4 and 5 rows; every
  row is faster.
- The ``proven`` class/unit computation grows the batch of its random-product
  refinement after long finish stalls: once four analytic finish checks in a
  row have failed, the next refinement asks for twice the previous batch
  (2, 4, 8, at most 8 relations); the part of that batch it does not reach
  is dropped afterwards, and a refinement that finds no relation still
  makes the computation give up, as before.  This is Silex's own rule, not
  a PARI or Hecke one, and the small-norm branch is unchanged.  Class
  groups, statuses, unit rank, regulator and ``regulator_radius`` are
  unchanged on all 179 ``proven`` benchmark rows that finish within 300 s
  on both builds, and all 179
  ``grh`` outputs match exactly.  Two ``proven`` rows publish different
  relation bookkeeping: ``x^4 - 10x^3 - 6x^2 + 10x + 1``
  (``simplest_quartic_t10``: ``relation_count`` 148 to 142,
  ``relation_kernel_unit_count`` 142 to 136, ``relation_sources.search``
  148 to 142) and ``x^12 + 7`` (``pure_x12_plus_7``: 93 to 65, 81 to 53,
  93 to 65).  Cold class/unit instruction counts fall 15.8% summed over the
  44 degree 4 and 5 rows (``simplest_quartic_t10`` 37.9% fewer) and 1.2%
  over the 76 degree 6 to 20 rows that take under a second
  (``pure_x12_plus_7`` 28.4%, ``cyclotomic_20_phi8`` 7.1% fewer); degree 3
  rows change by at most 0.0001%.
- A grown random-product refinement of the ``proven`` class/unit finish
  (the entry above) now repeats its random sweep, which adds at most one
  relation per useful pivot, until it reaches its batch, a candidate or
  relation cap is hit, or a sweep adds nothing; before, it stopped after
  one sweep, so a batch of 8 could add only 3 relations before the next
  finish check.  Class groups, statuses, unit rank, regulator and
  ``regulator_radius`` are unchanged on all 179 ``proven`` benchmark rows
  that finish within 300 s on both builds.  One row publishes different
  relation bookkeeping: ``x^4 - 10x^3 - 6x^2 + 10x + 1``
  (``simplest_quartic_t10``: ``relation_count`` 142 to 152,
  ``relation_kernel_unit_count`` 136 to 146, ``relation_sources.search``
  142 to 152), after 24 finish checks instead of 46.  Its published unit
  generators change too: the third fundamental unit is now ``-a``, the
  inverse of the previous third one (``a^3 - 10a^2 - 6a + 10 = -1/a``), and
  the compact representations of the second and third grow from 6 and 7
  factors to 8 and 9.  The reuse of the finish kernel for the ``proven`` HNF
  unit witnesses (an entry above) later changes them again: the second and
  third fundamental units become ``-1/a`` and the previous second
  (``-1/2a^3 + 9/2a^2 + 15/2a + 3/2``), with 5 and 8 factors; the next
  entry starts from that basis.  Its cold class/unit
  instruction count falls 28.1% (781.8M to 562.2M); ``pure_x12_plus_7``,
  ``cyclotomic_20_phi8``, ``random_d6_h8_s60`` and ``simplest_quartic_t6``
  run the same relation search and change by at most 0.00005%.
- The grown random-product refinement of the ``proven`` class/unit finish
  (the two entries above) now stops growing at 16 relations instead of 8
  (2, 4, 8, 16, then 16 each time).  The cap is Silex's own cutoff; of the
  caps 8, 12, 16, 24 and 32 it took the fewest instructions on
  ``simplest_quartic_t10``.  Class groups, statuses, unit rank and regulator
  are unchanged on all 165 ``proven`` benchmark rows that finish within
  20 s on both builds.  One row publishes different relation bookkeeping:
  ``x^4 - 10x^3 - 6x^2 + 10x + 1`` (``simplest_quartic_t10``:
  ``relation_count`` 152 to 88, ``relation_kernel_unit_count`` 146 to 82,
  ``relation_sources.search`` 152 to 88), after 13 finish checks instead of
  24.  Its published unit generators change too, to another basis of the
  same unit group: the second fundamental unit is now minus the previous
  third one, and the third is ``-a``, the inverse of the previous second
  (``a^3 - 10a^2 - 6a + 10 = -1/a``); their compact representations are
  one factor longer.  Its ``regulator_radius`` changes in the ninth
  significant digit (``7.1474511478e-47`` to ``7.1474511559e-47``).  Its
  warm class/unit instruction count falls 66.3% per repeat (451.9M to
  152.2M); the 23 other ``proven`` rows measured (degrees 2 to 9) run the
  same relation search and change by at most 0.03%.
- The ``grh`` class/unit computation also grows its relation refill after
  refill rounds that end without a full-rank unit candidate, including
  rounds that skip unit extraction (unit rank above zero): from the fourth such round on, the next refill
  asks for twice the previous target, at least 4 and at most 8 relations
  (Silex's own rule, not a PARI or Hecke one).  Rows that reach full unit
  rank within three such rounds are unchanged.  Class groups, statuses,
  unit rank and regulator are unchanged on all 184 ``grh`` benchmark rows,
  and all 67 ``proven``-mode rows match exactly.  Five ``grh`` rows publish
  different relation bookkeeping: ``x^4 - 10x^3 - 6x^2 + 10x + 1``
  (``simplest_quartic_t10``) now publishes from the first small-field
  attempt, without the Galois-image retry (``relation_count`` 13 to 35,
  ``relation_kernel_unit_count`` 7 to 29, ``relation_sources.random_product``
  6 to 28, ``skipped_dependent_relation_count`` 10 to 21); ``x^4 - 7``
  (``pure_x4_minus_7``: ``relation_count`` 34 to 36, kernel units 27 to 29,
  ``random_product`` 18 to 20); ``x^6 - 4x^5 - 3x^4 - 2x^3 + 8x^2 + x + 8``
  (``random_d6_h8_s60_proven``: ``relation_count`` 29 to 35, kernel units
  16 to 22, ``random_product`` 16 to 22);
  ``x^4 - 6x^3 - 6x^2 + 6x + 1`` (``simplest_quartic_t6``:
  ``skipped_dependent_relation_count`` 11 to 13) and
  ``x^4 - 2x^2 + 3x - 5`` (``quartic_disc35019_proven``: skipped dependent
  relations 6 to 7).  ``regulator_radius`` is unchanged on every row.  Cold
  class/unit instruction counts fall 3.55% summed over the 44 degree 4 and
  5 rows: ``pure_x4_minus_7`` 28.8%, ``simplest_quartic_t10`` 26.7%,
  ``simplest_quartic_t6`` 11.6%, ``quartic_disc35019_proven`` 10.3% and
  ``random_d6_h8_s60_proven`` 1.6% fewer; no other row changes by more than
  0.01%.  Starting the growth earlier or stopping it below 8 made rows a
  few refills from full rank run into the small-field attempt's relation
  budget and redo the computation.
- The grh small-field class/unit attempt no longer counts relations that
  leave the relation rank unchanged toward its relation budget; it leaves
  out at most twice the budget of them (Silex's own bound, not a PARI rule),
  and the fallback to the minimum-size base is unchanged.  Fields that used
  to run out of budget on the small base now reach full unit rank and
  publish on it: ``x^4 - 7`` (factor-base bound 112 to 25), ``x^5 - 3``
  (112 to 19), ``x^6 + 5`` (100 to 25), ``x^7 - 2`` (128 to 31),
  ``x^7 - 3`` (80 to 20) and ``x^8 - 2`` (100 to 49).  Class groups,
  regulator midpoints and every proven-mode output are unchanged (178 of
  the 183 benchmark rows compared in proven mode; the other five time out
  on both builds).  In grh mode the factor-base bound, the generator count
  and the relation rank differ on those six rows, and ``regulator_radius``
  differs only on ``x^4 - 7``.  On those six rows and on ``x^4 - 3``,
  ``x^6 - 3`` and the multiquadratic field
  ``Q(sqrt(5), sqrt(-7), sqrt(-11))``, whose bound is unchanged, the
  relation count, ``relation_kernel_unit_count``,
  ``skipped_dependent_relation_count`` and the relation sources differ.  Cold
  class/unit instruction counts fall 9.5% on the 89 small-base benchmark
  rows and 6.9% on the 117 rows that run the small-field attempt; one row
  is more than 2% slower: ``Q(sqrt(5), sqrt(-7), sqrt(-11))`` (+6.5%, two
  more relations).
- The order multiplication table (``Order::multiplication_table``, the
  cached table that prime decomposition reads, and the table
  ``Order::p_radical`` uses) is built by exact integer arithmetic when the field polynomial is monic in ``Z[x]``
  and the degree exceeds 2: the basis is written as integer rows over row
  denominators and its inverse as an integer matrix over one denominator,
  the products of basis rows are reduced modulo the polynomial in ``Z[x]``,
  all ``n(n+1)/2`` products are mapped to coordinates by one integer matrix
  product, and each coordinate is divided exactly by the combined
  denominator.  It replaces a field multiplication and a rational
  row-times-matrix product per entry, which remain in use for other field
  polynomials and for degrees 1 and 2.  Tables are the same integers as
  before; a basis that is not closed under multiplication still fails
  without changing the output.  ``grh`` outputs are identical on the 184
  ``grh`` corpus and fixture rows, and ``proven`` outputs on the 177 of
  them that finish within 60 s (the other seven do not).  Callgrind
  instruction counts of the class/unit transaction, ``grh`` mode (no
  timing), over the 184 rows: 2.98% fewer in total (3.1249e10 to
  3.0317e10), for example ``cyclotomic_72_phi24`` 7.1% fewer and
  ``cyclotomic_35_phi24`` 6.9% fewer.  No row is slower by more than 0.5%;
  the largest increase is 0.16% on the 2.6e5-instruction
  ``degree_one_proven``.

- ``silex::flint::FmpzMat`` builds and destroys an empty 0 x 0 matrix
  inline, without ``fmpz_mat_init`` or ``fmpz_mat_clear``, and its move
  constructor, move assignment and ``swap`` exchange the FLINT struct
  inline instead of calling ``fmpz_mat_swap``.  A moved-from or 0 x 0
  matrix is the same value-initialized struct that ``fmpz_mat_init``
  produces, so FLINT routines see no difference.  The destructors of
  ``OrderElement``, ``Ideal`` and ``FractionalIdeal`` no longer call
  ``clear()`` first; the member destructors release the same storage.
  Results are unchanged: ``grh`` outputs are identical on the 184 ``grh``
  corpus and fixture rows.  Instructions per warm repeat (field and order
  preparation plus the class/unit transaction), ``grh`` mode (callgrind,
  no timing), fall 1.9% on ``simplest_cubic_a12``, 4.4% on
  ``random_d3_h16_s48_proven``, 3.5% on ``cubic_x3_minus_2_proven`` and
  3.5% on ``cubic_disc81_proven``.  No wall-clock figure is claimed here.
  The change
  is inline code in the installed header ``silex/flint/fmpz_mat.hpp``
  with no API change; code compiled against the earlier header remains
  correct but should be rebuilt to get the inline paths (Silex makes no
  ABI promise in the 0.x line).

- The ``grh`` small-field base (degree 2 to 20) is floored at the proven
  generation requirement only when that requirement is at most the
  minimum-size bound.  When it is larger, neither base reaches it, so both
  record unconditional generation as unavailable and GRH generation at the
  GRH bound; the floor then kept the smaller base from being tried.  Such
  fields now first try the base at the larger of the GRH bound and
  ``nthideal(N)`` (PARI 2.17.3 ``buch2.c:Buchall_param``, lines
  3810-3823).  Certification labels, proof statuses, the generation and
  completeness records (``factor_base_generation_*``,
  ``generation_different_route``, ``class_unit_completeness_*``), class
  groups, unit ranks and regulator values are unchanged on the 184 ``grh``
  corpus and fixture rows, and ``proven`` outputs are identical on the 178
  rows that finish within 60 s on both builds (six time out on both).  26
  ``grh`` rows publish on a smaller base, so these fields change:
  ``factor_base_bound`` (for example 76 to 19 for ``x^3 + x + 200`` and
  160 to 40 for ``x^2 - 100003``), ``relation_count``, ``relation_rank``,
  ``generator_count``, ``relation_kernel_unit_count``,
  ``skipped_dependent_relation_count``, the ``relation_sources`` split, and,
  on 9 rows, ``unit_group.regulator_radius`` (by at most 9e-36).  The rows
  are ``cubic_disc1080004_proven``, ``quintic_disc401370255_proven``,
  ``quartic_disc1412343_proven``, ``random_d3_h16_s42``, ``d4_h16_s52``,
  ``d4_h16_s54``, ``d5_h16_s58``, ``d5_h16_s43``, ``d7_h4_s55``,
  ``d7_h4_s52``, ``d8_h4_s49``, ``d8_h2_s48``, ``d6_h4_s11``,
  ``d6_h8_s60``, ``d6_h8_s64`` and ``d6_h4_s12`` (all ``_proven``),
  ``pure_x8_minus_3``, ``multiquadratic_m23_m31``, ``_p10_m47``,
  ``_m5_m23``, ``_m3_m5_m7`` and ``_p5_m7_m11``,
  ``real_quadratic_disc416012_proven``, ``real_quadratic_100003_grh``,
  ``real_quadratic_10007_grh`` and ``imaginary_quadratic_100003_grh``.
  Callgrind instruction counts of the class/unit transaction, ``grh`` mode
  (no timing), over 16 rows of degree 4 to 8: 24.81% fewer in total
  (1.0308e9 to 7.751e8), for example ``pure_x8_minus_3`` 67.3% fewer and
  ``multiquadratic_m3_m5_m7`` 53.5% fewer.  Two rows are slower because
  the new attempt does not publish and the transaction falls back to the
  minimum-size base, with the same output as before: ``pure_x7_minus_3``
  by 17.4% and ``pure_x6_plus_5`` by 10.9%.  The later change to the
  attempt's relation budget (first entry under Changed) lets both fields
  (``x^7 - 3``, ``x^6 + 5``) publish on the small base, so they no longer
  fall back; this entry's two figures were measured before that change.
  Four of these rows are also slower (whole-process callgrind Ir of the
  ``grh`` run, from the build before the small-base change to the build after this change):
  ``random_d4_h16_s52_proven`` by 34.6% (50.09M to 67.43M),
  ``random_d6_h8_s60_proven`` by 21.9% (69.79M to 85.07M),
  ``random_d7_h4_s52_proven`` by 11.3% (76.88M to 85.53M) and
  ``random_d7_h4_s55_proven`` by 7.1% (67.01M to 71.78M).  The smaller base
  needs more unit-extraction batches (``set_class_relation_units`` runs 8
  batches of ``unit_candidate_witnesses`` instead of 1 on ``d4_h16_s52``)
  and, on ``d7_h4_s55``, an added full-rank unit improvement; results are
  identical.  Accepted by decision, as are ``pure_x7_minus_3`` and
  ``pure_x6_plus_5`` above.
- While the LLL relation route refills the relations of a context that
  already has a presentation for a ``grh`` class/unit request, on fields of
  degree at most 3, a relation ``alpha`` whose exponent row is a stored row
  ``r_i`` plus or minus a stored row ``r_g`` supported on one prime
  (``row = s r_i + e r_g``, ``s`` and ``e`` in ``{1, -1}``) is skipped when
  the unit
  ``q = alpha alpha_i^(-s) alpha_g^(-e)`` is a root of unity, tested exactly
  as ``q^w = 1`` with ``w`` from ``root_of_unity_order``.  Every
  relation-kernel vector that uses such a row differs from one over the
  stored rows by a multiple of the triple whose unit is ``q``, so the
  relation lattice and the relation-kernel units modulo torsion are those of
  the stored rows; a pair with a non-torsion quotient is kept, since it can
  carry a unit the stored rows do not give (the measured rows hold 10 such
  pairs).  The skip is counted in ``skipped_dependent_relation_count`` and
  the test runs under the new profile label
  ``class_group.append_relation_pair_check``.  Class groups, units, the
  regulator midpoint, factor bases and the generation, certification and
  proof records are identical on 183 ``grh`` rows (one row times out before
  and after).  Eleven rows change bookkeeping fields only:
  ``skipped_dependent_relation_count`` on 10 rows (``simplest_cubic_a12``
  70 to 94, ``real_quadratic_d10000000005`` 1 to 12), ``relation_count``,
  ``relation_kernel_unit_count`` and ``relation_sources.random_product`` on
  5 rows (``simplest_cubic_a12`` 34 to 22 relations), and
  ``unit_group.regulator_radius`` on 3 rows (smaller on
  ``simplest_cubic_a1`` and ``simplest_cubic_a12``, larger on
  ``simplest_cubic_a4``, 1.32e-38 to 2.35e-38).  Callgrind instruction counts
  of the cold ``grh`` class/unit transaction over 43 small rows fall 4.32%
  (6.2899e8 to 6.0180e8, the test's cost included): ``simplest_cubic_a12``
  40.4%, ``simplest_cubic_a2`` 37.6%, ``cubic_x3_minus_2_proven`` 36.1% and
  ``simplest_cubic_a10`` 28.7% fewer.  Eight rows take more:
  ``simplest_cubic_a4`` 23.1%, ``simplest_cubic_a5`` 6.8%,
  ``simplest_cubic_a1`` 5.1%, ``real_quadratic_5_proven`` 4.9%,
  ``pure_x3_minus_6`` 2.9%, ``simplest_cubic_a8`` 1.8%, ``pure_x3_minus_7``
  1.0% and ``real_quadratic_d100000005`` 0.7% more; the rest are within
  0.5%.
- The torsion-redundant ``alpha beta`` pair test of the entry above now also
  runs in the initial relation search of a ``grh`` class/unit request, on
  fields of degree at most 3: a relation whose exponent row is a stored row
  plus or minus a stored single-prime row, with a root-of-unity quotient, is dropped
  before it is stored.  Class groups, units, the regulator midpoint and the
  certification labels are identical on 183 compared ``grh`` rows
  (``cyclotomic_real_163_deg81`` times out before and after), and identical
  on 178 compared ``proven`` rows.  35 ``grh`` rows change bookkeeping
  fields and, on one row, proof-record metadata: ``skipped_dependent_relation_count``, ``relation_count``,
  ``relation_kernel_unit_count`` and ``relation_sources``, and
  ``unit_group.regulator_radius`` on ``simplest_cubic_a1``,
  ``simplest_cubic_a5``, ``simplest_cubic_a6``, ``simplest_cubic_a10`` and
  ``simplest_cubic_a12``.  ``real_quadratic_d10000000005`` also changes
  ``relation_saturation_status`` (``unavailable`` to ``not_checked``) and
  the ``zeta_bf_proof_record`` cutoff, error bound and work precision
  (20007/192 to 3168/64).  Callgrind instruction counts of the cold ``grh``
  class/unit transaction over 43 small rows fall 6.16% (5.5151e8 to
  5.1755e8); ``real_quadratic_d10000000005`` falls 66.7%,
  ``real_quadratic_d100000005`` 37.0% and ``simplest_cubic_a1`` 25.6%.
  Fourteen rows take more than 2%: ``cubic_seeded_h4_proven`` 38.0%,
  ``cubic_disc81_proven`` 26.6%, ``cyclotomic_4_phi2`` 18.7%,
  ``imaginary_quadratic_34_grh`` 11.3%, ``imaginary_quadratic_14_proven``
  8.7%, ``imaginary_quadratic_100003_grh`` 8.3%, ``simplest_cubic_a0``
  6.8%, ``real_quadratic_210_proven`` 6.4%, ``cyclotomic_3_phi2`` 5.9%,
  ``imaginary_quadratic_disc3_alternate_proven`` 5.7%,
  ``imaginary_quadratic_disc3_proven`` 5.7%, ``real_quadratic_31333_grh``
  4.7%, ``cubic_x3_minus_2x_minus_5_proven`` 3.8% and
  ``imaginary_quadratic_46_grh`` 3.1%.  Fields of degree 4 to 8
  (``pure_x4_minus_5`` to ``pure_x8_minus_2``) are within 0.01% by Ir.
- The word-size kernel for ``x^e mod f`` (degree 2 to 12), which serves the
  Rabin root split of the ``proven`` stable scan and the batched root counts
  of the zeta Belabas-Friedman sums, now squares and folds with straight-line
  code, and folds the multiplication by ``x`` for a set exponent bit into
  the squaring's reduction through one more table row (``x^(2d - 1) mod f``).
  The unreduced sums keep the existing overflow bound, and the remainder of
  division by the monic ``f`` is unique, so the residues are unchanged: a new
  test compares the kernel with the loop form and with
  ``nmod_poly_powmod_x_ui_preinv`` at every degree 2 to 12, including the
  largest primes below the kernel's limit.  Outputs are identical, with
  timing keys removed, on the measured rows in ``proven`` and ``grh`` mode.
  Callgrind instruction counts of the class/unit transaction, ``proven``
  mode: ``random_d9_h4_s8`` 7.00% fewer, ``random_d10_h2_s21`` 6.72%
  fewer, ``random_d9_h2_s8`` 5.41% fewer (4.8418e9 to 4.5183e9 in total,
  6.68% fewer); in ``grh`` mode, where the zeta sums use the kernel, the
  same rows are 1.69%, 0.96% and 1.45% fewer.  The control
  ``x^16 - x - 1``, whose kernel calls are at degree 16 and keep the loop
  form, is unchanged in ``grh`` mode and 0.009% more in ``proven`` mode
  (8.8e4 instructions, from the degree dispatch).
- The same word-size kernel takes the high word of its Barrett quotient
  product from ``unsigned __int128`` where the compiler provides it
  (``__SIZEOF_INT128__``), instead of FLINT's ``umul_ppmm``, which is a C
  routine on 32-bit halves when FLINT is built without assembly.  The
  128-bit product of two words is exact, so the quotient and every residue
  are unchanged; the ``umul_ppmm`` form is kept for other compilers and is
  still compiled and tested everywhere, against the ``__int128`` form, a
  schoolbook reference and ``nmod_poly_powmod_x_ui_preinv``.  Callgrind
  instruction counts of the class/unit transaction, ``proven`` mode:
  ``random_d9_h4_s8`` 4.33% fewer, ``random_d10_h2_s21`` 4.04% fewer,
  ``random_d9_h2_s8`` 3.48% fewer (4.5171e9 to 4.3314e9 in total, 4.11%
  fewer); in ``grh`` mode the same rows are 1.52%, 0.83% and 1.32% fewer.
  Outputs are identical, with timing keys removed, on the 184-row ``grh``
  and ``proven`` corpus rows that finish on both builds.
- For a quartic defining polynomial and a prime ``p`` below ``2^30``, the
  residue degrees that the defining-polynomial route of the zeta and
  factor-base code reads modulo ``p`` now come from word-size arithmetic
  instead of FLINT's ``nmod_poly_factor_distinct_deg``: the number of roots,
  ``deg gcd(f, x^p - x)``, fixes the degrees except when there is no root,
  and then one composition ``g(g) = x^(p^2) mod f`` with ``g = x^p mod f``
  separates ``2 2`` from ``4`` (Cohen, GTM 138, Section 3.4.3).  The
  degrees come out in the order FLINT's factorization gives them and are
  kept with the maximal order as before; other degrees, larger primes and
  any case the word path does not decide keep the FLINT path.  A new test
  compares both paths on six quartics modulo every prime below 3000 not
  dividing the discriminant and primes around ``2^30``, and every
  splitting type occurs.  Outputs are identical, with timing keys removed,
  on the 34 degree-4 corpus rows in ``grh`` and ``proven`` mode and on the
  degree-4 native benchmark rows.  Callgrind ``Ir`` of the warm class and
  unit transaction over the 34 rows falls from 381.11M to 347.58M (-8.80%)
  in ``grh`` mode and from 1055.20M to 920.81M (-12.74%) in ``proven``
  mode; the 30 rows that take the path fall by 3.3% to 25.1%, the four
  that do not (cyclotomic and real-cyclotomic closed forms) change by at
  most +0.01%, and cubic, quintic and sextic controls by -0.05% to +0.06%.
  ``Ir`` only; no wall-time claim.
- On the ``grh`` small-field path (degree 2 to 20) the factor-base size
  probes after the first only count the prime ideals of their base instead
  of building it, and the minimum-size base is built only when the
  small-field base is not selected, or later if the small-field attempt
  falls back.  The count visits the same primes through the same
  decomposition cache as the build, so the size test, the selected bounds
  and the attempt's relation budget are unchanged.  The Belabas-Diaz y
  Diaz-Friedman bound also skips Catalan's constant for fields with no real
  place, whose real-place term is an exact zero.  Outputs are identical on
  the 183 ``grh`` rows and the 166 ``proven`` corpus rows that finish on
  both builds (one and six rows time out on both).  Callgrind instruction counts of the class/unit
  transaction, ``grh`` mode (no timing), over 43 small rows: 4.13% fewer in
  total, up to 17.9% fewer on the smallest
  (``imaginary_quadratic_disc3_alternate_proven``) and at most 0.08% more
  (``real_quadratic_disc416012_proven``).
- The split-prime norm evaluation of class-group relation candidates
  (defining polynomials of degree 16 and more) no longer repeats a search
  that found no split prime.  A class-group context remembers each field
  polynomial whose bounded search ended at its budget with no prime at which
  the polynomial splits completely, and the relation passes after the first
  start with the search exhausted.  The search is deterministic in the
  polynomial, so the skipped search would have ended the same way and the
  same candidates take the exact-resultant fallback: ``grh`` outputs are
  identical on the 184 corpus and fixture rows.  Callgrind instruction
  counts of the class/unit transaction, ``grh`` mode:
  ``hexadecic_x16_minus_x_minus_1_proven`` 3.91% fewer (3.1212e8 to
  2.9991e8), ``nonadecic_x19_minus_x_minus_1_proven`` 1.88% fewer
  (4.8760e8 to 4.7841e8); rows whose search finds split primes, such as
  ``cyclotomic_25_phi20`` and ``cyclotomic_real_64_deg16``, change by less
  than 0.01%.  No timing has been measured.

- Unit-kernel saturation in the class/unit transaction solves the
  lower-triangular leading block of the transposed Hermite normal form by
  exact forward substitution instead of FLINT's dense rational solve; any
  other block shape still takes the dense solve.  Both return the same
  integral solution or both fail, so results are unchanged: the 184
  ``grh`` rows and the 175 ``proven`` rows that finish on both builds
  (nine time out at 90 s on both) give identical outputs with timing keys
  removed.  Callgrind instruction counts of the class/unit transaction,
  ``grh`` mode (no timing): ``simplest_quartic_t10`` 15.5% fewer,
  ``pure_x4_minus_7`` 10.0% fewer, ``simplest_cubic_a12`` 5.8% fewer and
  ``simplest_quartic_t6`` 5.2% fewer; 70 rows drop by more than 1% and
  none rises.
- The unit-candidate kernel saturation in the class/unit transaction no
  longer computes the rank of its seed ``[S | -d I]`` before saturating:
  the ``-d I`` block with ``d`` nonzero makes the seed full row rank by
  construction, so the check could not fail (debug builds still assert it).
  Results are unchanged: the 184 ``grh`` rows and the 179 ``proven`` rows
  that finish on both builds (five time out at 300 s on both) give
  identical outputs with timing keys removed.  Callgrind instruction counts
  of the class/unit transaction, ``grh`` mode (no timing):
  ``real_quadratic_d1000000000009`` 2.67% fewer (1.6027e8 to 1.5600e8),
  ``real_quadratic_d100000000000009`` 1.60% fewer (2.4324e8 to 2.3936e8);
  ``imaginary_quadratic_d1000000000271``, which does not reach this step,
  is unchanged.
- The relation-unit log memo serves a request with no stored result at its
  precision from a stored result of the same element, mode and embedding
  cache version at the smallest higher precision, rounded to the requested
  precision, instead of computing the logarithmic embedding again.  The
  rounded ball still encloses the same log vector and is usually tighter
  than a fresh evaluation.  Outputs are identical on the 184 ``grh`` rows
  and on the ``proven`` rows that finish on both builds, except one
  rigorous enclosure: ``quintic_x5_minus_x_minus_1_proven``'s
  ``regulator_radius`` tightens from 3.5e-20 to 3.7e-39 (``grh``) and
  1.6e-39 (``proven``), with the same ``regulator_midpoint``, and
  ``regulator_decimal`` prints more digits.  Because the candidate sort key
  and the log cutoff matrices read midpoints and bounds, a field outside
  these rows may get a different but equally valid unit basis.  Callgrind
  instruction counts of the class/unit transaction, ``grh`` mode (no timing):
  ``simplest_quartic_t10`` 4.35% fewer, ``random_d10_h4_s27_proven`` 4.12%
  fewer, ``cyclotomic_real_q10_c11_deg10`` 2.53% fewer; the largest increase
  is 0.76% (``cyclotomic_real_136_deg32``).
- In ``proven`` mode (and ``grh`` mode, though no measured ``grh`` row
  reaches it) the relation screen over a degree-2 maximal order accepts a
  candidate that is divisible by the missing conjugate over a split prime
  ``p`` of the base: the candidate ``alpha`` is stored as ``alpha / p^k``
  with exponent ``-k`` at the base prime, where ``k = v_p(N(alpha))`` minus
  the exact valuation at the base prime.  The row ideal is unchanged, so
  class groups, unit groups and certification are unchanged.  The public
  ``Relation::set_generator`` is unchanged.  On the 178 ``proven`` corpus
  and fixture rows that finish on both builds (six time out on both under
  load) outputs match except ``imaginary_quadratic_d1000000000271``
  (``relation_count`` 29 to 41, ``relation_kernel_unit_count`` 5 to 17,
  ``relation_sources.search`` 29 to 41); an extra ``x^2 - x + 12345678``
  row also shows ``relation_count`` 17 to 19 and kernel units 5 to 7.  Seven
  further imaginary-quadratic rows (including the 1e8 and 1e14 corpus
  rows) match exactly, as do all 184 ``grh`` rows.  Callgrind
  instruction counts, ``proven`` mode, process total: ``d10000000799``
  38.1% fewer, ``d100000031`` 53.5% fewer, ``d1000000000271`` 16.6% fewer;
  degree-2 real, imaginary small-discriminant and cubic controls change by
  at most 0.01%.
- The compact-representation evaluation decides whether an auxiliary
  prime is usable (every irreducible factor of the reduced
  defining polynomial has degree at most the threshold) from FLINT's
  distinct-degree factorization alone instead of the complete factorization
  into irreducibles.  For the squarefree reduction checked first, the
  distinct-degree factorization reports exactly the irreducible-factor
  degrees, so the same primes are accepted.  Outputs, accepted-prime counts
  and profile counters are identical on the 179 ``proven`` rows that finish
  on both builds.  Callgrind instruction counts of the whole run, ``proven``
  mode (no timing): ``cyclotomic_25_phi20`` 8.31% fewer,
  ``cyclotomic_27_phi18`` 6.63% fewer, ``cyclotomic_35_phi24`` 3.97% fewer,
  ``cyclotomic_33_phi20`` 3.84% fewer and ``cyclotomic_52_phi24`` 0.30%
  fewer.
- The compact-representation evaluation raises the projected factors at
  each auxiliary prime with one shared square-and-multiply chain over the
  positive exponents and one over the negative exponents, followed by a
  single inversion, instead of one inversion per negative exponent and one
  modular power per factor.  The result is the same reduced polynomial and
  a prime is rejected under the same condition (a merged factor whose
  combined exponent is negative is not invertible), since a product is
  invertible exactly when each factor is.  Outputs are identical on the 166 ``proven`` corpus rows
  that finish within 300 s (and ``cyclotomic_real_163_deg81``) on both
  builds.  Callgrind instruction counts of the whole run, ``proven`` mode
  (no timing): ``cyclotomic_25_phi20`` 13.4% fewer,
  ``cyclotomic_35_phi24`` 20.5% fewer, ``cyclotomic_27_phi18`` 4.8% fewer,
  ``cyclotomic_33_phi20`` 3.1% fewer; hardware user-instruction counts:
  ``cyclotomic_39_phi24`` 21.4% fewer, ``cyclotomic_84_phi24`` 19.6%
  fewer, ``cyclotomic_45_phi24`` 16.8% fewer, ``cyclotomic_56_phi24``
  12.7% fewer, ``cyclotomic_72_phi24`` 9.7% fewer and
  ``cyclotomic_52_phi24`` 6.3% fewer.  No measured row has more
  instructions.
- The shared square-and-multiply chains of the compact-representation
  evaluation, and the product that combines them, divide each product
  by the auxiliary-prime modulus with a precomputed inverse of the
  reversed modulus (FLINT's ``fmpz_mod_poly_mulmod_preinv``), computed
  once per projection call (one element and one prime; it is not shared
  across calls), instead of FLINT's default division, which is schoolbook
  for a modulus of length at most 30 and otherwise recomputes that
  inverse in every division.
  The remainder is unique, so results and rejected primes are unchanged.
  Outputs and profile call counts are identical on the 166 ``proven``
  corpus rows that finish within 300 s on both builds and on
  ``cyclotomic_real_163_deg81``.  Callgrind
  instruction counts of the whole run, ``proven`` mode (no timing):
  ``cyclotomic_35_phi24`` 7.2% fewer, ``cyclotomic_39_phi24`` 6.3% fewer,
  ``cyclotomic_84_phi24`` 4.2% fewer, ``cyclotomic_45_phi24`` 3.8% fewer
  and ``cyclotomic_25_phi20`` 1.0% fewer.
- The reduced evaluation of factored elements at a degree-one root mod p,
  used by the ``proven`` saturation columns, evaluates every distinct factor
  as the sum of its reduced coefficients times a table of the root's powers,
  built once per root, accumulated in one to three words and reduced once,
  instead of a reduced multiply and add per Horner step.  The residues are
  the same, so the columns are unchanged.  Outputs are identical on the
  three measured rows.  Callgrind instruction counts of the class/unit
  transaction, ``proven`` mode (no timing): ``random_d9_h4_s8`` 5.8% fewer,
  ``random_d10_h2_s21`` 4.2% fewer and ``random_d9_h2_s8`` 3.3% fewer.
- The degree-one saturation candidate search computes the index of the
  equation order in the order once per auxiliary-prime scan instead of rebuilding
  the equation order for every candidate prime.  The same auxiliary primes
  are rejected as index divisors, so candidates and results are unchanged:
  the 184 ``grh`` rows and the 179 ``proven`` rows that finish on both
  builds (five time out on both) give identical outputs with timing keys
  removed.  Callgrind instruction counts of the class/unit transaction,
  ``grh`` mode (no timing): ``pure_x6_minus_3`` 12.9% fewer,
  ``pure_x4_minus_3`` 8.1% fewer and ``simplest_cubic_a12`` 1.1% fewer; no
  row gains more than 0.0002%.
- The first root isolation of an ``EmbeddingContext`` above 32 bits now
  isolates the roots at 32 bits with FLINT ``arb_fmpz_poly_complex_roots``,
  refines them to the requested precision from those roots with the
  existing certified refinement, and re-sorts them the way FLINT sorts its
  own output (as Hecke.jl ``acb_root_ctx`` builds its root contexts).
  Polynomials in ``x^k`` for ``k > 1``, a zero constant term, and a failed
  refinement keep full isolation at the requested precision.  Every
  published ball is still certified, accurate to the request and isolating.
  Visible change: complex places whose ``|Im|`` differ by less than balls
  at the requested precision resolve may be ordered differently from
  before.  The documented place-order contract is unchanged: real places
  first, each complex place as its upper root followed by the conjugate,
  indices fixed once set.  No corpus row is affected: the 184 ``grh`` rows
  and the 179 ``proven`` rows that finish on both builds (five time out on
  both) give identical outputs with timing keys removed, the fallback
  never fires and the re-sort never moves a root.  Callgrind instruction
  counts of the class/unit transaction, ``grh`` mode (busy machine; no
  timing): ``hexadecic_x16_minus_x_minus_1_proven`` 3.51% fewer and
  ``nonadecic_x19_minus_x_minus_1_proven`` 3.49% fewer, against
  ``cyclotomic_12_phi4`` 0.012% and ``pure_x4_minus_7`` 0.001% more;
  ``degree_one_proven`` gains 415 instructions and polynomials in ``x^k``
  about 1,000 for the deflation check.
- When the T2 checks or the exact check reject the one-LLL basis of an
  ideal in the LLL relation search, every later ideal of that order in the
  same class-group context now takes the two-LLL route directly, without
  first repeating the one-LLL reduction, its Gram product and its checks;
  only an ideal whose two-LLL reduction fails still makes a one-LLL attempt.
  Before, each ideal made its own one-LLL attempt, so an order outside the
  corpus whose later one-LLL basis passes the checks may now get a
  different, equally valid two-LLL reduced basis.  On the 184 ``grh`` corpus
  rows (``cyclotomic_real_163_deg81`` not run) no order has a one-LLL basis
  accepted after a rejection; the reduced bases, Gram matrices and
  published outputs (timing keys removed) are identical.  Five rows skip
  repeated attempts.  Callgrind instruction counts of the class/unit
  transaction, ``grh`` mode: ``multiquadratic_m3_m5_m7`` 7.83% fewer,
  ``multiquadratic_m23_m31_m47`` 7.53% fewer,
  ``cyclotomic_real_q10_c11_deg10`` 4.93% fewer, ``lmfdb_6_6_49744125_1``
  3.57% fewer, ``lmfdb_8_8_82944000000_1`` 2.85% fewer; no other row
  changes by more than 0.001%.  No timing has been measured.
- The relation residue screen on a maximal order decides a candidate
  generator non-smooth when the factor-base primes over a rational prime
  ``p`` carry less than ``v_p`` of its norm: for an integral generator, a
  prime over ``p`` outside the base then divides it.  Such candidates no
  longer go through a second screen, the principal-ideal Hermite normal
  form and the ideal factorization, which reached the same answer by the
  same leftover test.  Blocks over a divisor of ``[O : Z[theta]]``, blocks
  with a prime that has no residue polynomial, and the numerator of a
  non-integral generator keep the previous path.  Published results are unchanged: ``proven`` outputs
  (165 corpus rows; seven time out on both builds) and ``grh`` outputs (171
  rows; one times out on both), with timing keys removed, are identical.
  Whole-process callgrind Ir of ``proven`` (busy machine; no wall timing)
  drops against commit d60e93ae by 14.75% on
  ``imaginary_quadratic_d10000000799``, 22.50% on
  ``imaginary_quadratic_d100000031``, 2.97% on
  ``imaginary_quadratic_d1000000000271`` and 1.61% on
  ``imaginary_quadratic_d100000000000319``; no other measured row (115
  ``proven`` and 116 ``grh`` rows of degree at most eight) rises by more
  than 0.04%.
- The ``grh`` small-field attempt now retries once (at degree four to twenty)
  when it stalls on relation rank, adding the Galois images of its relations
  (PARI 2.17.3 ``buch2.c`` ``add_rel``) from an internal automorphism finder
  ported from Hecke.jl v0.39.19.  The retry runs only when every rational
  prime of the small base has all its prime ideals in the base.
  ``simplest_quartic_t10`` now publishes on the small base
  (``factor_base_bound`` 264 to 49) instead of the fallback, so its
  ``generator_count``, ``relation_count``, ``relation_kernel_unit_count``,
  ``relation_rank``, ``relation_sources.random_product`` and ``.search``,
  ``skipped_dependent_relation_count`` and ``regulator_radius`` change.
  In whole-process instruction counts (callgrind ``Ir`` only; no wall-time
  claim) that row is 0.831 of the previous count, no row of the 114-row
  ``grh`` corpus rises by more than 0.02% (the largest is about +0.013%), and the geometric mean is 0.9984.
  Published class groups, regulators and labels are unchanged on every row.
- Where that retry can run (degree four to twenty, a base stable under the
  automorphisms, and a field with automorphisms), the ``grh`` small-field
  attempt now stops as stalled after six or more unit extractions that leave the
  unit group below full rank, instead of extending its relations up to its
  relation budget first, and the retry reuses the automorphisms found for
  that check.  The limit (six, set by the entry above; it was eight when
  this stop was first added) is Silex's own: on the 80 measured rows of
  degree four to eight, no attempt that publishes needs more than five such
  extractions.  Every route still publishes only through the same ``grh``
  validation, so the stop changes which existing route publishes, never a
  published class group, regulator or unit rank.  The radius of the
  regulator enclosure, the generators and the units may differ between
  routes.  An input whose first attempt would have published after six
  or more such extractions now runs the retry and then the
  minimum-size fallback, and if both fail it reports the failure of a
  transaction without the small-field attempt.  At this limit no
  measured row reaches the stop on its first attempt:
  ``pure_x4_minus_7`` takes the direct retry above without that attempt,
  and ``simplest_quartic_t10`` publishes on its first attempt after five
  such extractions (the figures of 0.434 for its transaction and 0.503 for
  the whole process were measured when the limit was eight and no longer
  apply).  The stop still guards a field that the three-prime check does
  not send straight to the retry, because its bound does not rule out
  normality.  At limit eight, no other of the 80 rows moved by
  more than 0.001% (``Ir`` only; busy machine, no wall-time claim), and
  the 184 ``grh`` corpus and fixture rows publish identical outputs.
  The unit-rank precheck is not suppressed in the sixth round, so the
  extraction schedule and the representatives may differ on a field that
  reaches it; no measured row does.

- A ``grh`` class/unit transaction on a maximal order of degree two to
  twenty first runs on a smaller factor base: the GRH bound raised to PARI's
  ``nthideal`` of the degree and to the proven generation requirement, with
  no minimum number of prime ideals, as PARI 2.17.3 ``Buchall_param`` sizes
  its base.  The attempt may use at most ``max(L, 2 KC + 2 RU + 5)``
  relations, where ``KC`` and ``L`` are the numbers of prime ideals in the
  smaller and the minimum-size base and ``RU = r1 + r2`` (PARI 2.17.3
  ``buch2.c`` line 3905 stops its small-norm relation search at
  ``2 KC + 2 RU + 5`` relations), and the attempt's candidate cap, eight per budgeted
  relation, bounds the main relation search and each LLL slice (a measured
  Silex budget); if it does not publish, the
  transaction runs on the minimum-size base exactly as before and reports
  only that run's outcome (stage timings and profile counters after a
  fallback include the attempt).  See :doc:`../reference/algorithms_and_sources`.  On 68
  ``grh`` rows (44 of degree one to three, plus controls) every published
  class group, unit rank, regulator, certification and generation record is
  the same as at commit ff3206f0; generators and unit representatives were
  not compared.  32 rows publish on the smaller base, so their
  presentation (generator, relation and kernel counts) differs from before:
  ``imaginary_quadratic_34``, ``_46``, ``_66``, ``_185``,
  ``cyclotomic_3_phi2``, ``imaginary_quadratic_disc3`` and
  ``_disc3_alternate``, ``cyclotomic_4_phi2``, ``real_quadratic_5``,
  ``imaginary_quadratic_47``, ``_14``, ``real_quadratic_210``,
  ``cubic_seeded_h4``, ``cubic_disc23``, ``random_cubic``,
  ``simplest_cubic`` a0, a1, a2, a4, a5, a6, a8 and a10, ``cubic_disc81``,
  ``cubic_x3_minus_2``, ``pure_x3_minus_6``, ``_7`` and ``_10``,
  ``cubic_x3_minus_2x_minus_5``, ``cubic_disc2213``,
  ``supp_imag_quad_10007`` and ``supp_cubic_x3_x_20``.  Callgrind Ir of the
  transaction against ff3206f0 (busy machine; no wall timing): the geometric
  mean over the 44 small rows is 0.486, for example 0.120 on
  ``imaginary_quadratic_34_grh``; the 34 rows that do not try the smaller
  base are within 0.07%.  Two rows were slower because the attempt fails and the
  transaction falls back: ``simplest_cubic_a12`` (``x^3 - 12x^2 - 15x - 1``)
  by 31.8% and ``random_d3_h16_s48`` (``x^3 - 11x^2 - 5x + 16``) by 18.1%;
  the small-index saturation described below rescues ``simplest_cubic_a12``
  in the unreleased state.
  The attempt was first enabled up to degree three; extending it to
  degrees four to eight was measured on 56 ``grh`` rows of those degrees
  plus 36 controls of degree one to three and nine to 24, against commit
  cdbf4064: every published
  class group, unit rank, certification and generation record is the same,
  and the regulator differs only in the radius of its enclosure, on 17 rows
  (for ``quintic_x5_minus_x_minus_1`` the radius is about ``3.5e-20``
  instead of ``1.8e-39``, so ``silex-class-unit-instance`` prints fewer
  digits; the ``proven`` run of that field already gives a radius of
  ``3.1e-20``).  37 rows publish on the smaller base, so their presentation
  differs: ``pure_x4_minus_2`` and ``_5``, ``pure_x5_minus_2``,
  ``pure_x6_minus_5``, ``quartic_disc1856``, ``_35019``, ``_70640`` and
  ``_223479``, ``quartic_x4_minus_x3_minus_x2_plus_2``,
  ``quartic_x4_plus_1``, ``quartic_x4_minus_x_minus_1``,
  ``simplest_quartic`` t1, t2, t4, t5, t6, t7, t8 and t12,
  ``quintic_disc4417``, ``_11119`` and ``_57895``,
  ``quintic_x5_minus_x_minus_1``, ``septic_x7_minus_x_minus_1``,
  ``cyclotomic_5_phi4``, ``_7_phi6``, ``_9_phi6``, ``_12_phi4``,
  ``_15_phi8`` and ``_16_phi8``, ``biquadratic_v4_disc7056``,
  ``multiquadratic_m1_m3_p5``, ``random_d4_h8_s41``,
  ``lmfdb_6_6_46411625_1``, ``lmfdb_6_6_49744125_1``,
  ``lmfdb_8_0_64000000_3`` and ``lmfdb_8_8_73116160000_2``.  Callgrind Ir
  of the transaction (busy machine; no wall timing): the geometric mean over
  the 56 rows is 0.634 (degree four 0.642, five and six 0.533, seven and
  eight 0.776), for example 0.167 on ``cyclotomic_7_phi6``; the 10 rows
  that do not try the smaller base are within 0.05%, and the controls are
  unchanged.  Nine rows were slower because the attempt did not reach a
  full-rank unit group within its budget and the transaction fell back (the
  later change to the attempt's relation budget, first entry under Changed,
  lets ``pure_x5_minus_3`` and ``pure_x4_minus_7`` publish on the small
  base; ``pure_x4_minus_3`` and ``pure_x6_minus_3`` were published on the
  small base even before that change, so none of these four falls back now, and
  their figures below are stale): ``simplest_quartic_t10``
  (``x^4 - 10x^3 - 6x^2 + 10x + 1``) by 225% (no longer among the fallback
  rows in a later measurement), ``pure_x6_minus_3`` by 47%,
  ``pure_x5_minus_3`` by 43%, ``pure_x4_minus_7`` by 38%,
  ``pure_x4_minus_3`` by 32%, ``pure_x8_minus_5`` by 28%,
  ``quartic_disc1208000`` by 19%, ``random_d4_h16_s59`` by 17% and
  ``pure_x5_minus_7`` by 6.5%.
  Raising the attempt's relation budget from ``L`` to the reference count
  above was measured on 112 ``grh`` rows (the 56 rows of degree four to
  eight, rows of degree one to three and controls) against commit
  3222ddcf: every published class group, unit rank, regulator,
  certification and generation record is the same.  Five rows that fell
  back now publish on the smaller base, so their presentation and factor
  base bound differ (and on ``pure_x8_minus_5`` the regulator radius):
  ``random_d3_h16_s48``, ``pure_x5_minus_7``, ``pure_x8_minus_5``,
  ``quartic_disc1208000`` and ``random_d4_h16_s59``.  Their callgrind Ir
  ratios are 0.748, 0.304, 0.777, 0.862 and 0.849; the other 107 rows
  are within 0.002%.
  Inputs whose ``max_relations`` or candidate caps made such a ``grh`` run
  fail can now succeed when the smaller-base attempt completes within them.
  When the smaller-base attempt's relation search stalls after a failed
  validation with index bound ``idx``, ``1 < idx < 20``, the attempt now
  saturates its units at the primes below ``2 idx`` and repeats the same
  validation before falling back (the small-index loop of Hecke v0.38.6
  ``Clgp.jl:_class_unit_group``, until now run only for ``unknown``
  requests).  Measured on the same 112 ``grh`` rows against commit
  8057d1c1: every published class group, unit rank, regulator midpoint,
  certification and generation record is the same.  Three rows that fell
  back now publish on the smaller base, so their presentation (generator,
  relation, kernel and saturation-relation counts) and factor base bound
  differ, and on ``simplest_cubic_a12`` the regulator radius:
  ``simplest_cubic_a12``, ``pure_x6_minus_3`` and ``pure_x4_minus_3``.
  Their callgrind Ir ratios are 0.389, 0.805 and 0.734 (busy machine; no
  wall timing); the other 109 rows give identical outputs and Ir within
  0.004%.
  Extending the attempt from degree eight to degrees nine to twelve (where
  the Galois-image retry and the early stall above now also apply) was
  measured on the 184 ``grh`` corpus and fixture rows against commit
  356ccbf0: every published class group, regulator midpoint,
  certification, proof-status, generation and failure record is the same,
  and only 17 rows of degree nine to twelve change.  They publish on the
  smaller base, so ``factor_base_bound`` and the presentation
  (``generator_count``, ``relation_count``, ``relation_rank``,
  ``relation_kernel_unit_count``, ``relation_sources.random_product``, and
  on some rows ``skipped_dependent_relation_count``,
  ``relation_sources.search`` and ``.large_prime_match``) differ:
  ``nonic_x9_minus_x_minus_1_proven``, ``decic_x10_minus_x_minus_1_proven``,
  ``undecic_x11_minus_x_minus_1_proven``,
  ``duodecic_x12_minus_x_minus_1_proven``, ``random_d9_h2_s8_proven``,
  ``random_d9_h4_s8_proven``, ``random_d10_h2_s21_proven``,
  ``random_d10_h2_s34_proven``, ``random_d12_h2_s11_proven``,
  ``random_d12_h2_s16_proven``, ``pure_x12_plus_7``,
  ``cyclotomic_11_phi10``, ``_13_phi12``, ``_21_phi12``, ``_28_phi12`` and
  ``_36_phi12``, and ``cyclotomic_real_23_deg11``.  On 10 of them (the
  four ``x^n - x - 1`` rows, the ``random_`` rows other than
  ``random_d12_h2_s16_proven``, and ``pure_x12_plus_7``) the regulator
  radius (``unit_group.regulator_radius``) differs, for example
  ``2.74e-37`` to ``2.68e-37`` on ``nonic_x9_minus_x_minus_1_proven``.  No
  row falls back; three rows of those degrees keep the minimum-size base
  because the smaller base is not smaller.  Callgrind Ir of the
  transaction (busy machine; no wall timing) over the 20 rows of degree
  nine to twelve falls 13.10%, for example by 47.64% on
  ``decic_x10_minus_x_minus_1_proven``.  Three rows are
  slower, on a smaller base that needs more relation work:
  ``cyclotomic_11_phi10`` by 4.34%, ``cyclotomic_21_phi12`` by 3.51% and
  ``random_d12_h2_s11_proven`` by 2.59%.
  Extending it further to degrees 13 to 20 adds a guard there: a field
  keeps the minimum-size base when it looks Galois (at four primes ``p``
  from 101 up at which the defining polynomial is squarefree, all its
  irreducible factors modulo ``p`` have one degree) and its discriminant
  has two or more distinct prime factors.  The guard runs only while the
  smaller base can still be smaller, and it only chooses the base: a
  misclassified field runs on the other base.  Measured on the 184 ``grh``
  corpus and fixture rows against commit 8522a194, every published class
  group, unit group, regulator midpoint, certification, generation and
  failure record is the same, and 15 rows of degree 13 to 20 change.  They
  publish on the smaller base, so ``factor_base_bound`` and the
  presentation counts above differ:
  ``tridecic_x13_minus_x_minus_1_proven``,
  ``tetradecic_x14_minus_x_minus_1_proven``,
  ``quindecic_x15_minus_x_minus_1_proven``,
  ``hexadecic_x16_minus_x_minus_1_proven``,
  ``septendecic_x17_minus_x_minus_1_proven``,
  ``octodecic_x18_minus_x_plus_1_proven``,
  ``nonadecic_x19_minus_x_minus_1_proven``, ``cyclotomic_17_phi16``,
  ``_19_phi18``, ``_27_phi18`` and ``_32_phi16``, and
  ``cyclotomic_real_29_deg14``, ``_31_deg15``, ``_37_deg18`` and
  ``_64_deg16``.  On the seven ``x^n - x - 1`` and ``x^18 - x + 1`` rows
  the regulator radius differs, for example ``2.2749e-35`` to
  ``2.2781e-35`` on ``tridecic_x13_minus_x_minus_1_proven``.  No row falls
  back.  ``cyclotomic_40_phi16``, ``_48_phi16``, ``_60_phi16`` and
  ``_33_phi20`` keep the minimum-size base by the guard, and
  ``cyclotomic_25_phi20``, ``_44_phi20`` and ``cyclotomic_real_41_deg20``
  because the smaller base is not smaller.  Callgrind Ir of the
  transaction (busy machine; no wall timing) over the 22 rows of degree 13
  to 20 falls 11.58%, for example by 42.09% on
  ``hexadecic_x16_minus_x_minus_1_proven``; the 13 rows of degree 21 to 40
  are unchanged (within 0.001%).  Eight rows are slower.  Four publish on
  a smaller base that needs more relation work:
  ``cyclotomic_real_37_deg18`` by 12.05%, ``cyclotomic_real_31_deg15`` by
  7.24%, ``cyclotomic_real_29_deg14`` by 6.49% and
  ``quindecic_x15_minus_x_minus_1_proven`` by 0.61%.  Four pay for the
  guard and keep the minimum-size base: ``cyclotomic_33_phi20`` by 0.86%,
  ``cyclotomic_40_phi16`` by 0.85%, ``cyclotomic_48_phi16`` by 0.61% and
  ``cyclotomic_60_phi16`` by 0.33%.  The other rows of degree 13 to 20 that
  keep the minimum-size base move by less than 0.01%.
- A ``proven`` paired class/unit transaction of degree three or higher with a
  nonzero ``zeta_bf_max_cutoff`` no longer computes the Belabas--Friedman
  audit for a certify step that cannot succeed: while no unconditional
  analytic check is recorded and either the units are not proven or relation
  saturation is not verified, that step failed and rolled back every
  certification field, so its audit value was never used.  Results, failure
  cases, labels and proof records are unchanged: ``proven`` outputs of the
  127 corpus rows of degree three or higher and unit rank at least two that
  finish within 30 s, with timing keys removed, are identical.  Callgrind Ir
  of the whole ``silex-class-unit-instance`` process against commit ccedbd2f
  (busy machine; no wall timing): ``simplest_cubic_a10`` drops from 68.41M to
  31.06M (-54.60%), ``pure_x4_minus_2`` from 72.20M to 34.63M (-52.03%), and
  ``quintic_disc11119_proven`` from 101.11M to 67.50M (-33.24%).
- The exact count of reduced forms of a fundamental imaginary quadratic
  discriminant (the ``proven`` route for ``|D| < 2^54`` and the ``grh`` route
  below ``2^34``) keeps the square roots of ``D`` modulo each prime power
  from its FLINT ``n_sqrtmod_primepow`` calls and, for ``4a^2 >= |D|``,
  builds the roots modulo ``4a`` by the Chinese remainder theorem from them,
  with ``4a`` factored by a sieve, instead of calling ``n_factor`` and
  ``n_sqrtmodn`` for every such ``a``.  The roots, and so the counts, are the
  same: the count equals that of commit 6dd17810 on 92,132 fundamental
  discriminants (every one with ``|D| <= 300000`` and others up to
  ``2^44``), and ``proven`` and ``grh`` outputs of nine imaginary quadratic
  rows, timing keys removed, are identical.  Callgrind Ir against commit
  6dd17810 (busy machine; no wall timing): the count on
  ``imaginary_quadratic_d10000000799`` drops from 39.30M to 21.23M, and the
  whole ``grh`` run by 21.32% (``proven`` 1.64%); on
  ``imaginary_quadratic_d100000031`` the count drops from 3.65M to 2.07M and
  the ``grh`` run by 5.08% (``proven`` 0.58%).

- ``logarithmic_embedding`` logs every place at no more than the working
  precision equal to the least relative accuracy over the places plus
  that place's own exponent bit length plus ``MAG_BITS`` (FLINT's
  ``arb_log`` cap, applied with the least accuracy), instead of logging accurately known
  places at the full evaluation precision.  A large real quadratic unit
  evaluated at 524288 bits keeps only a few thousand correct bits in its
  tiny conjugate, so its large conjugate was logged at 524288 bits for no
  gain.  Every entry is still a rigorous enclosure of the log, and the
  added rounding stays below the radius the least accurate place already
  carries.  ``proven`` outputs (167 corpus rows) are identical, including
  ``regulator_radius``; ``grh`` outputs (171 rows) are identical except one
  rigorous enclosure: ``cyclotomic_real_41_deg20``'s
  ``unit_group.regulator_radius`` widens from 4.3932e-27 to 4.5486e-27
  (regulator unchanged).  Timing keys are removed and the rows that time
  out do so on both builds.  Whole-process callgrind Ir (busy machine)
  drops against commit 034d35f8 by 21.24% on
  ``real_quadratic_d1000000000009`` and 6.49% on
  ``real_quadratic_d100000000000009`` (``proven``); no other measured row
  (161 ``proven``, 171 ``grh``) changes by more than 0.04%.

- The ``grh`` residue screen of smooth generator candidates converts the
  integral generator to an order element once and reuses it for the
  residue-polynomial test and the valuation work, tests the residue
  polynomial before allocating the valuation cache, and ``Ideal::contains``
  reads the element coordinates in place instead of copying them.  Results,
  failure cases and the stored ideals are unchanged: ``grh`` outputs (171
  corpus rows, one times out on both builds) and ``proven`` outputs (166
  rows, six time out on both), with timing keys removed, are identical.
  Callgrind Ir against commit 034d35f8 (busy machine; no wall timing): the
  timed transaction of ``cyclotomic_real_q10_c11_deg10`` ``grh`` drops from
  823.81M to 792.73M (-3.77%; whole process -2.74%).  Over all 171 ``grh``
  rows no row rises, the largest drop is 5.6% (``pure_x6_minus_5``); over
  the 161 ``proven`` rows under the 20 s cap no row rises by more than
  0.03% and the largest drop is 5.48% (``multiquadratic_m1_m3_p5``).

- ``ClassGroupContext::publish_presentation`` republishes into the storage
  of the presentation that the last relation append discarded, and takes
  the relation rows and basis it forms instead of copying them.  When the
  Hermite normal form basis of the relation lattice is unchanged, only the
  relation rows are replaced: the Smith form, transforms and invariants
  depend on the basis alone.  The published presentation and every failure
  case are unchanged.  ``grh`` outputs (171 corpus rows) and ``proven``
  outputs (166 rows), with timing keys removed, are identical; the rows
  that time out do so on both builds.  Whole-process callgrind Ir of
  ``grh`` against main commit 6dd17810 drops by 9.12% on
  ``simplest_cubic_a12`` (115.38M to 104.86M) and 3.58% summed over eight
  small degree 2 and 3 rows (563.12M to 542.94M); every one of those rows
  is down.

- ``Ideal::add`` stores the Hermite normal form of the sum of two ideals of
  one order without the closure test that multiplies every pair of basis
  elements: a sum of ideals is an ideal, so the test cannot fail there.
  Builds with assertions enabled still run it.  The stored ideal, its norm
  and every failure case are unchanged.  This speeds up the degree-one prime
  ideals built for the proven unit-saturation proof.  ``proven`` outputs
  (167 corpus rows) and ``grh`` outputs (171 rows), with timing keys
  removed, are identical; the rows that time out do so on both builds.
  Whole-process callgrind Ir of ``proven`` (busy machine) drops against
  commit 2eef3e90 by 19.74% on ``multiquadratic_p5_m7_m11`` (25.3% in the
  class/unit computation after the maximal order), 20.39% on
  ``multiquadratic_m3_m5_m7``, 30.44% on ``cyclotomic_60_phi16`` and 36.16%
  on ``tridecic_x13_minus_x_minus_1_proven``, and by more than 5% on 58 of
  161 measured rows; ``grh`` drops by at most 1.41%, and no measured row
  rises by more than 0.01%.

- The unit stage of a relation-based class/unit computation starts its
  embedding context from a copy of the certified roots the order's own
  embedding context already isolated for the Minkowski rows of the relation
  search, instead of isolating the roots of the defining polynomial a
  second time.  The copy keeps that context's place order and precision;
  requests above it refine the copied roots as before, and the unit stage
  isolates on first use when the order context has no roots.  ``grh``
  outputs, with timing keys removed, are identical on 171 corpus rows
  (``cyclotomic_real_163_deg81`` times out on both), including
  ``regulator_radius``; no output field changed.  Whole-process callgrind Ir
  of ``grh`` (busy machine) drops by 9.05% on ``cyclotomic_39_phi24`` and
  6.91% on ``random_d12_h2_s16_proven`` against commit 8fe8c171, and by
  6.90% on ``cyclotomic_real_37_deg18`` and 3.62% on
  ``hexadecic_x16_minus_x_minus_1_proven`` against commit eecd18e0; no
  measured row is slower.
- The cached Hensel valuation of a prime ideal with residue degree one and
  ramification index one on an equation order now evaluates the element
  at the lifted p-adic root of the defining polynomial (Newton lifting,
  Cohen, GTM 138, Section 3.5) instead of reducing modulo the lifted linear
  factor.  The valuations are bit-for-bit those of the generic path.
  Only maximal equation orders (prime ideals with residue degree and
  ramification index one) take the new route; other orders and primes keep
  their existing path.  Outputs are identical on the proven and grh corpora with timing
  keys removed (171 grh rows and 167 proven rows; the rows that time out
  on both builds are excluded).  Measured in Ir only, on a busy machine:
  ``imaginary_quadratic_d10000000799`` proven falls 13.08% (1,229.0M to
  1,068.2M) and ``real_quadratic_d10000000005`` proven 5.06% against
  commit c32b5e95.  Across all
  171 grh rows and the 158 proven rows under 10 s, no row rises more than
  0.13%.  No wall-clock claim is made.
- The ``grh`` index bound used by validation now computes a refined
  Belabas-Friedman value (Theorem 7, target denominator ``max(8, 2B)``)
  before the default ``hR`` computation and stops there when the enclosure
  holds a single integer index; otherwise the default value decides as
  before.  Regulators, class groups, units, labels and published bounds are
  unchanged on the 172-row grh corpus.  On 18 rows only
  ``class_group.zeta_bf_proof_record`` (cutoff, error_bound, work_precision)
  differs: ``cubic_disc1080004_proven``, ``cyclotomic_48_phi16``,
  ``cyclotomic_7_phi6``, ``imaginary_quadratic_d100000000000319``,
  ``lmfdb_6_6_49744125_1``, ``lmfdb_8_8_73116160000_2``,
  ``multiquadratic_m3_m5_m7``, ``nonadecic_x19_minus_x_minus_1_proven``,
  ``pure_x4_minus_7``, ``pure_x5_minus_7``, ``pure_x6_minus_3``,
  ``pure_x8_minus_3``, ``quintic_disc401370255_proven``,
  ``quintic_x5_minus_x_minus_1_proven``, ``random_d10_h4_s27_proven``,
  ``real_quadratic_d100000001``, ``simplest_cubic_a0``, ``simplest_cubic_a12``.
  Whole-process callgrind Ir (busy machine) drops by 13.03% on
  ``simplest_cubic_a12``, 17.16% on ``simplest_cubic_a0`` and 22.70% on
  ``pure_x4_minus_7``.  Where the refined value is unavailable the step is
  wasted work, so these ``grh`` rows are slower, accepted by decision for
  now: ``imaginary_quadratic_d100000000000319`` (+10.23%),
  ``cyclotomic_real_q10_c11_deg10`` (+3.77%), ``cyclotomic_37_phi36``
  (+0.91%), ``real_quadratic_d10000000005`` (+21.99%) and
  ``real_quadratic_d1000000000009`` (+29.29%).  A later change is planned to
  recover them.

- The refined ``grh`` index-one value is skipped when the coarse value's
  audit proves that no cutoff up to the default maximum reaches its target:
  a ball-arithmetic lower bound on the Belabas-Friedman Theorem 7 bound
  from the coarse cutoff to the maximum, with the prime-ideal sum past the
  coarse cutoff bounded above, is at least ``1/q - 2^-20``.  The default
  ``hR`` then decides as before.  ``grh`` outputs, with timing keys
  removed, are identical on 171 corpus rows (``cyclotomic_real_163_deg81``
  times out on both).  Whole-process callgrind Ir of ``grh`` (busy machine)
  drops by 18.08% on ``real_quadratic_d10000000005``, 22.74% on
  ``real_quadratic_d1000000000009`` and 0.89% on ``cyclotomic_37_phi36``.
  Rows that reach the refined value without a proven failure pay for the
  test: ``cubic_disc1080004_proven`` (+0.32%), ``simplest_cubic_a0``
  (+0.27%), ``real_quadratic_d100000001`` (+0.21%),
  ``quintic_x5_minus_x_minus_1_proven`` (+0.21%),
  ``quintic_disc401370255_proven`` (+0.20%), ``cyclotomic_7_phi6``
  (+0.16%), ``pure_x5_minus_7`` (+0.16%), ``pure_x4_minus_7`` (+0.16%),
  ``lmfdb_6_6_49744125_1`` (+0.15%), ``simplest_cubic_a12`` (+0.15%),
  ``pure_x6_minus_3`` (+0.12%), ``pure_x8_minus_3`` (+0.11%),
  ``cyclotomic_real_q10_c11_deg10`` (+0.08%), ``random_d10_h4_s27_proven``
  (+0.07%), ``imaginary_quadratic_d100000000000319`` (+0.07%),
  ``cyclotomic_48_phi16`` (+0.06%), ``lmfdb_8_8_73116160000_2`` (+0.04%),
  ``multiquadratic_m3_m5_m7`` (+0.04%) and
  ``nonadecic_x19_minus_x_minus_1_proven`` (+0.03%).

- The ``grh`` index bound used by validation now stops at the coarse
  Belabas-Friedman index-one value when that value does not show index one
  but its index enclosure already holds a single integer; the refined value
  and the default ``hR`` are then not computed.  Otherwise the refined value
  and the default ``hR`` decide as before.  ``grh`` outputs, with timing
  keys removed, are identical on 171 corpus rows and the 15 fixture-only
  test fields, including published index bounds and
  ``class_group.zeta_bf_proof_record`` (``cyclotomic_real_163_deg81``
  times out on both).  Whole-process callgrind Ir of ``grh`` (busy
  machine, single runs; baseline Ir varies by up to about 2% between runs
  on these rows) drops by about 33% on ``real_quadratic_d100000001``,
  about 25% on ``imaginary_quadratic_d100000000000319``, about 18% on
  ``quintic_disc401370255_proven``, about 17% on
  ``cubic_disc1080004_proven`` and about 1% to 13% on 12 further rows
  that reach the refined step.  No row is slower by more than 0.02% in
  these runs.

- The ``grh`` index bound used by validation now keeps the coarse
  Belabas-Friedman bound when the coarse index enclosure shows an index of
  at least 2, instead of scanning for the narrower refined value (the
  default ``hR`` is still used when the coarse bound is 2^19 or more).  The
  kept bound can be looser than before (``cyclotomic_5_phi4``: 16 to 20,
  so the ``< 20`` small-index saturation step no longer runs for it), and
  the bound is still an upper bound on the index, so acceptance, labels and
  results are unchanged.  ``grh`` outputs with timing keys removed are
  identical on 183 of 184 corpus rows; on
  ``cyclotomic_real_q10_c11_deg10`` only ``class_group.zeta_bf_proof_record``
  changes, now recording the coarse cutoff, precision and error bound.
  Callgrind Ir of ``grh`` drops by 13.9% on ``nonadecic_x19_minus_x_minus_1_proven``,
  9.6% on ``cyclotomic_real_q10_c11_deg10``, 20.6% on ``pure_x6_minus_3``
  and 12.3% on ``cyclotomic_5_phi4``; no row is slower by more than
  0.003%.

- The ``grh`` Belabas-Friedman Theorem 7 cutoff scan now screens each
  ``cutoff += 9`` step with a double-precision lower bound on the Theorem 7
  bound and skips the Arb evaluation when that lower bound, with a relative
  safety margin of ``2^-30``, is above the target.  A cutoff is still
  accepted only on the Arb bound, so the selected cutoffs, bounds and prime
  sums are those of the unscreened scan; a failure of the bound on ``delta``
  is detected at the same step as before.  ``grh`` outputs, with timing
  keys removed, are identical on 171 corpus rows and the 15 fixture-only
  test fields (``cyclotomic_real_163_deg81`` times out on both), and a
  build that also evaluates every skipped step in Arb found none below the
  target.  Whole-process callgrind Ir of ``grh`` (single runs) drops by
  4.26% on ``nonadecic_x19_minus_x_minus_1_proven``, 3.66% on
  ``cyclotomic_real_q10_c11_deg10`` and 0.81% on
  ``hexadecic_x16_minus_x_minus_1_proven``; no row measured is slower.
  No wall-clock claim is made.

- The residue degrees that the defining-polynomial route reads from the
  distinct-degree factorization modulo ``p``
  (``nmod_poly_factor_distinct_deg``) are now kept with the maximal order,
  so the ``grh`` factor-base bound search, the norm-bounded factor-base
  build and the Belabas-Friedman index-one sums factor each ``p`` once per
  order instead of once per phase.  Index and discriminant divisors,
  cyclotomic closed forms and the root counts of degrees 1 to 3 are not
  stored.  ``grh`` outputs, with timing keys removed, are identical on 171
  corpus rows (``cyclotomic_real_163_deg81`` times out on both).
  Whole-process callgrind Ir of ``grh`` (busy machine, single runs) drops
  by 5.98% on ``random_d12_h2_s16_proven``, by 6.15% on
  ``octodecic_x18_minus_x_plus_1_proven``, and by 1% to 6% on 81 rows in
  all; no row is slower by more than 0.03%.

- ``Ideal::multiply`` on a maximal order, when the two-generator search for
  the product fails, now takes a modular Hermite normal form of the ``n^2``
  basis products modulo the product of the two ideal minima
  (``fmpz_mat_hnf_modular_eldiv``) instead of an exact HNF; the modulus lies
  in the product ideal, so the result is the same unique HNF.  ``grh``
  outputs, with timing keys removed, are identical on 60 corpus rows.
  Whole-process callgrind Ir of ``grh`` (busy machine) drops by 5.15% on
  ``multiquadratic_m23_m31_m47``; ``multiquadratic_m3_m5_m7`` and
  ``multiquadratic_p5_m7_m11`` do not reach the fallback and are unchanged.

- ``ClassGroupContext`` no longer deep-copies the relation module's HNF
  checkpoint into the row module on every relation publish; the checkpoint
  is lent by exchange and taken back before the next change.  HNF contents
  and rebuild order are unchanged, and ``grh`` outputs and relation logs are
  identical on 171 corpus rows.  Whole-process callgrind Ir of ``grh`` (busy
  machine) drops by 4.08% on ``simplest_cubic_a12`` (1.67% on
  ``simplest_cubic_a5``, 0.68% on ``lmfdb_8_8_73116160000_2``).


- ``proven`` class/unit computations on an imaginary quadratic field with
  ``2^44 <= |D| < 2^54`` count the reduced forms of the fundamental
  discriminant ``D`` for the exact class number ``h(D)``, as below ``2^44``,
  instead of taking it from the class number formula (the cutoff
  ``imaginary_quadratic_count_max_abs_discriminant_bits`` moves from ``2^44``
  to ``2^54``).  With the routes forced, the count costs 4.8 to 6.5 times
  fewer instructions than the formula on the whole computation at every
  ``|D|`` measured from ``1e14`` to ``1e17``.  Its memory grows like
  ``sqrt(|D|)`` while the formula's stays near 40 MB: the peak resident set
  is 49 MB at ``|D| = 1e14`` and 391 MB at
  ``D = -18014398509481979``, just below the new cutoff; ``2^54`` keeps it
  under the 461 MB that FLINT's listing of a non-fundamental ``D`` reaches
  below ``2^44``.  Outputs (the full instance JSON without timings) and
  labels are unchanged on ``imaginary_quadratic_d100000000000319``, on
  ``|D| = 18000000000003`` and on ``D = -18014398509481979``, and the count
  and the formula agree at ``D = -(2^44 + 3)`` and ``D = -(2^50 + 3)``.
  Callgrind Ir of the class/unit computation of
  ``imaginary_quadratic_d100000000000319`` (``proven``) drops by 84.8% (363.19G to 55.29G).
  A non-fundamental ``D``, which no maximal order has, keeps the listing
  below ``2^44`` and from ``2^44`` on gets no ``h(D)``: the internal class
  number routine refuses it instead of evaluating the formula, whose
  ``L(1, chi_D)`` enclosure holds only for a fundamental ``D``.  See
  :doc:`../development/class_number_route_cutoff`.

- The class-group relation search no longer factors a generator candidate
  that generates the same ideal as a generator it already stored on the
  duplicate-skipping path.  Two nonzero integral elements with equal absolute
  norm generate the same ideal exactly when their quotient lies in the order, so the
  search keys stored generators by absolute norm, checks the quotient, and
  counts the candidate as a skipped dependent relation exactly as the
  duplicate-row skip did.  Results and counters are unchanged.  Callgrind
  instruction counts over ten small grh rows fall by 3.69% in total; the rows
  ``pure_x4_minus_7`` (+0.30%), ``imaginary_quadratic_34_grh`` (+0.24%) and
  ``imaginary_quadratic_d10000000799`` (+0.10%) are slightly slower.

- That stored-generator check now runs only on orders of degree at most 7.
  Each stored generator it prepares costs a matrix inverse of size ``n``,
  and in fields with many conjugates of equal norm, such as cyclotomic
  fields, most checks find no match, so above degree 7 it cost more than
  the factoring it saved: up to twice the instructions of the whole
  computation.  Results and counters are unchanged, and ``grh`` outputs
  with timing keys removed are identical on 171 corpus rows.  Callgrind
  instruction counts of ``grh`` (busy machine) return to their level before
  the check on ``cyclotomic_64_phi32`` (3,895.7M to 1,875.4M, -51.9%) and
  ``cyclotomic_real_136_deg32`` (13,204.7M to 5,683.4M, -57.0%), and fall by
  10.9% on ``cyclotomic_39_phi24`` and 2.8% on
  ``random_d12_h2_s16_proven``.  Orders of degree at most 7, including the
  ten rows above, keep the check and its savings.  The seven corpus rows of
  degree 8 to 10 that gained from the check lose that gain and are slower:
  ``octic_x8_minus_x_minus_1_proven`` (+1.59%),
  ``nonic_x9_minus_x_minus_1_proven`` (+1.53%),
  ``decic_x10_minus_x_minus_1_proven`` (+0.83%),
  ``lmfdb_8_8_82944000000_1`` (+0.83%), ``lmfdb_8_8_73116160000_2``
  (+0.68%), ``lmfdb_8_0_64000000_3`` (+0.27%) and
  ``cyclotomic_real_q10_c11_deg10`` (+0.18%).

- The saturation proof scans (the stable scan and the proof-prime
  selectors) update the ``ell``-character kernel when a column is appended,
  intersecting the previous kernel with the new character as Hecke
  ``compute_candidates_for_saturate`` does, instead of recomputing
  ``fmpz_mod_mat_nullspace`` on the whole proof matrix.  The update keeps the
  basis FLINT's nullspace publishes, row for row (the unique kernel basis
  that is the identity on the non-pivot columns of the reduced row echelon
  form), and a multiword ``ell`` still takes the full recomputation.
  Kernels, certification and stability counts are unchanged: ``proven``
  outputs (the full instance JSON without timings) and every profiling
  counter are identical on 13 corpus rows of degree 3 to 12.  Callgrind Ir
  of the ``proven`` class-unit computation (busy machine) drops by 6.06% on
  ``random_d9_h4_s8`` and 4.75% on ``random_d10_h2_s21``.

- The exact class number ``h(D)`` of an imaginary quadratic maximal order
  with ``|D| < 2^44`` (the ``proven`` route, and the ``grh`` route below
  ``2^34``) counts the reduced forms of the fundamental discriminant ``D``
  without building them: a sum over ``a <= sqrt(|D| / 3)`` of half the number
  of square roots of ``D`` modulo ``4a``, from FLINT ``n_sqrtmod_primepow``
  per prime power, with the reduced-form test applied to the roots from
  ``n_sqrtmodn`` only when ``4a^2 >= |D|`` (Cohen, GTM 138, Proposition
  5.3.3, Lemma 5.3.4, Theorem 1.3.9).  A non-fundamental ``D`` keeps the
  listing of FLINT ``qfb_reduced_forms``.  Class numbers and labels are
  unchanged: the count equals the listing on every fundamental
  ``|D| <= 2e5``, and ``proven`` and ``grh`` outputs (the full instance JSON
  without timings) are identical on the 8 imaginary-quadratic corpus rows.
  Memory falls from the stored forms to about 5 bytes per ``a``.  Callgrind
  Ir of the class-unit computation of
  ``imaginary_quadratic_d10000000799`` drops by 17.6% (``proven``) and 78.4%
  (``grh``).  See "Class groups and order units" in
  :doc:`../reference/algorithms_and_sources`.

- The good-prime step of ``roots_of_unity`` reads the gcd of the residue
  degrees above each prime from FLINT's word-size distinct-degree
  factorization (``nmod_poly_factor_distinct_deg``), as PARI's ``guess_roots``
  reads it from ``Flx_nbfact_by_degree``, instead of a full multiprecision
  ``fmpz_mod_poly`` factorization.  The gcd is the same for every prime, so
  ``w`` and its generator are unchanged; ``grh`` outputs, including ``w``,
  are identical on 23 corpus rows.  Callgrind Ir per prime drops from about
  478k to 74k, and the ``grh`` class-unit computation of
  ``multiquadratic_m3_m5_m7`` (busy machine) drops by 3.22% (0.80% on
  ``multiquadratic_m23_m31_m47``; ``cyclotomic_23_phi22`` is unchanged).

- The stable scan's columns, when they reduce the distinct unit factors
  modulo ``q``, now reduce each stored coefficient and denominator inline
  when it is a word-size integer smaller in magnitude than ``q``, and they
  skip the modular power for exponents ``1`` and ``-1`` when the base is
  already reduced; every other input takes the same FLINT calls as before.  Residues and
  results are unchanged: ``proven`` outputs (the full instance JSON without
  timings) are identical on 13 corpus rows of degree 3 to 12.  Callgrind Ir
  of the ``proven`` instance (busy machine) drops by 7.07% on
  ``random_d9_h4_s8``, 4.58% on ``random_d10_h2_s21`` and 1.68% on
  ``pure_x12_plus_7``.

- The ``proven`` factor-base honesty witness search forms the reduced basis
  rows and the Gram matrix of each witness ideal's T2 setup in double
  precision, and falls back to the Arb setup when a value is not finite, a
  reduced-basis entry exceeds ``2^53``, the Gram-Schmidt pivot test fails, the
  product of the Gram-Schmidt pivots differs
  from the exact lattice determinant ``|disc(O)| N(I)^2`` by more than
  ``2^-20`` in ``log2`` (cancellation in the double rows, as on
  ``multiquadratic_m23_m31_m47``, which keeps its earlier enumeration counts),
  no rounding scale passes the LLL bound test, or the enumeration of the
  double-row data finds no witness (the ideal is then enumerated again from the
  Arb data).  ``grh`` relation search is unchanged.
  Every witness is still verified exactly, so the route only orders the
  candidates; the generators, twist counts and relation or witness bookkeeping
  counts may differ from earlier builds on some ideals, with equally valid
  outputs.  Callgrind Ir of the ``proven`` instance (busy machine) drops by
  9.40% on ``random_d9_h4_s8``, 8.74% on ``random_d10_h2_s21`` and 10.61% on
  ``pure_x12_plus_7``, with identical certification fields.  No timing has
  been measured.

- The finite-ideal T2 enumeration setup (``proven`` factor-base honesty
  witnesses and ``grh`` relation search) no longer forms an Arb Cholesky
  factor of each reduced basis's Gram matrix.  Its LLL bound test takes the
  determinant from the exact ``|disc(O)| N(I)^2``, as Hecke's ideal LLL
  does, and positive definiteness comes from the double-precision
  Gram-Schmidt test the enumeration already ran.  Only the choice of reduced
  basis can be affected; every enumerated element is still verified exactly.
  Callgrind Ir of the ``proven`` instance (busy machine) drops by 2.23% on
  ``random_d9_h4_s8``, 2.30% on ``random_d10_h2_s21`` and 3.18% on
  ``pure_x12_plus_7``, with identical outputs.

- The T2 witness search of the ``proven`` factor-base honesty check starts
  its per-ideal basis setup (LLL, Gram matrix and its Gram-Schmidt data) at 100
  bits instead of 200, the start precision of Hecke's unconditional
  class-group proof; it keeps the retry at 1.2 times the precision up to
  1000 bits.  ``grh`` relation search keeps its 200-bit start.  Every witness
  is still verified exactly, so the precision only orders the candidates.
  ``proven`` outputs are identical on the 165 corpus rows that finish within
  120 s on both builds (classes, regulators, labels and the full instance
  JSON without timings); ``cyclotomic_real_q10_c11_deg10`` needs two more
  precision retries (206 basis setups instead of 204).  Callgrind Ir of the
  ``proven`` instance (busy machine) drops by 4.86% on ``random_d9_h4_s8``,
  4.88% on ``random_d10_h2_s21``, 5.32% on ``pure_x12_plus_7`` and 1.81% on
  ``cyclotomic_real_q10_c11_deg10``.

- ``decompose_prime`` records on the order when its search for a monogenic
  generator (an element whose powers form a basis of the order) has tested
  every candidate and found none, and skips the search for later primes of
  that order.  The search depends only on the order's basis, so it would fail
  again; a search that finds a generator is not recorded.  The analytic
  Belabas-Friedman sums of a ``grh`` computation also read the residue
  degrees of an index-divisor prime directly off the split of ``O/pO``
  without building the prime ideals or storing the decomposition in the
  order, when they keep those degrees themselves; the factor-base bound
  search, whose primes the sums revisit, still stores them.  Prime
  decompositions, their order and ``grh`` outputs are unchanged (identical
  on the 36 corpus rows of index above 1 whose ``grh`` sums decompose
  primes, among them the rows that reach the changed code:
  ``cyclotomic_real_q10_c11_deg10``, ``multiquadratic_m3_m5_m7``,
  ``multiquadratic_p5_m7_m11``, ``multiquadratic_m23_m31_m47``,
  ``lmfdb_6_6_46411625_1``, ``lmfdb_8_8_73116160000_2`` and
  ``lmfdb_8_8_82944000000_1``).  On ``cyclotomic_real_q10_c11_deg10`` callgrind Ir of
  ``grh`` (busy machine) drops by 3.23% in the class and unit computation
  and by 2.52% for the whole process; on ``multiquadratic_m23_m31_m47`` the
  class and unit computation drops by 2.91%.

- The word-size primitive-root search used by the proven saturation columns
  and the binomial root path tests a candidate ``c`` against the prime ``2``
  with the Legendre symbol ``(c / p)`` (FLINT ``n_jacobi_unsigned``) instead
  of computing ``c^((p-1)/2) mod p``.  By Euler's criterion the two tests
  agree for every odd prime ``p`` and every ``c`` prime to ``p``, so the root
  is the same smallest primitive root as before (a test compares the new
  search with the previous one on every prime below ``2^22`` and on primes
  next to ``2^32``, ``2^63`` and ``2^64``).  Published ``proven`` outputs and
  proof records are identical on ``random_d9_h4_s8``, ``random_d10_h2_s21``
  and ``pure_x12_plus_7``.  Under callgrind (``proven``, profile-release)
  the instruction count of the class and unit computation fell 1.71% for
  ``random_d9_h4_s8`` and 1.31% for ``random_d10_h2_s21``.  No timing has been measured.
- The compact regulator of a candidate unit group, which must reach a
  ball radius below ``2^-64``, no longer doubles its working precision from
  128 bits on the first miss.  The ball radius shrinks by about one bit per
  bit of working precision, so the next pass runs at the precision plus the
  missing bits plus a 24-bit margin when that is below twice the precision.
  If that pass also misses, the loop returns to the doubling it skipped, so
  it visits the doubling sequence plus at most one pass and stops at the
  same precision cap.  Below 128 bits it still doubles.  ``grh`` outputs
  are identical on the 156 corpus rows of degree 3 and higher that finish
  in 15 s, except ``unit_group.regulator_radius`` (a different rigorous
  enclosure, still below ``2^-64``) on ``cyclotomic_real_37_deg18``,
  ``cyclotomic_real_64_deg16`` and ``cyclotomic_real_136_deg32``.  The timed
  region Ir (callgrind) drops by 1.94% on ``cyclotomic_real_37_deg18``,
  2.33% on ``cyclotomic_real_64_deg16`` and 0.47% on
  ``cyclotomic_real_136_deg32``; ``cyclotomic_real_31_deg15`` is unchanged.

- When ``decompose_prime`` splits a prime ``p`` dividing the index by
  enumerating the idempotents of the Frobenius-fixed subalgebra of ``O/pO``
  (or of ``O/(p, I_p)``), it now builds a component basis only for the
  primitive idempotents instead of for every idempotent it meets.  The
  primitive idempotents are found by splitting ``1`` by the enumerated
  idempotents until the number of pieces equals the dimension of the fixed
  space, and are returned in the enumeration order as before.  Prime
  decompositions, their order and ``grh`` outputs are unchanged (identical
  on the eight multiquadratic corpus rows, ``cyclotomic_real_q10_c11_deg10``
  and ten other corpus rows that reach this route).  On
  ``multiquadratic_m23_m31_m47``, where ``p = 2`` splits into eight primes
  and 255 idempotents are enumerated, callgrind Ir of ``grh`` (busy machine)
  drops by 5.58% in the class and unit computation and by 2.38% for the
  whole process.

- When ``decompose_prime`` builds a prime ``(p, theta - r)`` from a
  degree-one factor ``x - r`` of the defining polynomial modulo ``p`` on an
  equation order, it now writes the ideal's Hermite normal form directly
  instead of reducing the ``2n x n`` two-generator matrix modulo ``p``: the
  rows ``e_j + c_j e_(n-1)`` with ``c_j = -r^(j-n+1) mod p`` and
  ``p e_(n-1)``, or ``diag(p, 1, ..., 1)`` when ``r = 0``.  This is the
  analogue of the reference ``basis_mat_prime_deg_1`` construction in
  Silex's upper triangular convention, with the pivot in the last column and
  entries ``-r^j / r^(n-1) mod p``.  It applies for every ramification index (for
  example ``e = 2``, ``f = 1``); factors of degree above one, other orders
  and any root the closed form cannot confirm take the previous route.  The stored
  matrix is the same, so prime ideals and ``grh`` outputs are unchanged (all
  non-timing output fields identical on the 171 ``grh`` corpus rows that
  finish; ``cyclotomic_real_163_deg81`` times out on both).  Callgrind Ir
  of the whole ``grh`` process (busy machine) drops by 2.71% on
  ``nonadecic_x19_minus_x_minus_1_proven``, 1.47% on
  ``hexadecic_x16_minus_x_minus_1_proven`` and 3.58% on
  ``cyclotomic_32_phi16``.

- The same closed form now covers factors of degree ``f > 1``: for a monic
  factor ``g`` of the defining polynomial modulo ``p`` on an equation order,
  ``decompose_prime`` writes the Hermite normal form of ``pO + g(theta)O``
  directly.  With ``u = x^-1`` in ``F_p[x] / (g)``, the rows are
  ``e_j - sum_k w_(j,k) e_(n-f+k)`` for ``j < n - f``, where
  ``u^(n-f-j) = sum_k w_(j,k) x^k``, followed by ``p e_(n-f+k)`` for
  ``k < f``.  It applies for every ramification index.  Inputs the closed
  form cannot confirm (``g`` not dividing the polynomial modulo ``p``, or
  ``g(0) = 0`` modulo ``p``) and other orders take the previous route.  The
  stored matrix is the same, so ``grh`` outputs are unchanged: class group,
  unit group and labels are identical on ``nonadecic_x19_minus_x_minus_1``
  and ``hexadecic_x16_minus_x_minus_1``.  Callgrind Ir of the whole ``grh``
  process (RelWithDebInfo with profiling, busy machine) drops by 6.60% on
  ``x^19 - x - 1`` (867.34M to 810.08M) and by 2.46% on ``x^16 - x - 1``
  (409.23M to 399.17M).

- When the closed forms above do not apply (always on orders other than the
  equation order), ``decompose_prime`` no longer builds the Hermite normal
  form of each prime ``pO + gO`` when it decomposes ``p``.  The prime keeps ``g`` and builds the same matrix, by the same
  modular HNF, the first time the ideal itself is read (``get_ideal``,
  membership and valuation, ``equal``, ideal powers); ``p``, ``e``, ``f``,
  the norm and the residue data are available without it.  Copies carry the
  pending generator.  Most primes the ``proven`` factor-base honesty check
  decomposes are read only for ``p``, ``e`` and ``f``.  Outputs are
  unchanged: all non-timing output fields are identical on the 36 ``proven``
  corpus rows of degree at least 3 whose maximal order is not the equation
  order.  Callgrind Ir of the whole ``proven`` process on
  ``pure_x12_plus_7`` (RelWithDebInfo, busy machine) drops by 8.66%
  (5,588.86M to 5,104.92M).

- ``IdealFactorization::factor`` no longer multiplies the prime powers back
  together and compares the product with the input in release builds.  It
  now checks norm accounting instead: for every rational prime ``p`` dividing
  ``N(I)``, the sum of ``f_P v_P`` over the primes ``P`` above ``p`` must
  equal ``v_p(N(I))``, the test PARI 2.17.3 ``buch2.c`` (``can_factor``,
  ``divide_p_id``) uses to accept a factorization.  Over a maximal order,
  with exact valuations, this is equivalent to the product being the input.
  The zero ideal is still rejected.  Builds with ``SILEX_ENABLE_DEBUG_CHECKS``
  keep the full reconstruction as a self-check.  The public ``reconstruct()``
  method and failure behavior are unchanged.  ``grh`` and ``proven`` outputs
  and labels are identical on the 70 expected-success corpus rows of degree
  at most 24.  Whole-process callgrind Ir of ``grh`` (busy machine) drops by
  9.76% on ``nonadecic_x19_minus_x_minus_1_proven``, 10.8% on
  ``undecic_x11_minus_x_minus_1_proven``, 9.82% on
  ``tridecic_x13_minus_x_minus_1_proven``, and 7.21% on
  ``septendecic_x17_minus_x_minus_1_proven``.  No row that calls ``factor()``
  got slower, and rows that do not call it are unchanged.

- A ``grh`` class group and unit computation on a field given by the exact
  cyclotomic polynomial ``Phi_m`` now seeds the cyclotomic units into the
  unit context before relation search, as PARI 2.17.3 ``buch2.c``
  (``add_cyclotomic_units``) does; every seed is checked exactly to be
  integral with norm ``+-1``.  Class groups, regulators, and certification labels are unchanged
  on all 46 cyclotomic corpus rows.  Whole-process callgrind Ir of ``grh``
  drops by 11.3% on ``cyclotomic_37_phi36``, 11.2% on ``cyclotomic_41_phi40``,
  12.3% on ``cyclotomic_64_phi32``, 17.5% on ``cyclotomic_27_phi18``, and
  4.8% on ``cyclotomic_19_phi18`` (busy machine); the one slower row is
  ``cyclotomic_7_phi6``, 0.71% more Ir (140,219,379 to 141,210,090).
  ``proven`` requests and
  other presentations are unchanged.

- The same ``grh`` requests on a field given by ``psi_n``, the minimal
  polynomial of ``2 cos(2 pi / n)`` (a maximal real cyclotomic field), now
  seed ``deg - 1`` independent real cyclotomic units before relation search.
  PARI seeds nothing on these fields; for ``n`` prime or a prime power the
  units are those of Hecke (after Schoof and Washington), and for other
  ``n`` products of the ``1 - zeta_n^a`` with exponents from an integer
  kernel.  Every seed is checked exactly to be integral with norm ``+-1``,
  independence is decided by a positive Gram-determinant ball, and a
  construction that fails a check seeds nothing.  The seeds are not proof
  input: the class group and regulator pass the same analytic validation.
  Class groups, regulators, unit ranks and certification labels are
  unchanged on all 46 cyclotomic corpus rows that finish
  (``cyclotomic_real_163_deg81`` timed out on both builds).  Record fields
  change on ``cyclotomic_real_31_deg15``, ``cyclotomic_real_37_deg18``,
  ``cyclotomic_real_41_deg20`` and ``cyclotomic_real_136_deg32``: the
  analytic-check audit record (``zeta_bf_proof_record``, e.g. cutoff 20007
  to 1971 and work precision 192 to 64 on ``cyclotomic_real_31_deg15``,
  where the coarse index-one evaluation is now accepted), ``relation_count``,
  ``relation_kernel_unit_count``, ``relation_sources`` and
  ``skipped_dependent_relation_count``; ``regulator_radius`` also changes
  on the other ``psi_n`` rows.  Callgrind Ir of the ``grh`` timed region
  (``compute_class_unit_transaction``, ``profile-release``, busy machine)
  drops by 18.5% on ``cyclotomic_real_136_deg32``, 22.2% on
  ``cyclotomic_real_23_deg11``, 41.5% on ``cyclotomic_real_29_deg14``,
  58.8% on ``cyclotomic_real_31_deg15``, 29.6% on
  ``cyclotomic_real_37_deg18``, 55.8% on ``cyclotomic_real_41_deg20`` and
  21.9% on ``cyclotomic_real_64_deg16``; ``cyclotomic_real_q10_c11_deg10``,
  which is not a ``psi_n`` presentation, is unchanged.  See "Class groups
  and order units" in :doc:`../reference/algorithms_and_sources`.

- The Galois-image step of the ``grh`` relation search (fields of degree 30
  or more with a Galois-stable factor base) now also runs on fields given by
  ``psi_n``: the images are ``sigma_k(x) = D_k(x)``, the Dickson
  polynomials, for ``1 < k < n / 2`` prime to ``n``, each checked exactly
  to be a root of ``psi_n`` with an integral image matrix.  ``psi_n``
  fields of degree below 30 get images only under the gate and cap of the
  items below.  Class groups, regulators, unit
  ranks and certification labels are unchanged on all 46 cyclotomic corpus
  rows that finish.  Callgrind Ir of the ``grh`` timed region (as above) on
  ``cyclotomic_real_136_deg32``, the one such row of degree 30 or more that
  finishes, drops by a further 72.2% (77.4% with the unit seeding).  On
  that field the relation sequence changes, so the relations found and
  record fields such as ``relation_count`` (101 to 711) and
  ``regulator_radius`` change.

- On ``grh`` class group and unit computations for fields of degree 30 or
  more given by the exact cyclotomic polynomial ``Phi_m``, the relation
  search also tries the Galois images ``sigma_k(alpha)`` of its relations
  (``sigma_k(x) = x^k``) when the factor base is Galois-stable, keeping
  them by the rule of PARI 2.17.3 ``buch2.c`` (``add_rel``, ``add_rel_i``).
  Each image is formed exactly and factored like a searched candidate.  The
  degree-30 crossover is Silex's own, set by measurement and shared with
  the one-random-ideal-per-pass rule (PARI adds images at every degree);
  other fields and ``proven`` requests run exactly as before, and fields
  of degree below 30 get images only under the gate and cap of the next
  item.  Class groups,
  regulators and certification labels are unchanged on all 46 cyclotomic
  corpus rows that finish (``cyclotomic_real_163_deg81`` timed out on both
  builds).  Whole-process callgrind Ir of ``grh`` drops by 47% on
  ``cyclotomic_51_phi32``, 70% on ``cyclotomic_64_phi32``, 48% on
  ``cyclotomic_37_phi36`` and 81.5% on ``cyclotomic_41_phi40``; paired
  timing on a busy machine (median of 9) gives 0.51x, 0.28x, 0.47x and
  0.16x.  On these fields the relation sequence changes, so the relations
  found, the class-group generators, and record fields such as
  ``class_group.relation_count``, ``class_group.zeta_bf_proof_record`` and
  ``unit_group.regulator_radius`` can
  differ from earlier versions.

- Below degree 30, ``grh`` class group and unit computations on fields
  given by the exact cyclotomic polynomial ``Phi_m`` now also try the
  Galois images of their relations, under two rules of Silex's own, set by
  measurement rather than taken from PARI or Hecke.  The gate: only fields
  of degree at most 20, or with a factor-base bound of at least 300, get
  images, which leaves out the degree 22 and 24 fields with a smaller
  bound, where the images cost more relation work than they save.  The
  cap: within one relation round of the LLL route, images stored at full
  modular rank stop once the round's relation target plus ``|G| - 1`` of
  them are stored, and these images count toward the kernel-unit target
  (from degree 30 on they still do not).  Stored images count toward the
  round's relation target, as they already do from degree 30 on.  ``psi_n`` fields below degree 30
  are covered by the next item; other fields and ``proven`` requests are
  unchanged.  Class groups,
  regulators, unit ranks and certification labels are unchanged on all 46
  cyclotomic corpus rows that finish (``cyclotomic_real_163_deg81`` times
  out on both builds); the relations found, the class-group generators and
  record fields such as ``class_group.relation_count`` and
  ``unit_group.regulator_radius`` can differ.  Callgrind Ir of the ``grh``
  timed region (``compute_class_unit_transaction``, ``profile-release``,
  busy machine) over the 34 ``Phi_m`` corpus rows below degree 30 drops by
  18.6% in total (10569M to 8600M), by 64.0% on ``cyclotomic_19_phi18``,
  44.3% on ``cyclotomic_84_phi24`` and 40.3% on ``cyclotomic_32_phi16``.
  Two rows are slower: ``cyclotomic_7_phi6`` by 34.7% (128M to 172M Ir;
  the unit validation needs 7 passes instead of 3) and
  ``cyclotomic_60_phi16`` by 12.1% (276M to 309M Ir).

- Below degree 30, ``grh`` class group and unit computations on fields
  given by the exact polynomial ``psi_n`` (the minimal polynomial of
  ``2 cos(2 pi / n)``) now also try the Galois images of their relations
  (the Dickson images ``sigma_k(x) = D_k(x)``), under the same cap as the
  ``Phi_m`` item above and a gate of Silex's own, set by measurement: only
  fields of degree at most 18, or with a factor-base bound of at least 300,
  get images; a ``psi_n`` field outside the gate builds no automorphism
  data.  The gate leaves out ``psi_41`` and ``psi_132`` (degree 20, smaller
  bound), where the images cost 27-28% more Ir.  Over 65 ``psi_n`` fields
  (``n`` not 2 mod 4, degree 4 to 29) the images cut Ir on every field of
  degree at most 18 (12% to 80%) and every field with a bound of at least
  300 (17% to 83%).  Class groups, unit ranks, statuses and certification
  labels are identical on all of them and on all corpus rows that finish;
  regulators are identical except for the enclosure radius noted below.
  The record fields ``class_group.relation_count``,
  ``class_group.skipped_dependent_relation_count``,
  ``class_group.relation_kernel_unit_count`` and
  ``class_group.relation_sources`` change on ``cyclotomic_real_23_deg11``,
  ``_29_deg14``, ``_31_deg15``, ``_37_deg18`` and ``_64_deg16``, and the
  zeta BF proof record (``cutoff``, ``work_precision``, ``error_bound``)
  changes on 9 of the 65 ``psi_n`` fields (among them ``psi_11``, ``psi_13``,
  ``psi_15``, ``psi_16``, ``psi_21``, ``psi_28``, ``psi_116`` and
  ``psi_120``): the cutoff falls on most (``psi_11``: 18432 to 288, work
  precision 192 to 64) and rises on ``psi_120`` (1971 to 20007), and every
  error bound stays at or below the 0.249 already accepted.
  ``unit_group.regulator_radius`` changes on 4 fields (``psi_39``,
  ``psi_84``, ``psi_105``, ``psi_120``); only the radius changes.
  Callgrind Ir of the ``grh`` timed region (``compute_class_unit_transaction``,
  ``profile-release``) drops by 56.6% on ``cyclotomic_real_23_deg11``,
  34.1% on ``_29_deg14``, 22.9% on ``_31_deg15``, 53.8% on ``_37_deg18`` and
  62.2% on ``_64_deg16``; ``cyclotomic_real_41_deg20`` (gated out),
  ``cyclotomic_real_q10_c11_deg10`` and ``cyclotomic_real_136_deg32`` are
  unchanged.

- Ideal membership for a triangular (Hermite) basis and the coordinate
  divisibility valuation of prime ideals now run word-size screens first:
  membership reduces modulo the basis determinant (the precondition of the
  HNF modulo D, Cohen, GTM 138, Section 2.4.2, remark before Algorithm
  2.4.6) and the valuation screen reduces the multiplier
  matrix modulo p.  Results are unchanged.  On ``q10_c11_deg10`` the timed
  region of ``grh`` drops by 2.93% Ir (callgrind, busy machine) with
  identical outputs; ``cyclotomic_39_phi24`` outputs are identical and its
  Ir is unchanged.

- When p fits in a word, the coordinate divisibility valuation of prime
  ideals now carries the element modulo a word-size power q = p^k of p
  instead of its exact coordinates.  Reduction modulo q is a ring map, so
  k steps of the loop (multiply by the cached multiplier matrix, test every
  coordinate for divisibility by p, divide by p) run in word arithmetic,
  each step losing one p-adic digit of precision; the exact element is
  advanced only after k passing steps, and not at all when the loop ends
  first.  k is the largest exponent with q below 2^64 and, for odd p,
  n (q - 1)^2 below 2^64 (one-word dot products of length n, the degree).
  The steps tested and the valuations returned are unchanged.  On
  ``multiquadratic_m23_m31_m47`` the timed region of ``grh``
  (``compute_class_unit_transaction``, ``profile-release``) drops by 10.3%
  Ir (callgrind, busy machine); ``nonadecic_x19_minus_x_minus_1_proven``
  drops by 0.03% and ``hexadecic_x16_minus_x_minus_1_proven`` is unchanged.
  ``grh`` outputs are identical to the previous code on 171 of the 172
  class/unit corpus fields; ``cyclotomic_real_163_deg81`` did not finish
  within 240 s on either build.

- The exact LLL-reducedness test behind the certified first LLL phase (the
  integral Gram-Schmidt recurrence on the Gram matrix) first runs the same
  Gram-Schmidt recurrence in FLINT ball arithmetic at 64 bits, following the
  Cholesky factorization of the Gram matrix (Nguyen and Stehle, SIAM J.
  Comput. 39 (2009), Section 3.2, Figure 4).  It accepts only when the balls
  prove every positivity, size and Lovasz condition the exact test checks;
  otherwise the exact recurrence runs.  The test's result is therefore
  unchanged on every input, and so are the certified LLL outputs.  ``grh``
  outputs are identical on the 184 corpus and fixture rows that finish
  within 300 s (``cyclotomic_real_163_deg81`` timed out on both builds).
  Callgrind instruction counts for the whole process, ``grh`` mode:
  ``cyclotomic_64_phi32`` 4.69% fewer (1.1659e10 to 1.1111e10),
  ``cyclotomic_37_phi36`` 4.91% fewer (1.5118e10 to 1.4376e10),
  ``cyclotomic_41_phi40`` 4.42% fewer (4.0555e10 to 3.8761e10).  No timing
  has been measured.

- On fields of degree 30 or more, the ``grh`` pivot relation search draws
  one random ideal R per pass over the pivots and multiplies that R by each
  pivot's prime power, as PARI's ``rnd_rel`` (``buch2.c``) keeps one random
  ideal for every prime of a pass, instead of drawing a new R for every
  pivot.  The degree-30 threshold is Silex's own, set by measurement (PARI
  and Hecke have no such threshold).  Fields of degree below 30 run exactly
  as before (outputs identical on all 166 ``grh`` corpus rows of degree
  below 30).  On the larger fields
  the relation sequence changes, so the record fields
  ``class_group.relation_count``, ``relation_kernel_unit_count``,
  ``skipped_dependent_relation_count`` and ``relation_sources``, and the
  rigorous ``unit_group.regulator_radius``, differ; class groups, units,
  regulators and certification labels are unchanged on
  ``cyclotomic_37_phi36``, ``cyclotomic_41_phi40``, ``cyclotomic_51_phi32``,
  ``cyclotomic_64_phi32`` and ``cyclotomic_real_136_deg32``.  As for any
  change to the random relation path, ``relation_saturation_status`` depends
  on the random sequence: with other walk seeds it moved from
  ``not_checked`` to ``unavailable`` on two of 84 seeds of
  ``cyclotomic_real_136_deg32``.  Callgrind instruction counts for the whole
  process, ``grh`` mode: ``cyclotomic_64_phi32`` 25.4% fewer (1.1583e10 to
  8.644e9) and ``cyclotomic_41_phi40`` 26.1% fewer (4.0423e10 to 2.9868e10).
  No controlled timing has been measured.
  The relation path for fields of degree 30 or more changed, so path-dependent
  results (relation counts, ``relation_saturation_status``,
  ``regulator_radius``, and which non-default walk seeds reach the existing
  overflow failure in the unit reduction) can differ from earlier versions.

- The embedding rows of an ideal basis (and of the LLL-reduced basis in the
  T2 enumeration setup of the ``proven`` factor-base honesty check) are now
  computed with one ``arb_dot_fmpz`` per entry, a row of the integer matrix
  against a column of the order's embedding rows, instead of a loop of
  ``arb_addmul_fmpz`` steps.  The entries stay rigorous Arb enclosures of the
  exact products, but their midpoints and radii can differ from the previous
  ones by rounding noise.  Published results were identical on the tested
  ``proven`` corpus rows (178 rows compared; 7 more timed out at 120 s on
  both builds) and on three ``grh`` rows.  Callgrind instruction counts of
  the ``proven`` computation fell by 2.17% for ``random_d10_h2_s21``, 2.09%
  for ``random_d9_h4_s8`` and 3.15% for the field defined by ``x^12 + 7``.

- The logarithmic-embedding cache of an ``EmbeddingContext`` finds a stored
  element through a hash index instead of comparing the element with every
  entry.  The hash is the factored-element screen hash of the stored
  coefficients, and every hash match is still confirmed with
  ``Element::equal``, which compares stored forms; entries with one hash
  are tried in insertion order, so a lookup returns the same entry as the
  former scan and every published result is unchanged: ``grh`` outputs are
  identical on ``cyclotomic_real_q10_c11_deg10`` and
  ``cyclotomic_real_64_deg16``.  Callgrind instruction counts for the whole
  process, ``grh`` mode: ``cyclotomic_real_q10_c11_deg10`` 1.03% fewer
  (1.5818e9 to 1.5655e9; the class/unit transaction 1.29% fewer) and
  ``cyclotomic_real_64_deg16`` 0.58% fewer (9.368e8 to 9.314e8).  No timing
  has been measured.

- ``decompose_prime`` factors the defining polynomial (or the minimal
  polynomial of a monogenic generator) modulo a small prime with word-size
  arithmetic.  Where FLINT's ``fmpz_mod_poly_factor`` takes its
  Cantor--Zassenhaus route (``5 * bits(p) + deg <= 75``, so ``p < 2^14``),
  Silex runs the same distinct-degree loop (Cohen, GTM 138, Algorithm
  3.4.3; FLINT ``fmpz_mod_poly_factor_cantor_zassenhaus``) with
  ``nmod_poly`` Frobenius powers, gcds and divisions, and splits each
  equal-degree block with FLINT's own ``fmpz_mod_poly_factor_equal_deg``.
  The factors, exponents and their order are those of
  ``fmpz_mod_poly_factor``, so the primes and their order are unchanged:
  ``proven`` outputs are identical on the 178 corpus and fixture rows that
  finish within 120 s, and ``grh`` outputs on 184 (the rest time out on
  both builds), and on ``random_d10_h2_s21``.  Callgrind instruction counts for the whole process,
  ``proven`` mode: ``random_d10_h2_s21`` 2.95% fewer (3.5325e9 to
  3.4284e9), ``pure_x12_plus_7`` 0.45% fewer (1.0709e10 to 1.0662e10).  No
  timing has been measured.

- The grh two-LLL ideal-lattice route (the reference ``_lll`` route, used
  when the one-LLL basis of an ideal fails the T2 checks or its order fails
  the route check) no longer recomputes the order's scaled T2 Gram numerator
  for each ideal.  The rounded-embedding cache of the order keeps, per embedding precision and precision, the
  order's Minkowski rows and the Gram computed from them, and reuses that
  Gram only while the order's current rows are equal to the kept rows as
  balls (midpoint and radius), so it is exactly the Gram a recomputation
  gives and the certified LLL inputs are unchanged.  ``grh`` outputs are
  identical on the 184 corpus and fixture rows that finish within 300 s
  (``cyclotomic_real_163_deg81`` timed out on both builds).  Callgrind
  instruction counts for the whole process, ``grh`` mode:
  ``cyclotomic_real_37_deg18`` 5.88% fewer (1.4688e9 to 1.3824e9),
  ``multiquadratic_m3_m5_m7`` 1.85% fewer (7.443e8 to 7.305e8).  No timing
  has been measured.

- The split-prime norm evaluation of class-group relation candidates
  (defining polynomials of degree 16 and more) combines the residues modulo
  its split primes with a mixed-radix conversion in word-size arithmetic,
  instead of one ``fmpz_CRT_ui`` per prime per candidate.  It is a variant
  of Garner's conversion (Knuth, TAOCP Vol. 2, Section 4.3.2): each prime
  gets one inverse, of the product of the earlier primes, in place of
  Garner's pairwise inverses.  These per-prime constants are computed once
  per set of split primes.  The result is the same symmetric
  residue modulo the same product of primes, so every norm, and every
  published result, is unchanged: ``grh`` outputs are identical on the 26
  cyclotomic and real cyclotomic corpus rows of degree 16 and more that
  finish within 400 s (``cyclotomic_real_163_deg81`` timed out on both
  builds).  Callgrind instruction counts for the whole process, ``grh``
  mode: ``cyclotomic_41_phi40`` 1.16% fewer (4.4003e10 to 4.3491e10).  No
  timing has been measured.

- Wherever the relation search finds the factor-base primes that no stored
  relation already shows to be principal (the random-relation rounds and the
  ideal-lattice relation collection), it now does so
  in one pass over the stored relations, instead of one pass per prime.  A
  prime counts as principal, as before, when some relation row has a single
  nonzero entry, in its column, equal to 1 or -1; when a pass could fail,
  the per-prime check runs instead, so failures are unchanged.  The primes
  found, and so the relation search and published results, are the same:
  ``proven`` outputs and proof records are identical on the 178 corpus and
  fixture rows that finish within 120 s on both builds
  (``multiquadratic_m23_m31_m47`` with a 900 s cap; seven large cyclotomic
  rows timed out on both builds).  Callgrind instruction counts (busy
  machine, ``proven``): ``real_quadratic_d10000000005`` 10.0% fewer
  (3.671e9 to 3.302e9), ``simplest_quartic_t10`` 1.5% fewer (1.311e9 to
  1.292e9).  No timing has been measured.

- The number ``w`` of roots of unity of a field whose monic integral
  defining polynomial is exactly a cyclotomic polynomial ``Phi_n`` is
  bounded directly by ``w = lcm(2, n)``, as in Hecke's ``_torsion_units_gen``
  for cyclotomic fields, instead of by the good-prime loop with its
  factorizations modulo many primes.  ``Phi_n`` is recognized with FLINT's
  ``fmpz_poly_is_cyclotomic`` (exact coefficient comparison); translates
  ``Phi_n(+-x + c)`` that are not themselves cyclotomic and all other
  polynomials keep the loop.
  The bound is ``w`` itself, and ``w`` is still published only after a root of
  that exact order is certified.  Published results are unchanged on every
  cyclotomic row of the corpus that finishes (47 ``grh`` and 42 ``proven``
  rows compared); only the work changes (callgrind instruction counts,
  ``grh`` mode: ``cyclotomic_32_phi16`` 6.5% fewer, ``cyclotomic_41_phi40``
  0.8%).  See "Roots of unity" in :doc:`../reference/algorithms_and_sources`.

- The Belabas-Friedman prime loop counts the degree-one primes above ``p``
  in closed form when the defining polynomial is exactly a cyclotomic
  polynomial ``Phi_n`` (recognized once per evaluation, with the same exact
  comparison as the roots-of-unity bound): for ``p`` not dividing ``n``,
  ``Phi_n`` has ``phi(n)`` roots modulo ``p`` when ``p = 1 mod n`` and none
  otherwise (Lidl and Niederreiter, *Finite Fields*, Theorem 2.47;
  Washington, *Introduction to Cyclotomic Fields*, Theorem 2.13).  Primes
  dividing ``n`` and all other polynomials keep the root count modulo ``p``.
  The counts are the same, so the zeta values and published results are
  unchanged: ``grh`` and ``proven`` outputs, proof records and unit
  generators are identical on every cyclotomic row of the corpus that
  finishes (46 ``grh`` and 41 ``proven`` rows compared).  Callgrind
  instruction counts, ``grh`` mode: ``cyclotomic_19_phi18`` 9.9% fewer
  (1.508e9 to 1.360e9), ``cyclotomic_32_phi16`` 4.7% fewer (5.687e8 to
  5.417e8).  No timing has been measured.

- The same Belabas-Friedman count is taken in closed form when the defining
  polynomial is exactly ``psi_n``, the minimal polynomial of
  ``2 cos(2 pi / n)`` that defines the real subfield of ``Q(zeta_n)``
  (recognized once per Belabas-Friedman context by exact comparison with FLINT's
  ``fmpz_poly_cos_minpoly``, the detector the split-prime resultant search
  uses): for ``p`` not dividing ``n``, the roots of ``psi_n`` modulo ``p``
  are the distinct sums ``zeta^k + zeta^-k``, so ``psi_n`` has
  ``phi(n) / 2`` roots when ``p = +-1 mod n`` and none otherwise (derived
  from the ``Phi_n`` case above).  Primes dividing ``n`` and all other
  polynomials keep the root count modulo ``p``.  The counts are the same,
  so zeta values and published results are unchanged: ``grh`` and
  ``proven`` outputs are identical on the ``cyclotomic_real`` rows of
  degree 11 to 20 and the three smaller corpus rows that are exactly
  ``psi_n``, and in ``grh`` mode on ``cyclotomic_real_136_deg32``.
  Callgrind instruction counts, ``grh`` mode: ``cyclotomic_real_37_deg18``
  8.8% fewer (1.769e9 to 1.614e9).  No timing has been measured.

- The residue degrees of a prime ``p`` read from the defining polynomial
  (used for the small primes of the Belabas-Friedman Theorem 7 cutoff scan
  and by factor-base construction to skip primes with no prime ideal of
  norm within the bound) are taken in closed form for ``Phi_n`` and
  ``psi_n`` instead of from the distinct-degree factorisation modulo
  ``p``.  For ``p`` not dividing ``n``, ``Phi_n`` has
  ``phi(n)/f`` irreducible factors of degree ``f``, the order of ``p``
  modulo ``n`` (Lidl and Niederreiter, *Finite Fields*, Theorem 2.47), and
  ``psi_n`` has ``(phi(n)/2)/f`` factors of degree ``f``, the least
  ``f >= 1`` with ``p^f = +-1 mod n`` (derived from the ``Phi_n`` case; see
  "Roots of unity" in :doc:`../reference/algorithms_and_sources`).  Primes
  dividing ``n`` and all other polynomials keep the factorisation.  The
  degrees are the same, so zeta values and published results are
  unchanged: ``grh`` outputs are identical on ``cyclotomic_real_64_deg16``,
  ``cyclotomic_real_37_deg18``, ``cyclotomic_19_phi18`` and
  ``cyclotomic_23_phi22``.  Callgrind instruction counts, ``grh`` mode:
  ``cyclotomic_real_64_deg16`` 4.2% fewer (1.0429e9 to 9.991e8).  No timing
  has been measured.

- The FLINT route of the stored-unit reduction (the LLL of the scaled unit
  log rows, run when a unit group's stored units are reduced) takes the
  shared certified first LLL phase, which replaces FLINT's multiprecision
  check of the phase output by an exact reducedness certificate.  A failed
  certificate restores the input and calls ``fmpz_lll``, and rows with
  entries above 250 bits call ``fmpz_lll`` directly, so the reduced rows,
  the transform and the stored units are those ``fmpz_lll`` returns on every
  route.  In ``grh`` mode, published outputs and unit generators are
  identical on the 184 corpus and fixture rows that finish within 120 s on
  both builds (``cyclotomic_real_163_deg81`` timed out on both).
  Callgrind instruction counts (busy machine, ``grh``):
  ``cyclotomic_real_64_deg16`` 3.2% fewer, ``cyclotomic_real_q10_c11_deg10``
  0.9% fewer, ``cyclotomic_19_phi18`` 0.8% fewer.  No timing has been
  measured.  See ``Lat::lll_reduce`` in
  :doc:`../reference/algorithms_and_sources`.

- The ``proven`` finish workspace no longer keeps an HNF of its relations.
  Its only use was the check that the number of nonzero HNF rows equals the
  class group's relation rank; a sync that appends relations now checks
  ``fmpz_mat_rank`` of all stored relations against that rank instead, and
  fails, leaving the workspace unchanged, in the same cases.  The
  workspace's finish kernel no longer repeats that rank check: it runs
  only after a sync on the same context, and the stored relations are
  append-only, with the workspace cleared when they are, so the check was
  made on the same relations.  Published outputs are identical on the
  ``proven`` corpus and fixture rows (177 rows that finish within 120 s on
  both builds, and ``multiquadratic_m23_m31_m47`` with a 900 s cap; seven
  large cyclotomic rows timed out on both builds).  Callgrind instruction
  counts (busy machine, ``proven``): ``simplest_quartic_t10`` and
  ``real_quadratic_d10000000005`` unchanged (both under 0.1% fewer).  No
  timing has been measured.

- Quadratic fields decompose a split rational prime in closed form: for a
  monic quadratic defining polynomial ``x^2 + b x + c`` and a prime that
  fits a word, the splitting type comes from ``b^2 - 4c`` modulo ``p`` and
  the roots from ``n_sqrtmod``, the square root checked by squaring, instead
  of ``fmpz_mod_poly_factor`` (Cohen, GTM 138, Proposition 5.1.4, Theorem
  4.8.13, Algorithm 1.5.1).  This covers the maximal quadratic integral
  generator route and the Dedekind--Kummer routes.  For word-size ``p``, the
  two primes above a split ``p`` are now listed in increasing order of the
  root in ``[0, p)`` on every quadratic route (larger ``p``, the
  ``squarefree_roots`` route and index-divisor factoring keep FLINT's
  order), so the factor-base order and the retained prime above ``p`` can
  differ from earlier builds.  Class group, unit rank and torsion, regulator
  and certification statuses are unchanged on every corpus and fixture row
  that finishes within 120 s on both builds; the relation and generator
  records differ on these rows (equally valid, from a different relation
  sequence).  ``proven``, changed: ``real_quadratic_10007_grh``,
  ``real_quadratic_31333_grh``, ``real_quadratic_d1000000000009``,
  ``real_quadratic_d10000000005``, ``real_quadratic_d100000001``,
  ``real_quadratic_d100000005`` (172 rows identical,
  ``multiquadratic_m23_m31_m47`` with a 900 s cap).  ``grh``, changed:
  ``cyclotomic_3_phi2``, ``imaginary_quadratic_100003_grh``,
  ``imaginary_quadratic_14_proven``, ``imaginary_quadratic_185_grh``,
  ``imaginary_quadratic_46_grh``, ``imaginary_quadratic_d100000000000319``,
  ``imaginary_quadratic_d1000000000271``,
  ``imaginary_quadratic_d10000000799``, ``imaginary_quadratic_d100000031``,
  ``real_quadratic_100003_grh``, ``real_quadratic_10007_grh``,
  ``real_quadratic_210_proven``, ``real_quadratic_31333_grh``,
  ``real_quadratic_5_proven``, ``real_quadratic_d100000000000009``,
  ``real_quadratic_d1000000000009``, ``real_quadratic_d10000000005``,
  ``real_quadratic_d100000001``, ``real_quadratic_d100000005``,
  ``real_quadratic_disc416012_proven`` (164 rows identical).  The record
  field ``class_group.relation_saturation_status`` changes only on three
  ``grh`` rows, because the relation sequence differs:
  ``real_quadratic_d1000000000009`` and ``real_quadratic_d10000000005`` from
  ``not_checked`` to ``unavailable``, and ``real_quadratic_d100000005`` from
  ``unavailable`` to ``not_checked``.  The record
  ``class_group.zeta_bf_proof_record`` (cutoff, work precision, error bound)
  changes on five ``grh`` rows, with ``zeta_bf_proof_status`` still
  ``verified``: ``real_quadratic_d1000000000009`` (cutoff 3465 at 64 bits to
  20007 at 192 bits), ``real_quadratic_d100000001`` (2070 at 64 bits to
  20007 at 192 bits), ``real_quadratic_d100000005`` (20007 at 192 bits to
  2124 at 64 bits), ``real_quadratic_d100000000000009`` (20007 at 192 bits
  to 4239 at 64 bits) and ``imaginary_quadratic_d1000000000271`` (20007 at
  192 bits to 3402 at 64 bits).  Seven large cyclotomic rows in ``proven``
  and ``cyclotomic_real_163_deg81`` in ``grh`` timed out after 120 s on both
  builds and were not compared.  Instruction counts
  (``perf stat -e instructions:u``, whole process, repeatable to 0.01%), on
  every changed row: in ``proven``, ``real_quadratic_d10000000005`` 57.2%
  fewer (3.246G to 1.388G), ``real_quadratic_d100000001`` 58.4% fewer
  (568.6M to 236.7M), ``imaginary_quadratic_d100000000000319`` (output
  unchanged) 5.05% fewer (443.4G to 421.0G), control
  ``cyclotomic_real_q10_c11_deg10`` unchanged (7.443G); in ``grh``,
  ``real_quadratic_d100000000000009`` 40.5% fewer (608.9M to 362.6M),
  ``imaginary_quadratic_100003_grh`` 34.5% fewer,
  ``imaginary_quadratic_d1000000000271`` 28.2% fewer,
  ``real_quadratic_d100000005`` 28.4% fewer.  Six changed rows are more than
  5% slower, all from the different relation sequence: ``proven``
  ``real_quadratic_d1000000000009`` 57.4% more (14.05G to 22.11G; 198
  relations instead of 95, so the saturation proof and the finish kernel
  grow), ``proven`` ``real_quadratic_d100000005`` 12.6% more (307.7M to
  346.3M; 58 relations instead of 42), ``grh``
  ``real_quadratic_d1000000000009`` 116.7% more (132.9M to 287.9M; a bounded
  saturation pass and the BF cutoff change above), ``grh``
  ``real_quadratic_d100000001`` 98.8% more (44.2M to 87.9M; the BF cutoff
  change above), ``grh`` ``real_quadratic_d10000000005`` 41.0% more (292.9M
  to 413.0M; 121 relations instead of 112 and a bounded saturation pass at
  2, 3 and 7), ``grh`` ``real_quadratic_disc416012_proven`` 12.2% more
  (35.6M to 39.9M; 44 relations instead of 35).  No other changed row is
  more than 3% slower.  No timing has been measured.
- The maximal imaginary quadratic relation backend builds the conjugate of
  an ambiguous prime form (``a == c``) by negating ``b``.  ``qfb_inverse``
  returns such a form unchanged, so a negative exponent had used ``P`` in
  place of its conjugate ``P'``; results stay correct (this was an internal
  fallback route), and a regression test covers ``D = -420`` with ``p = 11``
  and ``D = -1155`` with ``p = 17``.
- Tests were re-baselined for the new relation sequence: the deferred
  before-acceptance order-unit test now uses ``x^2 - x - 2500000003``, the
  certified-LLL fallback class-group test uses ``x^2 - x - 25000005``, the
  order-unit validation-outcome test uses ``Q(sqrt 94)`` with a relation cap
  of 7 instead of ``Q(sqrt 146)`` with 9, and the instance-tool budget test
  caps ``x^2 - 146`` at 7 relations instead of 8.

- The ``proven`` finish workspace no longer keeps the transform of its
  relation HNF (and, with the change above, no HNF at all).  The transform,
  whose entries reached tens of thousands of bits and was multiplied out on
  every append, was not read by the class group, unit, regulator,
  saturation or certification code.
  Published outputs are identical on the corpus and fixture rows that
  finish within 120 s on both builds (``proven`` 176 rows, ``grh`` 184
  rows) and on ``cyclotomic_72_phi24`` and ``multiquadratic_m23_m31_m47``
  in ``proven`` mode with a 900 s cap; seven large cyclotomic rows in
  ``proven`` and ``cyclotomic_real_163_deg81`` in ``grh`` timed out on both
  builds.
  Callgrind instruction counts (busy machine, ``proven``):
  ``simplest_quartic_t10`` 3.0% fewer, ``pure_x6_minus_2`` 1.9% fewer,
  ``multiquadratic_m23_m31`` 0.2% fewer.  No timing has been measured.

- When ``decompose_prime`` splits a prime ``p`` that divides the index of a
  maximal order (the Frobenius kernels, the etale split and the p-radical
  quotient of ``O/pO``), it reduces the order's multiplication table modulo
  ``p`` once instead of reducing each table entry for every term of every
  product.  For ``p`` that fits a word the products use word arithmetic
  with one reduction per output coordinate; larger ``p`` keep ``fmpz``
  residues, also with one reduction per coordinate.  Every product is the
  same residue as before, so decompositions and published results are
  unchanged: ``grh`` outputs are identical on the 171 corpus rows that
  finish within 120 s (``cyclotomic_real_163_deg81`` timed out on both
  builds).  Busy-machine callgrind instruction counts, ``grh`` mode:
  ``cyclotomic_real_q10_c11_deg10`` 8.7% fewer (2.267e9 to 2.070e9); control
  ``cyclotomic_real_64_deg16`` unchanged.

- The two-element ideal product (``Ideal::multiply`` through a two-element
  presentation of one factor) forms ``H M``, the other factor's HNF times the
  multiplication matrix of the generator, by adding rows of ``M`` for the
  nonzero entries of ``H`` only, instead of a dense ``fmpz_mat_mul``.  An
  ideal HNF is upper triangular and every column with a unit pivot is zero
  above it, so in the ``grh`` cyclotomic rows about 9% of ``H`` is nonzero
  (32 x 32 and 40 x 40, entries up to 124 bits).  The product is the same
  integer matrix, so ideal products and class/unit results are unchanged:
  the ``grh`` instance output agrees on ``cyclotomic_64_phi32``,
  ``cyclotomic_41_phi40``, ``cyclotomic_real_37_deg18``,
  ``cyclotomic_real_64_deg16``, ``multiquadratic_m3_m5_m7``,
  ``duodecic_x12_minus_x_minus_1_proven`` and ``random_d8_h4_s49_proven``.
  Busy-machine callgrind instruction counts for the whole
  ``silex-class-unit-instance`` process, ``grh`` mode: ``cyclotomic_64_phi32``
  5.0% fewer (1.332e10 to 1.265e10), ``cyclotomic_41_phi40`` 3.8% fewer
  (4.693e10 to 4.515e10).  No timing has been measured.

- ``Order::p_radical`` on an order that is not an equation order, as
  ``maximal_order`` calls it while it enlarges an order, reduces the order's
  multiplication table modulo ``p`` once per call instead of reducing each
  table entry for every term of every product in ``O/pO``.  For ``p`` that
  fits a word the Frobenius powers use word arithmetic with one reduction per
  output coordinate; larger ``p`` keep ``fmpz`` residues, also with one
  reduction per coordinate.  Every product is the same residue as before, so
  p-radicals and maximal orders are unchanged: the maximal-order bases,
  discriminants and the p-radicals at the discriminant's primes agree on all
  170 distinct corpus fields.  Busy-machine callgrind instruction counts for
  the whole ``silex-class-unit-instance`` process, ``grh`` mode:
  ``cyclotomic_real_q10_c11_deg10`` 5.8% fewer (2.049e9 to 1.931e9), all of
  it in ``maximal_order``.  No timing has been measured.

- ``Lat::intersection`` finds the integer kernel of the stacked bases
  ``[L; -R]`` with one HNF transform (the transform rows facing the zero rows
  of the HNF; Cohen, GTM 138, Proposition 2.4.9) instead of a Smith normal
  form with transforms.  Any Z-basis of the kernel gives the same
  intersection lattice and its HNF is taken as before, so intersections,
  colon ideals and maximal orders are unchanged: a test compares the result
  with the Smith form route on random, rank-deficient, full-rank, equal,
  nested and zero lattices, and the ``grh`` and ``proven`` instance output
  agrees on ``multiquadratic_m3_m5_m7``, ``cyclotomic_real_q10_c11_deg10``,
  ``multiquadratic_m23_m31_m47``, ``multiquadratic_p5_m7_m11``,
  ``lmfdb_8_8_73116160000_2``, ``pure_x8_minus_5``,
  ``random_d6_h8_s64_proven`` and ``simplest_cubic_a12``.  Callgrind
  instruction counts for the whole ``silex-class-unit-instance`` process,
  ``grh`` mode: ``multiquadratic_m3_m5_m7`` 22.0% fewer (9.593e8 to
  7.485e8), ``cyclotomic_real_q10_c11_deg10`` 14.5% fewer (1.871e9 to
  1.601e9), all of it in ``maximal_order``, which the instance runs before
  its timed class/unit region.  No timing has been measured.

- Local class-relation saturation does less repeated work per pass.
  ``ResidueField`` carries a content identity, as ``FactorBase`` does:
  ``set_prime`` issues a fresh one and ``set`` copies it, so
  ``ResidueField::equal`` answers ``true`` for the same field or an
  unchanged copy without comparing the prime ideals' HNF matrices; fields
  set separately from equal primes still use the full comparison, and
  undefined fields still compare unequal.  The saturation passes also keep
  their relation buffer across passes while its factor base equals the
  context base, instead of copying the factor base into a new relation on
  every pass.  Published results are unchanged: ``grh`` outputs are
  identical on the 45 cyclotomic corpus rows that finish within 180 s
  (``cyclotomic_real_163_deg81`` timed out on both builds).  Busy-machine
  callgrind instruction counts for the whole ``silex-class-unit-instance``
  process, ``grh`` mode: ``cyclotomic_19_phi18`` 3.8% fewer (1.353e9 to
  1.302e9).  No timing has been measured.

- The ``grh`` rounded-embedding ideal-basis reduction forms the scaled T2
  Gram ``B * G * B^T`` of the reduced basis ``B`` from the symmetric cached
  order Gram ``G`` with one matrix product ``B * G`` and dot products for the
  upper triangle only, mirrored to the lower one, instead of two full
  products.  The integer result is the same entry for entry, so reduced
  bases, relations and class/unit results are unchanged; the
  ``silex-class-unit-instance`` output, timing fields aside, is identical on
  ``cyclotomic_64_phi32``, ``cyclotomic_41_phi40``,
  ``hexadecic_x16_minus_x_minus_1_proven`` and
  ``random_d12_h2_s16_proven``.  Busy-machine callgrind instruction counts
  for the whole process, ``grh`` mode: ``cyclotomic_64_phi32`` 2.3% fewer
  (1.3318e10 to 1.3011e10), ``cyclotomic_41_phi40`` 1.5% fewer (4.6926e10
  to 4.6206e10).  No timing has been measured.

- The split-prime norm evaluation of the small-LLL relation candidates
  (defining polynomials of degree 16 and more) reuses per-row values.  Each
  candidate is a row ``b`` of the reduced ideal basis, or a sum or
  difference of two rows, and evaluation at a root ``r`` of the defining
  polynomial modulo a split prime is linear, so the values ``b(r) mod p``
  are computed once per ideal, row and split prime, as the candidates first
  need them, and a candidate's value at ``r`` is their sum or difference.
  The bound, the split primes used and the CRT are unchanged, so every norm
  is the one computed before; a candidate whose coefficients do not match
  its described rows is evaluated directly.  In ``grh`` mode, outputs are
  identical on the 184 corpus and fixture rows that finish within 120 s
  (``cyclotomic_real_163_deg81`` timed out on both builds).  Busy-machine
  callgrind instruction counts, ``grh`` mode: ``cyclotomic_41_phi40`` 9.7%
  fewer (5.312e10 to 4.796e10); ``cyclotomic_32_phi16``, whose split-prime
  cost is mostly the prime search, 0.1% fewer.  No timing has been
  measured.

- The split-prime resultant search of class-group relation search
  (defining polynomials of degree 16 and more) skips a candidate prime ``p``
  whose Jacobi symbol ``(disc(f) / p)`` is not +1, where ``disc(f)`` is the
  discriminant of the defining polynomial, before the ``x^p mod f`` test.
  A polynomial that splits into distinct linear factors modulo ``p`` has a
  nonzero square discriminant modulo ``p``, so the skipped primes would have
  failed that test.  They still count towards the search limit, so the
  split primes found, their order and the point where the search stops are
  unchanged.  In ``grh`` mode, outputs are identical on the 30 corpus and fixture
  rows of degree 16 and more that finish within 900 s
  (``cyclotomic_real_163_deg81`` timed out on both builds).  Busy-machine
  callgrind instruction counts, ``grh`` mode: ``cyclotomic_real_37_deg18``
  2.6% fewer (2.256e9 to 2.197e9); ``cyclotomic_64_phi32``, whose
  discriminant ``2^160`` is a square, 0.0015% more.

- The split-prime resultant search of class-group relation search
  (defining polynomials of degree 16 and more) decides the split primes in
  closed form when the defining polynomial is exactly a cyclotomic
  polynomial ``Phi_n`` or exactly ``psi_n``, the minimal polynomial of
  ``2 cos(2 pi / n)`` that defines the real subfield of ``Q(zeta_n)``
  (recognized once per polynomial by exact comparison with FLINT's
  ``fmpz_poly_cyclotomic`` and ``fmpz_poly_cos_minpoly``).  For ``p`` not
  dividing ``n``, ``Phi_n`` splits into distinct linear factors modulo ``p``
  exactly when ``p = 1 mod n`` and ``psi_n`` exactly when ``p = +-1 mod n``
  (Lidl and Niederreiter, *Finite Fields*, Theorem 2.47; Washington,
  *Introduction to Cyclotomic Fields*, Theorem 2.13), and the roots are the
  powers ``zeta^k`` of a primitive ``n``-th root of unity, or the sums
  ``zeta^k + zeta^-k``, which replaces the discriminant screen, the
  ``x^p mod f`` test and the root finding.  Every root is checked exactly
  against ``f`` and the roots are checked to be distinct; a prime where
  that fails takes the generic test.  The split primes found, their order
  and the point where the search stops are unchanged, and only the order of
  the roots modulo each prime differs, so every resultant is the one
  computed before.  In ``grh`` mode, outputs are identical on the 46
  cyclotomic and real-cyclotomic corpus rows that finish within 600 s, 26
  of them of degree 16 and more (``cyclotomic_real_163_deg81`` timed out
  on both builds).  Callgrind instruction counts, ``grh`` mode:
  ``cyclotomic_real_37_deg18`` 5.6% fewer (1.971e9 to 1.861e9),
  ``cyclotomic_19_phi18`` 3.6% fewer (1.364e9 to 1.315e9).  No timing has
  been measured.

- The quadratic ``L(1, chi_D)`` evaluation (the approximate functional
  equation used by the analytic class number and the proven class-unit
  computation of quadratic fields) no longer evaluates FLINT's tail bound
  ``acb_dirichlet_afe_tail_bound`` at every index of its two sums.  Before
  each sum it certifies, with the same bound rounded downward, an index
  below which the tail bound cannot fall under the tolerance (the bound
  decreases with the index), and evaluates the upward-rounded bound only
  after it.  Each sum stops at the same index as before and the enclosures
  are identical.  The user-mode instruction count of the proven
  ``imaginary_quadratic_d100000000000319`` benchmark row drops by about 14%.

- The quadratic ``L(1, chi_D)`` evaluation reads the character values
  ``chi_D(n) = (D / n)`` of its two sums from one table filled by a
  segmented sieve, instead of computing a Kronecker symbol for every index of
  each sum.  The symbol is computed at ``n = 1`` and at the primes only; the
  Kronecker symbol is completely multiplicative in ``n``, so every other value
  is the product of two earlier ones, and every value is the same as before.
  The table takes two bits per index and allocates at most about 16 MiB;
  past that size the symbol is computed directly.  Enclosures
  are identical, and the proven outputs of the six imaginary-quadratic corpus
  rows are unchanged.  Busy-machine callgrind instruction counts for the whole
  ``silex-class-unit-instance`` process, ``proven`` mode:
  ``imaginary_quadratic_d100000000000319`` 13.1% fewer (4.242e11 to
  3.684e11).  No timing has been measured.

- In quadratic fields, the coordinate-norm prefilter of class-group relation
  search computes the norm of a candidate ``a + b theta`` as the closed-form
  resultant ``a^2 - f1 a b + f0 b^2`` of the monic defining polynomial
  ``x^2 + f1 x + f0`` instead of calling FLINT's ``fmpz_poly_resultant``.
  The formula is the determinant of the 3 x 3 Sylvester matrix that defines
  the resultant, and the norm is this resultant (Cohen, GTM 138,
  Proposition 4.3.4).  The value is the same integer, so the prefilter's
  decisions and published results are unchanged: ``proven`` outputs are
  identical on every degree-2 row of the corpus and test fixture (26 rows
  compared).  Busy-machine callgrind instruction counts, ``proven`` mode:
  ``imaginary_quadratic_d100000031`` 11.8% fewer (4.70e8 to 4.15e8),
  ``real_quadratic_d100000001`` 0.1% fewer, control
  ``simplest_quartic_t10`` unchanged.

- In cubic fields with a monic defining polynomial
  ``f = x^3 + f2 x^2 + f1 x + f0``, the same prefilter computes the norm of
  a candidate ``g(theta)``, ``deg g <= 2``, as the determinant of the 3 x 3
  matrix of multiplication by ``g(theta)`` in the basis ``1, theta,
  theta^2`` instead of calling FLINT's ``fmpz_poly_resultant``.  FLINT
  defines ``Res(f, g)`` for monic ``f`` as the product of ``g(alpha)`` over
  the roots ``alpha`` of ``f`` (FLINT 3.6.0 ``doc/source/fmpz_poly.rst``,
  ``fmpz_poly_resultant``); that matrix is ``g(C)`` for the companion matrix
  ``C`` of ``f``, whose eigenvalues are the ``g(alpha)``, and the norm is
  this resultant (Cohen, GTM 138, Proposition 4.3.4).  The value is the
  same integer, so the prefilter's decisions and published results are
  unchanged: ``proven`` and ``grh`` outputs are identical on the corpus and
  test fixture (185 rows, 370 runs; 7 runs of degree-32 to degree-81 rows
  timed out at 60 s on both builds).  Callgrind warm-repeat
  instruction counts per transaction, ``proven`` mode:
  ``simplest_cubic_a10`` 3.9% fewer (11.25e6 to 10.81e6),
  ``simplest_cubic_a8`` 4.5% fewer (11.09e6 to 10.60e6), other cubic rows
  0.2-1.1% fewer, control ``real_quadratic_d100000005`` unchanged.

- ``FiniteAbelianGroup`` takes the Smith form of its Hermite normal form
  basis after splitting off the unit pivots (Cohen, Algorithm 5.5.2, steps
  10 and 12): the rows of the pivots with diagonal entry 1 are cleared by
  unimodular column operations and only the remaining block goes to
  ``fmpz_mat_snf_transform``.  This covers class group presentations, whose
  relation HNF is mostly identity.  Invariants are unchanged (the Smith form
  is unique), but the Smith transforms can differ, so a group can publish
  different, equally valid invariant generators.  On the ``grh`` corpus (184
  rows compared; ``cyclotomic_real_163_deg81`` timed out at 120 s on both
  builds) labels, invariants, units, regulators and proof records are
  unchanged.  The invariant generator matrix changed on three rows:
  ``cyclotomic_41_phi40`` and ``imaginary_quadratic_d100000000000319``
  publish the same generators in another order (two generators of equal
  order swapped), and ``real_quadratic_d100000000000009`` publishes a
  different first generator of order 2.  Busy-machine callgrind instruction
  counts, ``grh`` mode: ``real_quadratic_d100000000000009`` 28.6% fewer
  (1.535e9 to 1.096e9), ``imaginary_quadratic_34_grh`` 5.9% fewer,
  ``cyclotomic_64_phi32`` 1.5% fewer, control ``simplest_cubic_a12``
  0.1% fewer.  See "Class groups and order units" in
  :doc:`../reference/algorithms_and_sources`.

- The word-size kernel that counts the roots of the defining polynomial
  modulo each prime in the Belabas-Friedman prime loop squares ``x^k mod f``
  symmetrically: each cross product is formed once and doubled, so a degree
  ``d`` square takes ``d(d + 1)/2`` products instead of ``d^2`` (136 instead
  of 256 at degree 16).  The unreduced sums are the same integers, so the
  counts, the zeta intervals and published results are unchanged: the
  Belabas-Friedman class-regulator intervals are bit-identical on every
  corpus field of degree 2 to 20 (170 fields), and the ``grh`` corpus
  outputs are unchanged on every row that finishes (184 rows).  Callgrind
  instruction counts, ``grh`` mode: ``cyclotomic_32_phi16`` 2.0% fewer,
  ``cyclotomic_real_64_deg16`` 1.3% fewer.

- The same word-size kernel, which also serves the Rabin root split of the
  proven stable scan, reduces each square modulo a sparse defining
  polynomial ``f`` by division with remainder from the top coefficient
  down, one product per nonzero coefficient of ``f`` below the leading one,
  instead of folding every coefficient through a dense table of
  ``x^(d + k) mod f``.  It is used when ``f`` has at most ``d/2`` such
  coefficients at degrees 8 to 18, any number at degrees 19 and 20, and
  none (``f = x^d``) below degree 8, the crossover measured on every
  degree 2 to 20; other polynomials keep the dense table.  The remainder is
  unique and every coefficient is reduced modulo ``p``, so the counts, the
  zeta intervals and published results are unchanged: the ``grh`` corpus
  outputs, including the zeta Belabas-Friedman proof records, are identical
  on every row that finishes (171 of 172 rows).  Callgrind instruction
  counts, ``grh`` mode: ``nonadecic_x19_minus_x_minus_1_proven`` 8.2% fewer
  (the kernel 53% fewer); ``hexadecic_x16_minus_x_minus_1_proven`` and
  ``septendecic_x17_minus_x_minus_1_proven`` unchanged, since their root
  counts run before the kernel's batch and go through FLINT;
  ``cyclotomic_real_q10_c11_deg10``, a dense polynomial, 0.03% more.

- The per-prime root count of the zeta Belabas-Friedman prime loop, used by
  the index-one cutoff search (Theorem 7 prime sum) and for primes the
  batched pass does not cover, uses the same word-size kernel instead of
  FLINT's ``nmod_poly_powmod_x_ui_preinv`` and ``nmod_poly_gcd`` for
  defining polynomials of degree 7 to 20 and primes below the kernel's
  limit.  Both compute ``deg gcd(f, x^p - x)``, so the counts, the zeta
  intervals and published results are unchanged: the ``grh`` corpus
  outputs, including the zeta Belabas-Friedman proof records, are identical
  on every row that finishes (171 of 172 rows;
  ``cyclotomic_real_163_deg81`` timed out at 60 s on both builds).
  Callgrind instruction counts, ``grh`` mode:
  ``hexadecic_x16_minus_x_minus_1_proven`` 3.7% fewer,
  ``septendecic_x17_minus_x_minus_1_proven`` 4.1% fewer,
  ``nonadecic_x19_minus_x_minus_1_proven`` 2.7% fewer,
  ``cyclotomic_real_q10_c11_deg10``, a dense polynomial, 0.9% fewer.

- Once the relation module's HNF checkpoint has full rank, refreshing it
  first reduces each relation added since modulo the checkpoint HNF and keeps
  the checkpoint when every one reduces to zero, instead of recomputing the
  HNF of the checkpoint and the new rows with ``fmpz_mat_hnf_modular``.  Rows
  inside the checkpoint lattice cannot change it, and the HNF of a lattice is
  unique, so the skipped work would have reproduced the stored checkpoint; a
  row outside the lattice still triggers the full refresh.  On the ``grh``
  corpus 550 of 611 full-rank refreshes are skipped.  Published results are
  unchanged on every row of the ``grh`` and ``proven`` corpora that
  finishes (184 and 177 rows compared); only the work changes (callgrind
  instruction counts, ``grh`` mode: ``simplest_cubic_a12`` 15% fewer,
  ``real_quadratic_d100000000000009`` 4.9%,
  ``lmfdb_8_8_73116160000_2`` 2.4%, ``cyclotomic_35_phi24`` 0.2%).

- Appending a relation to a class-group computation adds the row to the
  relation module in place instead of first copying the whole module
  (modular rank basis, retained rows and HNF checkpoint).  The add records
  how to undo itself, and every failure after it restores the module exactly,
  so a failed append still leaves the module unchanged.  Published results
  are unchanged on every row of the ``grh`` corpus that finishes (184 rows
  compared); only the work changes (callgrind instruction counts, ``grh``
  mode: ``pure_x3_minus_6`` 25% fewer, ``real_quadratic_5`` 10%,
  ``imaginary_quadratic_34`` 11%, ``simplest_cubic_a12`` 8%,
  ``cyclotomic_64_phi32`` 3%).

- The relation residue screen in class-group relation search tests an
  element against the degree-one primes of a factor-base block in word-size
  arithmetic when the rational prime ``p`` is below ``2^64``.  It reduces the
  element's coordinates (or its polynomial in the generator) modulo ``p``
  once per block and evaluates them at each prime's root with FLINT's
  ``n_mulmod_shoup`` (``p`` below ``2^63``) or ``nmod_mul``, instead of a
  Horner evaluation in ``fmpz`` with a reduction at every step.  Larger
  primes keep the ``fmpz`` evaluation.  The screen's answers are the same,
  and published results are unchanged on every row of the ``grh`` corpus
  that finishes (184 rows compared); only the work changes (callgrind
  instruction counts, ``grh`` mode: ``cyclotomic_32_phi16`` 8% fewer,
  ``cyclotomic_real_64_deg16`` 0.7%).

- The general product of two integral ideals (neither scalar nor with a known
  principal generator) reduces the ``2n x n`` rows ``[m_k H; H M_beta]``
  with FLINT's ``fmpz_mat_hnf_modular_eldiv`` modulo ``m_h m_k``, the
  product of the two ideals' minima, as PARI's ``idealHNF_mul_two`` does
  with ``ZM_hnfmodid``, instead of a full ``fmpz_mat_hnf``.  The product
  ideal contains ``m_h m_k``, so the modulus is valid in any order and does
  not rely on the order's maximality flag; the result is the same canonical
  HNF.  Published results are unchanged on every row of the ``grh`` corpus
  that finishes (184 rows compared); callgrind instruction counts, ``grh``
  mode: ``cyclotomic_32_phi16`` 1.8% fewer, ``cyclotomic_real_64_deg16``
  4.4% fewer.

- The Hensel ``is_power`` path computes the leading coefficient of an
  element's primitive integral characteristic polynomial (its ``n``-th power
  pre-filter and height bound) from the integral multiplication matrix
  reduced modulo ``L^d``, with ``L`` the matrix's common denominator, instead
  of from the full rational characteristic polynomial.  The value is the same
  on every input; only the size of the numbers changes.  On the ``proven``
  ``multiquadratic_m23_m31_m47`` row the saturation proof's unit products
  have coefficients of 2-7 million bits over 24-bit denominators, while the
  reduced matrix entries have at most ``d log_2 L`` bits.

- The ``proven`` relation-saturation proof takes the relation-kernel basis of
  every multi-row kernel over a presentation with more than 32 generators,
  and the relation coefficients of its beta rows, from the LLL reduction of ``[c*A | I]`` (the same reduction as the analytic
  finish's kernel basis) instead of the left transform of the presentation's
  Hermite normal form: the kernel rows are the rows with zero ``A`` part,
  accepted on the exact checks and ``fmpz_mat_is_reduced``, and each beta row
  is solved exactly against the remaining rows (Havas, Majewski and Matthews,
  1998, section 6), checked as ``c*A`` equal to the exponent rows, and
  size-reduced as before.  A failed check, a kernel of one row, a
  presentation with at most 32 generators, or an unsolvable system reads
  the presentation's left transform as before.  The cutoff is a measured
  size crossover: on small presentations the extra reduction costs more
  than the left transform.
  Labels, certification and saturation statuses, and the published class
  group and units are unchanged on every row of the proven corpus that
  finishes (177 rows compared with the previous commit: no proof-record
  field changed on any row, including the ``rank``, ``target_rank`` and
  ``local_primes`` of every saturation record); only the running time
  changes.  Busy-machine measurement (3 repetitions each, medians): proven
  ``real_quadratic_d10000000005`` 2.44 s before and 0.35 s after;
  ``real_quadratic_d100000000000009`` did not finish within 120 s before and
  took 6.4 s after (5.0-6.9 s); the small ``real_quadratic_d100000001``,
  below the crossover, took 0.05 s before and after.

- ``decompose_prime`` reads the order's memoised multiplication table
  (``Order::multiplication_table``) when it splits a prime that divides the
  index, instead of forming every basis product through
  ``OrderElement::multiply`` on each call.  The table and every published
  result are unchanged on the ``grh`` corpus (184 rows compared;
  ``cyclotomic_real_163_deg81`` timed out at 180 s on both builds); only the
  work changes (busy-machine callgrind instruction counts: ``grh``
  ``cyclotomic_real_q10_c11_deg10`` 3.0% fewer, ``multiquadratic_m3_m5_m7``
  2.7% fewer, control ``cyclotomic_real_37_deg18`` unchanged).

- Ideal arithmetic that forms the multiplication matrix of an order element
  (principal and two-element ideals, two-element search and ideal products,
  and the inverse of a prime ideal) reads the order's memoised
  multiplication table in place instead of copying its n^3 entries on every
  call.
  ``Order::multiplication_table`` still returns a copy and is unchanged.
  Published outputs are identical on the ``grh`` corpus; only the work
  changes (busy-machine callgrind instruction counts, ``grh``:
  ``cyclotomic_64_phi32`` 2.9% fewer, ``cyclotomic_real_37_deg18`` 0.9%
  fewer).

- The ``proven`` analytic finish no longer reduces its relation kernel from
  scratch at every finish check.  The finish workspace keeps the
  double-precision LLL phase output of its last finish kernel and, after
  relations are appended, starts the next reduction from that output
  extended by the new relation rows, a basis of the same lattice; the rows
  are accepted on the same two exact checks, and the full reduction is the
  fallback.  Published outputs are identical on the ``proven`` corpus (178
  rows compared, ``multiquadratic_m23_m31_m47`` included; seven large
  cyclotomic rows timed out at 120 s on both builds).  Callgrind
  instruction counts (busy machine): ``simplest_quartic_t10`` 34.0% fewer
  (6.70G to 4.42G), ``pure_x6_minus_2`` 2.3% fewer.  No timing has been
  measured.

- The ``proven`` HNF unit witnesses take their relation-kernel rows from the
  same route as the analytic finish: FLINT's double-precision LLL phase
  (``fmpz_lll_d_with_removal_knapsack``) on ``[c*A | I_n]``, accepted on the
  exact kernel checks (row count ``n`` minus the rank, ``v*A = 0``, exact
  rank), with the ``fmpz_lll`` route as the fallback.  FLINT's final
  reducedness check, which the kernel claim does not use, no longer runs on
  the witness kernel.  Where that check would have rejected the phase, the
  witness rows are another basis of the same kernel lattice and the unit
  generators are equally valid generators of the same unit group.  Published
  outputs are identical on the ``proven`` corpus (178 rows compared,
  ``multiquadratic_m23_m31_m47`` included; seven large cyclotomic rows timed
  out at 120 s on both builds).  Callgrind instruction counts (busy
  machine): ``simplest_quartic_t10`` 68.2% fewer (4.41G to 1.40G),
  ``pure_x6_minus_2`` 46.4% fewer (299M to 160M), control
  ``imaginary_quadratic_d10000000799`` unchanged.  No timing has been
  measured.

- The extension route of the ``proven`` relation-saturation kernel basis
  (multi-row kernels over presentations with more than 32 generators) first
  takes the rows of FLINT's double-precision LLL phase
  (``fmpz_lll_d_with_removal_knapsack``) on ``[c*A | I_n]``, without
  FLINT's final reducedness check of the whole reduced matrix, and accepts
  them under the same checks as before: the exact kernel checks and the
  certificate ``fmpz_mat_is_reduced`` on the kernel rows.  When the phase or
  a check fails, ``fmpz_lll`` runs on the unchanged input as before.  Where
  FLINT's check would have rejected the phase but the certificate holds, the
  saturation kernel rows are another certified LLL-reduced basis of the
  kernel, and the image rows give another basis of the row lattice of the
  relation matrix, each derived beta row being checked exactly, so the
  proof's auxiliary data can differ as for a change of route; soundness and labels do not depend on it.  Published outputs and
  proof records are identical on the ``proven`` corpus (178 rows compared,
  five of them on this route, ``multiquadratic_m23_m31_m47`` included;
  seven large cyclotomic rows timed out at 120 s on both builds).  Callgrind
  instruction counts (busy machine): ``real_quadratic_d10000000005`` 26.3%
  fewer (4.99G to 3.67G), control ``imaginary_quadratic_d10000000799``
  unchanged.  No timing has been measured.

- ``decompose_prime`` rebuilds the index-divisor primes it keeps in the
  order's shared data without re-running the ideal closure test on each
  stored Hermite normal form: every stored matrix is one the library already
  built and published as an ideal of the same order, and builds with
  assertions enabled still run the test.  Decompositions and every published
  result are unchanged on the ``grh`` corpus; only the work changes
  (busy-machine callgrind instruction counts: ``grh``
  ``cyclotomic_real_q10_c11_deg10`` 7.6% fewer, ``multiquadratic_m3_m5_m7``
  11.0% fewer).
- ``grh`` incremental independence decides a dependent candidate unit without
  waiting for its Gram-determinant ball to shrink: when the incremental ball is
  undecided, it reconstructs a rational relation from the coordinates of the
  candidate's logarithmic row in the kept rows and accepts "dependent" only if
  the relation's unit is shown a root of unity by Hecke's ``is_torsion_unit``
  test (every ``|log|sigma||`` at most ``log(1 + log(d) / (6 d^2))``, with
  Dobrowolski's bound on the house of a non-root-of-unity).  A failed or
  inconclusive check leaves the test as before.  Labels, class and unit data
  (kept units inferred from identical regulator values and relation counts)
  are unchanged on the full ``grh`` and ``proven`` corpora; only
  ``unit_group.regulator_radius`` differs (the regulator value is identical) on
  ``cyclotomic_17_phi16``, ``cyclotomic_19_phi18``, ``cyclotomic_32_phi16``,
  ``cyclotomic_33_phi20``, ``cyclotomic_39_phi24``, ``cyclotomic_40_phi16``,
  ``cyclotomic_44_phi20``, ``cyclotomic_48_phi16``, ``cyclotomic_56_phi24``,
  ``cyclotomic_60_phi16``, ``cyclotomic_72_phi24``, ``cyclotomic_84_phi24``,
  ``cyclotomic_real_31_deg15`` (7.7484e-31 to 7.7615e-31),
  ``cyclotomic_real_q10_c11_deg10``, and the ``grh`` runs of the
  ``x^16 - x - 1``, ``x^17 - x - 1`` and ``x^19 - x - 1`` rows
  (``hexadecic_``, ``septendecic_`` and ``nonadecic_x*_minus_x_minus_1_proven``),
  because precisions at which embeddings are evaluated change.  See
  "Class groups and order units" in :doc:`../reference/algorithms_and_sources`.

- The ``proven`` analytic finish builds the kernel basis behind its unit
  count and regulator product with FLINT's double-precision LLL phase
  (``fmpz_lll_d_with_removal_knapsack``) and accepts the rows on the two
  exact kernel checks (row count ``n`` minus the rank, ``v*A = 0``), without
  FLINT's final reducedness check, which the kernel claim does not use; when
  the phase fails or a check fails it uses the ``fmpz_lll`` route as before.
  The relation-saturation kernel keeps ``fmpz_lll``.
  Decisions and every published result are unchanged on the proven and
  ``grh`` corpora; only the running time changes (busy-machine
  measurement: proven ``real_quadratic_d100000001`` used 60% fewer user
  instructions, 1.45e9 to 0.58e9, and ``real_quadratic_d100000005`` 20%
  fewer).

- Reducing relation units modulo the unit group applies at most 10
  approximate reductions at one precision and then doubles the precision, as
  the reference does, stopping at the existing precision cap.  Before, the
  retries at one precision had no bound.  The test suite applies at most one
  approximate reduction per precision, so its results are unchanged.

- The baby-step giant-step quotient logarithms of the unit saturation proof
  are taken only while their baby-step table fits in 2^24 slots (256 MiB,
  ``ell`` below about 2^46); a larger ``ell`` keeps the linear walk, which
  takes up to ``ell`` steps, so such an ``ell`` is a time cost, not a crash.
  Before, an ``ell`` near 2^64 would have asked for a table of tens of GB and
  an allocation failure would have terminated the process.  Below the cap
  the table is now allocated without throwing, and a failed allocation takes
  the same walk instead of terminating the process.  Logarithms and
  published results are unchanged.

- The baby-step giant-step quotient logarithms of the unit saturation proof
  (word-size degree-one primes, ``ell`` of 7 bits or more) look up their baby
  steps in a hash table, as the reference's ``baby_step_giant_step`` does with
  its ``Dict``, instead of a sorted array searched by binary search, and
  multiply by the fixed step factors with precomputed quotients.  Logarithms
  and every published result are unchanged; only the work changes (about
  7% fewer instructions on the proven row ``random_d9_h4_s8_proven``,
  busy-machine ``perf stat`` instruction counts).

- The capped T2 witness search of the ``proven`` factor-base honesty check
  rejects a candidate whose norm is not smooth over the factor-base and
  required rational primes from its coordinates, with the exact norm from the
  order's multiplication table times the norm of the search's back
  multiplier, before building the candidate element, and tells rational
  scalars apart from the same coordinates.  These are exactly the candidates
  the direct order-element test rejects by its norm cofactor
  (``buch2.c:can_factor``), and each still counts as a factor attempt, so
  witnesses, caps, honesty verdicts and every published result are
  unchanged; only the running time changes, on degree 2 to 4 fields.

- The small-LLL candidate loop of class-group relation search skips a
  candidate that is a root of unity times a candidate already tried for the
  same ideal, in imaginary and totally complex fields of even degree.  The
  candidate would give the same relation up to a unit already in the unit
  group, so it adds no new relation.  Each skipped candidate keeps its
  counters, matches are confirmed exactly (hash keys only index candidates),
  and when the orbit cannot be built the skip is off, so relation counts,
  class groups, regulators and every published result are unchanged; only the
  work changes (callgrind instruction counts: 14.7% fewer on
  ``cyclotomic_32_phi16``, 12.2% on ``cyclotomic_48_phi16``, 6.9% on
  ``cyclotomic_17_phi16``, controls within 0.1%; these figures were measured
  before the early exit for odd degree was added, which does not affect the
  degree 16 fields named, so odd-degree controls may differ slightly).

- The relation residue screen in class-group relation search values a
  factor-base prime that has no residue polynomial (an index divisor) by its
  exact valuation of the element, with the known norm, instead of sending the
  whole element to the principal-ideal factorization fallback.  A prime with
  a residue polynomial in the generator, over a rational prime that divides
  the index of the generator's order or the denominator of the element's
  polynomial in the generator, still uses the fallback.  Relations, valuations and every published result
  are unchanged; only the running time of relation search at fields with
  index divisors in the factor base changes.

- Valuations at primes of a maximal order that have no Kummer quotient map
  (such as index divisors) are, when the bound is at least two, the element
  lies in the prime, the norm shortcut does not apply and the rational prime
  fits in a word, counted with an anti-uniformizer, found once per prime by a linear system
  over ``F_p``, instead of testing containment in successive powers of the
  prime ideal.  Valuations, factorizations and every published result are
  unchanged; only the work changes (about 23% fewer instructions on the
  ``grh`` row ``multiquadratic_m23_m31_m47``).  Primes that do not fit in a
  machine word keep the earlier route.  The method follows the
  coordinate-divisibility valuation of the reference number-field system and
  Cohen, GTM 138, Section 4.8.3.

- ``factor_base_class_group_bound`` and the proven generation requirement
  now use Zimmert's bound (Zimmert 1981, Satz 2) in every degree, not only
  up to degree 20.  Above degree 20 the bound is much smaller: for
  ``Q(zeta_23)`` it drops from 9324407 to 28378.  The
  ``gamma`` of Satz 2 comes from a generated table up to degree 64 and from
  a deterministic Arb search above it.  Results for degree 20 and below are
  unchanged, and the generation basis stays ``minkowski_type``.  In proven
  mode the fields ``Q(zeta_m)`` for m = 23, 35, 39, 45, 56,
  72, 84 used to run past the 120 s caps used in testing (600 s for
  ``Q(zeta_23)``) and now finish; their class groups and regulators agree
  with ``grh`` mode.  See "Class groups and order units" in
  :doc:`../reference/algorithms_and_sources`.

- ``Element::is_power`` and ``Element::is_square`` (and the factored-element
  root tests built on them) now find roots in fields of degree 10 and higher,
  where they previously could only answer ``false`` from a residue disproof
  and reported every true power as unsupported.  The pure-power Hensel lift
  now runs in every degree and, from degree 10 on, chooses its prime as
  Hecke's ``_roots_hensel`` does there (``STABILIZED = 2``).  For example,
  ``zeta_19`` is now found to be a cube in ``Q(zeta_19)``, and ``zeta_8`` and
  ``2 zeta_8`` squares in ``Q(zeta_32)``.  A ``true`` answer still needs the
  exact check ``c^n == a``, a ``false`` answer still needs a residue
  disproof, and a lift that ends without a verified root is still reported
  as unsupported.  Two saturation consumers keep the old degree-10 limit:
  the square tests of ``grh`` and ``proven`` class-relation saturation with
  units, and the kernel-row root tests of the local unit saturation proofs
  (``OrderUnitGroup::prove_local_saturated`` and the proofs of
  ``prove_index_bound``).  Following the lift there gave the same results
  with more work (about 15% more instructions on
  ``cyclotomic_real_136_deg32`` in ``grh`` mode, 24% on
  ``cyclotomic_25_phi20`` in ``proven`` mode).  Published results are
  unchanged on every ``grh`` and ``proven`` corpus row that finishes within
  300 seconds.  The public unit-saturation calls
  ``OrderUnitGroup::saturate_row``, ``OrderUnitGroup::saturate_local_once``
  and ``OrderUnitGroup::saturate_bounded`` are not inside either limited
  scope, so they now lift in degree 10 and higher.  A true ``ell``-th power
  row that is not a formal power is now saturated with the verified root,
  where ``saturate_row`` used to fail because the root was undecided.  See
  "Element powers and roots" in
  :doc:`../reference/algorithms_and_sources`.

- The Taylor stepping of the incomplete gamma values in the real-quadratic
  ``L(1, chi_D)`` evaluation (the sums used by the proven class-unit
  computation of real quadratic fields) now bounds each block's truncation
  with Johansson's Lemma 5 (arXiv:2110.10583, section 3.2.2) with a power of
  two radius ``R`` below the anchor, as FLINT's ``arb_hypgeom`` stepping does,
  instead of the earlier geometric bound.  The block length, the number of
  terms (up to 48) and the choice between a block and a direct evaluation come
  from a measured cost model.  Every value remains a rigorous enclosure;
  published outputs and certification are unchanged on the tested ``proven``
  corpus rows, and the radii of the intermediate balls differ.  Each block's
  Taylor coefficients now come from recurrences in ``O(M)`` ball operations
  (Johansson's eq. (22), rewritten without subtraction) instead of ``O(M^2)``
  dot products; published outputs, including the regulator radius, are
  unchanged on the ``proven`` corpus rows.  See "Number fields, orders, and ideals" in
  :doc:`../reference/algorithms_and_sources`.

- When the relation search factors an integral relation generator ``g`` through
  its principal ideal ``g O``, it computes the HNF of ``g O`` modulo the norm
  ``|N(g)|`` it already knows, with FLINT's ``fmpz_mat_hnf_modular``, instead of a full
  HNF of the multiplication matrix.  The result is the same canonical HNF,
  so published outputs are unchanged on the tested ``grh`` and ``proven``
  corpus rows.  See "Number fields, orders, and ideals" in
  :doc:`../reference/algorithms_and_sources`.

- The compact-representation reconstruction of ``grh`` units, when an
  exponent has more than 64 bits, prefers CRT primes at which the defining
  polynomial splits into linear factors and reduces the exponents of the
  modular power products modulo the unit group exponent ``p - 1`` (``lcm(p^d - 1)`` at squarefree
  primes that do not split), making
  negative exponents positive where that is cheaper.  The primes differ from
  PARI's ``init_modular_big`` sequence only for such rows; every reconstructed
  unit and published output is unchanged.  See
  :doc:`../reference/algorithms_and_sources`.

- At a CRT prime found to split by that preference, the compact-representation
  reconstruction computes the modular power products in evaluation form: the
  values of each base at the roots of the defining polynomial modulo ``p`` are
  multiplied coordinate-wise, and the interpolation back is folded into the
  change to order coordinates, instead of multiplying polynomials modulo the
  defining polynomial as PARI's ``FlxqX_chinese_unit`` does.  Evaluation at
  the roots is a ring isomorphism, so the same primes are rejected, the
  residues are the same, and published outputs are unchanged on the tested
  ``grh`` and ``proven`` corpus rows.  On a busy machine, user-space
  instructions for ``cyclotomic_41_phi40`` in ``grh`` mode fall from
  66.19e9 to 61.22e9 (-7.5%, ``perf stat -r 3``); the control row
  ``cyclotomic_real_q10_c11_deg10`` is unchanged.  See
  :doc:`../reference/algorithms_and_sources`.

- The preference for CRT primes at which the defining polynomial splits, and
  with it the evaluation-form power products, now also applies when the
  exponents are short, whenever the modeled cost of the power products exceeds
  the cost of the search for such a prime.  Reconstructed units and published
  outputs are unchanged (184 of 185 ``grh`` corpus rows dump-identical; the ``cyclotomic_real_163_deg81`` row times out in both builds).
  Callgrind instruction counts (Ir, not wall time; busy machine) fall by
  7.42% on ``cyclotomic_64_phi32``, 7.24% on ``cyclotomic_real_37_deg18``,
  8.16% on ``cyclotomic_51_phi32``, 7.77% on ``cyclotomic_real_64_deg16``,
  7.22% on ``cyclotomic_real_41_deg20``, 5.32% on
  ``cyclotomic_real_29_deg14`` and 3.74% on ``cyclotomic_37_phi36``; no row
  changes by more than 1% in the other direction (``cyclotomic_real_31_deg15``
  +0.21%).

- That preference tests whether the defining polynomial splits into distinct
  linear factors modulo a candidate prime ``p`` in closed form when the
  polynomial is exactly ``Phi_n`` or exactly ``psi_n``, the minimal polynomial
  of ``2 cos(2 pi / n)`` (recognized once per reconstruction with the same
  exact detectors the Belabas-Friedman count uses): for ``p`` not dividing
  ``n``, ``Phi_n`` splits so exactly when ``p = 1 mod n`` and ``psi_n``
  exactly when ``p = +-1 mod n`` (Lidl and Niederreiter, *Finite Fields*,
  Theorem 2.47; Washington, *Introduction to Cyclotomic Fields*,
  Theorem 2.13), instead of computing ``x^p`` modulo the polynomial.  Primes
  dividing ``n`` and all other polynomials keep that test.  The answer is
  the same at every prime, so the same CRT primes are chosen and every
  reconstructed unit and published output is unchanged (46 of 47 cyclotomic
  and real-subfield ``grh`` corpus rows output-identical; the
  ``cyclotomic_real_163_deg81`` row was not run to completion).  Callgrind
  instruction counts (Ir, not wall time; busy machine) fall by 8.74% on
  ``cyclotomic_real_31_deg15``, 2.72% on ``cyclotomic_real_29_deg14``,
  2.33% on ``cyclotomic_real_37_deg18``, 1.11% on ``cyclotomic_real_64_deg16``
  and 0.97% on ``cyclotomic_real_41_deg20``; the ``Phi_n`` rows measured
  (``cyclotomic_19_phi18``, ``cyclotomic_27_phi18``, ``cyclotomic_64_phi32``,
  ``cyclotomic_41_phi40``) do not run the test and are unchanged, and
  ``cyclotomic_37_phi36`` is unchanged (+8 Ir on fresh base and branch
  builds; an earlier +0.03% was a memory-layout artifact in ``memcpy``).

- ``Lat::lll_reduce``, the rounded-embedding LLL of the LLL relation search,
  and the unit-candidate and relation-saturation kernel bases of the
  class-group computation share one certified first LLL phase.  Its exact
  reducedness certificate is an integer Gram-Schmidt test when the reduced
  entries have at most 20 bits and ``fmpz_mat_is_reduced`` otherwise; both
  decide the same predicate for FLINT's parameter range ``eta^2 < delta`` (all
  callers use eta 0.51 with delta 0.99 or 0.5), and the integer test measured faster at those
  sizes.  ``Lat::lll_reduce``, the rounded-embedding LLL and the saturation
  kernel previously always used ``fmpz_mat_is_reduced``.  Every route still
  returns the basis and transform ``fmpz_lll`` returns, so every published
  result is unchanged.  See ``Lat::lll_reduce`` in
  :doc:`../reference/algorithms_and_sources`.
- The two integer LLL calls of the grh two-LLL ideal-lattice route (the
  ``Z_BASIS`` pre-reduction and the ``GRAM`` reduction) take the same
  certified first LLL phase.  The ``GRAM`` certificate is the integer
  Gram-Schmidt test up to rows times bits of 3000 and FLINT's
  ``fmpz_lll_is_reduced`` above that; a failed certificate restores the input
  and calls ``fmpz_lll``, so every published result is unchanged.  See
  :doc:`../reference/algorithms_and_sources`.
- The integer LLL of the finite-ideal T2 enumeration setup (the reduction of
  a prime ideal's rounded embedding rows, run for each ideal of the
  factor-base honesty check, and for each ideal of the finite-ideal relation
  search in both ``grh`` and ``proven`` mode) takes the same certified first
  LLL phase, which skips FLINT's multiprecision check of the phase output.
  A failed certificate restores the input and calls ``fmpz_lll``, and rows
  with entries above 250 bits call ``fmpz_lll`` directly, so the reduced bases and
  every published result are unchanged.  On a busy machine the ``proven``
  class/unit computation of the field defined by ``x^12 + 7`` took about 16%
  less CPU time (median of seven alternating runs); no controlled measurement
  has been made.  See :doc:`../reference/algorithms_and_sources`.
- Relation factoring over the factor base no longer computes the valuation
  of the last residue hit above a rational prime ``p`` when the factor base
  holds every prime ideal above ``p``: it is what is left of the ``p``-adic
  valuation of the norm after the other hits, divided by the residue degree.
  Other cases compute it as before, so exponent rows and published results
  are unchanged wherever the computation previously succeeded.  On an idle
  machine (2026-10-16, 21 paired runs), the ``grh`` class/unit computation of
  ``cyclotomic_41_phi40`` took 4940.03 ms instead of 5025.96 ms (ratio 0.983),
  with identical outputs.  See :doc:`../reference/algorithms_and_sources`.

- The finite-ideal T2 enumeration setup computes the Arb Gram matrix of a
  reduced ideal basis once per unordered pair of rows instead of for both
  triangles: the lower triangle is copied into the upper one (the
  Cholesky step that read only the lower triangle was later removed).  On an idle
  machine (2026-10-16, paired interleaved runs, medians) the ``proven``
  class/unit computation of the field defined by ``x^12 + 7`` took 1198 ms
  before and 1138 ms after (ratio 0.950), and the per-ideal setup of the
  ``proven`` factor-base honesty scan of the 23rd cyclotomic field took about
  18% less time (21.4% more setups in 45 s); a control row was unchanged
  (ratio 1.000).

- Each lower-triangle entry of that T2 enumeration Gram matrix is now one
  ``arb_dot`` of two embedding rows instead of a sum of ``arb_mul`` products.
  The entries stay rigorous Arb enclosures of the Gram matrix, but their
  midpoints and radii can differ from the previous ones by rounding noise, so
  the double quadratic form handed to the enumeration can differ at that
  level.  Published results are therefore not guaranteed identical in
  general (for example, which element the enumeration finds first can
  change); they were identical on the tested ``proven`` corpus rows (197
  rows compared; 8 more timed out at 120 s on both builds).  On a busy machine (``perf stat``, 3 runs each), the
  ``proven`` class/unit computation used 2.9% fewer user-space instructions
  for the field defined by ``x^12 + 7`` and 6.6% fewer for the 23rd
  cyclotomic field; this has not been measured on an idle machine.

- Publishing a class-group presentation no longer recomputes the Smith form
  (``fmpz_mat_snf_transform``) of the HNF basis of the relation lattice when
  that basis is equal to the one of the previous publish, as it is when new
  relations leave the lattice unchanged; the Smith form and right transform
  of that basis are reused.  Published outputs are unchanged on the tested
  ``grh`` and ``proven`` corpus rows.  On a busy machine, the change in the
  ``grh`` class/unit computation of the field defined by ``x^32 + 1`` was
  small and within run-to-run noise; no controlled measurement has been made.

- The ``grh`` and ``proven`` class saturation with units no longer repeats the
  power test of a kernel row whose exact integer vector it has already
  settled in the same round of the prime scan: within a round no relation,
  unit or factor-base entry is appended, so the outcome of such a row cannot
  change at a later prime.  Published outputs are unchanged on the tested
  ``grh`` and ``proven`` corpus rows.  The scan runs on many ``grh`` corpus
  rows at the default settings (for example cyclotomic, pure and quadratic
  fields), and the memo skips rows on most of them; no controlled
  measurement has been made.  See :doc:`../reference/algorithms_and_sources`.

- The rounded-embedding LLL of the LLL relation search no longer pays
  FLINT's multiprecision reducedness pre-check on every call.  For at least
  two rows and entries of at most 250 bits it runs FLINT's double-precision
  first phase (``fmpz_lll_d_with_removal_knapsack``) and accepts it only when
  an exact certificate shows it LLL-reduced, as ``Lat::lll_reduce`` does;
  otherwise it restores the input and calls ``fmpz_lll``.  The reduced
  basis and transform are those ``fmpz_lll`` returns, so every ideal's basis
  and every published result is unchanged.  See "Class groups and order
  units" in :doc:`../reference/algorithms_and_sources`.

- The one-large-prime step of relation factoring builds only the prime
  ideals above the large rational prime that can contain the element, found
  by a Dedekind--Kummer divisibility test, instead of every prime above it,
  when the prime does not divide the index of the equation order.  The
  primes it builds are those built before, in the same order, so published
  outputs are unchanged.  See "Local algebra and relations" in
  :doc:`../reference/algorithms_and_sources`.

- On a maximal order that is not the equation order, a class-group partial
  relation whose large prime has norm a rational prime ``q`` no longer
  builds that prime ideal when it is found.  It is stored with ``q``, and the
  prime ideals are built only when a second partial relation lies above the
  same ``q``.  The store, match and drop decisions are unchanged, so
  published outputs are unchanged.  See "Local algebra and relations" in
  :doc:`../reference/algorithms_and_sources`.

- Two such deferred partial relations above the same ``q`` are now compared
  by a root key, the root modulo ``q`` of the degree-one gcd of the defining
  polynomial and the generator's polynomial, without building either prime
  ideal.  Equal keys mean the same prime ideal, so the store, match and drop
  decisions and published outputs are unchanged.  Pairs without a key are
  built and compared as before.  On ``cyclotomic_real_q10_c11_deg10`` in
  ``grh`` mode, callgrind instruction counts fall 4.5%.  See "Local algebra
  and relations" in :doc:`../reference/algorithms_and_sources`.

- On a maximal equation order whose defining polynomial is nice (monic
  with integer coefficients), a class-group partial relation whose norm
  divides out completely over the factor base's rational primes no longer
  factors the principal ideal to find its large prime.  Other orders and
  defining polynomials still take the full factorization.  The base-prime
  valuations leave a norm deficit over at most one rational prime ``p``; only
  ``p`` is decomposed, and the large prime is the prime above ``p`` outside
  the base with valuation 1 and residue degree equal to the deficit.
  Deficits over two primes, no deficit, or an exponent other than 1 discard
  the element, as the full factorization does.  ``grh`` outputs, with timing
  keys removed and including ``skipped_dependent_relation_count``, are
  identical on 171 corpus rows.  Whole-process callgrind Ir of ``grh`` drops
  by 5.85% on ``nonadecic_x19_minus_x_minus_1``, 9.46% on
  ``tridecic_x13_minus_x_minus_1`` and 5.46% on
  ``septendecic_x17_minus_x_minus_1``.  See "Local algebra and relations" in
  :doc:`../reference/algorithms_and_sources`.

- The ``proven`` analytic finish no longer computes the HNF transform of
  the relation matrix at every check.  It checks the relation rank with
  ``fmpz_mat_rank`` and computes the transform only when the LLL kernel
  basis fails its exact checks.  The kernel basis and every published
  output are unchanged on the tested ``proven`` corpus rows.  On a busy
  machine, the 17 analytic finish checks of the field defined by
  ``x^2 - 10000000005`` (``proven``) took 1.6 to 3.1 s instead of 71 to 143 s over three runs
  each.  See "Class groups and order units" in
  :doc:`../reference/algorithms_and_sources`.

- The relation search residue screen now also runs on maximal orders
  that are not the equation order, for primes that do not divide the
  equation-order index: it tests the theta-numerator of an element modulo
  the prime ideal's polynomial instead of falling back to a principal-ideal
  factorization.  Published results are unchanged: 185 corpus rows in
  ``grh`` and 185 in ``proven`` mode gave identical published output before
  and after (``grh``: 184 finished, 1 timeout on both; ``proven``: 168
  finished, 17 timeouts on both), and the screen agreed with the
  principal-ideal fallback on every decision checked.  See "Class groups and
  order units" in :doc:`../reference/algorithms_and_sources`.

- The ``proven`` analytic finish now obtains a small kernel basis for
  the unit exponent rows by LLL reduction of ``[c*A | I]`` with exact
  checks and a fallback to the HNF-transform rows, instead of using the
  HNF transform rows directly.  Published outputs are unchanged.  On a
  busy machine, ``real_quadratic_d1000000000009`` now finishes ``proven``
  within a 300 s limit where it timed out before.  See "Class groups and
  order units" in :doc:`../reference/algorithms_and_sources`.

- ``FactoredElement::is_power_si`` (the reduced test, ``n >= 3``) in degree
  10 and higher first runs the residue disproof at the first admissible
  prime on the factors of the leftover, before forming the leftover's
  product.  The disproof answers
  "not a power" only where the residue disproof on the expanded leftover
  would.  Otherwise the leftover is expanded and tested as before, so every
  answer is unchanged, with one accepted exception: a non-power that the
  disproof decides now returns "not a power" where expanding the leftover
  would have run out of resources and returned a failure.  ``grh`` saturation on ``Q(zeta_52)`` (degree 24)
  no longer expands most of its non-cube leftovers.  See "Factored elements and
  analytic products" in
  :doc:`../reference/algorithms_and_sources`.

- The ``proven`` relation-saturation proof now takes the relation-kernel
  basis that its ``beta`` rows are size-reduced against from the same
  ``[c*A | I]`` reduction, with the same exact checks and an
  ``fmpz_mat_is_reduced`` certificate, when the kernel has entries above
  250 bits, instead of running ``fmpz_lll`` on that kernel.  The
  ``fmpz_lll`` basis remains the fallback.
  On an idle machine (2026-10-16, release build, three paired runs),
  ``real_quadratic_d1000000000009`` ``proven`` took 14.58 s instead of
  104.07 s (ratio 0.140, range 0.139-0.141), with identical published outputs and
  saturation proof records; the proven corpus rows, whose kernels are
  smaller, take the route they took before.  See "Class groups and order units" in
  :doc:`../reference/algorithms_and_sources`.

- The exact class number of an imaginary quadratic field with
  ``|D| >= 2^44`` (``proven`` class/unit computations) now first evaluates
  ``L(1, chi_D)`` to an absolute tolerance sized for the class number,
  instead of FLINT's precision mapping at the bit length of ``|D|`` plus 32
  bits.  The enclosure is still rigorous and the class number is still taken
  only when its ball holds exactly one positive integer.  When that first
  step does not isolate it, the previous precisions are tried as before, so
  the class number and every published output are unchanged and no field
  fails that succeeded before.  See "Class groups and order units" in
  :doc:`../reference/algorithms_and_sources`.

- The ``proven`` imaginary quadratic witness step builds each factor-base
  row's ideal Hermite normal form by Hensel lifting the prime roots and
  combining them with the Chinese remainder theorem, instead of multiplying
  ideals.  Published results are unchanged.

- The stable auxiliary-prime scan of the ``proven`` unit saturation proof
  (proof rank two or more) builds each ``ell``-th-power character column by
  evaluating the units at the degree-one roots of the defining polynomial
  modulo ``q``, as the proof-selector scan already does, instead of
  decomposing ``q`` into prime ideals and reducing into each residue field.
  The roots are taken in the order ``decompose_prime`` lists its primes, and a
  root whose direct evaluation declines falls back to the prime ideal over
  it.  The two columns differ only by a nonzero scalar modulo ``ell``, so the
  proof kernel is unchanged.  The direct evaluation also gains a word-size
  route for word-size ``q``.  Published results are unchanged on the 70
  ``proven`` corpus rows.

- The word-size route of that column evaluation reads each unit factor's
  stored numerator polynomial and denominator in place, reducing them modulo
  ``q`` without copying the factor to a rational polynomial or inverting
  each coefficient's denominator, and inverts one accumulated denominator per
  unit.  A factor whose denominator is divisible by ``q`` takes the previous
  per-coefficient route, so the route fails where it failed before and the
  columns are unchanged.  Published results are unchanged on the 155
  ``proven`` corpus rows that finish within 60 seconds.

- That stable scan now builds the columns over each ``q`` one at a time and
  stops at the column that ends the scan (full rank, the stability threshold,
  or a failure), instead of building every column over ``q`` first.  The
  columns it no longer builds were discarded unused: whether ``q`` is skipped
  is decided before its first column, and an unavailable column is left out
  without affecting the others, so the proof kernel and the proof records'
  ``local_primes`` are unchanged.  On ``pure_x12_plus_7`` this avoids 5596 of
  14892 column evaluations.  Published results are unchanged on the 155
  ``proven`` corpus rows that finish within 60 seconds.

- The rational reconstruction of the reduced regulator in the ``proven``
  analytic finish stores each continued-fraction convergent of a unit
  coordinate as it is, instead of reducing it with a gcd.  Convergents and
  semiconvergents are already in lowest terms with a positive denominator, so
  the reconstructed rationals, the regulator and every published output are
  unchanged.  At high working precision (up to 40960 bits) that gcd was most
  of the finish time on large real quadratic fields.

- The same reconstruction now generates the continued-fraction terms of each
  coordinate one at a time and stops at the first term that exceeds the
  denominator bound, instead of expanding the full high-precision midpoint
  first.  The search reads the terms in order and never looks past the term
  where it stops, so the reconstructed rationals and every published output
  are unchanged.  The bound is a few bits in practice, so the search stops
  within three terms while the full expansion ran up to more than a hundred terms.

- Unit extraction's memo of factored logarithmic embeddings finds each stored
  factor through a hash of its coefficients and a hash table, instead of
  copying the factor to a rational polynomial and comparing against every
  stored factor.  Every hash match is still confirmed by element equality, so
  the memo returns the same values and published results are unchanged on
  the 184 ``grh`` corpus rows that finish within 120 seconds.

- Each factor stored in a ``FactoredElement`` keeps the hash of its
  coefficients and an origin shared by the copies the factored operations
  make of it.  The factored logarithmic embedding and unit extraction's log
  memo reuse the stored hash instead of hashing every factor again, and two
  factors of the same origin are known to be equal without comparing their
  coefficients.  Equal factors pushed separately are still compared, so the
  merged factors, the log embeddings and every published result are
  unchanged.

- Unit extraction's memo of factored logarithmic embeddings remembers the
  result of each comparison between two stored factors of different origins,
  true or false, and answers a later comparison of the same two origins from
  it.  This covers matching a candidate against the memo's entries and, when
  the memo misses, merging the candidate's equal factors.  An origin is never
  reused and a stored factor never changes, so each answer is the comparison
  it replaces, and the log embeddings and every published result are
  unchanged.  On ``cyclotomic_real_31_deg15`` in ``grh`` mode, 135,174 comparisons
  went through the memo; a further 69,643 come from callers that use
  ``FactoredElement::logarithmic_embedding`` directly, and those are not
  cached.  The row took about 8% less CPU time (busy-machine comparison).

- In fields of degree 10 and higher, the residue test that can prove an
  element is not a square or an ``n``-th power keeps its answer per defining
  polynomial, element and exponent, so asking it again does not scan the
  primes again.  Class-group saturation asks it of the same few elements many
  times; on ``Q(zeta_19)`` one of them is a true square that no residue can
  disprove, so every repeat used to scan all 40 primes.  The test reads
  nothing else, so its answers are unchanged: such a square is still reported
  as undecided, and published results are unchanged on the ``grh`` and
  ``proven`` corpus rows that finish within 120 seconds.

- Unit extraction from class-group relations reduces its kernel basis
  without FLINT's high-precision reducedness certificate.  ``fmpz_lll``
  first runs a double-precision pass and then certifies the result with an
  ``mpfr`` check before returning it; on these small kernels that check cost
  far more than the reduction.  Silex now runs the same first pass and
  accepts its output when an exact integer Gram-Schmidt test shows it meets
  FLINT's reducedness definition, and otherwise calls ``fmpz_lll`` as
  before.  The returned basis is the one ``fmpz_lll`` returns, so units and
  every published result are unchanged on the ``grh`` and ``proven`` corpus
  rows that finish within 120 seconds.

- The Belabas-Friedman ``hR`` estimate counts the roots of the defining
  polynomial modulo the large cutoff primes with its word-size kernel for
  defining polynomials of degree up to 20, instead of up to 6.  Degrees 7 to
  20 previously took the per-prime FLINT route.  The kernel covers primes
  below ``2^30`` up to degree 8 and below ``2^29`` for degrees 9 to 20,
  where its lazily reduced sums stay below ``2^64``; other primes keep the
  per-prime route.  The counts are the same, so the Belabas-Friedman
  values and published results are unchanged on the 184 grh corpus rows
  that finish within 120 seconds.

- In ``OrderUnitGroup::prove_index_bound`` (the ``proven`` unit proof),
  when the scan of the auxiliary primes ``q <= aux_bound`` at a prime ``ell``
  leaves a nonempty kernel that it has not certified, the first scan of the
  unbounded stable auxiliary-prime loop now runs before the ``ell``-th-root
  attempts on that kernel's rows.  If that scan's kernel is empty, ``ell`` is
  verified at once with the record the loop would have published, since no
  row can then have a root in the order; otherwise the root attempts and the
  loop run as before.  This skips root attempts that cannot succeed (on
  ``random_d9_h2_s8`` all 30 such primes ``ell``, on ``pure_x12_plus_7`` all
  15).  Published results, including the proof records' ``aux_prime_bound``
  and ``local_primes``, are unchanged on the 70 ``proven`` corpus rows.  See
  "Class groups and order units" in :doc:`../reference/algorithms_and_sources`.

- ``quadratic_fundamental_unit`` and the ``proven`` unit route now use the
  continued-fraction fundamental unit for every monic integral ``x^2+bx+c``
  with positive nonsquare discriminant, normalised as the existing quadratic
  route publishes it.  The published unit may differ from earlier releases on
  such polynomials.  On those rows ``regulator_radius``,
  ``unit_proof_record_count``, ``relation_count``,
  ``class_group.relation_sources.search``, ``relation_kernel_unit_count``,
  ``generator_count`` and ``relation_rank`` change, and the documented
  contract of ``quadratic_fundamental_unit`` widens from explicit quadratic
  fields and ``x^2-d`` to monic integral ``x^2+bx+c``.  Per-row cost moves
  both ways: ``real_quadratic_d100000005`` ``proven`` gets faster, while
  ``real_quadratic_d100000001`` ``proven`` gets slower.

- The ``proven`` factor-base honesty check accepts a principal witness that
  also carries a prime ideal ``Q`` outside the factor base, when ``Q`` lies
  above a rational prime ``q`` other than the required prime's, ``Q`` is
  unramified, and every other prime ideal above ``q`` is in the factor base.
  The relation ``qO_K = Q_1^e_1 ... Q_g^e_g`` puts the class of ``Q`` in the
  subgroup of the factor base, the step the proof-target selection already
  uses (PARI 2.17.3 ``buch2.c:be_honest`` and ``bnftestprimes``).  Accepting
  such a witness is a Silex extension; PARI's ``buch2.c:can_factor`` does
  not accept it.  Results are unchanged on the 65 ``proven`` benchmark rows
  that passed before (measured, not by construction); a computation that
  failed with ``factor_base_honesty_unwitnessed`` or timed out searching for
  a witness may now succeed.  For example, the ``proven`` computation for the imaginary
  quadratic field of discriminant ``-100000000000319`` now finishes, with
  class group invariants ``[2, 2, 3953768]``.  See
  :doc:`../reference/algorithms_and_sources`.

- When a unit group keeps units with exponents beyond ``slong`` and rebuilds
  them by bounded CRT reconstruction, and when compact unit generators are
  expanded to reduce relation units modulo the unit group, the CRT
  coordinate bound now evaluates the quantity PARI's ``log2Mbound``
  estimates, the norm of the inverse embedding matrix, with a certified Arb
  inverse, and uses it whenever it is certified.  PARI's expression is used
  only when the inverse cannot be certified at the working precision; it
  still decides success, the precision ladder and failure.  On every
  signature the new bound is never larger than before, so the
  reconstruction never uses more CRT primes.  For the ``grh``
  computation on the totally real degree-32 subfield of the 136th
  cyclotomic field the bound falls from 454 to 30 bits and the
  reconstruction uses 1 CRT prime instead of 8.  Published results are
  unchanged on the test corpus.  See "Class groups and order units" in
  :doc:`../reference/algorithms_and_sources`.

- The relation-production prepass drops its outstanding relation surplus
  after each small-norm pass, as PARI's ``Buchall_param`` does
  (``cache.end = cache.last``), so a later request asks only for the missing
  rank.  It previously kept asking for the surplus and stopped without
  collecting more relations.  The ``proven`` computation for
  ``x^5 - 2x^4 + x^3 + x^2 - 3x + 1`` (discriminant ``-11119``) now publishes
  the fundamental units ``2 - x + x^3 - x^4``,
  ``3 - x - x^2 + 2x^3 - x^4`` and ``-2 + 2x - 2x^3 + x^4`` instead of
  ``1 - x``, ``-3 + x + x^2 - 2x^3 + x^4`` and ``1 - x + x^2``.  The class
  group, regulator and ``proven`` labels are unchanged.

- In prime degree, ``OrderUnitGroup::regulator_index_bound`` on an order
  known to be maximal now also uses the discriminant-dependent regulator lower
  bound of Pohst-Zassenhaus (6.22), taking the larger of it and the
  signature bounds.  The unit-index scan of a ``proven`` unit computation
  then checks fewer primes: for the quintic of discriminant ``-401370255`` the
  index bound falls from 1184 to 236, for the cubic of discriminant
  ``-1080004`` from 1063 to 84.  Published groups, regulators and labels are
  unchanged on the test corpus; ``OrderUnitGroup::regulator_index_bound`` and
  the unit proof records (``unit_proof_record_count`` and
  ``unit_proof_record``) change: the records cover fewer primes.  For direct
  callers of ``OrderUnitGroup::set_relation_kernel_units_index_bounded`` and
  ``OrderUnitGroup::saturate_index_bounded``, which label a group ``proven``
  when the index bound reaches 1, the smaller bound can make that happen more
  often.  Composite degrees, non-maximal orders and
  ``unit_lower_regulator_bound`` are unchanged.  See
  "Class groups and order units" in
  :doc:`../reference/algorithms_and_sources`.

- ``grh`` class/unit computations on an imaginary quadratic field with
  ``|D| >= 2^44`` no longer list the reduced forms of discriminant ``D``,
  whose time and memory grow like ``sqrt(|D|)``.  They take ``h`` from the
  GRH relation lattice and the analytic index-one test, as in every other
  degree; for ``x^2 + 10^14 + 319`` this took 0.12 s and 22 MB instead of
  3.2 s and 1.4 GB on a busy machine.  ``h``, the invariants and the labels
  are unchanged.  For these fields completeness is now ``grh`` with basis
  ``belabas_friedman`` (previously ``proven``, ``exact_class_number``), and
  ``analytic_class_regulator_status()`` is ``verified`` with certification
  ``grh`` (previously ``not_checked``).  Fields with ``|D| < 2^44`` keep the
  exact class number and their output is unchanged.  See "Class groups and
  order units" in :doc:`../reference/algorithms_and_sources` and
  :doc:`../development/class_number_route_cutoff`.

- ``grh`` class/unit computations on an imaginary quadratic field with
  ``2^34 <= |D| < 2^44`` now also take ``h`` from the GRH relation lattice
  instead of the exact class number (the cutoff of the previous entry moves
  from ``2^44`` to ``2^34``).  ``grh`` is faster for these fields: on an idle
  machine the sum over sampled fields is about 0.83 times the exact route's
  time in the bin from ``n = 2^34``, and about 0.26 times near ``2^44`` (the
  sampled fields are ``x^2 + n``).  ``h``, the invariants and the invariant
  generator matrix are unchanged (compared on ``D = -(2^34 - 1)``,
  ``D = -(2^34 + 3)`` and ``D = -(2^40 + 3)``, which agree between the two
  routes), but the completeness record of these fields changes: completeness
  is now ``grh`` with basis ``belabas_friedman`` (previously ``proven``,
  ``exact_class_number``), ``analytic_class_regulator_status()`` is
  ``verified`` (previously ``not_checked``),
  ``analytic_class_regulator_certification()`` is ``grh``, and
  ``zeta_bf_proof_record()`` is now populated (previously none).  Fields with ``|D| < 2^34`` keep the
  exact class number and their output is unchanged; ``proven`` requests were
  unaffected by this entry (their cutoff stayed ``2^44``; a later entry
  raises it to ``2^54`` for fundamental ``D``).  See
  :doc:`../development/class_number_route_cutoff`.

- ``proven`` class/unit computations on an imaginary quadratic field with
  ``|D| >= 2^44`` took the exact class number ``h(D)`` from Dirichlet's
  class number formula with a rigorous ``L(1, chi_D)`` enclosure in ball
  arithmetic, instead of listing the reduced forms of discriminant ``D``
  (time and memory growing like ``sqrt(|D|)``).  The value is taken only
  when the ball contains exactly one positive integer, and otherwise the
  computation fails closed.  At ``|D| = 1e14 + 31`` a direct call of the
  function gives ``h = 14414435``, PARI's value, in about 100 s and 14 MB.
  No full proven run reaches this step today: ``x^2 + n`` fields above about
  ``4e11`` fail first at the factor-base size limit (next entry), and the
  ``x^2 + x + c`` presentation at ``1e14`` did not finish.  The formula is
  checked directly by the slow test ``t-zeta-quadratic-l1`` (run with
  ``SILEX_TEST_SLOW``, or ``ctest -L slow``).  Fields with ``|D| < 2^44`` and all labels are
  unchanged.  A later entry
  raises the cutoff to ``2^54`` for fundamental ``D``.

- A class-group factor base with more than ``2^14`` generators is refused
  before any matrix is allocated: ``ClassGroupContext::build_factor_base``,
  ``set_factor_base`` and ``set_relation_matrix`` return false, and a
  class/unit transaction fails with ``failure_reason`` ``factor_base_size_limit_exceeded`` in
  ``silex-class-unit-instance``.  The limit is a fixed Silex choice, so the
  same fields fail the same way on every machine.  Previously the dense
  relation matrices (2 GiB each at ``2^14``) were allocated, and FLINT
  aborted the process when the allocation failed.  For ``proven`` requests
  this affects imaginary quadratic fields with ``|D|`` above about
  ``4e11``, whose factor base reaches ``sqrt(|D| / 3)``: for
  ``x^2 + 10^14 + 31`` the run now fails with that reason in about 3 s
  instead of aborting.  Largest factor-base size seen in the test suite is
  380 and on the succeeding benchmark corpus rows 34, so no existing
  fixture changes.

- The ``proven`` factor-base honesty check of class-group relation search
  looks for each required prime's witness with the capped T2 enumeration of
  PARI's ``be_honest`` (at most 500 factored candidates per ideal and 50
  random sub-factor-base twists, ``maxtry_FACT`` and ``maxtry_HONEST`` in
  ``buch2.c``) instead of the uncapped scalar/lattice search.  A prime with
  no witness within the caps now ends in a factor-base restart or, without
  one, doubles the caps at up to three further stages (to 4000 candidates
  and 400 twists) and then fails closed with ``failure_reason``
  ``factor_base_honesty_unwitnessed`` (``failure_detail`` ``search``
  ``t2``) instead of searching until the caller's time limit.  Every
  witness passes the same exact check as before, and results and labels of
  the benchmark corpus's 65 succeeding ``proven`` rows are unchanged.  Seven
  benchmark rows now finish ``proven``, including three fields that ran past
  a 600 s limit, ``Q(zeta_31)^+`` and
  ``Q(sqrt(-3), sqrt(-5), sqrt(-7))`` and ``Q(sqrt(5), sqrt(-7), sqrt(-11))``, with the class groups and regulators of PARI's
  certified ``bnfinit``.

- The ``proven`` factor-base honesty check on the maximal order of a
  quadratic field reads each rational prime's splitting from the Kronecker
  symbol ``(D/p)`` of the field discriminant and skips an inert ``p``
  without computing its prime decomposition; an inert ``p`` has no proof
  target (its only prime ideal is ``pO_K``), so results are unchanged.  Split
  and ramified primes are decomposed as before.  Published outputs, labels
  and counters are identical on the 65 ``proven`` and the 183 completed
  ``grh`` benchmark rows.

- The class-relation saturation with units keeps a stack of ``ell``-th-power
  residue characters of the relation generators and units at degree-one
  primes, grown one prime at a time for each candidate that survives the
  divisibility check and the current stack, and skips the candidates outside
  the common kernel, which cannot be ``ell``-th powers.  The stack starts
  only after the round has run as many power tests as there are inputs, a
  Silex heuristic that Hecke does not have.  Stacking stops by
  Hecke's ``compute_candidates_for_saturate`` rule with ``stable`` starting
  at 1.5 and doubling after a failed power test on a candidate that the
  stopped stack let through.  The appended relations,
  class groups, generators and units are unchanged.  See "Class groups and
  order units" in :doc:`../reference/algorithms_and_sources`.

- **Breaking:** ``SUnitGroup::regulator`` now returns the regulator of the
  S-unit lattice, ``R_S = R h/h_S prod log N(P)`` for nonempty ``S``: the
  absolute value of a maximal minor of the log-S embedding of the free
  generators, so ``h_S R_S = h R prod log N(P)``.  It previously returned
  PARI ``bnfsunit``'s number ``R h_S prod log N(P)``, which equals
  ``R_S h_S^2 / h`` and agrees with ``R_S`` only when ``h = h_S^2``.  For
  example, ``Q(sqrt(-5))`` with ``S = {P2}`` now gives ``2 log 2`` (PARI and
  0.1.1: ``log 2``), and ``Q(sqrt(10))`` with ``S = {P3}`` gives
  ``3.99553...`` (PARI and 0.1.1: ``1.99776...``).  The index ``h / h_S`` is
  exact: the absolute determinant of the nonunit valuation HNF.  To compare
  with PARI, multiply by ``h_S^2 / h``.  Empty ``S`` still gives the ordinary
  regulator, and the value is still an Arb enclosure with the same proof
  status.  ``silex-class-unit-instance`` prints the new value as the S-unit
  ``regulator_midpoint``.  Sources: Bernard and Roux-Langlois (ASIACRYPT
  2020), Prop. 2.2.  See :doc:`../reference/sunit_groups`.

- The GRH generation bound of a ``grh`` class/unit request falls back to
  Bach's bound alone when the Belabas-Diaz y Diaz-Friedman criterion cannot
  be computed or decided (for example for a non-monic defining polynomial,
  or an interval comparison in its search that cannot be decided), and the
  generation record then names Bach's theorem
  (``ClassGroupGenerationBasis::bach``).  With logging compiled in, this
  fallback also emits a ``detail`` log note in the ``class_group`` module,
  "BDF generation bound could not be computed or decided; using Bach's
  bound", which tells it apart from a Bach bound below the BDF bound (both
  record ``bach``).  An interval comparison that cannot be decided at a
  bisection cutoff at or above Bach's bound also ends the search with this
  note; the bound was already Bach's there, and no bound changes.  A ``grh``
  request on a monic
  presentation whose criterion search cannot be decided used to fail closed
  at policy selection and now uses Bach's bound.  Proven results and the
  failure rules are unchanged; a ``grh`` request on a non-monic presentation
  still fails closed at policy selection, because the factor base needs a
  monic integral defining polynomial.  See "Class groups and order units" in
  :doc:`../reference/algorithms_and_sources`.

- The Belabas-Diaz y Diaz-Friedman bound of a ``grh`` class/unit request is
  now a cutoff at which an interval comparison proves the criterion, the
  smallest one unless an undecidable near-tie leaves a larger one
  (doubling from 2, then an exact bisection, as PARI 2.17.3
  ``Buchall_param``), instead of the result of a search that doubled from
  100 and stopped at a step below 100 and so never returned less than about
  50.  The reported GRH generation bound
  (``factor_base_generation_certification_bound()`` with basis ``bdf``) and
  the factor base built from it are smaller: for ``x^3 + x + 200`` the bound
  is 19 instead of 50 and the base is built to 76 instead of 100.  The base
  is still doubled until it has more than 20 prime ideals.  A ``grh`` base
  can now stay below the Minkowski-type bound where it used to reach it, so
  factor-base generation of such a result is recorded as ``grh`` rather than
  ``proven`` in ``factor_base_generation_certification()``, and a later zeta
  promotion of it fails closed, as documented for any base that covers only the GRH bound.  Labels and failure rules are
  unchanged.  See "Class groups and order units" in
  :doc:`../reference/algorithms_and_sources`.

- **Breaking:** ``FiniteAbelianGroup::set_relation_matrix_with_hnf_basis``,
  public in 0.1.1, is no longer public API; it is now internal.
  ``FiniteAbelianGroup`` also has a new private member, so its layout changed
  and code compiled against an earlier header must be rebuilt.

- ``factor_base_class_group_bound`` now returns a smaller proven bound in
  degree 3 and above: the smallest of Zimmert's bound (Zimmert 1981,
  Satz 2), Minkowski's bound with ``(4/pi)^r2``, and
  the former bound, which used ``2^r2`` in place of ``(4/pi)^r2``.  The
  bound never exceeds its former value; for example it drops from 463 to
  295 for ``x^3 + x + 200`` and from 43837247 to 6135 for ``x^19 - x - 1``.
  Proven class/unit computations therefore verify factor-base generation
  over fewer prime ideals; their results and certification labels are
  unchanged.  Degree one and quadratic bounds are unchanged.  See
  :doc:`../reference/algorithms_and_sources`.

- Proven class/unit computations in degree 3 to 20 can verify factor-base
  generation up to a smaller bound: Zimmert's twin-class bound (Zimmert
  1981, Korollar 1, with the series F enclosed by the certified tail bound
  GB-zimmert-F-tail-bound of silex-research, commit 06191ff), for every
  defining polynomial.  The bound generates the class group with no
  hypothesis on the class of the different, by the theorem
  GB-kor1-generation of silex-research (commit 8926120), so non-monogenic
  fields and non-monic defining polynomials get it too.  The
  bound is used only when it is below ``factor_base_class_group_bound``,
  which is unchanged.  Such results report the new generation basis
  ``ClassGroupGenerationBasis::zimmert_twin_class`` (printed as
  ``zimmert_twin_class`` by ``silex-class-unit-instance``) with that bound
  as ``factor_base_generation_certification_bound()``; other results still
  report ``minkowski_type``.  For example the bound drops from 295 to 263
  for ``x^3 + x + 200``.  Its constants come from a precomputed table of
  exact upper bounds, generated offline from an Arb enclosure and checked
  against it by the tests, so a run does not evaluate them.  A ``grh`` request whose factor base reaches the
  smaller bound now records unconditional (``proven``) generation where it
  used to record ``grh`` generation, as for the quartic field of
  ``x^4 - 8 x^3 + 3 x^2 + x + 4`` (bound 98 against 122, base 100).
  Results and overall certification labels are unchanged.  See "Class groups and
  order units" in :doc:`../reference/algorithms_and_sources`.

- The index-bounded relation-saturation pass of class/unit validation now
  reports ``relation_saturation_status()`` as ``verified`` only when its
  index bound holds without GRH or verified records cover every prime
  dividing the candidate class number (in this pass coverage holds only once
  the candidate class number has been reduced to 1, so it never rescues a
  GRH-conditional bound); otherwise it reports ``unavailable``.  The exact
  imaginary-quadratic index bound holds without GRH when factor-base
  generation has been verified up to the required bound, under a ``grh``
  request as under a ``proven`` one.  This changes the status after a
  ``grh`` imaginary quadratic run whose candidate class number exceeded the
  exact one and whose generation was not checked to that bound, and with it
  ``SUnitGroup::source_relation_saturation_status()``, which copies it.  The
  unconditional analytic index-one route keeps ``verified``.  Labels are
  unaffected.

- A relation-saturation proof at a prime ``ell`` whose local target rank is
  zero (``ell`` divides neither the candidate class number nor the torsion
  order, and the unit rank is zero) now succeeds and records a verified
  proof with rank 0 and target 0, instead of failing.  Such a prime needs no
  check: the saturation index is prime to ``ell``.

- The exact imaginary-quadratic index route of class/unit validation now
  rolls back its factor-base generation check when it fails.  A rank-zero
  quadratic pair whose input units under-claim the torsion is then
  recomputed with the computed torsion and can be published ``proven``;
  the under-claimed units are never published ``proven``.

- Bounded saturation (``saturate_bounded``, index-bounded saturation) may now
  return different, equally valid unit generators.  Its prime selector now
  skips rational primes dividing the order discriminant, like the public
  ``select_saturation_primes``, so the two pick the same primes.  Proof
  status is unaffected.

- The analytic index-one test of a ``grh`` paired class/unit transaction in
  degree three and higher now first evaluates ``hR`` to an absolute error
  below 1/4 on ``log hR`` with the Belabas-Friedman Theorem 7 error bound,
  instead of the full default zeta route.  When that value shows index one it
  is used, and the recorded ``zeta_bf_proof_record()`` values (cutoff and
  error bound) are those of the coarse evaluation.  Otherwise (no cutoff up
  to 20007, or the coarse value does not show index one) the coarse value is
  discarded and the default zeta route is used, so such fields pay up to
  part of one extra analytic evaluation.  Accept/reject results were
  unchanged on the checked corpus, but a field whose default route fails can
  now be accepted under GRH when the coarse value shows index one.  See "Class groups and order units" in
  :doc:`../reference/algorithms_and_sources`.

- The unit search of a ``grh`` paired class/unit transaction no longer
  computes the default-route ``hR`` just to set its stopping estimate at the
  first full-rank unit set when the coarse index-one test does not yet show
  index one there; the stop test retries the coarse test at the next
  improvement, and the default ``hR`` is computed by its next consumer.  On the
  twelve-field callgrind set, instruction counts fall by 15.4% (``32_phi16``),
  15.8% (``27_phi18``), 14.6% (``real_23_deg11``) and 8.0% (``real_64_deg16``),
  and no field rises by more than 0.03%.  On the 184 completed fields of the
  ``grh`` corpus the class group, units, regulator, certification labels and
  proof statuses were identical.  The published Belabas-Friedman record
  changes on the fields where the stop is now deferred: acceptance there goes
  through the coarse index-one value (an existing ``grh`` check) instead of
  the default ``hR``, so ``zeta_bf_proof_record()`` holds the coarse
  evaluation's cutoff, working precision and error bound (``32_phi16``:
  cutoff 2286 at 64 bits instead of 20007 at 192 bits), while
  ``zeta_bf_proof_status()`` still reads ``verified``.

- A ``grh`` paired class/unit transaction that is accepted by the analytic
  index-one test now records that check on the published class group.
  ``analytic_class_regulator_status()`` reads ``verified``, and
  ``analytic_class_regulator_certification()`` gives the check's own
  conditionality: ``grh`` for a Belabas-Friedman ``hR`` and ``proven`` for
  the quadratic ``L(1, chi)`` value (no longer reached by a ``grh`` request;
  see the x^2 - d entry under Changed).  With a Belabas-Friedman ``hR`` the
  evaluation's BF audit data is recorded too, so ``zeta_bf_proof_status()``
  reads ``verified`` and ``zeta_bf_proof_record()`` gives its error bound,
  cutoff, and precisions.  The record is informational.  The transaction
  keeps the class-group and unit labels at ``grh``, and that change leaves
  the public zeta and BF gates unchanged.  The one exception: a ``proven``
  record stored by another route lets a later explicit
  ``try_certify_with_units(units, proven)`` with proven units promote the
  class group to ``proven``; a ``grh`` run on ``x^2 - d`` stores no such
  record.  The exact imaginary-quadratic and degree-one
  ``grh`` routes use no analytic check and record none.  See "Class groups
  and order units" in :doc:`../reference/algorithms_and_sources`.

- A ``grh`` paired class/unit transaction in degree three and higher or for
  a real quadratic field may now take factor-base generation from GRH: its
  factor base contains every prime ideal up to the GRH bound (the minimum of
  the Belabas-Diaz y Diaz-Friedman and Bach bounds), which generates the
  class group under GRH.  Fields whose Minkowski-type bound lies above the
  GRH bound, such as ``x^3 + x + 200``, ``x^2 - 100003`` and many quartic
  and quintic fields, used to fail closed in ``grh`` mode and are now
  published with both labels ``grh``.  GRH generation is kept apart from
  unconditional generation: ``factor_base_generation_status()`` and
  ``relation_saturation_status()`` never read ``verified`` because of it,
  a ``proven`` request is unchanged, and a later ``proven`` promotion still
  requires generation verified up to the proven generation requirement (the
  Minkowski-type bound, or Zimmert's twin-class bound where it applies).
  See "Class
  groups and order units" in :doc:`../reference/algorithms_and_sources`.

- **Breaking:** ``OrderUnitGroup::residue_dlog_kernel`` and
  ``saturate_row`` now include the torsion generator when ``ell`` divides the
  torsion order ``w``, as Hecke's ``saturate!`` does.  When ``ell | w``,
  kernel rows have ``free_rank() + 1`` columns, the last one the exponent of
  the torsion generator, and ``saturate_row`` rejects rows of width
  ``free_rank()``.  When ``ell`` does not divide ``w`` the shape is
  unchanged.  See "Class groups and order units" in
  :doc:`../reference/algorithms_and_sources`.

- ``try_certify_with_units`` no longer evaluates a Belabas-Friedman
  ``hR``, and its ``zeta_bf_max_cutoff`` argument is ignored.  A ``proven``
  request still needs proven units.  It uses an analytic ``hR`` only when
  that value is unconditional (degree one or the quadratic ``L(1, chi)``
  route); otherwise, and always in degree three and higher, it runs the
  relation-saturation proof at every prime dividing the candidate class
  number itself.  See "Class groups and order units" in
  :doc:`../reference/algorithms_and_sources`.

- The public zeta gates ``try_certify_class_unit_with_zeta`` and
  ``try_certify_class_unit_with_zeta_bf`` are stricter outside degree one.
  When the analytic ``hR`` is a Belabas-Friedman value, which assumes GRH, they
  now succeed only if the units are already ``proven`` and the class group
  already has an unconditional proof component for this presentation: relation
  saturation proven at every prime dividing the candidate class number, or an
  unconditional analytic check recorded earlier (degree one or the quadratic
  ``L(1, chi)`` route, which a ``grh`` run on ``x^2 - d`` no longer stores),
  and then they only record the GRH-conditional check; otherwise they return
  ``false`` and leave both objects unchanged.
  ``try_certify_class_unit_with_zeta_bf`` uses a Belabas-Friedman value for
  quadratic fields too, and in degree one the exact value ``hR = 1``.  Degree
  one and the quadratic ``L(1, chi)`` route of
  ``try_certify_class_unit_with_zeta``, whose ``hR`` is unconditional, are
  unchanged.  See "Class groups and order units" in
  :doc:`../reference/algorithms_and_sources`.

- The unconditional unit proof (``OrderUnitGroup::prove_index_bound`` and
  ``proven`` class/unit validation) no longer fails at once when the
  ``ell``-th root of a residue-character kernel row cannot be decided, which
  happens mostly in degree 10 and higher.  As in Hecke's ``saturate!``, it treats
  the row like a non-power and rescans with more auxiliary primes until the
  kernel is empty.  ``proven`` class/unit computations that previously failed
  this way now succeed, for example ``Q(zeta_13)`` at ``ell = 17``,
  ``Q(zeta_17)``, ``Q(zeta_19)`` and ``Q(sqrt(-1), sqrt(-3), sqrt(5))``,
  with the class number and regulator of PARI's ``bnfinit`` and
  ``bnfcertify``.  The certification rule is unchanged: ``ell`` is verified
  only by an empty character kernel, and roots are adjoined only after
  exact verification.  The failure behavior changes: a row that really is an
  ``ell``-th power but whose root cannot be computed now fails as
  ``unavailable`` only after the ``2^16``-prime scan guard instead of at
  once, so such a failure takes longer.  See "Class groups and order units"
  in :doc:`../reference/algorithms_and_sources`.

- ``OrderUnitGroup::prove_index_bound``, ``saturate_index_bounded``,
  ``saturate_index_bounded_adaptive`` and ``prove_local_saturated`` now check
  on entry that the unit group's torsion is the torsion Silex computes for
  the order, and return ``false`` with the output unchanged otherwise.  A
  ``grh`` paired transaction makes the same check before it publishes the
  ``grh`` labels.  Every unit group built through the installed API already
  carries the computed torsion, so no result from the installed API changes.
  See :doc:`../reference/class_units_compact`.

- The unconditional quadratic ``L(1, chi)`` route now evaluates
  ``L(1, chi_D)`` with the Kronecker character ``(D/.)`` and an approximate
  functional equation adapted from FLINT ``acb_dirichlet_l_fmpq_afe``,
  instead of FLINT's Dirichlet-character ``L``-function.  It no longer builds
  a Dirichlet group, so its cost grows like ``sqrt(|D|)`` rather than
  ``|D|``.  Quadratic fields whose ``L(1, chi)`` evaluation previously failed
  (the Dirichlet group could not be initialized) or did not finish, and which
  therefore fell back to a GRH-conditional Belabas-Friedman ``hR``, now get an
  unconditional ``hR`` when ``|D| < 2^44`` (about ``1.76e13``).  The route
  takes only those fields, which bounds its running time; larger quadratic
  fields use the Belabas-Friedman fallback.  The class/unit routes that use
  it, such as ``try_certify_class_unit_with_zeta`` and the analytic
  index-one check, then record a ``proven`` analytic check where they
  previously recorded ``grh`` or failed.  The certification rule is
  unchanged: a finite, positive ``L``-value ball is unconditional, and
  anything else still falls back to Belabas-Friedman.  The incomplete gamma
  values of the evaluation are obtained by Taylor stepping over blocks of
  consecutive terms instead of being evaluated term by term, which lowers
  the cost for large ``|D|``.  At ``|D|`` near ``10^12`` and 64-bit
  precision, an evaluation now takes 10.0 s instead of 123 s for a real field
  (12.4x) and 12.5 s instead of 34.7 s for an imaginary field (2.8x), on one
  core of a Ryzen AI 9 HX PRO 370.  See "Class groups and order units" in
  :doc:`../reference/algorithms_and_sources`.

- A ``grh`` class/unit request on a quadratic field written as ``x^2 - d``
  now takes a Belabas-Friedman ``hR`` for the analytic index-one test, first
  the coarse index-one value, as for every other presentation, instead of
  the unconditional ``L(1, chi_D)`` value, whose cost grows like
  ``sqrt(|D|)``.  Hecke (``Clgp.jl``, ``zeta_log_residue``) takes the
  Belabas-Friedman residue in every degree, and PARI's GRH-conditional
  ``quadclassunit`` a truncated Euler product approximation
  (``buch1.c``, ``compute_invresquad``).  On the real quadratic benchmark
  rows the analytic step fell from 38 to 138 ms to about 1 ms (``|D|`` of
  4e4 to 4e5; one run, not a timing claim).  The class number,
  regulator and generators are unchanged.  Three published informational
  fields of such a ``grh`` result change: ``class_unit_completeness_basis()``
  is ``belabas_friedman`` instead of ``unconditional_analytic``,
  ``class_unit_completeness_certification()`` and
  ``analytic_class_regulator_certification()`` are ``grh`` instead of
  ``proven``, and ``zeta_bf_proof_status()`` is ``verified`` instead of
  ``not_checked``, with the BF audit record stored.  Consequently a ``grh``
  run no longer stores a ``proven`` analytic record, a later
  ``try_certify_with_units(units, proven)`` computes ``L(1, chi)`` itself
  (at a usable precision) to promote, and ``unconditional_analytic`` is no
  longer reachable through public transactions.  ``proven`` requests and the
  public zeta gates are unchanged.  See "Class groups and order units" in
  :doc:`../reference/algorithms_and_sources`.

- ``Element::is_power`` and ``Element::is_square`` (and the factored-element
  root tests built on them) now answer ``false`` for many inputs they
  previously reported as unsupported, such as ``2^(1/3)`` as a cube in
  ``Q(2^(1/3))`` or ``2`` as a square in ``Q(sqrt(-3), sqrt(-5), sqrt(-7))``.
  Before the Hensel lift, the residue of the input is tested at every prime
  above the chosen prime and above up to 40 further unramified primes; a
  residue that is not an ``n``-th power proves the input is not an ``n``-th
  power.  In degree 10 and higher the
  same residue test runs at up to 40 unramified primes before the Hensel
  lift, so ``is_power`` and ``is_square`` there also return a definite
  ``false`` when a residue disproves the input.  Inputs with no such residue are handled as before,
  and ``true`` answers and their roots are unchanged.  See "Element powers
  and roots" in :doc:`../reference/algorithms_and_sources`.

- ``FactoredElement::logarithmic_embedding`` merges equal bases before
  summing, as Hecke's ``conjugates_arb_log`` sums over a ``FacElem``
  dictionary (``src/NumFieldOrd/NfOrd/FacElem.jl``, 149-205): each distinct
  factor contributes one term with the exact sum of its exponents (exponents
  that cancel contribute nothing), and the guard bits come from the merged
  exponents and the number of terms.  The result is still a rigorous Arb
  enclosure within the requested ``2^-precision``, but its bits differ from
  the entry-by-entry sum.  Unit candidates built from products of relation
  units repeat a few dozen bases thousands of times, so this shortens unit
  computations on such fields (for example ``grh`` on the maximal real
  subfield of ``Q(zeta_31)``).  The published regulator enclosure changes in
  its last bits: on the class/unit benchmark corpus, 36 of 237 ``grh`` and
  ``proven`` results report a different ``regulator_radius`` (between 0.71
  and 1.11 times the previous value) and some a regulator midpoint that
  differs in its last bits; every new enclosure overlaps the previous one.
  Units, class groups and labels are unchanged on that corpus.

- The relation-kernel basis that the class-relation saturation proof
  size-reduces its ``beta`` rows against no longer runs a full ``fmpz_lll``
  when the basis for the unit candidates is not already built.  For a kernel
  with at least two rows and entries of at most 250 bits, it takes FLINT's
  double-precision first phase (``fmpz_lll_d_with_removal_knapsack``) and
  accepts it only when an exact certificate shows it LLL-reduced with the
  default parameters, as ``Lat::lll_reduce`` does; otherwise it falls
  back to ``fmpz_lll``.  ``fmpz_lll``'s own certification of that phase
  dominated the proof on a 71 x 94 kernel for ``x^2 - x - 25000000``.
  With FLINT's default routing a certified first phase is exactly what
  ``fmpz_lll`` returns, so the basis, and with it every published result,
  is unchanged; this was also checked on the ``proven`` corpus and the
  class/unit test matrix.  See "Class groups and order units" in
  :doc:`../reference/algorithms_and_sources`.

- The compact power test of a unit or saturation candidate embeds each base
  once.  It bounds the conjugate logarithms of the candidate and of its
  formal residual, which have the same bases, and then reduces the chosen
  one to a compact presentation, which embeds it again.  The three steps
  previously used separate embedding contexts, so a base whose logarithm
  needs a high working precision (a base with large coefficients and a tiny
  conjugate) was evaluated up the whole precision ladder three times.  They
  now share one context per candidate, and the later steps take each base's
  logarithm from its cache, stored at the highest precision the first step
  reached.  The cached values are the same Arb enclosures, so every bound
  stays rigorous; published results are unchanged on the class/unit test
  corpus.

- Copying a factored value (``FactoredElement::set``) and multiplying or
  dividing a value into itself now share the factor storage and copy it only
  when a shared value is modified, instead of deep-copying every factor.
  Published results are unchanged.

- ``Order::maximal_order`` and ``Order::pmaximal_overorder`` apply Dedekind's
  criterion before Round 2 when the input is the equation order of a monic
  integral defining polynomial, and return the input order at primes where it
  is ``p``-maximal.  Results are unchanged.

- ``decompose_prime`` on a maximal order keeps the decomposition of each
  prime dividing the index ``[O : Z[theta]]`` with the order, before any
  residue-degree bound, and later calls for that prime on the same order
  rebuild the primes from it instead of splitting ``O/pO`` again.  When a
  prime has more prime ideals above it than ``p`` itself, the split no longer
  searches for a separating element, which cannot exist.  Decompositions,
  prime order included, are unchanged.

- When the Bach-Friedman sums of a ``grh`` class/unit computation need only
  the residue degrees of an unramified prime ``p`` dividing the index, and
  the decomposition is not kept, the degrees are read off the
  characteristic polynomial ``chi`` of the order basis element ``w_0`` or
  ``w_1`` whose discriminant is prime to ``p``, instead of splitting
  ``O/pO``.  Then ``chi`` is squarefree modulo ``p``, ``p`` does not divide
  ``[O : Z[w_i]]``, and the degrees are those of the factors of ``chi``
  modulo ``p`` (Dedekind-Kummer, Cohen, GTM 138, Theorem 4.8.13).  They are
  used only when all are equal, where they also fix the order
  ``decompose_prime`` lists them in; other primes split ``O/pO`` as before.
  Degrees, their order, and published results are unchanged (identical
  ``grh`` outputs on 39 corpus rows with a nontrivial index, including
  ``cyclotomic_real_q10_c11_deg10`` and ``multiquadratic_m23_m31_m47``).
  Callgrind instruction counts of the timed transaction, ``grh``:
  ``cyclotomic_real_q10_c11_deg10`` 3.6% fewer (1.005e9 to 0.969e9),
  ``multiquadratic_m23_m31_m47`` unchanged (0.352e9).  No timing has been
  measured.

- The Bach-Friedman Euler factors of a ``grh`` class/unit computation read
  the residue degrees of a prime dividing the index from the decomposition
  the maximal order keeps, instead of rebuilding its prime ideals.  When the
  decomposition is not yet kept, the quotient ``O/pO`` of an unramified
  prime is built once for the bounded and the recursive split, and the
  decomposition kept is the one ``decompose_prime`` would keep.
  ``decompose_prime`` and published results are unchanged (identical on the
  ``grh`` corpus and the ``proven`` matrix compared).  On
  ``cyclotomic_real_q10_c11_deg10`` (``grh``) the class/unit CPU time went
  from a median of 354 ms to 331 ms over 11 interleaved runs (Release build
  on a busy machine, not a controlled measurement).

- The ``grh`` factor-base probe no longer decomposes a rational prime that has
  no prime ideal of norm at most the probe bound.  It reads the residue
  degrees of the prime from the defining polynomial modulo the prime, and when
  ``p`` raised to the smallest residue degree exceeds the bound it keeps a
  placeholder and decomposes the prime only if a later, larger bound admits
  it.  Factor bases and outputs are unchanged (identical on the 13 ``grh``
  rows compared).  On ``cyclotomic_real_163_deg81`` the probe went from 48.5 s
  to 8.9 s (busy machine, one sample each, not a controlled measurement).
  Behavior change: a skipped prime is never decomposed, so an internal error
  that decomposing it would have raised no longer fails the build; the prime
  contributes nothing to the factor base either way.

- The validation loop of a ``grh`` class/unit computation no longer repeats
  a bounded class-relation saturation pass that appended no relation while
  the candidate class number, the number of factor-base generators and the
  candidate regulator (within a certified factor two) are unchanged; it
  keeps the result of the earlier pass (``relation_saturation_status()``
  ``unavailable``) instead.  The skip assumes that the repeated pass would
  again append nothing, which is not proven; published results are
  unchanged on the class/unit benchmark corpus.  If a skipped pass would
  itself have failed, the computation now keeps the earlier ``unavailable``
  result instead of failing.  The skip never adds a proof label, and
  ``proven`` requests are unchanged.

- A ``grh`` class/unit computation now runs its first relation-extension
  slice before the first bounded ``ell = 2`` class-relation saturation, an
  adaptation of Hecke v0.38.6 ``Clgp.jl:_class_unit_group`` (lines 248-258),
  which saturates at 2 only when the unit search of a round did not lower
  the index (its first round has no such measure).  Unlike Hecke's finishing
  loop (lines 267-281), which saturates at small primes for indices below
  20 in every round, Silex defers the pass for every index and has no
  per-round unit-search measure.  The deferred pass stays pending while
  extension slices append relations; it runs only when an extension slice
  fails or appends nothing (and, when validation accepts index one on the
  relations of the deferral, it ends without running; see below), and a
  failed extension
  with a deferred pass runs that pass and continues when it appended
  relations.  Class groups, unit groups,
  regulators and proof labels are unchanged on the class/unit benchmark
  corpus; on the benchmark rows compared, the
  relation and generator lists are identical except for
  ``simplest_cubic_a0`` (85 relations instead of 84: the saturation relation
  is not added and two more random-product relations are used; same class
  group and units).
  When validation accepts index one with no relation appended since a
  deferred pass, that pass ends without running (see the next entry), so
  ``relation_saturation_status()`` and its per-ell records stay as they were
  at the deferral.
  On ``simplest_cubic_a0`` the extension relation reaches index one before
  the pass runs, and the status is ``not_checked`` instead of ``verified``.
  ``proven`` requests are unchanged.  Outputs, statuses and proof labels are
  identical on 171 of the 172 ``grh`` rows of the class/unit benchmark corpus
  (``cyclotomic_real_163_deg81`` timed out on both sides and was not
  compared); instruction counts fall by 25.6% on
  ``lmfdb_8_8_73116160000_2``.  With a user-set ``max_relations`` the
  deferred pass may not run before the relation budget is exhausted.

- Under ``grh``, when class/unit validation accepts index one on the same
  relations that a pending deferred class-relation saturation pass recorded
  (no relation appended since), that pass now ends without running.  At
  acceptance the index bound is at most one, so the pass has nothing to find
  under the generation hypothesis that the ``grh`` acceptance already
  assumes, and ``grh`` acceptance does not read the status it would leave.
  ``relation_saturation_status()`` reads ``not_checked`` instead of
  ``unavailable`` on such rows; on the class/unit benchmark corpus only
  ``real_quadratic_d1000000000009`` changed, and its other outputs are
  unchanged.  Cold transaction instructions on that row fall by about 8.1%
  (instruction counts, no wall-clock timing).  Behavior change: such a run
  now publishes its ``grh``-conditional result where an internal failure of
  the skipped pass (for example an undecided square test in degree 10 or
  more) would previously have ended it with ``class_saturation_failed``.
  The pass is no input to the label, and ``proven`` requests are unchanged.

- Unit-basis reduction of the stored units no longer lets their factored
  form grow without bound.  When a transform would give the stored units more
  than 5000 factors in total (20000 before the change to relation-unit
  reduction below), or they already exceed that total (as after
  an adjoin), on an order known to be maximal the units are rebuilt as single
  field elements by the existing wide path (``rebuild_wide_unit_generators``,
  the port of PARI 2.17.3 ``buch2.c`` ``vec_chinese_units``, 1214-1240).  The
  cutoff is a Silex cost limit, not a source constant.  If the rebuild fails
  the factored units are kept.  Units, class groups, regulator values and
  labels are unchanged.  The published ``unit_group.regulator_radius``
  changes (still a valid enclosure; some radii shrink, some grow) because the
  regulator is computed from the rebuilt generators: on the class/unit
  benchmark corpus (degree at most 40, ``grh``) 10 fields differ in it, among
  them ``cyclotomic_37_phi36`` and ``cyclotomic_64_phi32``.  No other published field differs; in ``proven`` mode
  no compared field differs.

- Reducing relation units modulo the unit group now stores each reduced
  value with equal factors merged: one entry per distinct factor, in order of
  first occurrence, with the summed exponent, as Hecke's
  ``reduce_mod_units`` does by ``mul!`` on a ``FacElem``
  (``src/NumFieldOrd/NfOrd/Clgp/Map.jl`` and ``src/Misc/FactoredElem.jl``;
  the order of first occurrence is Silex's choice).  Before, each reduction appended every generator's whole factor
  list again, so the stored units repeated a few dozen relation elements
  thousands of times.  When a summed exponent does not fit ``slong``, or
  every exponent cancels, the concatenated list is stored as before.
  ``FactoredElement`` arithmetic and ``normalize`` still do not merge
  factors.  With merged lists the stored-unit rebuild cutoff of the entry
  above is lowered from 20000 to 5000 factors, a measured Silex cost
  choice.  On the class/unit benchmark corpus (``grh``) this cuts the
  user-space instructions of ``cyclotomic_real_31_deg15`` by about 33% and of
  ``cyclotomic_52_phi24`` by about 38%, and of the corpus by about 4.5%; no
  field takes more than 0.1% more instructions.  Units, class groups,
  regulator values, labels and statuses are unchanged.  Each published unit
  generator is the same unit written as a different product: the factor
  lists change on 21 ``grh`` fields (``pure_x8_minus_3``, ``lmfdb_8_0_76488065_1``,
  ``random_d10_h4_s27_proven``, ``cyclotomic_36_phi12``,
  ``cyclotomic_real_23_deg11``, ``cyclotomic_real_31_deg15``,
  ``cyclotomic_48_phi16``, ``cyclotomic_real_64_deg16``,
  ``septendecic_x17_minus_x_minus_1_proven``,
  ``octodecic_x18_minus_x_plus_1_proven``,
  ``cyclotomic_real_q10_c11_deg10``, ``cyclotomic_19_phi18``,
  ``cyclotomic_27_phi18``, ``nonadecic_x19_minus_x_minus_1_proven``,
  ``cyclotomic_real_37_deg18``, ``cyclotomic_72_phi24``,
  ``cyclotomic_23_phi22``, ``cyclotomic_52_phi24``, ``cyclotomic_45_phi24``,
  ``cyclotomic_35_phi24``, ``cyclotomic_37_phi36``) and, in ``proven`` mode,
  on ``quintic_disc11119_proven``.  Most lists get shorter (for example
  8769 to 1895 factors in total for ``cyclotomic_real_q10_c11_deg10``, and
  7041 to 11 for ``cyclotomic_35_phi24``, now rebuilt).  Where the rebuild now
  happens at an earlier reduction, the published generators carry a few
  factors instead of one (``cyclotomic_real_31_deg15``,
  ``cyclotomic_real_64_deg16``, ``cyclotomic_real_37_deg18``,
  ``cyclotomic_52_phi24``: 14, 15, 17 and 11 factors in total become 94, 31,
  49 and 62).  The published ``unit_group.regulator_radius``, still a valid
  enclosure, changes on 6 ``grh`` fields: ``cyclotomic_real_31_deg15``
  (7.54e-31 to 7.75e-31), ``cyclotomic_real_64_deg16`` (2.137e-29 to
  2.125e-29), ``cyclotomic_real_37_deg18`` (1.20e-28 to 1.26e-28),
  ``cyclotomic_35_phi24`` (8.26e-30 to 8.17e-30), ``cyclotomic_52_phi24``
  (1.286e-29 to 1.277e-29) and ``cyclotomic_37_phi36`` (2.10e-23 to
  2.01e-23).  No other published field differs; in ``proven`` mode no
  compared instance output differs.

- A ``proven`` class/unit computation over an imaginary quadratic field
  reduces the very large binary forms of its witness step (more than 9000
  bits) with a port of the recursive fast reduction of PARI 2.17.3
  (Schönhage, ISSAC 1991; see the source map).  For ``x^2 + 100000007``
  the witness step falls from about 25--31 s to 9--10 s and the total from
  27--35 s to 11--13 s (release build on a busy machine; the controlled
  comparison is pending).  Relation rows, norms, labels and instance JSON
  are unchanged on the test corpus.  Above the switch the reduced form is
  the same, but ``Relation::generator`` can differ in sign (171 of the 394
  witnesses at ``x^2 + 100000007``), or by a unit when ``D = -3`` or
  ``-4``; below it nothing changes.  The port
  does not copy PARI's treatment of forms with ``b < 0``, which yields a
  transformation of determinant ``-1``.  If a step of the fast path fails,
  or the input form does not take the reduced minimum at the computed
  vector, the reduction falls back to the earlier basecase reduction, so
  published results and failures are as before.

- When ``decompose_prime`` splits ``O/pO`` for an unramified prime dividing
  the index, it no longer tests that each new prime ideal's lattice is an
  ideal in builds with ``NDEBUG`` defined (for example Release).  The
  lattice is ``pO`` plus sums of ideals ``e(O/pO)`` of ``O/pO``, so it is an
  ideal by construction.  Builds with assertions enabled still assert the
  test.  Decompositions are unchanged.

- The same holds now for a ramified prime dividing the index: the prime
  ideals that ``decompose_prime`` builds from the ``p``-radical of ``O/pO``
  (the radical itself when one prime lies above ``p``, otherwise the
  preimage of a sum of ideals of ``O/(p, radical)``) are no longer tested to
  be ideals in builds with ``NDEBUG`` defined.  The ``p``-radical is the
  kernel of the ring map ``x -> x^(p^j)`` on ``O/pO``, so each lattice is
  the preimage of an ideal and is an ideal by construction.  Builds with
  assertions enabled still assert the test.  Decompositions are unchanged.

- ``FractionalIdeal::set_integral_den`` and ``set_integral``, the
  maximal-order ``FractionalIdeal::invert`` and the scaling step of
  fractional ``add`` and ``intersect`` no longer test that a lattice is an
  ideal in builds with ``NDEBUG`` defined (for example Release) when the
  lattice is an ideal by construction: an ``Ideal`` argument divided by its
  common content with the denominator, a positive integer multiple of an
  ``Ideal``, or the colon ``(O : I)`` scaled into ``O``.  ``Ideal::set_hnf``
  still rejects a matrix whose lattice is not an ideal, and builds with
  assertions enabled still assert the test.  Results are unchanged.

- The LLL relation search reduces each ideal once, with integer LLL on the
  ideal basis mapped through a rounded embedding of the order that is
  computed once per order, as PARI 2.17.3 ``Fincke_Pohst_ideal``
  (``buch2.c`` 2461-2462) does with the rounded ``M`` of ``RM_round_maxrank``
  (``base4.c`` 2631-2640).  It previously built a floating-point T2 Gram
  matrix for every ideal.  When the reduced basis fails the T2 bounds, or
  the per-order data cannot be formed, the ideal is reduced by the earlier
  route instead.  The reduced bases differ, so the relation search
  tries other candidates and ``grh`` results change in how they were found:
  class groups, regulator values and labels are unchanged on the test corpus,
  while ``relation_count``, ``relation_kernel_unit_count``,
  ``relation_sources``, ``skipped_dependent_relation_count``, the chosen
  fundamental units, ``unit_group.regulator_radius`` (still a valid
  enclosure) and the ``zeta_bf_proof_record()`` cutoff and error bound
  (still GRH-conditional) can differ.  For the degree-12 field
  ``x^12 - x^11 - x^9 + ... + 1`` the coarse index-one check now succeeds,
  so the record has the coarse cutoff 2547 instead of the default route's.
  ``cyclotomic_56_phi24`` reports
  ``relation_saturation_status`` ``not_checked`` instead of ``unavailable``.
  Of 40 compared ``grh`` runs (the test-suite class/unit field manifest and
  eight further fields up to degree 40), 22 differ in these fields, 8 of them
  in ``regulator_radius``; the 19 ``proven`` runs are unchanged.
  One row is slower: for ``x^3 + x + 200`` in ``grh`` mode
  (``cubic_x3_x_200_grh``) the first unit candidate fails the coarse
  Belabas-Friedman check, so the run refines its validation and saturates
  the class group, and takes about 26 ms instead of 9 ms (release build on a
  busy machine).
- The analytic finish check of class-group computations, which runs at each
  relation checkpoint, keeps its embedding context between checks at the
  same precision instead of rebuilding it, and the regulator product reuses
  the unit-log matrix and pivot selection that the independent-unit check
  just built from the same relations.  The kept context is released when
  the check finishes.  This is a speed-up for computations that run the
  check many times; outputs are unchanged.

- The one-LLL reduction of the LLL relation search now checks, for the first
  ideal in each order whose one-LLL basis is accepted and whose two-LLL
  reduction also succeeds, that the reduced basis is about as short
  in T2 as the basis of the earlier two-LLL route: the product of its T2
  diagonal entries may exceed the two-LLL product by at most ``2^n`` for
  degree ``n``.  When the check fails, that ideal and every later ideal of
  the order use the two-LLL route.  Silex rounds the embeddings of its order
  basis, which, unlike PARI's T2-reduced integral basis, can be badly
  conditioned; on the power basis of the real subfield of ``Q(zeta_136)``
  (``cyclotomic_real_136_deg32``) the rounded embedding steered the LLL to
  bases that found almost no relations, so ``grh`` ran for more than 1200 s
  instead of about 8 s.  It now takes about 7.9 s (release build on a busy
  machine).  Where the check passes, the reduction and all results are
  unchanged; it costs one two-LLL reduction per order and class-group
  context, or more when that reduction itself fails and the check repeats on
  the next ideal.  The check runs once per order in a class-group context, on the
  first accepted ideal, and its result is shared by all relation slices of
  that context; each slice does not repeat it on its own first ideal.
  Of the 172 ``grh`` corpus rows (the comparison did not cover the fixture
  rows), three more take the two-LLL
  route for some orders: ``cyclotomic_real_37_deg18``,
  ``cyclotomic_real_41_deg20`` and ``multiquadratic_p5_m7_m11``.  Their class groups, regulator values and
  labels are unchanged, while ``relation_count``,
  ``relation_kernel_unit_count``, ``relation_sources``,
  ``skipped_dependent_relation_count``, ``unit_group.regulator_radius``
  (still a valid enclosure) and the chosen fundamental units can differ.
  ``cyclotomic_real_41_deg20`` falls from about 1.00 s to 0.44 s and
  ``multiquadratic_p5_m7_m11`` from 0.12 s to 0.05 s.  ``proven`` runs are unchanged on the same rows.  Because the check runs
  once per context, ``cyclotomic_real_31_deg15`` (whose first ideal passes
  the check, while a later slice's first ideal failed it narrowly) keeps the
  one-LLL route and returns to the outputs and time it had before this
  check.

- The two-LLL ideal-lattice reduction of the LLL relation search (and of
  the continuation search of the class-group ideal-relation witness) now
  starts each ideal's precision schedule at the precision the order's
  previous two-LLL reduction succeeded at, instead of at the requested
  precision.  An order whose ideals all fail the rounding checks at 200 bits
  and pass at 400 no longer repeats the failed 200-bit attempt for each
  ideal.  Every basis is still accepted only by the same checks at the
  precision it was built at.  Visible consequence: in an order where an
  earlier ideal needed a higher precision and a later ideal would have
  passed at a lower one, the later ideal now gets the reduced basis of the
  higher precision, a different but equally valid LLL basis, so relations,
  ``relation_sources`` and the chosen fundamental units or witness
  multipliers can differ, as can the one-LLL/two-LLL route chosen for later
  ideals of the order (class groups, regulators and labels are unaffected
  for computations that complete; failure outcomes under
  ``max_candidates`` or ``max_relations`` caps can also differ).  On the 184 ``grh`` corpus rows (``cyclotomic_real_163_deg81``
  not run) no order has such an ideal, and the instance JSON, with timing
  keys removed, is identical.  Whole-process callgrind Ir of ``grh`` drops by
  10.30% on ``cyclotomic_real_q10_c11_deg10``; it is unchanged (within
  0.001%) on ``multiquadratic_m3_m5_m7``, ``multiquadratic_m23_m31_m47``,
  ``lmfdb_6_6_49744125_1``, ``lmfdb_8_8_82944000000_1`` and
  ``nonadecic_x19_minus_x_minus_1``.  See "Class groups and order units"
  in :doc:`../reference/algorithms_and_sources`.

- ``roots_of_unity``, ``root_of_unity_order`` and ``root_of_unity_generator``
  remember their result per thread for the last few defining polynomials,
  so repeated queries on the same field, such as those made during a
  class-group and unit computation, no longer repeat the good-prime search
  for ``w``.  Results and failures are unchanged: an entry is keyed by the
  defining polynomial and backend, the computation reads nothing else, and
  failures are not stored.  ``grh`` on ``Q(zeta_45)`` falls from about 0.70 s
  to 0.61 s and on ``Q(zeta_72)`` from about 1.23 s to 1.16 s (release
  build, three runs each on a busy machine; the controlled comparison is
  pending).  Instance JSON is unchanged on the ``grh`` corpus and the 65
  ``proven`` benchmark rows.

- The factored-element root tests and the compact power roots of the
  class-group and unit computation verify a Hensel-lifted root against a norm
  computed from the small factors of the input, as the product of the factor
  norms to their exponents, instead of the norm of the expanded input, which
  on ``proven`` runs of degree 6 to 9 can have tens of thousands of bits.
  The value is the same norm, so every answer, root and failure is
  unchanged; only the time spent rejecting candidate roots falls.

- The large-prime partial relations of the class-group relation search test
  which factor-base primes divide an element with word-size arithmetic
  modulo the rational prime when it fits in a machine word, instead of
  multi-precision modular polynomials.  The test is the same, so outputs are
  unchanged: instance JSON is identical on the ``grh`` corpus and the 65
  ``proven`` benchmark rows.  ``grh`` CPU time on ``Q(zeta_41)`` falls by
  about 4% (7.73 s to 7.40 s) and on ``Q(zeta_37)`` by about 3% (2.63 s to
  2.55 s) (release build, medians of nine paired runs on a busy machine; the
  controlled comparison is pending).

- The exact HNF context ``fmpz_smat::HnfContext``, which the class-group
  relation search uses, folds newly added rows into the HNF it already holds
  when that HNF has less than full rank, instead of recomputing the HNF of
  all rows with ``fmpz_mat_hnf``.  The row HNF is unique, so the
  lattice, rank, index and every dependent-row decision are unchanged:
  instance JSON is identical on the 65 ``proven`` and the 183 completed
  ``grh`` benchmark rows.  ``grh`` CPU time on ``Q(zeta_64)`` falls by about 4%
  (1.43 s to 1.37 s) and on ``Q(zeta_41)`` by about 2% (4.98 s to 4.88 s)
  (release build, medians of nine paired runs on a busy machine; the
  controlled comparison is pending).

- ``FiniteAbelianGroup`` computes the inverse of its Smith right transform
  on the first call of ``invariant_generator_matrix`` or ``reduce`` instead
  of on every ``set_relation_matrix``, so class-group candidates that publish
  a presentation several times during relation collection no longer invert
  that matrix each time (four inversions fewer on ``grh`` runs of
  ``Q(zeta_64)`` and ``Q(zeta_41)``).  Outputs are unchanged: instance JSON
  is identical on the ``grh`` corpus and the 70 ``proven`` benchmark rows.
  One failure point moves: the right transform from FLINT's Smith form is
  unimodular, but if its inverse were not integral, ``set_relation_matrix``
  would now succeed and the first ``invariant_generator_matrix`` or
  ``reduce`` call would return ``false`` instead, before writing any output.
  ``FiniteAbelianGroup`` has a new private member.  As with the existing
  left-transform cache, ``const`` calls may fill internal caches, so one
  object must not be used from several threads at once.

- ``ResidueField::set`` copies a defined residue field's prime,
  characteristic and modulus instead of re-running the primality and
  irreducibility checks, which the field already passed when
  ``set_prime`` defined it.  Every ``ResidueFieldElement`` constructor
  copies its parent this way, so residue-field arithmetic and
  ``ResidueFieldQuotientLog::apply`` no longer repeat those checks per
  call.  ``set_prime`` and the ``PrimeIdeal`` constructor still validate
  their input, and results are unchanged on the ``grh`` class/unit corpus
  and the 70 ``proven`` benchmark rows.  On ``cyclotomic_19_phi18`` in
  ``grh`` mode the computation takes about 13% less time (release build on
  a busy machine, five runs each).

- Class-relation saturation (with and without units) installs the evaluated
  ``ell``-th root with the row it already knows, the kernel combination of
  the stored rows divided by ``ell``, instead of factoring the root over the
  factor base again.  The root is exact and valuations are additive, so the
  row is the one factoring would give; the saturation pass of the class/unit
  pipeline and the reference ``saturate!`` install their roots the same way.
  One consequence: a resource or factoring failure in that re-factoring can no
  longer fail the saturation pass.  Instance JSON is identical on the 184
  ``grh`` corpus rows and the 70 ``proven`` benchmark rows.  ``grh`` CPU time
  on ``real_quadratic_d100000000000009`` falls from about 0.53 s to 0.42 s
  (about -20%; release build on a busy machine, measured after the rebase
  with ``cyclotomic_real_41_deg20`` as a control row that stayed flat; the
  controlled comparison is pending).
- ``PrimeIdeal::valuation`` on an ``Ideal`` with a known principal generator
  ``a`` reuses the power of ``p`` in the ideal norm, which equals
  ``|N(a)|``, instead of computing ``N(a)`` again for every prime.  Class-group
  relation candidates in maximal orders that are not the equation order take
  this route for every factor-base prime they are tested against.
  Valuations are unchanged: instance JSON is identical on the 184 ``grh``
  corpus rows and the 70 ``proven`` benchmark rows.  ``grh`` CPU time on
  ``cyclotomic_real_q10_c11_deg10`` falls by about 9% (0.64 s to 0.58 s)
  (release build, medians of 15 paired runs on a busy machine; the
  controlled comparison is pending).

- ``ResidueFieldQuotientLog::apply`` at a prime of residue degree
  ``f > 1`` takes the logarithm through the norm to ``F_p`` when ``ell``
  divides ``p - 1``: ``N(x)^((p - 1)/ell) = x^((p^f - 1)/ell)``, with the
  norm computed as a resultant, instead of raising ``x`` to
  ``(p^f - 1)/ell`` in ``F_(p^f)``.  It returns the same logarithm, and
  results are unchanged on the ``grh`` class/unit corpus and the 70
  ``proven`` benchmark rows.  On ``cyclotomic_19_phi18`` in ``grh`` mode,
  where nearly all of these logs are at residue degree 3 to 18 with
  ``ell = 2``, the computation takes about 28% less time (release build on
  a busy machine, eleven interleaved runs each).

- ``ResidueFieldQuotientLog::set_ell`` screens each candidate of its
  generator scan through the norm to ``F_p`` when ``ell`` divides ``p - 1``:
  ``N(x)^((p - 1)/ell) = x^((p^f - 1)/ell)``, a Legendre symbol of the norm
  for ``ell = 2``, so candidates that cannot generate the order-``ell``
  quotient are skipped without two powers in ``F_(p^f)``.  The scan order,
  the selected generator and the quotient generator are unchanged; instance
  output and the stored generators are identical on the 184 ``grh``
  class/unit corpus rows that finish within 120 s.  On
  ``cyclotomic_19_phi18`` in ``grh`` mode the instruction count falls by
  4.7% (callgrind, 1,647M to 1,570M; ``set_ell`` itself 94M to 17M);
  ``cyclotomic_52_phi24`` falls by 0.7% and a control row without these
  calls is unchanged.  No wall-time measurement has been made.

- Unit extraction for ``grh`` class/unit computations tests each candidate
  unit for independence incrementally, from the Gram matrix and inverse of the
  units already kept (Schur complement identity), instead of rebuilding the
  whole logarithmic Gram determinant per candidate.  Wherever the previous test
  decided, the decision is the same.  A candidate it dropped at the precision
  cap, or after a failed logarithmic embedding, may now be decided at higher
  precision (both need about ``2^20`` bits).  See "Class groups and order units" in
  :doc:`../reference/algorithms_and_sources`.

- A ``grh`` class/unit computation no longer rebuilds the units in its
  validation loop when the units were just built from the same class
  context and that context has not changed since.  Hecke finds units once
  per outer iteration and does not rebuild them during validation
  (``Clgp.jl``, ``_class_unit_group`` and ``_validate_class_unit_group``).
  The rebuild drew a fresh random subset of relations, so skipping it
  shifts later random draws.  Class groups, class generators, regulator
  midpoints and certification labels are unchanged on every ``grh`` corpus
  row that completed (``cyclotomic_real_163_deg81`` timed out on both builds
  and was not compared).  The published unit generators change on five rows,
  and on each the new generators generate the same unit group as the old:
  ``cyclotomic_35_phi24``, ``cyclotomic_52_phi24``,
  ``cyclotomic_real_41_deg20``, ``cyclotomic_real_q10_c11_deg10`` and
  ``simplest_cubic_a12``.  On all of these except ``cyclotomic_52_phi24``
  the regulator radius changes too.  On an idle machine (2026-10-16, 31
  paired runs), ``grh`` class/unit computations took (ratio):
  ``multiquadratic_m3_m5_m7`` 146.03 ms instead of 170.39 ms (0.857),
  ``simplest_cubic_a12`` 20.33 ms instead of 29.13 ms (0.698),
  ``cyclotomic_real_31_deg15`` 169.22 ms instead of 189.10 ms (0.895) and
  ``pure_x5_minus_7`` 24.17 ms instead of 28.27 ms (0.855); the control
  ``cyclotomic_32_phi16`` was 1.005.  Outputs are identical except
  ``unit_group.regulator_radius`` on ``simplest_cubic_a12``.

- The ``grh`` class/unit computation grows the relation refill of its
  refine loop geometrically (4, 8, ...) once the validation has repeated the
  same index bound above one, with the class order unchanged by the refill,
  twice in a row; a single repeat keeps the 2-relation refill, and any other
  round restarts at 2.  ``proven`` computations are unchanged.  On the
  release corpus the class group, invariants, regulator, regulator radius,
  unit generators and proof labels are unchanged.  The relation bookkeeping
  fields ``relation_count``, ``relation_kernel_unit_count`` and
  ``relation_sources.random_product`` differ on 6 of the 185 ``grh`` corpus
  rows: ``imaginary_quadratic_34_grh``, ``simplest_cubic_a12``,
  ``pure_x5_minus_7``, ``pure_x8_minus_3``, ``lmfdb_8_8_73116160000_2`` and
  ``multiquadratic_m3_m5_m7``; ``skipped_dependent_relation_count`` differs
  too on ``simplest_cubic_a12``, ``lmfdb_8_8_73116160000_2`` and
  ``multiquadratic_m3_m5_m7``.  On an idle machine (2026-10-16, release
  build, 31 paired rounds;
  ratio is candidate over baseline) two of these rows were slower:
  ``imaginary_quadratic_34_grh`` 7.38 ms instead of 7.19 ms (1.026; 7.38 ms
  instead of 7.18 ms, 1.028, in an 81-round rerun) and ``pure_x8_minus_3``
  38.91 ms instead of 38.44 ms (1.012; 38.86 ms instead of 38.46 ms, 1.010, in
  the 81-round rerun).  Faster rows: ``multiquadratic_m3_m5_m7`` 117.74 ms
  instead of 146.06 ms (0.806), ``lmfdb_8_8_73116160000_2`` 121.26 ms instead
  of 139.98 ms (0.866), ``pure_x5_minus_7`` 21.85 ms instead of 24.23 ms
  (0.902), ``simplest_cubic_a12`` 19.13 ms instead of 20.35 ms (0.940) and
  ``lmfdb_6_6_49744125_1`` 25.63 ms instead of 26.81 ms (0.956; output
  unchanged).  The controls ``cyclotomic_32_phi16`` (1.005) and
  ``real_quadratic_d10000000005`` (1.001) are within noise.  See "Class
  groups and order units" in :doc:`../reference/algorithms_and_sources`.

- The incremental independence test of ``grh`` unit extraction no longer
  doubles its working precision one step at a time after an undecided ball.
  It estimates from the ball's radius the precision at which the radius
  falls below the independence lower bound and skips the doublings below
  it; the skipped precisions are tried last, so the test tries the same
  precisions as before and every decision is unchanged.  Published outputs
  are identical on the 172 tested ``grh`` corpus rows.  In the ``grh``
  class/unit computation of ``cyclotomic_real_31_deg15`` dependent
  candidates are now decided at 512 bits without the 256-bit pass, and the
  computation runs 4.8% fewer user-space instructions; ``cyclotomic_64_phi32``
  is unchanged.  No timing has been measured.  See "Class groups and order
  units" in :doc:`../reference/algorithms_and_sources`.

- After it keeps a unit, the incremental independence test of ``grh`` unit
  extraction extends the enclosures of the inverse and the determinant of
  the kept units' Gram matrix by the block-inverse (Schur complement)
  formula, from the balls of the test that accepted the unit, instead of
  rebuilding the Gram matrix and inverting it again for the next candidate.
  The extended balls enclose the same values; when a test stays undecided
  on them it runs again on rebuilt ones before the full Gram determinant
  is used.  Every decision is still the true answer; in rare cases a
  candidate that the old code left undecided at the precision cap is now
  decided (and kept when independent).  The corpus showed no such case.
  Published outputs are identical on
  the 172 tested ``grh`` corpus rows.  The ``grh`` class/unit
  computation of ``cyclotomic_real_31_deg15`` runs 2.4% fewer user-space
  instructions, ``cyclotomic_64_phi32`` 0.1% fewer.  No timing has been
  measured.  See "Class groups and order units" in
  :doc:`../reference/algorithms_and_sources`.

- After an undecided ball, the incremental independence test of ``grh``
  unit extraction now first tries its estimate of the deciding precision
  plus 32 bits, rounded up to a multiple of 64, when that lies below the
  next doubling precision, instead of going straight to that doubling
  precision; if the ball is still undecided there it goes on doubling.
  It still tries every precision it tried before when it stays
  undecided, every decision is still made by the same ball tests, and the
  kept units are unchanged.  Published outputs are identical on the 177
  tested ``proven`` corpus rows and on 178 of the 184 tested ``grh`` rows;
  on the other six the published regulator ball has the same midpoint and
  a radius that differs by -5.3% to +0.2%, as with the start at the
  previous reject's precision (logarithmic embeddings are now cached at
  other precisions).  In the ``grh`` class/unit computation of ``cyclotomic_real_37_deg18`` dependent candidates are decided at 576
  bits instead of 1024, and the computation runs 7.0% fewer user-space
  instructions; ``cyclotomic_real_31_deg15`` (448 bits instead of 512)
  runs 1.9% fewer, and ``cyclotomic_32_phi16`` is unchanged.  No timing
  has been measured.  See "Class groups and order units" in
  :doc:`../reference/algorithms_and_sources`.

- ``FiniteAbelianGroup`` builds its left-transform witnesses (the rows behind
  ``relation_kernel_matrix``, ``relation_kernel_row`` and
  ``invariant_generator_relation_matrix``) without multiplying the whole
  Smith left transform into the HNF transform.  It forms only the rows those
  accessors return, which are the same exact rows as before.  The full
  product took most of the time of the ``proven`` relation-saturation proof
  on real quadratic fields with large discriminant.  On one busy-machine run
  each, ``x^2 - x - 2500000001`` went from 18.9 s to 4.5 s and
  ``x^2 - x - 250000000002`` from 11.2 s to 2.2 s.  Published outputs and
  proof records are identical on the 177 ``proven`` corpus rows that finish
  within 120 s.  The HNF transform of the relation matrix is still computed,
  and on ``x^2 - x - 2500000001``, the one row profiled, it is now the
  largest cost.

- Each candidate of the incremental independence test of ``grh`` unit
  extraction now starts at the working precision at which the previous
  candidate in the same extraction was decided dependent, and tries the
  lower precisions last.  The test still tries the same precisions, every
  decision is the true answer, and the kept units are unchanged on the
  tested corpus (a candidate at the precision cap could in principle be
  decided differently).  Because
  some logarithmic embeddings are now cached at a higher precision, the
  published ``regulator_radius`` changes on 9 of the 172 tested ``grh``
  corpus rows, with identical midpoints: it grows by at most 1% on
  ``cyclotomic_17_phi16``, ``cyclotomic_19_phi18``, ``cyclotomic_39_phi24``,
  ``cyclotomic_40_phi16``, ``cyclotomic_44_phi20``, ``cyclotomic_56_phi24``,
  ``cyclotomic_72_phi24``, ``nonadecic_x19_minus_x_minus_1_proven`` and
  ``tetradecic_x14_minus_x_minus_1_proven``.  Every other published output
  is identical.  On a busy machine the ``grh`` class/unit computation of
  ``cyclotomic_real_31_deg15`` ran 2.0% fewer user-space instructions,
  ``nonadecic_x19_minus_x_minus_1_proven`` 9.5% fewer, and
  ``cyclotomic_64_phi32`` the same number; a few rows ran up to 0.4% more
  (``cyclotomic_39_phi24``).  No timing has been measured.  See "Class
  groups and order units" in :doc:`../reference/algorithms_and_sources`.

- ``OrderElement::set_coordinates`` reads the order basis in place instead of
  copying it on every call, and when the basis is exactly the identity
  matrix (as for an equation order) it takes the coordinates as power-basis
  coefficients without the basis multiply.  Whether the basis is the
  identity is decided once per order and cached.  The element set is the
  same as before.  Published outputs are identical on the tested ``grh``
  corpus rows (184 rows compared; ``cyclotomic_real_163_deg81`` timed out at
  120 s on both builds).  Under callgrind the ``grh`` class/unit computation
  ran 7.0% fewer instructions for ``cyclotomic_19_phi18``, 2.1% fewer for
  ``cyclotomic_real_q10_c11_deg10`` and 9.5% fewer for the field defined by
  ``x^16 + 1``.  No timing has been measured.

- The T2 enumeration of an ideal (all modes) starts its rounding-scale loop
  at a per-order hint (the smallest scale accepted so far for that order)
  instead of at scale 4, which skips scales below the smallest scale accepted
  for an earlier ideal of the order.  The ``grh`` corpus outputs are
  unchanged.  If no scale at or above the hint is accepted, the loop reruns
  from scale 4, so fallback and failure results are those of the unhinted
  loop.  The lattice and the reduction test are unchanged; only the starting
  scale moves, so an ideal whose own loop would accept a coarser scale than
  the hint gets a different, equally valid basis of the same lattice.  On
  the ``proven`` corpus (185 rows compared, 177 with output on both builds;
  ``cyclotomic_72_phi24`` timed out only on the candidate and was identical
  when rerun without the cap)
  class groups, generators, units and proof records are identical, and
  the changes are two rows' bookkeeping and one enclosure.  On
  ``cyclotomic_real_37_deg18``, ``class_group.skipped_dependent_relation_count``
  goes from 3 to 16.  On ``lmfdb_8_8_82944000000_1``,
  ``class_group.relation_count`` goes from 22 to 32,
  ``class_group.relation_kernel_unit_count`` from 12 to 22,
  ``class_group.relation_sources.search`` from 22 to 32, and
  ``unit_group.regulator_radius`` from 4.919e-44 to 8.750e-44 (a larger
  rigorous enclosure of the same regulator).  That row is also slower, by
  5.3% in callgrind instructions (5.974e8 to 6.288e8).  Instruction counts
  elsewhere: ``cyclotomic_real_q10_c11_deg10`` 23.6% fewer (1.1384e10 to
  8.700e9), ``multiquadratic_m23_m31_m47`` 26.4% fewer (``perf stat``
  user instructions, 3.2209e12 to 2.3701e12; busy-machine wall time 454 s to
  324 s), and the control ``imaginary_quadratic_d10000000799`` +0.02%.  No
  controlled timing has been measured.

- ``Order::is_equation_order`` reads the cached identity-basis flag instead
  of testing the basis matrix on every call, and ``Order::set_basis`` fills
  the flag from the test it already runs.  The result is the same as before
  for every order.  Published outputs are identical on the tested ``grh``
  corpus rows.  Under callgrind the ``grh`` class/unit computation ran 3.0%
  fewer instructions for ``cyclotomic_19_phi18`` and 2.3% fewer for the field
  defined by ``x^16 + 1``.  No timing has been measured.

- The ``grh`` unit-candidate linear solve keeps its Dixon prime and inverse
  while the unit basis is unchanged, instead of recomputing them on every
  call.  The solution is the same unique rational solution, and published
  outputs are identical on 184 of 185 ``grh`` corpus rows
  (``cyclotomic_real_163_deg81`` timed out in both builds).  Under callgrind
  the ``grh`` class/unit computation ran 12.3% fewer instructions for
  ``real_quadratic_5_proven``, 10.7% fewer for ``simplest_cubic_a12``, 25.7% fewer
  for ``real_quadratic_d100000000000009`` and 1.3% fewer for
  ``cyclotomic_64_phi32``.  No timing has been measured.

- The least positive integer in an ideal, used by the two-generator ideal
  product, is found by forward substitution on the ideal's triangular Hermite
  normal form instead of a general rational linear solve.  Every division in
  the substitution is by a common factor, so it is exact, and the result is
  the same integer as before.  Published outputs are identical on the ``grh``
  corpus (184 rows compared) and on the ``proven`` corpus rows that finish
  (176 rows compared, 87 of which reach this routine).
  Under callgrind the ``grh`` class/unit computation ran 5.4% fewer
  instructions for ``cyclotomic_32_phi16`` and 4.7% fewer for
  ``cyclotomic_real_64_deg16``.  No timing has been measured.
- The proven saturation scan finds the degree-one prime roots of the defining
  polynomial modulo each prime ``q`` below ``2^64`` with word-size arithmetic
  (a squarefree check, then a splitting step on ``gcd(x^((q-1)/2) -/+ 1, f)``
  as in the first step of Rabin's root finder), also for maximal orders that
  are not the equation order.  The second ``fmpz_mod_poly_roots`` pass, which
  only restored the order of the prime decomposition, is dropped.  Every root
  is checked against the polynomial modulo ``q``; a prime whose check fails
  goes to the prime decomposition route (the earlier word-size route had no
  check).  Published ``proven`` outputs are identical on the rows
  compared (``random_d9_h4_s8``, ``random_d10_h2_s21``, ``pure_x12_plus_7``).
  The columns of the saturation relation matrix now come in a different
  order, so on any scan the published ``local_primes`` count of
  ``unit_proof_record`` and the path of the scan (which columns are built,
  how many primes are examined) can change (for example 7 to 6 on a test
  case that certifies at full rank).  The certifying condition and the
  soundness of the outcome are unchanged.  Under callgrind
  (``proven``) the instruction count fell 10.27% for ``random_d9_h4_s8``,
  14.21% for ``random_d10_h2_s21`` and 0.69% for ``pure_x12_plus_7``.  No
  timing has been measured.
- The proven saturation columns find the primitive root modulo a prime ``p``
  below ``2^64`` in word-size arithmetic: ``p - 1`` is factored once and a
  candidate ``c`` is tested by ``c^((p-1)/q) != 1`` for each prime ``q``
  dividing ``p - 1``, instead of factoring ``p - 1`` again and running an
  fmpz order computation for every candidate.  The root is the same smallest
  primitive root as before (a test compares both searches on every prime
  below 3000 and on primes next to ``2^32``, ``2^63`` and ``2^64``), so the
  quotient generators and the columns are unchanged.  Published ``proven``
  outputs are identical on ``random_d9_h4_s8``, ``random_d10_h2_s21``,
  ``pure_x12_plus_7`` and seven small fields.  Under callgrind (``proven``,
  Release) the instruction count fell 5.41% for ``random_d9_h4_s8``, 4.62%
  for ``random_d10_h2_s21`` and 1.88% for ``pure_x12_plus_7``.  No timing has
  been measured.
- The splitting step of that root scan computes ``x^((q-1)/2) mod g`` with
  the word-size kernel of the Belabas-Friedman root counts, now shared and
  taking any exponent, instead of FLINT's ``nmod_poly_powmod_x_ui_preinv``,
  for ``g`` of degree 2 to 20 and ``q`` below ``2^30`` (degree up to 8) or
  ``2^29``; other cases keep the FLINT route.  The power is the same reduced
  polynomial (a test compares both on random ``g`` and ``q`` up to the
  bounds), so the roots, the columns and published results are unchanged.
  Published ``proven`` outputs are identical on ``random_d9_h4_s8``,
  ``random_d10_h2_s21``, ``pure_x12_plus_7`` and the other 174 ``proven``
  corpus rows that finish (8 rows finish in 90 seconds on neither build).
  Under callgrind (``proven``) the instruction count fell 11.22% for
  ``random_d10_h2_s21``, 12.86% for ``random_d9_h4_s8`` and 7.82% for
  ``pure_x12_plus_7``.  No timing has been measured.
- For a binomial ``g = x^n + c`` (pure fields such as ``x^12 + 7``), that
  splitting step takes ``x^((q-1)/2) mod g`` in closed form as the single
  term ``(-c)^k x^j``, where ``(q-1)/2 = k n + j`` and ``0 <= j < n``, since
  ``x^n = -c`` modulo ``g``.  This replaces the word-size kernel or the FLINT
  power for every ``q`` below ``2^64``.  The power is the same reduced
  polynomial (a test compares it with FLINT for degrees 1 to 24, primes
  from 2 up to the largest below ``2^64`` and primes ``q = 1 mod n``).  So
  the roots, their order, the columns and the published results are
  unchanged.  Published ``proven`` outputs are identical on
  ``pure_x12_plus_7``, ``random_d9_h4_s8``, ``random_d10_h2_s21`` and the
  other 175 ``proven`` corpus rows that finish (7 rows finish in 90 seconds
  on neither build).  Under callgrind (``proven``) the instruction count
  fell 6.92% for ``pure_x12_plus_7``.  It rose 0.01% or less for
  ``random_d9_h4_s8`` and ``random_d10_h2_s21``, which are not binomials.
  No timing has been measured.
- When ``q`` has two or more degree-one roots, the stable scan's columns
  over ``q`` share the work that does not depend on the root: the
  quotient-log setup (the smallest primitive root modulo ``q`` and the
  generator of the order-``ell`` subgroup) and the reduction modulo ``q`` of
  every coefficient and denominator of every unit factor are done once per
  ``q`` instead of once per root.  Each column is then evaluated by the same
  steps from the stored reductions, so it fails where it failed before and is
  otherwise the same column (a test compares both on every residue modulo
  small primes).  Published ``proven`` outputs are identical on
  ``random_d9_h4_s8``, ``random_d10_h2_s21``, ``pure_x12_plus_7`` and the
  other 172 ``proven`` corpus rows that finish (10 rows finish in 45 seconds
  on neither build).  Under callgrind (``proven``) the instruction count fell
  4.99% for ``random_d9_h4_s8``, 3.98% for ``random_d10_h2_s21`` and 4.24%
  for ``pure_x12_plus_7``.  No timing has been measured.
- The stable scan's columns now evaluate each distinct unit factor once per
  root instead of once for every free generator that contains it.  Equal
  factors (the same stored numerator polynomial and denominator) are found
  once per scan, since they do not depend on ``q``, and the scan keeps them,
  with the free generators, for every ``q`` it examines, also when ``q`` has
  a single degree-one root.  At each ``q`` the distinct factors are reduced
  modulo ``q``; at each root their values are computed once and each
  generator multiplies its own factor powers in its own factor order.  Each
  generator value, each column and each failure are unchanged (a test
  compares the shared evaluation with the evaluation of each element alone
  on every residue modulo small primes).  Published ``proven`` outputs and
  proof records are identical on ``random_d9_h4_s8``, ``random_d10_h2_s21``,
  ``pure_x12_plus_7`` and the other 175 ``proven`` corpus rows that finish
  (7 rows finish in 90 seconds on neither build).  Under callgrind
  (``proven``) the instruction count fell 11.44% for ``random_d9_h4_s8``,
  9.04% for ``random_d10_h2_s21`` and 4.90% for ``pure_x12_plus_7``.  No
  timing has been measured.
- ``OrderUnitGroup::prove_index_bound`` now computes the field's unit rank
  once and passes it to each of its ell-local passes, which used to compute
  the field signature again for every ``ell``.  Each pass still requires the
  free rank of its group to equal that rank, so the checks that certify the
  result are unchanged.  Published ``proven`` outputs and proof records are
  identical on ``random_d9_h4_s8``, ``random_d10_h2_s21`` and 10 other
  ``proven`` corpus rows.  Under callgrind (``proven``) the instruction
  count fell 2.76% for ``random_d9_h4_s8`` and 2.53% for
  ``random_d10_h2_s21``.  No timing has been measured.

- For such a binomial and ``q`` not dividing ``n``, the root scan now finds
  the roots themselves in closed form instead of splitting with
  ``nmod_poly_roots``.  With ``d = gcd(n, q-1)``, ``g`` has a root exactly
  when ``(-c)^((q-1)/d) = 1``, and then exactly ``d`` roots ``x0 zeta^i``:
  ``x0 = y^v`` for a ``d``-th root ``y`` of ``-c`` (Adleman-Manders-Miller,
  with a Pohlig-Hellman logarithm in the subgroup of order the ``d``-smooth
  part of ``q - 1``) and ``v (n/d) = 1 mod (q-1)/d``, and ``zeta`` a
  primitive ``d``-th root of unity from the smallest primitive root.  Each
  root is still checked by evaluation.  ``q = 2``, ``q`` dividing ``n``,
  ``c = 0``, ``q`` above the word size, non-binomial reductions and any
  failed step keep the previous route.
- The roots found in closed form are listed in ascending order.  Before,
  their order came from FLINT's seeded random splitting, which no closed
  form reproduces.  Every other route (the ``nmod_poly_roots`` split,
  ``q = 2`` and the ``fmpz_mod_poly_roots`` route above the word size) keeps
  FLINT's order.  The route follows the reduction modulo ``q``, not the
  defining polynomial: a field whose reduction modulo ``q``, after removing
  ``x^k``, is a binomial (for example ``x^4 + 5x^2 + 7`` at ``q = 5``) gets
  the ascending order at that ``q``, and a field whose reduction modulo
  ``q`` is not a binomial keeps FLINT's order at that ``q``.  The order
  decides which degree-one primes, and so which proof columns, the stable
  scan uses.  The saturation proof is valid for any root order, but for
  fields with binomial reductions these outputs may change: the
  ``local_primes`` count of ``unit_proof_record``, the unit generators,
  the list of ``OrderUnitGroup::select_saturation_primes`` (order and
  count), the regulator enclosure and, in principle, a record status
  through the stability threshold or the resource guards.  On the
  ``proven`` corpus, published outputs are identical on all 178 rows that
  finish (7 finish on neither build in 90 seconds), and the proof-record
  dumps differ only in ``local_primes``, on 10 rows, all binomials: ``pure_x4_minus_2``,
  ``pure_x5_minus_2``, ``pure_x6_minus_3``, ``pure_x6_minus_5``,
  ``pure_x7_minus_2``, ``pure_x8_minus_2``, ``pure_x10_plus_5``,
  ``pure_x12_plus_7``, ``cyclotomic_16_phi8`` and ``cyclotomic_32_phi16``.
  Under callgrind (``proven``, Release) the instruction count fell 5.68% for
  ``pure_x12_plus_7`` and is unchanged (-0.004%) for
  ``cyclotomic_27_phi18``, which is not a binomial; the binomial check is
  made once per prime and shared by both closed forms.  No timing has been
  measured.
- On the ``nmod_poly_roots`` route of the root scan, a degree-two factor
  ``x^2 + b x + c`` of ``gcd(h -+ 1, g)`` now gives its two roots in closed
  form, ``(-b +- s) / 2`` with ``s^2 = b^2 - 4c`` from FLINT's
  ``n_sqrtmod``, instead of going to ``nmod_poly_roots``.  The roots are
  listed in the order ``nmod_poly_roots`` gives them: below 10 ascending;
  otherwise it splits by ``gcd((x + delta)^((q-1)/2) - 1, f)``, first with
  ``delta = 0`` and then with the values of ``n_randint`` from a fresh
  ``flint_rand_init`` state, until one root ``r`` has ``r + delta`` a
  nonzero square and the other does not, and lists the other root first.
  That rule is evaluated with quadratic characters, without polynomial
  arithmetic.  A test compares the two roots and their order with
  ``nmod_poly_roots`` for every quadratic modulo the primes below 60 and for
  random quadratics modulo random primes up to the largest below ``2^64``,
  so a FLINT change to that order fails the test instead of changing
  columns.  Factors of degree three or more, a failed square root and more
  than 128 draws keep ``nmod_poly_roots``.  The roots, their order, the
  columns and the published results are unchanged: published ``proven``
  outputs and proof-record dumps are identical on ``random_d9_h4_s8``,
  ``random_d10_h2_s21``, ``pure_x12_plus_7`` and the other 174 ``proven``
  corpus rows that finish on both builds in 90 seconds (8 rows do not).
  Under callgrind (``proven``, Release) the instruction count fell 3.99%
  for ``random_d9_h4_s8`` and 3.18% for ``random_d10_h2_s21``; it is
  unchanged for ``pure_x12_plus_7`` (binomial roots in closed form) and
  ``cyclotomic_27_phi18`` (+0.001%).  No timing has been measured.

- The ``proven`` relation-saturation proof builds the relation-kernel vectors
  its beta rows are size-reduced against from a subset of the relations when
  the presentation has more than 32 generators (the existing size crossover
  of the saturation kernel, above which the beta rows are solved from the
  kernel route's image rows).  It reduces ``g + 8`` of the ``n`` relations,
  for ``g`` the generator count: ``g`` rows independent modulo a word-size
  prime and 8 more, adding up to 8 further rows while the image rows do not
  span the full relation lattice (checked against the class order).  Every
  kept vector is checked to be in the relation kernel and the image rows are
  kept only when their index check passes; any failure reduces all ``n``
  rows as before.  At or below 32 generators the full-kernel route is
  unchanged: there the beta rows come from the left transform, which a basis
  supported on the subset would not reduce.  Published ``proven`` outputs are
  identical on the 13 rows compared (real quadratic ``d100000001``,
  ``d100000005``, ``d10000000005``, ``d1000000000009``; imaginary quadratic
  ``d100000031``, ``d10000000799``, ``d1000000000271``,
  ``d100000000000319``; ``cyclotomic_real_31_deg15``,
  ``cyclotomic_real_37_deg18``; ``random_d10_h2_s21``, ``random_d10_h4_s27``,
  ``random_d10_h2_s34``).  The beta rows now differ by other units, so the
  auxiliary primes a saturation proof record uses (its ``local_primes``
  count) can change where the subset route runs: on
  ``real_quadratic_d1000000000009`` 6 to 5 at ``ell = 2``, on
  ``real_quadratic_d10000000005`` 5 to 9 at ``ell = 2`` and 5 to 10 at
  ``ell = 3``, and on ``real_quadratic_d100000005`` 10 to 8 at ``ell = 2``
  and 2 to 3 at ``ell = 53``.  Ranks and target ranks are unchanged; in
  principle a record could also stop within a different auxiliary-prime
  bound.  Under callgrind (``proven``) the instruction count fell 29.08% for
  ``real_quadratic_d1000000000009``, 5.04% for
  ``real_quadratic_d10000000005`` and 4.86% for
  ``real_quadratic_d100000005``; ``real_quadratic_d100000001`` is unchanged.
  No timing has been measured.


- The ``grh`` unit extraction reuses the embedded logarithms of repeated
  factor lists.  ``compact_log_matrix``, the scaled log matrices, the
  incremental unit-row logarithms, the log matrix of the reduce-mod-units
  cutoff and the unit-group updates that follow a
  verified dependent relation now go through the factored log memo that the
  relation extraction already held, instead of re-embedding each factor.  A
  memo entry is used only while the embedding cache version is unchanged, so
  every result is the value a fresh call would give: published ``grh`` outputs
  are identical on 13 of 13 compared corpus rows (timing fields stripped).
  Callgrind instruction counts for the whole ``silex-class-unit-instance``
  process, ``grh`` mode: ``cyclotomic_real_31_deg15`` 3.5% fewer (9.89e8 to
  9.55e8), ``cyclotomic_real_37_deg18`` 1.6% fewer (1.972e9 to 1.941e9).  No
  timing has been measured.

- ``EmbeddingContext::evaluate_all`` evaluates an element at every root as one
  dot product of its exact numerator coefficients with a stored row of root
  powers, divided by the denominator, for fields of degree at most 64,
  instead of FLINT's product-tree multipoint evaluation of the rounded
  coefficients.  The power table is built once per root set and reused for
  any request at or below its precision; at a real root the value has an
  exactly zero imaginary part.  Fields of larger degree keep the product
  tree.  The values are rigorous enclosures of the same numbers, but their
  midpoints and radii differ, so derived enclosures can differ: on the class/unit corpus (169 ``grh`` and 159
  ``proven`` rows compared, timing fields stripped) published outputs are
  identical except ``regulator_radius`` on 28 ``grh`` and 3 ``proven`` rows
  (ratios 0.95 to 1.28).  Callgrind instruction counts for the whole
  ``silex-class-unit-instance`` process, ``grh`` mode:
  ``cyclotomic_real_64_deg16`` 6.4% fewer (1.080e9 to 1.011e9),
  ``q10_c11_deg10`` 1.0% fewer (1.871e9 to 1.852e9),
  ``cyclotomic_23_phi22`` 7.7% fewer, ``cyclotomic_41_phi40`` 3.5% fewer.  No
  timing has been measured.
- The logarithmic embedding of a factored element now sums each place with
  one ``arb_dot`` of the factor logs and the merged exponents, in place of a
  term-by-term ``arb_addmul_fmpz`` loop, and keeps the storage for the factor
  logs on the thread for its next call when it holds at most 4096 of them
  (a longer call frees its storage on return).  Like every Arb operation,
  ``arb_dot`` returns a ball that contains the exact sum, so the result is
  still a rigorous enclosure, but its midpoint and radius can differ in the
  last bits.  This change was decided without a separate review question,
  under the rule that a regulator enclosure may change if it stays rigorous.
  On 171 class/unit corpus rows in ``grh`` mode (timing fields stripped;
  ``cyclotomic_real_163_deg81`` was not run), every published output is
  identical except ``regulator_radius`` on 63 rows, with ratios (new radius
  over old) 0.91 to 1.80.  The radius is wider on 60 rows.  The 15 rows
  widened by 1.05 or more are ``sextic_x6_minus_x_minus_1_proven`` 1.80,
  ``quartic_x4_minus_x_minus_1_proven`` 1.66, ``pure_x4_minus_5`` 1.54,
  ``simplest_cubic_a0`` 1.17, ``septic_x7_minus_x_minus_1_proven`` 1.15,
  ``octic_x8_minus_x_minus_1_proven`` 1.15,
  ``quintic_x5_minus_x_minus_1_proven`` 1.15, ``simplest_cubic_a12`` 1.10,
  ``cyclotomic_real_23_deg11`` 1.08, ``nonic_x9_minus_x_minus_1_proven`` 1.08,
  ``cyclotomic_real_136_deg32`` 1.08, ``quartic_disc70640_proven`` 1.08,
  ``simplest_quartic_t4`` 1.07, ``decic_x10_minus_x_minus_1_proven`` 1.07,
  ``cyclotomic_real_64_deg16`` 1.06.  The 45 rows widened by less than 1.05
  are ``cyclotomic_32_phi16``, ``cyclotomic_40_phi16``,
  ``cyclotomic_45_phi24``, ``cyclotomic_48_phi16``, ``cyclotomic_56_phi24``,
  ``cyclotomic_60_phi16``, ``cyclotomic_64_phi32``, ``cyclotomic_72_phi24``,
  ``cyclotomic_84_phi24``, ``cyclotomic_real_31_deg15``,
  ``cyclotomic_real_q10_c11_deg10``, ``duodecic_x12_minus_x_minus_1_proven``,
  ``hexadecic_x16_minus_x_minus_1_proven``, ``lmfdb_6_6_46411625_1``,
  ``lmfdb_6_6_49744125_1``, ``lmfdb_8_8_73116160000_2``,
  ``lmfdb_8_8_82944000000_1``, ``multiquadratic_m3_m5_m7``,
  ``nonadecic_x19_minus_x_minus_1_proven``,
  ``octodecic_x18_minus_x_plus_1_proven``, ``pure_x6_minus_2``,
  ``pure_x8_minus_2``, ``pure_x8_minus_3``, ``quartic_disc1856_proven``,
  ``quindecic_x15_minus_x_minus_1_proven``, ``random_d10_h2_s21_proven``,
  ``random_d10_h4_s27_proven``, ``random_d12_h2_s11_proven``,
  ``random_d6_h4_s11_proven``, ``random_d6_h8_s60_proven``,
  ``random_d6_h8_s64_proven``, ``random_d7_h4_s52_proven``,
  ``random_d7_h4_s55_proven``, ``random_d8_h2_s48_proven``,
  ``random_d9_h2_s8_proven``, ``random_d9_h4_s8_proven``,
  ``septendecic_x17_minus_x_minus_1_proven``, ``simplest_cubic_a6``,
  ``simplest_quartic_t10``, ``simplest_quartic_t12``, ``simplest_quartic_t6``,
  ``simplest_quartic_t8``, ``tetradecic_x14_minus_x_minus_1_proven``,
  ``tridecic_x13_minus_x_minus_1_proven``,
  ``undecic_x11_minus_x_minus_1_proven``.  The radius is narrower on 3 rows:
  ``random_d12_h2_s16_proven`` 0.9996, ``cyclotomic_real_37_deg18`` 0.94 and
  ``pure_x8_minus_5`` 0.91.
  Each new regulator enclosure contains the old midpoint, and each old one
  contains the new midpoint.  Callgrind instruction counts for the whole
  ``silex-class-unit-instance`` process, ``grh`` mode:
  ``cyclotomic_real_41_deg20`` 3.9% fewer (1.245e9 to 1.197e9) and
  ``cyclotomic_real_31_deg15`` 2.5% fewer (6.531e8 to 6.369e8).  No timing
  has been measured.

- ``decompose_prime`` screens the candidates of its search for a monogenic
  generator modulo the word prime ``2^28 - 57`` before the exact check.  The
  determinant of the matrix of the order coordinates of a candidate's powers
  must be ``1`` or ``-1``;
  reduction modulo a prime is a ring map, so a determinant that is neither
  ``1`` nor ``-1`` modulo the prime rules the candidate out, and every
  candidate that passes the screen still goes through the unchanged exact
  check.  The candidates, their order and the failure record are unchanged,
  so prime decompositions and ``grh`` outputs are unchanged (identical on the
  184 ``grh`` corpus rows and on 166 ``proven`` corpus rows; 6 ``proven``
  rows did not finish within 300 s on either build and were not compared).
  Whole-process callgrind Ir of the ``grh`` class and unit transaction on
  ``lmfdb_6_6_46411625_1`` drops from 150.74M to 76.75M, of which the search
  for a generator from 82.63M to 8.67M.  The profile labels
  ``prime_ideal.find_monogenic_generator.screen_rejected`` and
  ``prime_ideal.find_monogenic_generator.screen_passed`` count the candidates
  the screen rules out and passes.  No timing has been measured.

- The relation-saturation beta coefficients of a ``proven`` class/unit
  computation solve each invariant's row from the extension route's image
  rows once per presentation and reuse it for every tested ``ell``, instead
  of repeating the solve for each ``ell``.  Each row is the unique solution
  of the same system whatever the other rows of the solve, and the exact
  check ``c * A == d_i * (V^-1)_i`` still runs on every solved row, so the
  rows are unchanged.  ``proven`` outputs, with timing keys removed, are
  identical on 166 corpus rows (6 rows did not finish within 300 s on either
  build and were not compared).  Whole-process callgrind Ir of ``proven``
  (busy machine) drops by 4.79% on ``real_quadratic_d10000000005``
  (1.2705e9 to 1.2097e9); ``random_d9_h4_s8_proven`` (-0.03%) and
  ``pure_x12_plus_7`` (-0.07%) are unchanged, and
  ``imaginary_quadratic_d10000000799`` is 0.03% higher (1.26708e9 to
  1.26741e9).  No timing has been measured.

- The ``proven`` analytic finish first checks the regulator product of a
  subset of the relations: relations independent modulo a word-size prime
  plus ``unit_rank + 12`` others.  Only a ``finished`` subset decision is
  taken; otherwise the full check runs as before.  The subset is tried on the
  first finish check of a relation search and after a full check that did not
  report a relation defect.  Acceptance is analytic, with no exact index
  check.  Under the assumptions the full check already needs to conclude
  index one, the subset check stops at the same relation count as the full
  check, possibly at a lower finish precision, since the full check might
  accept only after a precision retry; outside them (an analytic ``hR``
  estimate off by more than its assumed accuracy, or a factor base that does
  not generate) the two can stop at different relation counts.  See "Class
  groups and order units" in the algorithms and sources reference.
  ``proven`` labels still come from the downstream proofs; on the tested
  proven and ``grh`` corpora outputs are identical.  ``grh`` computations do
  not use it.  Cold proven Ir: ``real_quadratic_d1000000000009`` -37%,
  ``real_quadratic_d10000000005`` -5.7%, ``pure_x12_plus_7`` unchanged.

- The zeta Belabas-Friedman sums count the roots of a quadratic defining
  polynomial modulo a prime ``p`` in closed form: by evaluation at 0 and 1
  for ``p = 2``, and ``1 + (disc / p)`` for odd ``p`` (1 when the
  discriminant vanishes), instead of ``x^p mod f`` and a gcd.  The count is
  the same: a new test compares it with the existing path on every monic
  quadratic modulo every prime below 200 and on primes near ``2^30``,
  ``2^62`` and ``2^64``.  Outputs and ``zeta_bf_proof_record`` are identical
  on the 184-row ``grh`` corpus.  Cold ``grh`` transaction Ir:
  ``real_quadratic_d10000000005`` -4.9%, ``real_quadratic_d1000000000009``
  -2.7%, degree-2 rows -3.8% in total; other degrees unchanged (no row more
  than +0.004%).  No timing has been measured.

- The ``grh`` unit-candidate linear solve keeps the LU factors of the unit
  basis modulo its Dixon prime instead of the inverse, and computes each
  Dixon digit by two triangular solves.  The prime is the one FLINT's
  ``fmpz_mat_find_good_prime_and_invert`` picks (the same primes with the
  same nonsingularity test), the digits are the same unique solutions modulo
  that prime, and the solution is unchanged.  Published outputs, with timing
  keys removed, are identical on the 184 ``grh`` corpus rows and on 179
  ``proven`` corpus rows (5 rows did not finish within 120 s on either
  build).  Under callgrind the ``grh`` class/unit computation ran 13.0%
  fewer instructions for ``real_quadratic_d10000000005``, 3.1% fewer for
  ``real_quadratic_d1000000000009`` and 0.47% fewer over the 184 rows; the
  largest increase is 0.40% (``pure_x4_minus_7``).  No timing has been
  measured.

- ``fmpz_smat::HnfContext`` no longer rebuilds its sparse basis copy, its
  sparse HNF rows and its modular rank state each time its HNF is replaced
  (a refining dependent row, or a new relation-module checkpoint).  Each copy
  is built from the stored HNF the first time it is needed; a checkpoint that
  is only read never builds them.  Values are unchanged: instance JSON, with
  timing keys removed, is identical on the 184 ``grh`` and 67 ``proven``
  corpus rows.  Cold callgrind Ir of the ``grh`` class/unit transaction (busy
  machine) drops by 7.5% on ``real_quadratic_d10000000005``, 5.2% on
  ``real_quadratic_d1000000000009`` and 0.74% summed over the ``grh`` corpus;
  no row rises by more than 0.12%.  No timing has been measured.  The
  profiling scope of the modular rank rebuild is now
  ``fmpz_smat.hnf_context.materialize_mod_rank`` (previously
  ``fmpz_smat.hnf_context.replace_hnf.mod_rank``).
- The relation-search norm prefilter computes the norm of an integral
  candidate of a non-equation order from the order's cached Minkowski rows
  in Arb when the field has degree at least 8 and its defining polynomial
  has a coefficient of at least 8 bits.  The norm is the product of the
  candidate's embeddings.  It is accepted only when its enclosure holds a
  single integer, which is then the exact norm.  Any other case uses
  ``Element::norm`` as before: an ambiguous enclosure, a candidate with a
  denominator, an order with no cached rows, or a field below the
  threshold.  The threshold is a measured cost crossover, fixed per order
  before the search.  Norms and prefilter decisions are unchanged.  Outputs
  are identical on the 184-row ``grh`` corpus and on the 179 rows of the
  proven corpus that finish within 30 minutes.  Cold ``grh`` transaction Ir:
  ``cyclotomic_real_q10_c11_deg10`` -6.9%, ``multiquadratic_m23_m31_m47``
  -3.3%, no row more than 0.04% higher.  Wall time has been checked only on
  a busy machine.
- The per-prime root count of the zeta Belabas-Friedman prime loop (the
  Theorem 7 prime sum of the index-one cutoff search, and primes the batched
  pass does not cover) now uses the word-size kernel for defining
  polynomials of degree 3 to 6 as well, below the kernel's prime limit
  ``2^30``, instead of FLINT's ``_nmod_poly_powmod_ui_binexp`` and
  ``_nmod_poly_gcd`` on fixed scratch storage.  Degree 2 keeps its closed
  form and degrees 7 to 20 already used the kernel.  Both compute
  ``deg gcd(f, x^p - x)``, so the counts, the zeta intervals and published
  results are unchanged: the ``grh`` corpus outputs, including the zeta
  Belabas-Friedman proof records (170 rows), are identical on all 184 rows,
  and the ``proven`` corpus outputs on the 178 rows that finish within
  60 s (the other six time out on both builds).  Callgrind instruction counts of the
  class/unit transaction, ``grh`` mode: 4.4% fewer over the 44 degree 4
  and 5 rows, 1.5% fewer over 43 rows of degree 1 to 3 (3.0% fewer over
  the 22 cubic rows), 5.1% fewer over the degree 6 rows and 0.24% fewer
  over the 184-row corpus; ``pure_x6_plus_5`` 11.4% fewer.  No row rises
  by more than 2e-6 of its count (run-to-run callgrind noise).  No timing has been measured.
- The ``grh`` factor-base size probe counts the prime ideals of norm at
  most the bound for a prime that is not yet decomposed, unramified and does
  not divide the index of the order generated by a root of the defining
  polynomial from the residue degrees of the irreducible factors of the
  defining polynomial modulo that prime, instead of decomposing the prime.
  By the Dedekind-Kummer theorem each distinct factor is one prime ideal
  whose residue degree is the factor degree.  The prime is stored
  undecomposed (a placeholder holding its smallest residue degree, the
  existing form for skipped primes) and is decomposed only when a later
  factor-base build or fallback needs a bound of at least ``p^f``.  Ramified
  primes, index divisors and fields whose defining polynomial is not monic
  integral are still decomposed.  Results are unchanged: instance JSON,
  with timing keys removed, is identical on the 184 ``grh`` and 179
  finishing ``proven`` corpus rows.  A failure to decompose a prime that was
  counted this way is no longer reported by the probe; it surfaces at the
  later factor-base build that needs the prime, which falls back as before.  Cold callgrind Ir
  of the ``grh`` class/unit transaction (busy machine) drops by 6.7% over
  the 44 rows of degree 4 and 5, 6.9% over the 43 rows of degree 1 to 3 and
  0.5% over all 184 rows; no row rises by more than 0.03%.  No timing has
  been measured.

- A ``grh`` class/unit computation for a field of degree 4 or more now checks,
  before reading units from the relations' kernel, whether the log vectors of
  that kernel can reach the unit rank.  The check computes in doubles
  ``rank([V | L]) - rank(V)`` for the valuation rows ``V`` and the generators'
  log embeddings ``L``, with the pivot rule of PARI 2.17.3 ``buch2.c``
  ``compute_multiple_of_R_pivot`` (lines 2959-2969); the rank defect of
  ``compute_multiple_of_R`` makes ``Buchall_param`` ask for more relations
  before it reads any unit (lines 2995-3000 and 4095-4111).  Where PARI adds a
  column of the place degrees and asks for rank ``r + 1`` for the unit rank
  ``r``, Silex drops one log coordinate and asks for rank ``r``: the same rank
  in exact arithmetic, though the double elimination differs.  When the rank
  is below the unit rank, the round skips the unit extraction and goes
  straight to the relation extension.  Seeded units, a basis that is not of
  full rank, wide log balls, small basis pivots and every internal failure
  count as not short, and the extraction runs as before.  The guard is Silex's
  own, not from the reference: a round whose extraction was skipped runs that
  extraction late, on the relations at hand, before either relation-search
  stall exit, and publishes as the round would have, and the check does not
  run on the round whose extraction below full rank would stop a small-field
  attempt early as rank-stalled, so a deficit reported wrongly costs one
  relation extension and cannot turn a success into a failure.  Class groups,
  regulators, unit ranks, success and certification are unchanged on the 184
  ``grh`` corpus rows.  Informational output fields change on seven rows:
  ``unit_group.regulator_radius`` on ``simplest_quartic_t1``,
  ``simplest_quartic_t6``, ``simplest_quartic_t10``,
  ``random_d6_h8_s60_proven``, ``septic_x7_minus_x_minus_1_proven`` and
  ``hexadecic_x16_minus_x_minus_1_proven``; and on ``pure_x6_minus_2`` the
  ``regulator_radius`` together with ``class_group.relation_count`` (40 to
  38), ``relation_sources.random_product`` (25 to 23) and
  ``relation_kernel_unit_count`` (25 to 23).  Cold callgrind Ir of the ``grh``
  class/unit transaction (instruction counts, not timing) drops by 5.95% over
  the 44 rows of degree 4 and 5 (geometric mean 4.26%) and is unchanged
  (+0.000%) over the 43 rows of degree 1 to 3, where the check does not run.
  Rows the check never skips pay for the basis generators' logs the extraction
  does not read: ``quartic_disc1208000_grh`` +1.64%,
  ``random_d4_h16_s59_proven`` +1.63% and ``quartic_disc223479_proven`` +1.06%
  Ir; no other row rises by more than 0.86%.  No timing has been measured.

- The ``proven`` saturation proof of high-degree fields no longer forms two
  large objects.  The kernel-row root tests of the leftover of a factored
  element, which cannot lift in degree 10 and higher, now take their answer
  from the residues of the factors where the evaluated test would answer
  "not a power" or fail (the same 40-prime residue scan, run on the factor
  residues), so the product is not evaluated; a product the scan does not
  decide is evaluated as before.  The power of a degree-one prime ideal of an
  equation order is written in closed form, as the HNF of ``a O + (theta - r)
  O`` with ``a`` the prime power and ``r`` the lifted root, when the second
  generator vanishes at the root modulo ``p`` (then ``P^k`` lies in that
  ideal and both have index ``a``); otherwise the second generator is powered modulo ``p^m``, which
  gives the same HNF.
  Results are unchanged: ``cyclotomic_52_phi24`` ``proven`` gives the same
  output as before and dropped from 55.5 s to 17.1 s on a busy machine, a
  measurement that has not been repeated on an idle one.

- The T2 setup of a ``proven`` honesty witness ideal on the double-row route
  forms the LLL input from integers: the ideal HNF times the order's
  Minkowski row midpoints rounded at ``2^(s + 64)`` (kept once per order,
  precision and rounding scale ``s``), divided by ``2^64`` and rounded to
  the nearest integer, instead of rounding the midpoints of Arb rows from
  ``arb_dot_fmpz``.  The order-row midpoints in double are kept in the same
  cache rather than recomputed per witness, and the Arb rows of the ideal are
  built only when the setup falls back to the Arb route, whose Gram and
  bounds use them as before.  The two roundings agree up to the errors of
  the two approximations of the same exact sum: an entry can differ only
  within ``|b|_1 2^-65`` (``b`` the HNF row) plus the ``arb_dot_fmpz``
  midpoint error of a rounding boundary.  They agreed on every LLL input of
  the five rows below and of the test suite.  On the 185-row class and unit
  corpus in ``proven`` mode, the 179 rows that finish within 180 s on both
  builds give the same output as before: success and failure, certification
  labels, class groups, unit rank, published flag, regulator midpoints and
  radii, and unit generators are identical, as are the honesty witness
  counts and every other profile count apart from the embedding-row labels.
  Six cyclotomic rows (``cyclotomic_37_phi36``, ``cyclotomic_41_phi40``,
  ``cyclotomic_51_phi32``, ``cyclotomic_64_phi32``,
  ``cyclotomic_real_136_deg32`` and ``cyclotomic_real_163_deg81``) time out
  at 180 s on both builds and were not compared.  Warm callgrind Ir per
  repeat of the ``proven``
  transaction (instruction counts, not timing): ``random_d9_h4_s8_proven``
  1107.6M to 1004.1M (-9.34%), ``random_d5_h16_s43_proven`` 145.1M to
  136.8M (-5.73%), ``random_d4_h16_s54_proven`` -2.20%,
  ``cubic_disc1080004_proven`` -1.73% and ``quartic_disc1412343_proven``
  -1.41%.  No timing has been measured.

- In cubic fields whose class-group zeta term finds the residue degrees of an
  odd prime ``p`` through the monic defining polynomial, ``p`` dividing
  neither the order discriminant nor the equation-order index, and the
  discriminant ``d`` of the order a non-square modulo ``p``
  (Jacobi symbol ``(d/p) = -1``), the residue degrees ``{1, 2}`` now come
  from Stickelberger's theorem instead of ``x^p mod f``: for ``f`` monic and
  squarefree modulo ``p``, the number ``r`` of irreducible factors satisfies
  ``(disc(f)/p) = (-1)^(3 - r)`` (R. G. Swan, Pacific J. Math. 12 (1962),
  Theorem 1), so ``r = 2``, and the only splitting of 3 into two parts is
  ``1 + 2``.  Primes with ``(d/p) = 1``, ``p = 2`` and the primes dividing
  the discriminant or the index keep the root count; a cyclic cubic, whose
  discriminant is a square, skips the Jacobi symbol.  The degrees are the
  ones the root count gives, so ``proven`` and ``grh`` outputs are unchanged:
  the corpus comparison covers 164 runs, and the unit test compares the
  route with the reference at every prime below 20000 on nine S3 and three
  cyclic cubic fields.  Callgrind warm-repeat instruction counts per
  transaction, ``proven`` mode: ``pure_x3_minus_7`` 7.14% fewer (7.174e6 to
  6.662e6), ``pure_x3_minus_10`` 5.79% fewer, ``cubic_x3_minus_2_proven``
  5.56% fewer, ``random_d3_h16_s48_proven`` 4.14% fewer,
  ``cubic_disc2213_proven`` 4.06% fewer, ``cubic_disc23_analytic_grh``
  3.71% fewer, ``random_cubic_proven`` 3.67% fewer and
  ``cubic_disc1080004_proven`` 3.19% fewer; controls ``simplest_cubic_a1``,
  ``a8``, ``a10`` and ``a12`` (cyclic) and ``real_quadratic_d100000005``
  change by 0.01% or less.  No timing has been measured.

- The cubic primes that keep the root count, those of cyclic cubics and
  those with ``(d/p) = 1`` of the other cubics, now count the roots of the
  defining polynomial modulo ``p`` below ``2^30`` with the word-size
  ``x^p mod f`` kernel the zeta sums already use for linear-factor counts,
  instead of FLINT's ``nmod_poly`` powering and gcd; both compute
  ``deg gcd(f, x^p - x)``, and primes at or above ``2^30`` keep FLINT.
  Performance only: the residue degrees on every call and all non-timing
  ``proven`` outputs are identical on the 22 proven cubic rows.  Callgrind
  warm-repeat instruction counts per transaction, ``proven`` mode:
  ``simplest_cubic_a8`` 9.79% fewer, ``a10`` 9.29% fewer, ``a1`` 7.43%
  fewer and ``a12`` 3.92% fewer (12.12e6 to 11.65e6).  No timing has been
  measured.

- The class-group and unit transaction of the field ``Q`` (degree 1) now
  publishes the known result without the relation search, unit search or
  certification: class number 1 with no invariants, rank 0, regulator 1,
  torsion order 2 with generator ``-1`` and no fundamental units, as the
  reference ``Buchall_deg1`` returns.  The factor base is still the prime
  base up to the requested bound, built and recorded as before, with the
  principal relation ``(p) = p`` for each of its primes, so
  ``ideal_class_coordinates`` and ``compute_sunit_groups`` answer on it as
  before.  The shortcut is taken only for a request with a positive
  precision, unlimited candidate and relation budgets, valid saturation
  options, a factor-base bound from 2 to 16384 and a monic integral
  defining polynomial; any other request (for example ``2x + 1``,
  ``3x - 7`` or ``2x``, whose factor-base build fails) runs the previous
  route and fails as before.  Class number, invariants, rank, regulator,
  torsion, labels, component receipts, the factor base, its build and
  generation bounds and records, relation count and rank, the diagnostics
  context of both results, and the success or failure of ideal class
  coordinates and of S-units for S = {2}, {3} and {2, 3} are unchanged in
  ``proven`` and ``grh`` mode at bounds 2, 3 and 30.  Changed: the
  relations are recorded with source ``supplied`` instead of ``search``
  (``relation_source_count`` 1, 2 and 10 at bounds 2, 3 and 30 move
  between the two), ``skipped_dependent_relation_count`` is 0 (was 1 at
  bound 3 and 9 at bound 30), and each relation generator is the prime
  ``p`` itself, where the search found ``p`` or ``-p`` depending on the
  bound (for example ``-2, -3`` at bound 3), so the S-unit generators
  for S = {2} or {3} can differ from before by the sign ``-1``.  Callgrind
  warm-repeat instructions per transaction on ``degree_one_proven``:
  bound 2, 132.0K to 90.8K (``grh``) and 123.6K to 90.8K (``proven``);
  bound 30, 993.5K to 669.3K (``grh``) and 984.7K to 669.3K (``proven``).
  No timing has been measured.

- The degree-one shortcut for ``Q`` now builds the prime base and the
  relation presentation directly, instead of building the base through
  ``FactorBase::build`` and appending each principal relation ``(p) = p``
  through the general relation path.  The published results are unchanged:
  the base has the same primes, ideals and blocks as ``FactorBase::build``
  (a test compares them at bounds 2 and 30), and a probe of every published
  field (class number, invariants, rank, regulator, torsion, labels, proof
  records, base primes and norms, relation generators, sources and counts,
  ideal class coordinates, S-units for S = {2}, {3} and {2, 3}, diagnostics
  pointers and failures of the non-monic requests) is identical to the
  previous route at bounds 2, 3 and 30 in ``grh`` and ``proven`` mode.
  Warm per-repeat callgrind instructions per transaction fall from 97.9K to
  43.8K at bound 2 and from 724K to 322K at bound 30 (both ``grh`` and
  ``proven``).  The shortcut now also publishes its identity presentation
  and relation base directly, and the row-module Hermite normal form cache
  on the shortcut is refreshed on demand; published results are unchanged.
  Warm callgrind instructions per transaction for ``Q`` then fall further,
  at bound 2 from 43,835 to 33,586 (``grh``) and from 43,793 to 33,582
  (``proven``), and at bound 30 from 320,933 to 222,809 (``grh``) and from
  320,926 to 222,802 (``proven``).  Instruction counts only; no wall time
  has been measured.

- The unit search on cyclic (Galois) cubic fields, meaning a monic integral
  defining polynomial of square discriminant, now also applies the field
  automorphism to each accepted unit and offers the image to the unit
  lattice.  The images are offered wherever the class-relation unit step
  accepts a unit, whatever the certification mode: in ``grh`` runs and in
  ``proven`` runs that reach that step.  The automorphism is built from the
  stored embedding roots and used only after exact checks; if any check fails,
  the search runs as before.  The lattice reaches full rank sooner and later
  rounds are skipped.  Units may come out as different but equally valid
  generators.  Class groups, regulators and every certification status are
  unchanged on the tested rows (simplest cubics ``a1``, ``a2``, ``a4``,
  ``a8``, ``a12`` and further cyclic cubics); the regulator enclosure radius
  and the relation counts may differ.  Fields that are not cyclic cubics are
  unaffected (byte-identical output on the non-Galois cubic and quartic
  controls).  Against baseline commit ``15e41d4e``, warm callgrind ``Ir`` of
  the whole class and unit transaction, measured in ``grh`` mode, falls by
  about 40% on ``a1``, 37% on ``a8`` and 52% on ``a12``.  ``Ir`` only; no
  wall-time claim.  See :doc:`../reference/algorithms_and_sources`.

Fixed
-----

- ``Order::p_radical`` and ``Order::maximal_order`` now succeed on the equation
  order of a defining polynomial that is not monic integral (for example
  ``2x^2 - 6``, whose root ``sqrt(3)`` is integral), where they used to
  return ``false`` whenever the square of a prime divided the discriminant.
  Such orders now use the Frobenius-kernel p-radical of orders with an explicit
  basis; monic integral equation orders are unchanged.

- Silex's own integer polynomial products no longer return a wrong
  coefficient with FLINT 3.6.0, whose ``fmpz_poly_mul`` and ``fmpz_poly_sqr``
  can misread the sign of a coefficient for rare near-maximal inputs (for
  example two length-8 polynomials with coefficients ``-(2^286 - 1)`` and
  ``2^286 - 1``; fixed upstream in FLINT commit 7ad753d51, not yet released).
  The order multiplication table, the p-maximality test of monic equation
  orders, and ``Element::norm`` in fields ``x^n + c`` with ``n`` even check
  each product coefficient against the bound ``b1 + b2 + clog2(len)`` bits,
  which every correct coefficient meets, and recompute with FLINT's classical
  product when a coefficient exceeds it.  Results are unchanged wherever
  FLINT's product was correct.  Products computed inside FLINT, for example by
  ``nf_elem_mul`` and the integer polynomial resultant and factorization
  routines, are not covered.

- A ``proven`` class/unit computation of a real quadratic field whose
  initial factor base has no prime ideal eligible for the sub-factor base
  (every rational prime up to the bound ramified or inert, as for
  ``x^2 - 3``, ``x^2 - 195`` and ``x^2 - 255``) no longer fails with
  ``class_unit_computation_failed``.  The relation search now enlarges the
  factor base and starts again, as PARI 2.17.3 ``bnfinit`` does, and the
  computation publishes the ``proven`` class group and units (``[2, 2]`` for
  ``x^2 - 255``).  Labels and failure reasons are unchanged.  See
  :doc:`../reference/algorithms_and_sources`.

- A ``proven`` class/unit computation of the real cyclic quartic
  ``x^4 - x^3 - 4x^2 + 4x + 1``, whose initial factor base has no prime ideal
  eligible for the sub-factor base, no longer fails with
  ``class_unit_computation_failed``.  The class/unit relation prepass of
  degree 3 and higher now enlarges the factor base and starts again in this
  case, and before its first finish check it keeps alternating small-norm and
  random relation passes until the rank and unit deficits are met, as PARI
  2.17.3 ``bnfinit`` does, instead of stopping after one pass.  The
  computation publishes the ``proven`` trivial class group and the PARI/GP
  regulator.  Labels and failure reasons are unchanged.  See
  :doc:`../reference/algorithms_and_sources`.

- Reducing relation-kernel unit candidates modulo the current unit group no
  longer fails when a scaled exponent of a stored generator overflows a
  machine word.  The reduced value is formed with arbitrary-size exponents
  and stored when its merged exponents fit; when they do not, the candidates
  keep their own factorizations (the same units, unreduced) instead of
  failing.
  Some ``grh`` runs on large cyclotomic real fields, for example
  ``cyclotomic_real_136_deg32`` under an alternative internal random
  sequence, previously ended in ``class_unit_computation_failed`` this way;
  they now publish the correct class group and regulator.  Published
  ``grh`` class/unit corpus output is unchanged.

- The ``proven`` analytic finish and the unit witness extraction no longer
  take their unit rows from the zero-row part of the finish workspace's HNF
  transform, an exact but unreduced kernel basis whose entries can have tens
  of thousands of bits.  They use the same reduced kernel bases as the path
  without a workspace, so ``multiquadratic_m23_m31_m47`` (previously
  ``class_unit_computation_failed`` in about one second) now certifies
  ``proven`` with class group ``[3, 15, 30]`` and the regulator that ``grh``
  and PARI give.  No unit generator changed on any corpus row (the unit hashes
  are identical), but the generators are not shown to be independent of the
  route, since the witness rows are another basis of the same kernel
  lattice (see "Class groups and order units" in
  :doc:`../reference/algorithms_and_sources`).
  On the proven class/unit corpus, 72 distinct rows change: 30 change both the
  radius of the published regulator ball and the number of local primes the
  unit and saturation proofs try on some prime, 21 change only the radius,
  and 21 change only the local primes.  The rows are mostly the cyclotomic
  and real cyclotomic fields (``cyclotomic_*_phi*``,
  ``cyclotomic_real_*_deg*``), with the ``pure_x*``, ``simplest_cubic_*``,
  ``simplest_quartic_*``, ``lmfdb_*`` (radius only except
  ``lmfdb_6_6_46411625_1``), ``random_d*_h*_s*_proven`` and
  ``x<n>_minus_x_minus_1_proven`` (``hexadecic``, ``septendecic``,
  ``nonadecic``, ``tridecic``, ``undecic``) families and
  ``cubic_seeded_h4_proven``, ``quartic_x4_plus_1_proven``.  The DUMP hashes
  of relation rows, relation generators, invariant generator matrix and
  units, every class group, label, certification status and regulator value
  are unchanged.

- ``ClassGroupContext::saturate_relations_bounded_with_units`` no longer
  weakens the proof metadata of a context already certified ``proven``.
  A pass that appends no relation cannot clear a prime of ``h_cand > 1``, and
  such a pass rewrote every ``ell``-record and
  ``relation_saturation_status()`` to ``unavailable`` while the label stayed
  ``proven``.  Such a pass now keeps the saturation status and records (it
  still records proven units), and a failed pass that appended no relation
  leaves every certification field as it found it.  Its ``changed`` and
  ``saturated`` outputs, the relations it appends, every pass with
  ``h_cand = 1``, and every successful pass on a context that is not
  ``proven`` are unchanged.

- A ``grh`` class/unit computation whose relation-search factor base exceeds
  the size limit of ``2^14`` generators now fails with ``failure_reason``
  ``factor_base_size_limit_exceeded``, as documented, instead of
  ``class_unit_computation_failed``.  The relation search of fields of degree
  at least 2 built its base on a context without the run's transaction, so
  the refusal was not recorded (for example ``x^2 - (10^140 + 1399)``, whose
  GRH base has more than ``2^14`` generators).  The same inputs fail as before; results,
  labels and successful runs are unchanged.

- ``FactorBase::index`` and ``FactorBase::contains`` compare prime ideals as
  ideals.  A prime equal to a base prime but recorded with other residue data
  (another residue polynomial or variable convention, or none) was reported
  absent; it is now found at the base prime's index.  Factor-base builds
  refuse to list a prime ideal twice, which the block-completeness checks of
  factorization over a base assume; no builder produced a repeat.
  Test-suite outputs are unchanged.

- The class-relation saturation proof with proven units size-reduces the
  relation coefficients of each invariant-generator ``beta`` row against an
  LLL-reduced basis of the relation kernel before forming its compact
  witness.  The
  presentation's coefficients can exceed the reduced size by orders of
  magnitude: in
  ``t-silex-class-unit-matrix`` the largest raw coefficients are 414 bits
  and the reduced ones 12 bits or fewer (measured at commit 49dfe1d on a
  busy machine).  The reduced row differs from the original by a relation-kernel unit, so the ``ell``-th
  power rank modulo ``ell`` is unchanged.
  Published class groups, units and labels are unchanged on the test
  manifest.  See "Class groups and order units" in
  :doc:`../reference/algorithms_and_sources`.

- Proven mode no longer fails in the finite-ideal T2 enumeration on fields
  such as the real cyclotomic field of conductor 11 and degree 10, where the
  ideal-lattice reduction ran on embeddings rounded too coarsely and every
  precision retry repeated the same input.  The reduction now repeats from a
  finer rounding scale when its result fails a Gram-Schmidt check or Hecke's
  ideal-LLL acceptance bounds.  The lattice and the bound rule are unchanged;
  the bound value and the enumeration order follow the new reduced basis.  On
  rows whose ideal bases are now reduced better, the published
  ``regulator_radius`` can change (still a valid enclosure; the regulator,
  units, class group and labels are the same).

- The class-relation saturation candidate search no longer uses an auxiliary
  prime ``q`` that divides ``lc(F) * disc(F)`` when the defining polynomial is
  not monic with integer coefficients (``F`` is its integer numerator, which
  keeps the content).  A root of the polynomial modulo such a ``q`` need not give a
  degree-one prime, and its ``ell``-th-power character could rule out a true
  ``ell``-th power.  Skipping the prime only leaves the candidate space
  larger.  Monic integral polynomials, including every field in the test
  manifests, are unaffected.  The search also no longer fails (closed) when
  the polynomial has non-integral coefficients: it reads the degree-one
  primes from the roots of ``F``, of which ``theta`` is a root, under the same
  rejection rule, and uses the same rows as the integral presentation for each
  auxiliary prime not dividing ``content(F) * lc(F) * disc(F)``.

- A ``grh`` class/unit computation now improves its candidate units when the
  a priori unit index bound ``R / R_low`` does not fit in a machine word, as
  for ``Q(zeta_41)`` (degree 40).  Such a computation previously never
  adjoined a dependent unit and kept extending relations; the grh run of
  ``Q(zeta_41)`` did not finish and now succeeds with class group
  ``[11, 11]`` and unit rank 19, agreeing with PARI.  The search then uses
  the GRH-conditional class/unit index bound that validation computes.
  ``proven`` requests, and ``grh`` computations whose a priori bound fits,
  are unchanged.  See
  "Class groups and order units" in
  :doc:`../reference/algorithms_and_sources`.

- A class/unit computation no longer exhausts memory while extracting units
  from the relation kernel when the raw kernel coefficients do not fit in a
  machine word, as for ``x^2 + 2x - 104002`` and ``x^2 - x - 25000000``, which
  now finish ``proven`` with ``h = 1`` and ``h = 720``.  Unit candidates now
  come from an LLL-reduced basis of the relation kernel, as in Hecke's
  ``find_candidates``; the reduced basis spans the same kernel lattice.  An
  intermediate unit-group candidate may differ from before, and is often
  closer to a fundamental system; no published unit basis changed on the
  test or benchmark corpora.  In the unit-extraction power routine, a power of
  a factored element with an exponent outside a machine word now fails
  instead of being expanded unless the base is a root of unity, which is
  raised to the exponent modulo the order of the roots of unity; the
  separate copy used by the relation-HNF witness still expands such powers.
  The setters ``OrderUnitGroup::set_relation_kernel_units*`` may return
  different generators and stronger (sound) labels than before: in
  Q(sqrt 2), ``set_relation_kernel_units_index_bounded`` now publishes
  ``proven`` where it published ``unknown``.

- The unit computation no longer fails with a class-unit computation error
  when the unit-basis transform needs exponents that do not fit in a machine
  word, as in the grh run of the real cyclotomic field of conductor 136
  (degree 32).  The transform now uses exponents of any size, and
  ``OrderUnitGroup::free_generator`` returns an equal unit rebuilt in
  word-size form, a documented deviation from Hecke.

- ``decompose_prime`` on a maximal order no longer fails at a prime ``p``
  dividing the index when ``p`` raised to the number of primes above ``p``
  exceeds 4096, as for ``p = 47`` in the sextic field of LMFDB 6.6.46411625.1
  (six primes) or ``p = 11`` in ``Q(sqrt(-3), sqrt(-5), sqrt(-7))`` (four
  primes).  When the bounded enumerations and the monogenic-generator route
  both fail, it now splits the residue algebra recursively, as PARI's
  ``idealprimedec`` does; decompositions that succeeded before are
  unchanged, prime order included.  The ``grh``
  class/unit computations of seven corpus fields that failed when choosing
  the factor-base bound now succeed with the expected class numbers and unit
  ranks.  See "Local algebra and relations" in
  :doc:`../reference/algorithms_and_sources`.

- A ``proven`` class/unit computation no longer fails when an inert rational
  prime lies below the proven generation requirement.  Such a prime has a
  single prime ideal ``pO_K``, which is principal; the generation proof now
  treats it as covered, as it already did for the last unramified prime
  ideal of a fully listed decomposition, instead of requiring it in a
  relation-completion base that omits inert primes.  The simplest cubic fields
  ``x^3 - a x^2 - (a + 3) x - 1`` for ``a = 6, 8, 10`` now succeed with
  ``proven`` class numbers 3, 1, 1 and unit rank 2, matching PARI.  A totally
  ramified prime with one prime ideal is still checked.  See "Class groups
  and order units" in :doc:`../reference/algorithms_and_sources`.

- A ``proven`` class/unit computation no longer fails closed when its
  relation-saturation proof at a prime ``ell`` needs an auxiliary prime
  ``q = 1 mod ell`` above 1000.  The proof now scans ``q`` with no fixed
  bound until it reaches full rank, as PARI's ``bnfcertify`` does, and checks
  every ``q`` it uses as before.  Only the caller's time or memory limit stops
  a longer scan, and a stopped request publishes no result.  For example,
  ``Q(sqrt(1575029))`` now succeeds with ``proven`` class group ``Z/89`` and
  the regulator PARI reports; it needs ``q = 2671``.  Results that succeeded
  before are unchanged.  See "Class groups and order units" in
  :doc:`../reference/algorithms_and_sources`.

- Class/unit computations no longer fail in relation search when the order's
  Minkowski embedding has large entries, as for the power bases of the real
  cyclotomic fields of conductor 37 and 41 (degree 18 and 20), which now
  succeed with ``grh``.  The ideal-lattice reduction raised its working
  precision without ever meeting its rounding check; it now raises the
  embedding precision by the measured shortfall.  Computations whose
  reductions passed that check are unchanged.  See "Class groups and order
  units" in :doc:`../reference/algorithms_and_sources`.

- ``FiniteAbelianGroup`` invariant generators now stay stable across witness
  requests.  A signed diagonal relation matrix such as ``diag(-2, 3)``
  previously could yield generators that changed between calls.

- A class group is promoted to ``proven`` only when its verified
  factor-base generation check covers the required generation bound
  (``factor_base_generation_checked_bound()`` at least
  ``factor_base_generation_bound()``).  Previously a public
  ``check_factor_base_generation_bound`` call at a smaller bound, such as 1,
  could stand in for the full check and let a ``proven`` real-quadratic
  analytic record promote the class group through
  ``try_certify_with_units``.  Routes that run the full check themselves,
  such as the relation-saturation proof, are unchanged.

- ``try_certify_quadratic`` on a real quadratic field with class number one
  no longer sets ``unit_proof_status()`` and ``regulator_proof_status()`` to
  ``verified``.  That route proves ``h = 1`` from factor-base generation and
  the candidate class number alone and never proves a unit group, so both
  statuses now keep their previous value (``not_checked`` on a fresh
  context).  The class group is still ``proven``.

- A ``proven`` class/unit result certified by the unconditional analytic
  index-one test (degree one or the quadratic ``L(1, chi)`` value, through
  ``try_certify_with_units``, including its promotion from an
  unconditional check stored earlier by another route,
  ``try_certify_class_unit_with_zeta``, or, in degree one, where
  ``hR = 1`` exactly, ``try_certify_class_unit_with_zeta_bf``) now
  reports ``relation_saturation_status()`` as ``verified``, as documented:
  index one with verified generation means the relations are saturated at
  every prime.  It was ``not_checked`` on that route, for example on a real
  quadratic field with class number greater than one such as
  ``x^2 - 12905``, and on an imaginary quadratic field certified through
  ``try_certify_with_units``.  These routes clear the per-prime records
  unless verified records already cover every prime dividing the candidate
  class number, in which case they are kept; this includes the internal
  fallback that ``try_certify_with_units`` runs when the direct index-one
  check fails.  Labels are unchanged.  The internal Belabas-Friedman audit
  route that class/unit validation uses when ``zeta_bf_max_cutoff`` is nonzero
  follows the same rule in degree one.  Validation only takes that route for
  orders of degree greater than two, so computations through it see no change
  from this entry.

- ``try_certify_class_unit_with_zeta_bf`` (and the ``--zeta-bf-audit`` option
  of the class/unit instance tool) no longer fails on an imaginary quadratic
  field with class number greater than one that the exact
  imaginary-quadratic route proved, such as ``x^2 + 5``.  That route now
  stores a verified relation-saturation record for every prime dividing the
  exact class number, so ``relation_saturation_record_count()`` is now
  positive for such fields (one record for each distinct prime of ``h``; it
  was zero), and the GRH-conditional audit keeps ``proven`` by promoting from
  those records.  Fields with class number one are unchanged.  See "Class
  groups and order units" in :doc:`../reference/algorithms_and_sources`.

- A ``grh`` paired class/unit transaction of positive unit rank whose
  GRH-sized factor base does not reach the Minkowski-type bound (for example
  ``x^3 + x + 200`` or ``x^2 - 100003``) now fails closed once the factor
  base and its initial relations are built.  It previously kept extending
  relations, which could never lead to acceptance, and did not finish in
  practice.  Which requests succeed is unchanged.

- ``roots_of_unity`` and ``root_of_unity_order`` no longer return a
  wrong ``w``.  ``Q(zeta_9)`` previously gave ``w = 6``, where the true value
  is 18, which made ``zeta_class_regulator_product`` three times too small.
  The search now builds prime-power roots of unity up to the good-prime bound
  and returns ``w`` only when it certifies a root of unity of exactly that
  order.  In every other case it fails.  Cyclotomic fields defined by
  (translates of) cyclotomic polynomials, such as ``Q(zeta_7)``, which
  previously failed, are now supported.  See "Roots of unity" in
  :doc:`../reference/algorithms_and_sources`.

- ``roots_of_unity``, ``root_of_unity_order`` and
  ``root_of_unity_generator`` now find ``w`` in cases that previously failed
  closed.  These include ``zeta_p`` for ``p >= 5`` when the defining
  polynomial is not a cyclotomic translate, such as ``Q(zeta_5)`` given by
  ``x^4 + 3x^3 + 9x^2 + 7x + 11``.  They also include 2- and 3-power roots
  of unity in fields of degree 10 or more, and defining polynomials that are
  not monic and integral.  A primitive ``p^e``-th root of unity that the
  exact square and cube roots cannot supply is now found by Hensel lifting a
  root of ``Phi_(p^e)`` from a good prime, following Hecke.  A non-monic
  field is searched in a monic integral model.  ``w`` is still returned only
  when a root of unity of exactly the proven bound's order is certified.

- ``roots_of_unity``, ``root_of_unity_order`` and
  ``root_of_unity_generator`` fail closed less often.  The good-prime bound
  search no longer stops while the Euler phi of its gcd does not divide the
  field degree, as in Hecke, since such a gcd cannot be ``w``.  For example,
  a presentation of ``Q(zeta_40)`` whose bound previously stalled at 120 now
  gives ``w = 40``.  ``w`` is still returned only when a root of unity of
  exactly the proven bound's order is certified.

- ``Element::is_power`` and ``Element::is_square`` now find non-integral roots
  that were previously reported as unsupported, for example
  ``((3 + 4i) / 5)^3`` in ``Q(i)``.  A non-integral input is rescaled by its
  power-basis denominator before the root is lifted, and the root is scaled
  back and verified exactly.  Answers for algebraic integers are unchanged.
  See "Element powers and roots" in :doc:`../reference/algorithms_and_sources`.
- ``OrderUnitGroup::class_regulator_index_bound`` now returns ``false`` when
  the upper endpoint of ``h_cand R_cand / hR`` is below one, instead of
  reporting an index of one.  No positive integer index is consistent with
  such an analytic value.  See :doc:`../reference/class_units_compact`.
- Unit saturation proofs now enlarge a unit that is an ``ell``-th power only
  up to torsion, such as ``-(3 + 2 sqrt2) = -(1 + sqrt2)^2`` at ``ell = 2``
  in ``Q(sqrt2)``.  Such cases previously failed closed.  Candidate roots now
  include the torsion generator, and verification still requires an empty
  torsion-extended kernel.
- ``saturate_local_once``, ``saturate_bounded``, ``saturate_index_bounded``,
  ``saturate_index_bounded_adaptive``, and
  ``set_relation_kernel_units_index_bounded_saturated`` now also find a unit
  that is an ``ell``-th power only up to torsion, such as ``-(3 + 2 sqrt2)``
  at ``ell = 2``, when ``ell`` divides the torsion order ``w``.  They test
  the torsion-extended candidates described under "Changed".  A ``proven``
  unit computation from a class-group context passes through
  ``set_relation_kernel_units_index_bounded_saturated`` before
  ``prove_index_bound``, so that step now considers torsion too and can hand
  the proof a different generator; ``prove_index_bound`` itself is
  unchanged, and ``ell`` is still verified only when the torsion-extended
  kernel is empty.  See "Class groups and order units" in
  :doc:`../reference/algorithms_and_sources`.
- ``zeta_residue_bf_audit`` and ``zeta_class_regulator_product_bf_audit`` now
  leave every output unchanged when they fail.  Every BF audit API now writes
  the value last, so a call that passes the same ``Arb`` for the value and the
  error bound receives the value.  A
  ``max_cutoff`` near ``UWORD_MAX`` is now accepted, where it previously
  wrapped and made every call fail.  See :doc:`../reference/factored_zeta`.
