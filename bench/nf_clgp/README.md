# nf_clgp benchmarks

This directory contains native class-group and paired class/unit benchmark
rows. The main target uses the public C++ API; explicitly named internal
targets may include implementation headers to isolate a source-backed
checkpoint without exposing it as stable API.

The `b-silex-nf_clgp` target includes:

- deterministic cubic, quartic, quintic, and bounded sextic candidate rows;
- scaled factor-base variants for selected fields;
- degree-one and real/imaginary quadratic paired class/unit rows;
- a separate GRH-conditional population of `BM_class_unit_0_1_0_*_grh` rows;
- deterministic random-sweep, random-matrix, and boundary workloads; and
- public counters for success, factor-base size, relation counts and rank,
  relation sources, kernel witnesses, class order, and proof metadata.

## GRH-conditional rows

The `BM_class_unit_0_1_0_*_grh` rows call
`OrderUnitGroup::compute_with_class_group` with `CertificationMode::grh`.
Each one is paired by name stem with the `_proven` row on the same field (for
example `BM_class_unit_0_1_0_cubic_disc23_grh` and
`BM_class_unit_0_1_0_cubic_disc23_proven`) and uses the same options and
exact expectation, so a pair differs only in the requested certification.
The `conditional` counter is 1 on every grh row and absent on proven rows.

A grh row fails unless both published objects carry exactly the `grh` label:
a conditional result is never `unknown` and never `proven`, and a grh row is
not proven evidence. `test/test_class_unit_google_benchmark.py` validates the
two populations separately and checks that each grh row has its paired proven
row with the same class order.

In grh mode factor-base generation may be GRH-conditional, so the grh
population includes fields whose generation is verified only below the
Minkowski-type bound, such as `x^3 + x + 200`
(`BM_class_unit_0_1_0_cubic_disc1080004_grh`) and `x^2 - 100003`
(`BM_class_unit_0_1_0_real_quadratic_100003_grh`). Their proven partners
must still verify relation saturation.

Private diagnostic counters must remain in separately named internal targets.
They must use existing internal boundaries, publish no production result, and
remain outside the stable API and default CTest suite.

The internal `b-silex-nf_clgp_factor_base_honesty` target compares exact
witness predicates on frozen quartic and quintic batches (672 and 3937
candidates). `BM_honesty_selected_*` measures the selected predicate, including
its fallback. Every timed candidate must match its frozen classification,
not merely the final match count. The `--dump-witness-fixtures` development
mode emits source-neutral JSON lines containing polynomial coefficients,
factor-base and required-prime lattices in the polynomial power basis, and
each candidate's expected classification for an independent exact oracle.

The `b-silex-nf_clgp_sunit` target holds the `BM_sunit_*` rows: an in-process
quick comparison for S-unit changes. Each row times only
`compute_sunit_groups`; the proven class group, ordinary units and prime
selection are built in untimed setup, and one untimed run checks the S-class
order and ranks against `test/data/sunit_fields.json`. The rows cover the
manifest fields that select all primes above a rational prime and run well
under a second. Single-prime-ideal witness rows stay with
`tools/bench/run-sunit-instance.py`.

## Reproduce a field

Run an exact failing or slow field with a process timeout before promoting it
to a benchmark:

```sh
python tools/bench/run-class-unit-instance.py \
  --field-id cubic_disc81_proven \
  --timeout 60 \
  --build-dir build/profile-release
```

Use the fast manifest gate for rows marked `must_pass_fast`:

```sh
python tools/bench/run-class-unit-priority-gate.py \
  --build-dir build/profile-release
```

For a bounded backtrace of a stuck process:

```sh
python tools/bench/gdb-class-unit-timeout.py \
  --field-id cubic_disc81_proven \
  --build-dir build/profile-release \
  --timeout 60
```

Promote a field to normal tests when it must pass inside the one-minute test
ceiling. Promote it to this benchmark only when it is stable performance
coverage rather than a transient investigation target.

## Noninstalled adapter

The honesty witness target includes `BM_honesty_scalar_selected_*` and
`BM_honesty_search_selected_*` rows. They respectively time the frozen scalar
prefix and the mixed scalar/enumerated batch through the search representation
boundary. The existing `BM_honesty_selected_*` rows retain the general
order-element path as a control. Setup checks each scalar against the exact
scalar kernel and reference classifications; positive and failure cases are
covered by the native factor-base honesty test.

`BM_honesty_lattice_*` times a batch of `Lat::lll_reduce` calls on all searched
prime ideals from the same quartic/quintic fixtures. Field construction,
decomposition, input preparation, witness validation, and reference checks
are outside timing. Each reduced basis must equal the same-build reference
with a zero transformation argument, an identity-initialized transformation,
and no transformation argument. Setup also checks the unimodular row identity,
canonical HNF, and reducedness independently. The `lattices` counter records
the number of reductions per batch; these are not per-lattice timing rows.

The `silex-class-unit-instance` executable is a source-tree development tool.
It is built when tests are enabled or
`SILEX_BUILD_BENCHMARK_ADAPTERS=ON`, and is not part of the installed package.
Its JSON output records the requested and published certification labels,
proof metadata, failure stage, publication state, component timings, and
transaction-phase timings.

Optional `--repeat-until-ms N` (off by default; output is unchanged without
it) adds a `warm_repeat` object for small rows whose single-call time is near
clock resolution. After the normal first call, the tool repeats the
class/unit transaction at least 3 times and until at least N ms of transaction
time have accumulated. Every repeat rebuilds the number field, equation and
maximal orders, compute options, class group context and unit group from the
polynomial, and empties the library's thread-local memos (Hensel data,
roots of unity) first; only the transaction is timed. The untimed
preparation of each repeat also builds the rebuilt maximal order's embedding
roots and Minkowski rows at the precision the transaction first requests them
(the starting precision of the small-LLL relation search), which the order
keeps; this matches a prebuilt reference number field, which already holds
its embedding roots and embedding matrix when the class group call is timed.
The transaction reuses those rows and raises the precision itself when it
needs more. The cold first call has no such preparation and still builds them
inside its own call. `warm_repeat` records
`first_class_unit_ms` (the cold first call, also in `component_timing_ms`),
`repeat_count`, `repeat_total_ms`, `repeat_mean_class_unit_ms`,
`repeat_mean_preparation_ms` (which includes those rows) and
`repeat_all_succeeded`. It cannot be combined
with `--marked-protocol` or `--compute-sunit`. A failing repeat stops the loop
after it is counted, so `repeat_total_ms` and `repeat_mean_class_unit_ms`
include the failed iteration and `repeat_all_succeeded` is false; it is also
false when the first call fails and no repeat runs. The existing timing fields
still describe the first call only.

Only compact, source-neutral correctness and certification fixtures belong in
`test/data/class_unit_fields.json`. External-engine corpora and campaign
configuration do not belong in this repository.

Validation uses focused CTest fixtures, the priority gate, and task-local
Google Benchmark JSON. Historical run narratives and raw campaign artifacts
are not part of the public source tree.
