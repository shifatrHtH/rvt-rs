# Shared cylinder trim following #2248

This research branch is based on `9dbe86ed298e63bdb4f9e82da1552bed3f9545da`.
The optional reader policy reconstructs a carrier only when every source edge
has reciprocal incidence, its prepared stations lie on both incident charts,
and the complete triangulated carrier is closed and consistently oriented.
The disabled arm is the normal shared-boundary policy at the pinned head.

Download Autodesk's public Revit 2026 Basic MEP sample separately. The replay
checks the sample SHA-256 against the exact save used for the 17 public IDs.

```sh
cargo build --locked --profile ci --features local-shared-trim-trial --example local_trim_ledger
python3 research-tools/2248-shared-trim/replay.py target/ci/examples/local_trim_ledger /path/to/public-sample.rvt /path/to/replay-output
```

The replay requires Python 3.11 or later and uses the standard library. Use the
`.exe` probe filename on Windows. It compares 24 weld grids and verifies that
repeat runs reproduce the enabled buffers. Pass `--exact-baseline` with NDJSON
from a checkout of the pinned parent to check the disabled arm's native rows.

A generated reciprocal sector with four planes and two cylinders is built in
`src/research/native_saved_mesh/body_trim/shared_contract.rs`. It includes a
stored-sample disagreement that must be refused. Run it with:

```sh
cargo test --locked --features local-shared-trim-trial --lib generated_plane_cylinder_sector_closes_with_opposite_edge_incidence
```

This is topology evidence. A same-save Fine Revit export is still needed for
an independent whole-body surface comparison on the public door cohort.
