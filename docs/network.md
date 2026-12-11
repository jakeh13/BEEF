# S-matrix networks and mode identity

## Networks

`beef.network` composes general S-matrices with Redheffer star products. It is independent
of `HybridSolver`, which only chains transmission.

- **`connect()`** joins two blocks' ports.
- **`close_loop()`** eliminates a block's port against itself. It was verified against the
  closed-form ring-resonator all-pass formula. `close_loop_pair()` eliminates two of a block's
  ports by wiring each one's output into the other's input.
- **`Circuit`** builds a multi-block network.
- **Conversion:** `from_transfer_matrix`, `from_smatrix` and `to_smatrix` convert to and from
  BEEF results.

## Mode identity

At each interior interface, `HybridSolver` matches mode *i* of one solver with mode *i* of the
next. `beef.mode_identity` checks that this pairing is right.

- **`field_overlap_matrix()`** computes the normalized transverse E-field overlap between every
  pair of modes from the two engines. It compares field shapes, so near-degenerate modes are
  not confused.
- **`best_correspondence()`** picks the one-to-one assignment with the largest total overlap
  (Hungarian algorithm).
- **`mesh_cell_centers()` / `stack_meow_mode_fields()`** put EME modes on the FDTD sampling
  grid, so the two engines' fields can be compared directly.

The overlap is deliberately E-only: MEEP and meow report E and H in mutually inconsistent
absolute units.

`HybridSolver(check_mode_correspondence=True)` runs this check automatically on every solve.

API: [mode identity](api/mode_identity.md), [results and networks](api/results.md).
