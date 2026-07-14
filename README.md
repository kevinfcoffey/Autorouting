# BGA Escape Routing

MATLAB prototypes for orthogonal and diagonal BGA escape routing using a
compiled min-cost max-flow solver. The current callable routers support
rectangular missing-pad regions and explicit high-cost fallback accounting
for populated pads that cannot be routed physically.

## Current entry points

The actively maintained files are under `bga_router_fresh/`:

- `Diag_Escape_Router_With_Unrouted.m` — diagonal/orthogonal channel router.
- `Ortho_Escape_Router_With_Unrouted.m` — orthogonal lattice router.
- `Test_Diag_Escape_Router_With_Unrouted.m` — diagonal regression tests.
- `Test_Ortho_Escape_Router_With_Unrouted.m` — orthogonal regression tests.
- `Diag_Escape_Router_With_Unrouted_Example.m` — diagonal example.
- `Ortho_Escape_Router_With_Unrouted_Example.m` — orthogonal example.

The files whose names contain `before_` and
`Simple_Escape_Router_inactive_missing_pads.m` are retained as historical
development snapshots; they are not current entry points.

The root-level `Diag_Escape_Router_Function_v2.m`, staging example, and
`Fan_In_Escape_Endpoints_General.m` are reference implementations and are
kept unchanged.

## Requirements

- MATLAB with table support.
- A compatible precompiled `mcmf_mex` binary on the MATLAB path, or a local
  build from `mcmf_mex.cpp`, `mcmf.cpp`, and `mcmf.h`.

The routers never compile native code automatically.

## Run the tests

From MATLAB:

```matlab
cd('/path/to/Autorouting/bga_router_fresh')
diag_results = Test_Diag_Escape_Router_With_Unrouted();
ortho_results = Test_Ortho_Escape_Router_With_Unrouted();
```

## Run the examples

```matlab
run('Diag_Escape_Router_With_Unrouted_Example.m')
run('Ortho_Escape_Router_With_Unrouted_Example.m')
```

The example-only `test_force_unrouted_pin_ids` option deliberately disables
physical source arcs for selected pads so fallback behavior is visible. Omit
that option for normal routing.

## Unrouted-pad behavior

Each active pad has a high-cost bookkeeping edge to a shared `unrouted_node`.
The penalty is calculated from the physical graph and is larger than a
conservative bound on total physical routing cost. The solver therefore
maximizes physically routed pads before minimizing ordinary route cost.
Bookkeeping arcs are excluded from `route_lines` and `escape_points`.

## Limitations

- Missing-pad components must be interior rectangles.
- Boundary missing pads and irregular connected components are rejected.
- Vacancy reconstruction supports one layer and capacity one.
- Compiled MEX files are platform-specific.

