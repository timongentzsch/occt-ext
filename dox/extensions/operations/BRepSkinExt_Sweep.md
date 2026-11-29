<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# Sweep

`BRepExt::sweep(kernel, profile, path, options, tolerance)` sweeps a profile
wire along a path wire. Both wires and the positive tolerance use model units.
The Sweep dialog offers Normal and Parallel alignment, twist, end scale,
guides, corner treatment and Simplify. [Sweep manual](https://doc.plasticity.xyz/solid/sweep)

## Settings

With the default options the operation makes a sheet with Normal alignment,
mitred corners, zero twist and an end scale of 1. Set `solid` for a closed,
planar profile. The caller converts the dialog's twist in degrees to radians
and applies Distance with `trimPath` before sweeping. A framed solid request
returns one solid. Failed caps and self-interference raise `no_solution`.

A twist or up to three guide wires select `sweepFramed`, which requires a
smooth open path. The guides determine the section placement and require zero
twist and unit scale. The two-guide method defaults to Point. Parallel
alignment with twist or guides raises `invalid_input`. With zero twist and
no guides, `sweepSection` supplies the alignment and corner transition.

## Simplify

The manual describes trimmed planar sections and gives OFF as the default.
With Simplify off, the operation returns the selected builder's result.
With Simplify on, it replaces flat B-spline and Bezier supports with planes,
preserving their oriented boundary wires, face count and sheet or solid type.
Existing analytic supports pass through.

For a spline with positive weights, its convex hull bounds the surface.
`GProp_PEquation` fits a plane to the poles. Their spread along the plane
normal must fit within both the sweep tolerance and the face tolerance.
The plane follows the orientation of the spline's parameter directions.
If substituting the planes produces an invalid shape, the operation raises
`no_solution`.

No paired Plasticity exports with Simplify off and on are available.
To measure seam removal and recognition of curved supports, sweep a straight
profile split into two collinear edges, then a circular arc, along a straight
path with one straight guide. Export each sheet as STEP with Simplify off
and on. Compare the face supports and the number of edges between faces.
