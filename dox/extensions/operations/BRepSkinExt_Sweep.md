<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# Sweep

`BRepExt::sweep(kernel, profile, path, options, tolerance)` sweeps a profile
wire along a path wire. Both wires and the positive tolerance use model units.

## Settings

With the default options the operation makes a sheet with Normal alignment,
mitred corners, zero twist and an end scale of 1. Set `solid` for a closed,
planar profile. Twist is in radians. To limit the path distance, call `trimPath` before sweeping. A framed solid request
returns one solid. Failed caps and self-interference raise `no_solution`.

A twist or up to three guide wires select `sweepFramed`, which requires a
smooth open path. The guides determine the section placement and require zero
twist and unit scale. The two-guide method defaults to Point. Parallel
alignment with twist or guides raises `invalid_input`. With zero twist and
no guides, `sweepSection` supplies the alignment and corner transition.

## Simplify

Simplify defaults to false.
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
