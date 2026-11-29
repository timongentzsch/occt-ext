<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# Pipe

`BRepExt::pipe(kernel, paths, options, tolerance)` sweeps a section along each
oriented edge or wire. One resulting body is returned directly. Several are
returned as separate children of a compound, one per material region in path order. The operation
publishes its result after constructing every path. This implements the Pipe
command's multiple-curve selection and its circular, polygon and custom section
choices. [Pipe manual](https://doc.plasticity.xyz/solid/pipe)

## Path and start section

Lengths and the required positive tolerance use model units. Start and end
default to 0 and 1. They are increasing fractions in [0,1] of each path's arc
length, measured in its oriented direction. Each path must be fully traversable
and contain a nondegenerate edge before trimming. The section lies in the plane
normal to the tangent at the trimmed start. The 20 mm straight-path export
`pipe-part.obj` spans 5 to 15 mm at settings 0.25 and 0.75. Arc length gives
the same fraction independently of each edge's curve parameterization.

With zero vertices the section is a circle. Three or more vertices give a
regular polygon inscribed in the circle of the given diameter. The API default
diameter is one model unit. In the recorded `pipe-square.obj` the four vertices
on each section lie on the coordinate axes at radius 5 mm for a diameter of
10 mm. A positive Angle rotates the initial section by the right-hand rule
around the oriented tangent. Its default is zero. A caller may supply a world
reference direction. Its projection into the start plane points to vertex
zero before Angle. An omitted direction uses OCCT's orthonormal axes for the
tangent. The export fixes the square's orientation on +Z. The choice of a
reference on other tangents and the positive sense are explicit kernel
conventions.

A custom edge, wire or planar face is supplied at the first trimmed start,
in its normal plane. Its plane coordinates relative to that point are carried
to each path's start frame. Angle also applies to custom sections.
An open curve makes a sheet. A closed wire makes a filled region, and a
face carries its holes. These placement and closure rules define the kernel
API for the custom profiles listed in the manual. The placement of arbitrary
custom profiles in Plasticity awaits a measured export. For a twisted custom
section the framed sweep ranks possible stations by distance to each boundary
wire's linear centroid. Its unique closest point on the path must be the
trimmed start. When the builder finds a support plane for the wire, that
plane must also contain the start within tolerance. Otherwise Pipe raises
`unsupported_geometry`. Each boundary of a wall or hole has its own check.

## Wall and transport

A zero thickness sweeps the entire section. Positive thickness grows a
closed starting region outward. The material lies between the original
boundary and the boundary of the grown region. Negative thickness selects
the inner side by the same signed-offset convention. The measured
`pipe-tube.obj` places a +1 mm wall at radii 5 and 6 mm for a 10 mm diameter.
On a polygon the offset is measured perpendicular to the sides and adjoining
sides are extended to their intersection. This follows the parallel-line
construction of a mitred offset. A region's existing holes participate through
the planar region offset. An open curve has no inside, so a wall requires a
closed region.

End scale is a positive ratio, initially 1. Linear interpolation in arc length
takes the entire starting section, including its wall, to the end scale.
The recorded `pipe-scale.obj` has radii 5, 3.75 and 2.5 mm at fractions
0, 1/2 and 1. Twist is a signed total angle in radians, initially zero.
The existing framed sweep distributes it by arc length about the forward
tangent, with positive angles following the right-hand rule. The operation
uses the existing section sweep for zero twist and its corner transitions
(mitre by default). A nonzero twist uses a smooth open path and the framed
sweep's four-turn limit. Twisted solids undergo a global self-interference
check, including between turns. A full closed path requires unit scale and
zero twist.
The manual and measured meshes leave combinations of twist, thickness and
end scale on curved paths open for comparison.

## Refusals

Malformed or nonfinite settings, an empty path list, an unusable start
direction, an out-of-plane custom section, and a collapsed wall are refused.
A nonzero wall must exceed the supplied tolerance. Open-section walls and
closed-path twist are unsupported. Failed offsets, sweeps, or hole subtraction
report a construction failure. Refusals use `BRepExt::Failure` with
`invalid_input`, `unsupported_geometry`, `no_solution`, or the underlying
operation's typed reason. No partial set of pipes is returned.
