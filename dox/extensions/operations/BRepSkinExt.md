<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# BRepSkinExt: skins, sweeps and drafts

Part of the [operations reference](../operations.md). Each entry gives the construction, the mathematics it rests on, the sources read, what is not proven, and the stock OCCT facility it relates to. "Unproven" always means a number or rule chosen for the code, not derived; the constants are named in the source next to their use.

## Contents

- [Skins and sweeps](#skins-and-sweeps)
- [Solid translation](#solid-translation)
- [Drafted extrusion](#drafted-extrusion)
- [Unproven choices](#unproven-choices)

### Interior guide crossings

For `skinGuided`, give the profiles in order and supply open guides crossing every
profile in the same sequence. Each guide occupies the mean of its normalized
arc-length positions across the profiles. This minimizes their squared changes
of parameter. A guide on every profile's endpoint occupies that endpoint.
The guide offset between successive nodes uses cubic Bézier controls A,A,B,B.
This keeps both nodal offsets and gives the correction zero transverse slope
there. An unconstrained outer edge has zero offset.

## Notes by topic

### Skins and sweeps

In `sweepFramed`, a single guide preserves the orientation and size of the profile in the
transported frame. The two-guide Point option scales the section by the change in chord
length. Chord preserves the profile size and aligns the chord direction. Curve keeps
the first contact fixed on a rigid planar section and allows the second to slide. Both
guides must initially touch the profile. Tracking fails if the section can no longer
span their separation. Three
noncollinear guide contacts determine a unique affine transformation of the plane.
Finite guides bound the sweep at their end section planes within the path. Reversing
a guide leaves the occupied interval unchanged.

Frames along a path are rotation-minimising by the double reflection method [WangJuttler08], with a fourth-order
error in the step; stock `BRepOffsetAPI_MakePipeShell` twists a profile only where the path starts square to it.
A skin's cross-section lines are natural C2 cubics, whose minimum of `integral |s''|^2` over H2 interpolants is
proved in [utilities.md](../utilities.md). For matched edge sections, station spacing is
the root-mean-square displacement of corresponding points weighted by their combined
arc length. Repeating the first wire closes the longitudinal cubic with matching first
and second derivatives.

For the seam alignment of single-edge rings, carry the preceding seam by the displacement
between the length centroids, then project it onto the next ring. The first section keeps
its seam. Rigidly moving the inputs carries the seam with them. Smooth lofts through
unlike rational rings also use the landmark correspondence described below.

Draft of walls that `BRepOffsetAPI_DraftAngle` does not take (it handles planes, cylinders and
cones) uses the ruled isocline surface over the wall's neutral curve, whose every tangent plane makes the draft
angle with the pull direction.

#### Solid translation

`BRepExt::sweepTranslation` constructs the volume occupied by one closed solid along a
straight displacement. Every occupied interval on a line parallel to the motion extends
from its forward endpoint. The operation therefore unites the original solid with prisms
of the boundary regions whose outward normal has a positive dot product with the motion.
Boolean union resolves overlapping intervals on nonconvex bodies. If the union cannot
produce a valid solid at full travel, the operation also tries to unite the half-travel
sweep with a translated copy of itself. Both constructions occupy the same intervals.

A straight prism translated along its extrusion direction can be built from its back cap
in one extrusion. The kernel checks for two parallel planar caps and requires every other
face to lie on a carrier invariant under that translation. Each line through the cap then
occupies one interval between the cap planes. Extending the interval preserves curved
outlines and through holes, including on skew prisms. A blind pocket adds a third cap and
uses the general construction.

Planes have a constant normal. On spheres, circular cylinders and cones, the directional
derivative of the implicit quadratic equation is affine, so a half-space clips the forward
part of each trimmed face. B-spline and Bézier carriers can also supply a planar face when
their entire control net lies in its tangent plane to roundoff. For a transverse ring torus,
the sign of the normal flux factors into two cosines. The resulting forward patches have
exact circular boundaries at constant surface parameters. For axial motion the torus
equator divides it into two parts. A wall extruded parallel to the motion contributes no
forward area. The construction respects inner wires and reversed boundary orientations.
Other carriers and oblique toroidal motion report an unsupported geometry error. The zero
vector returns the original solid. Positive travel must exceed OCCT's prism construction tolerance.
[Public C++ declaration](../../../src/ModelingAlgorithms/TKAlgoExt/BRepSkinExt/BRepSkinExt_SweepTranslation.hxx) ·
[Sweep contact condition, Adsul, Machchhar and Sohoni](https://arxiv.org/abs/1305.7351)

#### Drafted extrusion

`BRepExt::draftExtrude` takes a planar face with one closed wire, a pull vector perpendicular
to the face and a signed draft angle in radians. It accepts straight and circular edges.
The vector length sets the axial distance between the caps. The orientation of the source
face determines which way the walls taper. On success the operation returns a solid and
provides the cap and wall correspondences in a `BRepTools_History`.
[Public C++ declaration](../../../src/ModelingAlgorithms/TKAlgoExt/BRepSkinExt/BRepSkinExt_DraftExtrude.hxx)

#### Guided loft to a point

A simple planar polygon can close to an apex along polynomial corner guides. Each side
is ruled between two adjacent guides. After orienting and matching the guides to the
corners, the kernel puts them in one B-spline basis. A row of guide poles must describe
a translated, uniformly scaled copy of the base polygon within the requested tolerance.
The height poles must increase strictly toward the apex, with positive scale poles before
the final zero. Nonnegative basis functions then keep sections simple in distinct parallel
planes. The apex is the only collapsed section. The maximum change to a guide pole bounds
the change to its entire curve. Concave bases and lateral motion of the sections are supported.

#### Gordon network

Gordon [Gordon71] as presented by [Siggel18 §3.2.1-3.2.3, (8)-(17)]: the profile skin plus the guide skin minus
the intersection-grid tensor surface; also [PieglTiller97 ch. 10, p. 485]. Equation (8) is the compatibility
condition: each skin and the grid must use matching interpolation parameters and bases, which degree elevation
and knot insertion align without changing geometry. Compatibility and rational representability limits of
`GeomFill_Gordon` apply.

A guided skin through three or more profiles first constructs the compatible Gordon network, then applies the
G1/G2 end correction below, avoiding assembly and factoring of a dense plate system for a network already
representable by spline interpolation. The plate construction remains when the network or its correction cannot
be represented or fails its checks. An accepted plate can have a different interior and bending energy, so
validation compares the delivered surfaces; exact curve interpolation alone does not establish equivalence.

Coplanar networks with planar supports keep the plate construction (a plane has zero geometric bending energy,
and rebuilding its unit network rectangle would change an accepted carrier and trims); the model tolerance
defines the coplanarity search and the plate checks decide delivery. For curved networks the accepted interior
is compared with a matched reference surface in both sampled directions.

#### G1/G2 end correction (derived)

Two surfaces sharing an edge and their tangent planes along it meet G2 when their normal curvatures agree in one
direction across the edge (linkage curve theorem [PegnaWolter92]; for the geometric interpretation and its
tangent-plane-continuity assumption see [PMC09 §8.1.3.5]). The skin already holds the profile, so G1 needs only
the way across, `S_v`, turned into the support's tangent plane, and G2 only the normal part of `S_vv` set to the
support's second fundamental form at `S_v`; both moves are along the support's normal.

The correction is `h1(v) m1(u) + h2(v) m2(u)`, h1 and h2 the quintic Hermite functions of the end (`h1' = 1`,
`h2'' = 1` there, the rest zero) that vanish to the second derivative at the nearest place of the next profile.
The other profiles are kept and the skin stays C2; `m1`, `m2` are the moves less their straight interpolation
between the guides, so the guides are kept too. Its sampled field approximation is not a continuous error
certificate.

Where a guide leaves the end profile out of the support's plane, or with another bend, the surface follows the
guide. Nets whose skin carries weights are outside this correction. Exact interpolation does not imply less
bending energy (a counterexample raised the integral from 0.9364 to 1.2673), so this candidate needs a
family-wide geometry and fairness review before it replaces accepted results.

#### Pairing of unlike closed sections (open)

Approximating one conic by non-rational cubic pieces is not the problem of correspondence between unlike
sections. [Floater97 §2, Thm 3.1] give geometric Hermite interpolants and a Hausdorff bound for positive
normalized middle weights up to 3 (for degree three the subdivision order is six); it controls the conversion of
each section, not which points on two sections are joined. Repeated bisection of three initial parameter regions
can explain a knot pattern without determining the correspondence.

Rational reparameterization supplies none either: [HuWangWang18 §2.1, (3)] change weights by `w_i -> lambda^i
w_i` under `t = lambda u / (1 - u + lambda u)`, `lambda > 0`, preserving degree and geometry; their §2.2, (7),
(9), (12) use curvature maxima as breakpoints, normalized arc lengths as new breakpoints and matching
derivatives, as choices for one curve's speed, not a theorem selecting points between unlike curves; a
three-region knot pattern does not establish Möbius pieces (a one-map diagnostic through three places per region
missed the observed conics by 0.234 to 0.550 model units: evidence against that hypothesis, not a bound on
piecewise reparameterizations).

Compatibility is distinct from choosing correspondence: [PieglTiller97 §10.3, pp. 458-459, (10.7)] assume common
section degree and knots and interpolate the control points (homogeneous for rational sections);
[EngleitnerJuttler18 §2-4] permit incompatible section spaces through patchwork splines, with existence in the
chosen space (Thm 3, under shadow-compatibility and smoothness-monotonicity) and a constrained energy
minimization (§4.3). In every case the sections' parameterizations are given, so none identifies an unknown
pairing from an output knot pattern. No pairing law is installed.

#### Solid publication

Planar end caps are the only cap construction of the smooth section skin. A failed cap is a
construction failure for a solid request; an open sheet request returns its sheet. Before publication closure is
checked with `BRepCheck_Shell::Closed`, orientation with `BRepLib::OrientClosedSolid` and validity with
`BRepCheck_Analyzer` [OCCT8 BRepCheck_Shell, BRepLib]; disconnected shells are not silently discarded. These establish
topological closure and validity, not freedom from geometric self-intersection. Nonplanar end caps are open.

### Unproven choices

Landmark spacing for unlike rational rings, tolerance ladders of the Boolean
fallbacks, the sampling counts of the offset and skin validity checks.
