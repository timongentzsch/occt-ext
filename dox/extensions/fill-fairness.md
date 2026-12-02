# Measuring the fairness of a trimmed fill

`BRepPatchExt_Fairness.hxx` exposes three measurements in `BRepExt`. They inspect the delivered face in model space. A caller can use the readings alongside the fill's position, tangent and curvature tolerances.

```cpp
BRepExt::FairnessRequest request;
request.sides = {{firstEdge, firstSupport, 2}, {secondEdge, secondSupport, 0},
                 {closingEdge, {}, 0}};
request.guides = {guide};
request.tolerance = positionTolerance;
auto coarse = BRepExt::measureFillFairness(face, request, 256, nextFit);
auto fine   = BRepExt::measureFillFairness(face, request, 512, nextFit);
```

Supply the original edges, contact orders, support faces, guides and interpolated points. A supported positional edge has order zero and a non-null support. A curvature edge has order two and retains its curve on its support. `tolerance` has model length units, `g1Degrees` uses degrees and `g2Share` is a dimensionless relative curvature tolerance. Scale the positional tolerance with the geometry. `nextFit` is optional. A missing finer fit yields an empty `finerFitShare`.

## Sampling

The default density is 256 cells along each parameter axis of the trim bounding box. Cell centres are classified against the delivered face. Full periodic directions wrap across the chart seam. The surface derivatives give a 3D point, normal, area element and second fundamental form. Let *D* be the sampled rim diameter, *A* the measured area, and *K* the square root of the area mean of *k₁² + k₂²*. The diameter uses 33 equal-arclength samples per request edge. The outer wire supplies the oriented area plane and its principal in-plane direction. The fill's existing rim frame resolves ties on symmetric outlines.

## Stripe islands (F1)

In the rim frame, take the six antipodal axes of an icosahedron. For each axis *a*, partition the unit-normal scalar *N·a* into 24 equal bands on [−1, 1]. Interpolate this scalar on triangles between adjacent classified samples, choosing the shorter physical diagonal. Clip the triangles at each band level and connect the pieces across shared edges. A thin stripe can cross a triangle without containing a sample centre.

Count a connected band when it misses the trim and covers at least 0.0001 *A*. Exempt a component containing a sampled light pole (|*N·a*| > 0.9995), together with nested bands whose enclosed superlevel or sublevel component contains the pole and misses the trim. This removes closed contours around the normal of a smooth cap. `stripeIslands` sums over the six lights. `fillStripeIslands(reference, face, grid)` uses the delivered face's frame on the reference. Subtract that count to measure excess islands.

## Curvature ripple (F2)

For each cell, subtract the local area-weighted mean from its mean curvature *H*. Use a model-space radius

```text
r(p) = min(sqrt(A) / 16, distance(p, rim) / 2).
```

The area term sets a common interior wavelength. The distance term shrinks the window as a tip narrows, and as it approaches a constrained edge. A quarter of the local full width is the maximum radius at the centre of a narrow parallel-sided strip. The discretization uses 2*N* equal-arclength intervals per physical trim edge. The average includes classified cells in the 3D ball with that radius. Strongly folded sheets can contribute across a small spatial gap.

`ripplePatches` counts four-connected positive and negative residual regions separately where |*H* − mean| exceeds 0.25 *K* and the area reaches 0.0001 *A*. `rippleRms` is the area RMS of the full residual divided by *K*. A plane returns zero. The count distinguishes alternating lobes while the RMS retains their magnitude.

## Section inflections (F3)

The longitudinal guide cut contains the guide's endpoints and arclength midpoint, using the area-plane normal to select a plane for a straight guide. Transverse cuts pass through the guide at its endpoints and midpoint, perpendicular to its tangent. Opposite sides subtend at least 120° around the rim frame centre. Sections join their quarter, half and three-quarter arclength stations in the area-plane normal direction. Equivalent planes are measured once.

Each connected plane intersection has a `FairnessSection` containing its physical plane, observed sign changes and a lower bound from the prescribed data. Section segments follow the signed plane equation on the trimmed grid. For unit section tangent *T*, cut normal *m* and surface normal *N*, the curvature magnitude comes from the normal section curvature divided by |*N × m*|. Consistent traversal fixes its sign. Skip magnitudes at or below 0.05 *K* when counting observed sign changes.

At open ends, smooth supports prescribe tangents and curvature supports prescribe signed bends. Two independent positional tangents give a regular corner plane. In order along the cut, compare those directions and bends with turns of chords through the prescribed guide samples. Include the tangent and signed curvature at both ends of a coplanar guide. Opposite successive signs force at least one inflection. Short features, nonplanar guides and sections that only touch a guide between stations can leave the bound weak. Closed cuts report observed cyclic changes and a conservative forced count of zero.

## Overhang on supported positional edges (F4)

A supported positional edge has a neighbouring face that the fill only meets. The fill is to leave such an edge on the inner side of that face's tangent plane and to stay within the positional tolerance of the face continued. The distance is to the continued surface, not to the rim's outline: where a neighbouring skin tapers the two differ, and a control that follows the skin projects past the outline.

`outwardDegrees` is the largest angle by which the face leaves a supported G0 edge towards the outer side of the neighbour's tangent plane. `skinOverhang` is the largest distance, in model units, by which a point of the face lies on the outer side of the neighbour continued. Both are read at 258 places per edge. The distance is read along a walk on the face itself, straight on from the edge for a quarter of the width of the rim there, so that it does not depend on how the face is parametrized; each point is projected onto the neighbour, continued past its border. The rim's plane tells which side of the neighbour is the inner one, so both are read only where the outer wire is planar within the positional tolerance; they are empty for other rims and when the request has no such edge. Three kinds of place have no reading, because nothing there says which side is the inner one or which way the face runs. Within the positional tolerance of an edge's ends both neighbours have their say, and a corner that is collapsed has no one direction: the trim of a face stands still there over a stretch of its parameter, and the face's derivatives point nowhere. Where the neighbour lies in the rim's plane, within the angular tolerance, that plane tells no inner side of it, and the fill may stand off either way. Where the face has no normal there is no leaving direction. Every direction read is geometric: the edge's from the request's own curve, the face's from its normal. `patch` reads the same two quantities with the same code, in its fit and on the face it delivers, and refuses a face that exceeds the tangent limit or the positional tolerance.

At a collapsed end, a whole row of poles represents one point. If every outstanding correction asks for a leaving angle at a station that rounds onto that row, the fit has no transverse derivative there to constrain. When no candidate has passed, `patch` tries tangency on the supported positional edges and measures the result against the original request. If tangency fails, it tries the remaining positional fits.

## Request symmetry (F5)

Five arclength landmarks per rim edge give candidate images for a non-collinear frame. Try both handednesses. Verify a one-to-one correspondence of request edges, orders, guides and points within the position tolerance. For supports, check the trim curves and project interior witnesses onto the corresponding surface. Runs can reverse direction. Closed runs may shift by an integral sampling interval. Matching uses 33 stations per constraint curve, 17 per support trim edge and up to 16 interior witnesses per support.

`symmetries` counts the verified non-identity motions. `symmetryShare` is the largest distance from a moved interior point to the original trimmed face divided by *D*. A zero count distinguishes absence of a detected motion from a known symmetry held exactly. The search recovers finite landmark-preserving symmetries. For continuously symmetric rims it tests the subgroup resolved by the chosen landmarks.

## Curvature joins, finer fits and arm sections

Each `FairnessSeam` identifies the zero-based request side. At *N* equal-arclength midpoint stations compare the delivered second fundamental form with the unmodified support's. When a support station projects past the delivered trim, evaluate the jet at its nearest point on the trimmed face. Align normals, use an orthonormal frame along the seam and take the operator norm of the difference, including the mixed entry. Apply the fill's relative normalization and its flat-support floor. `p95` is the nearest-rank 95th percentile. `missedLengthShare` is the fraction of all stations exceeding `g2Share`.

At a shared G2 corner with incompatible neighbouring forms, let Δκ be their absolute operator-norm difference. The length ℓ = √(2 tolerance / Δκ) is where their osculating sections separate by one positional tolerance to second order. `cornerLengthShare` measures the union of these arclength intervals. `missedInCornerShare` measures their intersection with actual misses, divided by the entire edge length. Incompatibility establishes a conflict at the endpoint. Its finite reach is an estimate.

A second pair of readings uses the fill's corner-easing construction on the original neighbouring supports. `easedLengthShare` measures where the prescribed eased target differs from the original support beyond the G2 tolerance. `missedInEaseShare` measures the part of the actually missed length there, again as a fraction of the whole edge. These two pairs distinguish a positional-resolution estimate, the solver's chosen transition and misses beyond either.

Each `FairnessFullness` reads how full the fill's sections stand along a supported edge of order one or two. At *N* equal-arclength midpoint stations take the fill's normal curvature across the edge less the support's, signed towards the side of the support that the rest of the rim lies on, and multiply it by the radius of the largest ball that touches the support at the station from that side and reaches no other sampled place of the rim. The product has no unit: one where the fill leaves as a rolling ball would, zero where it continues the support's own bend. `least` and `most` are its extremes and `turns` counts its turning points, each counted once the reading has come back from it by a tenth of its size. Stations within a twentieth of the edge from an end are left out where no other side continues the edge there in its direction within `g1Degrees`. Sections of one shape along an edge read alike, and stripes that cross the edge then turn alike; on the rounded reference caps of the tapered wings the two forward edges read 0.75 to 0.82 and 0.71 to 0.90. The reading is a diagnostic. Near a collapsed end, and where the nearest point of the fill is not across the edge from the station, it is not reliable.

Supply the next finer trimmed fit in the same coordinate system to obtain `finerFitShare`. This is the larger of the two directed sampled maximum distances divided by *D*. Symmetry and fit-to-fit distances use every fourth grid row and column, project onto the other surface and check its trim. A projection outside the trim uses distance to the trimmed face.

For a straight arm, `fillSectionChange(face, first, last, translation, stations)` compares nine interior stations by default. Each station on the first chord has a corresponding translated station on the second. The result is the maximum difference in unsigned distance to the face divided by the chord length. A translated constant section gives zero for a circular, quartic or other fixed profile.

On a paced, fully tangent pointed cap, a single longitudinal guide bounds a strip on each side.
The fit follows the two banks, the guide and the line halfway across each strip in the fitting
chart. Between consecutive stations it projects the change in unit normal onto the chord direction
to integrate signed normal curvature. A turn counts when its accumulated angle exceeds the
requested tangent tolerance. A midpoint with two more sign changes than either bounding curve
has a pair of extra inflections. In that case the solver also minimizes curvature variation with
the same knots, boundary speeds and constraints. It prefers this fit only when the pair is gone
on both strips and the face passes the ordinary delivery checks.

## Resolution and decisions

Evaluate at 256² and 512² before using a reading near a decision boundary. Rigid motions, mirrors, uniform scaling and changes of surface parameters preserve the geometric quantities. Tolerances, the area floor, finite grid coverage and the approximation of connected components determine their measured agreement. A very small trim, near-tangent section, nearly degenerate rim frame or strongly distorted chart may need another refinement. Global extrema between stations can exceed the reported values.

On the thirteen native calibration faces the doubled-grid island counts differed by at most one, ripple counts by at most two, ripple RMS by less than 0.004, overhang beyond the neighbouring face by less than 0.0002, and relative symmetry distance by less than 0.000002. Treat counts near those margins as unresolved. Seam readings have an arclength resolution of 1/*N* per station.

Before delivery, `patch` checks the outward angle and distance on supported positional edges of planar rims. It also checks each requested G2 boundary against its eased target inside a corner release and against the original support beyond it. `PatchResult::releases` records the measured maxima and release lengths. Both checks run with the optional survey turned off.

Setting `PatchControls::fairnessGrid` to 16–2048 returns the survey in `PatchResult::fairness`, using the original edges, orders, supports, guides and points. Its seam length fractions describe the distribution of sampled misses. The survey is computed after the delivery checks.
