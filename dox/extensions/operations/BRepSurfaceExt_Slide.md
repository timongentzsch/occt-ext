# Sliding surface control vertices

`slideSurfacePoles(kernel, face, indices, slide, tolerance)` edits a whole rectangular,
nonperiodic, nonrational B-spline face of degree at most five in each direction and at
most 400 poles. It returns a new face with the input orientation. The existing
`moveSurfacePoles` operation applies Cartesian offsets and checks the result. Indices are distinct, zero-based U,V
pairs in selection order. Distance and positive finite tolerance are in model units.

The boundary must be one wire with four edges on the natural sides of the spline.
Line endpoints and spline control points certify those sides. A hole, a curved
trim leaving a side, or an uncertifiable boundary reports `unsupported_geometry`.

## Direction and distance

The manual describes signed hull-relative U and V directions and a normal handle.
For a positive distance the U+ ray points from the pole to its next U neighbour, and
U− to its previous neighbour. The V rays use the same construction down a column.
At an end there is one hull segment, whose direction continues past that end.
A negative distance reverses the chosen ray. Normal uses the unit cross product
of the two unit tangent directions at the pole's Greville parameters, as in
`surfacePoles`. Rescaling either knot interval preserves that direction.
It follows the U,V parameterization. All directions are read before moving any pole.
The length of the displacement is the absolute distance times the pole's weight.
These definitions use directed polygon edges and the differential surface normal.
The manual does not specify the endpoint convention or the normal on a reversed face.
[Slide Surface CV](https://doc.plasticity.xyz/solid/slide-surface-cv)

## Proportional editing

None moves each selected pole the full distance. Selected restricts proportional
influence to the selection. All allows the whole net to participate. The final
selection pair supplies the centre of proportional influence. The manual identifies
the last selected pole as the Selected gizmo origin and exposes separate U and V
falloff amounts. It gives no law, units, or All origin. The fork exposes **linear
radii in pole intervals**. At an index distance `i` and radius `r`, the one-dimensional
hat function is `max(0, 1 - i/r)`. At radius zero only the centre index has weight one.
Multiplying the two hats gives separate control over a tensor-product net. Each
affected pole follows its own hull direction. With scope None the radii have no effect.
[Slide Surface CV](https://doc.plasticity.xyz/solid/slide-surface-cv)

## Mirror

X, Y and Z choose the normal of a reflection plane through the supplied construction
frame origin. Reflection maps a pole to the unique pole within tolerance of its mirror
and maps its displacement by the same orthogonal transformation without translation.
Each participating pair must match uniquely in both directions. A pole on the mirror
keeps the tangent component of its displacement. If both poles have requested moves,
the greater influence drives the pair. At equal weight the result is the average of
the two requests in one common frame, the least-squares symmetric displacement.
These are geometric symmetry rules of this API. The manual specifies the construction
frame axes but leaves paired, unpaired and on-plane selections unspecified.
[Slide Surface CV](https://doc.plasticity.xyz/solid/slide-surface-cv)

The fork defaults to zero distance, U+, scope None, zero radii, and no mirror in the
world XY frame. Malformed selections, nonfinite inputs, negative radii and unknown
options report `invalid_input`. An unsupported face, ambiguous or absent mirror
partner, or an undefined direction for a nonzero move reports `unsupported_geometry`.
A failed result face reports the existing face-builder failure. The input is never edited.
