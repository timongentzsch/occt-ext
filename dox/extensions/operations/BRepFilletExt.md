# Fillet and chamfer operations

## Offset chamfer

Use `BRepExt::chamfer` with the selected edges and positive setbacks in model units. The
Fillet command selects a chamfer for negative input and Offset is its default chamfer shape.
Pass the magnitude of the distance to the kernel. The dialog allows either two distances
or a distance and an angle. [Fillet Shell](https://doc.plasticity.xyz/solid/fillet-shell)

With angle zero, the first setback lies on the reference face and the second on the
opposite face. Equal setbacks allow a null reference. For a distance and an angle, give
the reference face, the setback on it and the angle in radians between it and the bevel,
strictly between zero and π/2. Both distance arguments must be positive, including the
unused second distance in angle mode. A specified reference must border every selection.
Invalid distances, angles and references raise a structured input failure.

In a normal section through two planes the contact points and the old edge form a
triangle. With support opening θ, reference setback d and bevel angle α, the other
setback is d sin(α) / sin(θ + α), by the sine rule. The contacts exist on both
support rays only for θ + α < π. The missing volume per unit length of a convex
prismatic corner is half the product of the two setbacks and sin(θ).

## Remove fillets from a shell

`BRepExt::removeFillets` selects the fillets in a solid or consistently oriented sheet
and extends their neighbouring faces with `defeature`. The command offers Convex, Concave
or Any and a maximum radius. The 20 × 30 × 10 mm box with one convex 2 mm round returns
to its original six faces under both Any and Convex with the ceiling off. These are the
settings of the `remove-any` and `remove-convex` export trials.
[Remove Fillets From Shell](https://doc.plasticity.xyz/solid/remove-fillets-from-shell)

The fork defaults to Any with the ceiling off. A zero ceiling represents off. A positive
ceiling includes equality and compares the section radius in model units. Negative or
nonfinite ceilings and unknown convexities raise `invalid_input`. The query uses
`blendTopology`: a strip meets two supports tangentially across its section, and a
corner can close the gap between three or more strips. Without filters, both qualify.
With filters, a cylinder or sphere has its geometric radius and a ring torus its minor
radius. The parametric normal in a right-handed frame points away from the section-circle
centre. An indirect frame or a reversed face flips that sense. The round is convex where
the oriented normal points away from the centre. Reversing an open sheet exchanges the
two convexity selections. A recognised blend without a supported circular section raises
`unsupported_geometry` when a filter needs its radius or sense.

An empty selection raises `nothing_removed`. The operation removes the selected faces
together and returns their defeaturing history. Its result must have no remaining
qualifying blend. On an open sheet, the temporary closure used by `defeature` requires
planar boundary loops that can close a valid solid.
