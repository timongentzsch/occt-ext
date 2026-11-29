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
settings of the `remove-any` and `remove-convex` export trials. Under Concave and under
a 1 mm ceiling the exports `remove-concave` and `remove-below` still carry the round,
and the fork raises `nothing_removed`.
[Remove Fillets From Shell](https://doc.plasticity.xyz/solid/remove-fillets-from-shell)

The fork defaults to Any with the ceiling off. A zero ceiling represents off. A positive
ceiling compares the section radius in model units and includes equality within the model
length tolerance of 1e-7 model units. Negative or nonfinite ceilings and unknown convexities raise `invalid_input`. The
query uses `blendTopology`: a strip meets two supports tangentially across its section,
and a corner can close the gap between three or more strips. The default selection
keeps a toroidal bend without a recognised minor-circle rolling section. With filters, a cylinder or sphere has its geometric radius and a torus its minor
radius. A torus counts where tangent supports meet it on circles about its axis: the
rolling ball's section is then the minor circle, whatever the major radius. The elbow of a
bent rod meets its cylinders on minor circles instead. Its sections between them are major
circles of every radius across the rod, so under a filter it raises
`unsupported_geometry`. The parametric normal in a right-handed frame points away from the
section-circle centre. On a torus of major radius R and minor radius r the cross product
of the parametric tangents is r (R + r cos v) times the unit vector from the minor
circle's centre, so the sense reverses where a spindle torus (R < r) passes inside its
axis. An indirect frame or a reversed face flips that sense. The round is convex where the
oriented normal points away from the centre. Reversing an open sheet exchanges the two
convexity selections. A recognised blend without a supported circular section raises
`unsupported_geometry` when a filter needs its radius or sense.

An empty selection raises `nothing_removed`. The operation removes the selected faces
together and returns their defeaturing history. Its result must have no remaining
qualifying blend. On an open sheet, the temporary closure used by `defeature` requires
planar boundary loops that can close a valid solid.

## End planes of a planar chamfer

In a plane normal to a straight selected edge, the two contacts and the old edge
bound a triangle. Sweeping this triangle along the edge gives one planar bevel tool.
With propagation disabled its two end planes pass through the edge vertices. A convex
edge loses the intersection with that tool. The removed volume must have planar
faces, with both endpoints of the selected edge on the material side of each
plane. Then every point of the edge can reach every part of the removed material
along a straight segment inside it. A second arm across a gap fails this check
even if the tool also cuts the bridge between the arms. A setback that crosses
such a gap or cuts into a curved wall raises `no_solution`. A reentrant edge gains the tool only when
both rectangular legs meet their supports over their entire area. A surviving part of
a leg after fusion would be exposed beyond its support and raises `no_solution`.

For whole-edge recovery on a convex polyhedron, the solid lies inside the dihedral
wedge of the two support planes. Its section on the cut side of the bevel is therefore
inside the same triangle. Extrema of the linear projection along the edge occur at
vertices. Sweeping the triangle between the minimum and maximum projections covers the
entire body and removes exactly the material on the cut side of the bevel plane. This
also applies where a setback consumes a short face. The global recovery requires planar
faces and convexity because a distant part of a concave body can cross the bevel plane.

For example, parallel ends of a prism tilted by slope s along x have a constant spacing
h along the selected edge at x = 0. Between the endpoint planes the usable height at x
is h − |s| x wherever this is positive. For a right triangular section of equal setbacks d
the removed volume is (d²/2)(h − |s|d/3), from its area and centroid. Extending the
tool over the entire prism gives (d²/2)h.
