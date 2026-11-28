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
