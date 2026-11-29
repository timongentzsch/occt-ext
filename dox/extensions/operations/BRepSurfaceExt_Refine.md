# Refining a surface control net

## Subdivide

The command takes selected surfaces. The manual describes both doubling the degree
and span counts and adding one to each, depending on the input layout. The fork takes
an explicit `SurfaceSubdivision` choice for a single whole rectangular,
nonperiodic B-spline face, including rational faces. The caller invokes the operation
once per selected surface. CV selection after the edit belongs to the document.
[Subdivide](https://doc.plasticity.xyz/common/subdivide)

The boundary must be one wire with four edges on the natural sides of the spline.
Line endpoints and spline control points certify those sides. A hole, a curved
trim leaving a side, or an uncertifiable boundary reports `unsupported_geometry`.

* `Increment` adds one degree in each direction and bisects the widest active knot
  interval in each direction. In a tie it bisects the first such interval.
* `Double` doubles each degree and bisects every active interval in both directions.

Bisection puts a simple knot at the parameter midpoint. Bisecting the widest interval
reduces the largest remaining gap as far as one midpoint can. These layout choices
are explicit fork conventions. The manual gives no threshold for switching between
them. Degree elevation and knot insertion preserve the parametrized B-spline in
homogeneous coordinates, including its rational weights' effect. The result is a
new face with the input orientation. The positive finite model-space tolerance is
used for face validation. A malformed option or tolerance reports `invalid_input`,
an incompatible face or a requested degree above the kernel maximum reports
`unsupported_geometry`, and an unrepresentable new span reports `no_solution`.

## Raise Surface Degree

`raiseFaceDegrees` takes a body and its selected faces. `raiseBodyDegree` raises every
face of a face, shell or solid. Both return a new owner with shared edges, trims, face orientations and face history. Degrees
increase by the caller's explicit nonnegative integer U and V increments, each
from 0 to 24. A zero increment leaves that direction's degree alone. An empty
selection in the selected-faces operation reports `invalid_input`.

The manual offers a face or solid selection without specifying degree increments.
A plane restricted to finite UV bounds has an exact bilinear control net in the
same UV coordinates. B-spline degree elevation leaves that parametrization intact,
so its trimming curves can be retained on the replacement support. The existing
selected-face operation also retains both parameter curves of a seam. A positive
finite model-space tolerance is required. Invalid arguments report `invalid_input`,
incompatible supports or degrees above 25 report `unsupported_geometry`, and
invalid resulting topology reports `no_solution`.
[Raise Surface Degree](https://doc.plasticity.xyz/solid/raise-surface-degree)
