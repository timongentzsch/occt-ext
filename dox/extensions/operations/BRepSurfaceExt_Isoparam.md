# Parameter lines on a face

The `isoparamFamily` operation accepts an owner, a member face, a U or V direction,
a normalized centre parameter, a positive line count, an output kind, tolerance and
face history. U holds the U parameter fixed, V holds V fixed. Curves returns clipped
edges. Edges cuts the face inside its owner and retains the existing support.
Subdivide also gives each resulting region its own bounded spline support, with
compatible boundary poles along the cut. Selection and tool retention belong to
the caller. The manual describes the axes, parameter, count and layout switch.
[Isoparam](https://doc.plasticity.xyz/solid/isoparam)

For one line its position is the supplied parameter. The public manual does not
place a family of several lines relative to that parameter. The fork specifies the
centre and optional nonnegative normalized spacing. For count `n` the positions
are `centre + (i - (n-1)/2) * spacing` for zero-based `i`. A spacing of zero
chooses `1/(n+1)`, which gives equal interior and exterior gaps at centre 0.5.
The caller explicitly chooses another spacing when needed. Parameters refer to
the selected face's UV box. Curve output permits its ends. Cuts must be interior.
Count, finite coordinates, membership and positive finite model-space tolerance
are checked. Malformed inputs and coincident cut parameters report `invalid_input`.

For subdivision, a bounded plane is exactly bilinear in its original parameters.
A nonperiodic B-spline can be segmented at the same parameters by exact knot
insertion. Subdivide requires the cut coordinates and the two ends of the interval
to be distinct at the kernel's parameter resolution. Each patch is segmented at
the requested coordinates and its bounds are checked against the model-space
tolerance using the source spline's U and V resolutions. OCCT composes the
original trimming wires on this grid of
patches and replaces the split face and shared edges in a copy of the owner.
The operation accepts finite planar and nonperiodic B-spline faces on faces,
shells and solids. Other supports report `unsupported_geometry`. A failed split
or invalid result reports `no_solution`. The original owner remains available.

The archived trial used a 20 × 30 mm XY rectangle with U at 0.5 and count one.
Its Subdivide OBJ has a shared straight cut from (10, 0, 0) to (10, 30, 0) mm,
two rectangles, six vertices and four triangles. The mesh records the cut and
its position. The maximum nearest-vertex distance in both directions is 0 mm
on the archived rectangle input. The OBJ carries no spline degrees, knots or weights.
