# Body deformation from curves

The operation `deformBodyWithSupports` accepts a pair of faces or a pair of open edges
or wires. The two curves must define a straight reference and a regular planar target.
The moving input is a whole rectangular sheet, a supported sheet shell, or a planar
cuboid aligned to the reference frame. The fit, topology checks, face history and
residuals are those of the face-based deformation. A model-space tolerance of at
least the kernel precision is required. The manual allows curve pairs and advises
using a straight reference curve. [Deform Solid and Sheet](https://doc.plasticity.xyz/solid/deform-solid-and-sheet)

The public `deformSupports` construction pairs equal fractions of the curves'
arc lengths and preserves the lateral distance in the reference strip. The curve
tangent and a plane normal determine the lateral direction by their cross product.
The moving plane, target plane and displacement from the reference to the moving
body supply the existing fork frame convention. A target whose chord opposes the
reference is traversed backwards. The normal is chosen consistently between the
planes. The strip is fitted to the specified tolerance and the resulting support
feeds the same UVN map as a face target. The manual does not determine the roll
of a straight curve, the endpoint pairing, or the station law.

The fork defaults to unit U,V,N scales, zero offsets and all switches off. U and V
offsets are fractions of the target support ranges, N offset is a signed model-space
length. Swap exchanges U and V before horizontal mirroring. The mapped surface
normal carries signed height according to N scale and Flip Normal. Those conventions
come from the existing normalized UVN map. A mixed curve/face pair or closed
curve pair reports `invalid_input`. A curved reference, spatial target or
unsupported body reports a structured failure. An ill-defined frame, singular map,
or missed fit tolerance also reports failure.

Enabling Reblend raises `unsupported_geometry` because the operation cannot regenerate fillets.
A B-spline target also raises `unsupported_geometry` if its pole count in either direction
exceeds the allowance for its control-net length, turning and fit tolerance. Each direction
allows at least 21 poles. Redundant knots can therefore cause refusal at unchanged geometry.
