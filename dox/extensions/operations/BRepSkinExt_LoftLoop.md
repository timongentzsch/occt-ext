<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# Loop and continuous lofts

## Loop through ordered sections

Set `LoftOptions::loop` on `skinSections` for a smooth sheet through at
least three distinct ordered profiles, optionally with limit points. Give
the first profile once. All retained sections must be open, or all closed.
The default is an ordinary open-ended loft. A loop with caps, ruled
interpolation, mixed section closure or repeated selections raises
`invalid_input`. The Loft manual describes an ordered loop sheet and its
limit points. [Loft manual](https://doc.plasticity.xyz/solid/loft)

The loop repeats the *same wire* internally and uses the fork's compatible
wire construction and cyclic cubic interpolation. The last span rejoins
the first with matching position, first derivative and second derivative.
Each matched edge contributes one face. The loop must admit a common spline
basis and close as a cyclic construction or the operation raises
`no_solution`. Section matching and station spacing are the existing
geometric choices of `skinThrough`. A circle swept around the loop is
a closed sheet without caps. An open polyline gives an annular sheet.
The two cases describe topology. The interpolation follows the ordered input.

## Continuous lofting

The manual's continuous loft takes one selected edge and uses its two
adjacent edges as guides. Its video shows the new strip ending in a curved
far section that nobody selected. The manual does not say how that section
follows from the profile and the guides, so the fork has no operation for
it. With the far section given, the four boundaries are a `skinGordon`
network of two profiles and two guides.
[Continuous lofting](https://doc.plasticity.xyz/solid/loft)
