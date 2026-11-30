<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# BRepToolsExt: shared host interface

[Operation guides](../operations.md) · [C++ calls and arguments](../cpp-operations.md)

## Shape handles and history

The host implements `store(kernel, shape)`, `get(kernel, id)` and `release(kernel, id)`.
A successful modelling call returning `EvolutionData` supplies the new shape handle in
`resultId`. Its `modified` and `generated` vectors contain records of the form
`[inputFaceHash, count, resultFaceHash...]`. The `deleted` vector holds the hashes of
deleted input faces. Pass a positive hash bound. The optional OCCT history can also
carry edges and vertices when the builder tracks them.
[Session declarations](../../../src/ModelingAlgorithms/TKAlgoExt/BRepToolsExt/BRepToolsExt_Session.hxx) ·
[Face history](../../../src/ModelingAlgorithms/TKAlgoExt/BRepToolsExt/BRepToolsExt_History.hxx)

## Native test host reference lifetime

The native test host keeps shape entries in `std::deque`. Its `get()` interface returns a
reference; an operation can retain that reference while `store()` appends an intermediate
shape. A vector can invalidate it when it reallocates, making an otherwise identical operation
depend on the number of earlier stores. This is a host-lifetime correction, not a change to
the geometric construction. ISO C++ working draft, *Containers library*,
[deque.modifiers], paragraph 1 (accessed 2026), guarantees that end insertion preserves
references to existing elements: <https://eel.is/c++draft/deque.modifiers#1>.
