#!/usr/bin/env python3
# Copyright (c) 2026 Timon Gentzsch
# SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
"""Write instrumented copies for the Linux whole-operation comparison."""

import argparse
import re
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent
SOURCES = SCRIPTS.parents[2] / "src/ModelingAlgorithms/TKAlgoExt"

# Time explicit checks at the extension boundary. Builders (including orientation
# and sewing), their internal guards, and unscoped work stay on the building clock.
# A function name covers its body. An expression times just that call.
PROBES = {
    "BRepSkinExt_Extrude": {"input validity": ["profileAxis"], "draft": ["drafted"]},
    "BRepSkinExt_Limits": {"input validity": ["BRep_Tool::IsClosed(wire)"]},
    "BRepSkinExt_Gordon": {
        "input validity": ["BRepOffsetAPI_ThruSections::IsSectionBounded(wire)"],
        "result validity": ["BRepCheck_Shell(shell).Closed()"],
        "fit": ["onOneGrid"], "arc stations": ["parametersAt(i, rising)"],
        "match": ["matchedCurves"], "compatibility": ["compatible.Perform()"],
        "section faces": ["sectionFaces"], "caps": ["addCaps"], "shell": ["closedSkin"],
        "sewing": ["sewing.Perform()"], "orient": ["BRepLib::OrientClosedSolid(body)"],
        "skin": ["throughWires"], "builder": ["maker.Build()"],
    },
    "BRepSkinExt_SweepParallel": {"sweep": ["sweepSection"], "builder": ["maker.Build()"]},
    "BRepSkinExt_DraftFaces": {"builder": ["maker.Build()"]},
    "BRepSkinExt_Pipe": {"section": ["pipeSection"], "difference": ["difference"]},
    "BRepOffsetExt_Solid": {
        "fillet collapse": ["withoutVanishing"], "fillet removal": ["remove.Build(progress(true)->Start())"],
        "offset": ["buildOffset"], "offset builder": ["maker.MakeOffsetShape(progress(true)->Start())"],
        "input validity": ["estimatedVolume(body)"],
        "result validity": ["estimatedVolume(result)", "estimatedVolume(work)"],
    },
    "BRepOffsetExt_Parts": {"self-interference": ["intersectsItself"], "clearance": ["clearance"]},
    "BRepOffsetExt_HollowByOffset": {},
    "BRepOffsetExt_Shell": {
        "input validity": ["subShapes(kernel, op, given, ids, TopAbs_FACE)",
                  "planarWallContact(given, picked, thickness)"],
        "result validity": ["estimatedVolume(source)", "estimatedVolume(made)",
                   "TopExp_Explorer(maker.Shape(), TopAbs_FACE, TopAbs_SOLID).More()"],
    },
    "BRepOffsetExt_Thicken": {"input validity": ["checkSheetSweep"], "result validity": ["solidWall"]},
    "BRepOffsetExt_ThickenSides": {
        "result validity": ["TopExp_Explorer(fuse.Shape(), TopAbs_FACE, TopAbs_SOLID).More()"],
    },
    "BRepOffsetExt_Faces": {
        "input validity": ["subShapes(kernel, op, body, faceIds, TopAbs_FACE)"],
        "result validity": ["landed", "gains"],
    },
    "BRepFilletExt_Range": {
        "input validity": ["subShapes(kernel, op, shape, {edgeId}, TopAbs_EDGE)"],
        "result validity": ["BRepExt::invalidity(maker.Shape(), shape)", "BRepExt::invalidity(result, shape)",
                   "BRepExt::invalidity(fuse.Shape(), shape)"],
    },
    "BRepPatchExt_Chart": {"result validity": ["regularMargin"]},
    "BRepPatchExt_Exact": {"input validity": ["checkInteriorProjection"]},
    "BRepPatchExt_Inside": {"result validity": ["insideFault"]},
    "BRepPatchExt_Patch": {"result validity": ["remeasureDelivered"]},
    "BRepPatchExt_Measure": {"result validity": ["measureAll", "measureSpatialBoundary", "rimBend",
                                        "measureTrimmedInterior"]},
    "BRepBlendExt_AttachFaces": {"self-interference": ["Attach::collisions"]},
    "BRepBlendExt_AttachCorners": {"result validity": ["checkJoins"]},
    "BRepBlendExt_AttachFolds": {},
    "BRepBlendExt_AttachMiters": {},
    "BRepBlendExt_Solver": {},
    "BRepBlendExt_Fit": {"self-interference": ["checkFold", "Dips::of"]},
    "BRepBlendExt_Split": {"result validity": ["checkJoined"]},
    "BRepBlendExt_Stages": {
        "self-interference": ["checkCrossing", "Blend::foldedJoints"],
        "crossing curves": ["crossings(rail, stations, fitted)"],
    },
    "BRepCurveExt_Offset": {
        "self-interference": ["anyCross(all)", "anyCross(final)"],
        "clearance": ["addPolys(op, outline, plane, measure.deflection, measure.source)",
                      "addPolys(op, loop.wire, plane, measure.deflection, all)",
                      "addPolys(op, wires.back(), plane, measure.deflection, final)",
                      "leastGap(all, measure.source)"],
        "result validity": ["twiceArea(loop.runs, plane)"],
    },
}

# These checks span several statements. End each scope before construction resumes.
BLOCKS = {
    "BRepSkinExt_Pipe": [("input validity", "      int         traversed", "      if (o.start")],
    "BRepOffsetExt_HollowByOffset": [("result validity", "  for (TopExp_Explorer faces(outside", "  walls.through(cut);")],
    "BRepFilletExt_Range": [("input validity", "  BRepAdaptor_Curve rangeCurve(edge);", "  BRepFilletAPI_MakeFillet maker(shape);")],
}


def replace(source, old, new):
    if old not in source:
        raise ValueError(f"Missing profile site: {old}")
    return source.replace(old, new)


def timed(expression, stage):
    return f'profile::timed("{stage}", [&] {{ return {expression}; }})'


def instrument(name, source):
    # Input analyzers are distinguished from intermediate and final result checks.
    def analyzer(match):
        arg = match[1]
        is_input = arg in ("input, false", "profile", "section", "spine") or (
            name == "BRepSkinExt_Pipe" and arg == "face.Face()")
        return timed(match[0], "input validity" if is_input else "result validity")

    source = re.sub(r"BRepCheck_Analyzer\(([\w., ]+(?:\(\))?)\)\.IsValid\(\)", analyzer, source)
    for stage, probes in PROBES[name].items():
        for probe in probes:
            if "(" in probe:
                source = replace(source, probe, timed(probe, stage))
            else:
                signature = rf"(?m)^[ \t]*(?:[\w:,&<>*()]+[ \t]+)+{re.escape(probe)}\((?:[^;{{}}]|\{{\}})*\)\s*(?:const\s*)?\n\s*\{{"
                source, count = re.subn(signature, rf'\g<0>\n  profile::Scope clock("{stage}");', source)
                if count != 1:
                    raise ValueError(f"Expected one definition of {name}::{probe}, found {count}")
    for stage, first, last in BLOCKS.get(name, []):
        start = source.index(first)
        end = source.index(last, start)
        scope = f'  {{ profile::Scope clock("{stage}");\n' + source[start:end] + "  }\n"
        source = source[:start] + scope + source[end:]
    if name == "BRepPatchExt_Measure":
        # Only the post-sewing contact measurements are checks here.
        source = replace(source, "  TopoDS_Face sewnPatch;", '  profile::Scope clock("result validity");\n  TopoDS_Face sewnPatch;')
    if "profile::" not in source:
        raise ValueError(f"No profile sites in {name}")
    return source


def driver(source):
    # Wrap the public calls alone, excluding the harness's independent geometry tests.
    for expression in (r"BRepExt::filletRange\([^;]*?Bound\)", r"BRepExt::patch\([^;]*?Auto\)",
                       r"BRepExt::hollow\([^;]*?Bound\)", r"BRepExt::offsetCurve\([^;]*?Round\)",
                       r"BRepExt::blending::blend\(request\)", r"BRepExt::skinThrough\([^;]*?ruled\)",
                       r"extension\(\)(?=\.resultId)"):
        source, count = re.subn(expression, lambda m: f"profile::operation([&] {{ return {m[0]}; }})", source)
        if count != (2 if "blending" in expression else 1):
            raise ValueError(f"Unexpected number of driver calls for {expression}: {count}")
    return replace(source, "  const std::string refused", '''  if (std::strcmp(who, "extension") == 0)
    profile::report(operation, input, s.runs + 1);
  const std::string refused''')


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="directory for the instrumented sources")
    out = parser.parse_args().directory
    out.mkdir(parents=True, exist_ok=True)
    for name in PROBES:
        path = SOURCES / name.split("_")[0] / (name + ".cxx")
        (out / path.name).write_text(instrument(name, path.read_text()))
    (out / "comparison.cxx").write_text(driver((SCRIPTS / "operation-benchmark.cxx").read_text()))
