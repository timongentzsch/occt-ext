#!/usr/bin/env python3
# Copyright (c) 2026 Timon Gentzsch
# SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
"""Draw accuracy, CPU cost and measured checking shares from the comparison record."""

import argparse
import math
import re
import statistics
from pathlib import Path
from xml.etree import ElementTree as ET


def read_runs(path):
    runs = []
    for line in path.read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        if line.startswith("operation |"):
            runs.append({})
            continue
        op, name, who, calls, cpu, quality = (s.strip() for s in line.split("|", 5))
        key = (op, name, who)
        if key in runs[-1]:
            raise ValueError(f"Duplicate measurement: {key}")
        runs[-1][key] = (float(cpu.split()[0]), calls, quality)
    if not runs or not runs[0] or any(run.keys() != runs[0].keys() for run in runs):
        raise ValueError("Expected complete runs of the same comparison")
    return runs


def deviation(quality):
    # Only distances and length errors share the modelling tolerance's units.
    for pattern in (r"interior ([^,]+), sides (\S+)", r"ball defect max (\S+)",
                    r"sections (\S+) off", r"\|dL\| (\S+)"):
        match = re.search(pattern, quality)
        if match:
            return max(abs(float(v)) for v in match.groups())
    return None


def measurements(runs):
    data = {}
    for key in runs[0]:
        op, name, who = key
        if who == "stock+check":
            continue
        samples = [run[key] for run in runs]
        if any(int(calls.split("/")[0]) == 0 for _, calls, _ in samples):
            raise ValueError(f"No completed call on a logarithmic cost axis: {key}")
        cpu = statistics.median(ms for ms, _, _ in samples)
        gaps = [deviation(q) for _, _, q in samples]
        data.setdefault((op, name), {})[who] = (cpu, max(gaps) if None not in gaps else None)
    return data


WIDTH, LEFT, RIGHT = 880, 320, 820
TOP, ROW = 76, 25
STYLE = """
svg {font: 15px Arial, Helvetica, sans-serif; color: #24292f}
text {fill: currentColor} .bg {fill: #fff} .grid {stroke: #d8dee4}
.axis {stroke: #59636e; stroke-width: 1.5} .join {stroke: #87929e; stroke-width: 2}
.stock {fill: #f47230} .ext {fill: #257de0} .dot {stroke: #fff; stroke-width: 1}
@media (prefers-color-scheme: dark) {
 svg {color: #e6edf3} .bg {fill: #0d1117} .grid {stroke: #30363d}
 .axis {stroke: #adb7c2} .join {stroke: #8b949e} .dot {stroke: #0d1117}
 .stock {fill: #e76624} .ext {fill: #338ced}
}
"""


def element(parent, tag, **attrs):
    return ET.SubElement(parent, tag, {k: str(v) for k, v in attrs.items()})


def label(svg, x, y, value, anchor="start", **attrs):
    element(svg, "text", x=x, y=y, **{"text-anchor": anchor, **attrs}).text = value


def line(svg, x1, y1, x2, y2, style):
    element(svg, "line", x1=x1, y1=y1, x2=x2, y2=y2, **{"class": style})


def canvas(title, n):
    bottom = TOP + ROW * n
    height = bottom + 32
    svg = ET.Element("svg", xmlns="http://www.w3.org/2000/svg", width=str(WIDTH),
                     height=str(height), viewBox=f"0 0 {WIDTH} {height}", role="img")
    element(svg, "title").text = title
    element(svg, "style").text = STYLE
    element(svg, "rect", width="100%", height="100%", **{"class": "bg"})
    label(svg, 12, 25, title, **{"font-size": 20, "font-weight": "bold"})
    return svg, bottom


def tick(svg, x, bottom, title, style="grid"):
    line(svg, x, TOP, x, bottom, style)
    label(svg, x, bottom + 22, title, "middle")


def row_label(svg, key, index):
    op, name = key
    name = name.replace(" (2r near height)", "").replace("crossed cylinders R10 and R6", "cylinders R10/R6")
    y = TOP + (index + 0.5) * ROW
    label(svg, LEFT - 12, y + 5, f"{op.capitalize()} · {name}", "end")
    return y


def accuracy(data):
    rows = [(key, v["stock"][1], v["extension"][1]) for key, v in data.items()
            if v["stock"][1] is not None and v["extension"][1] is not None]
    rows.sort(key=lambda row: -row[1])
    svg, bottom = canvas("Deviation from the reference geometry · model units", len(rows))
    values = [v for _, a, b in rows for v in (a, b) if v > 0]
    low = min(-8, math.floor(math.log10(min(values))))
    high = max(-6, math.ceil(math.log10(max(values))))

    def x(value):
        # A separate rail holds exact zeros outside the logarithmic axis.
        if value == 0:
            return LEFT + 8
        return LEFT + 60 + (math.log10(value) - low) / (high - low) * (RIGHT - LEFT - 60)

    tick(svg, x(0), bottom, "zero")
    for power in range(low, high + 1):
        if power == -7:
            tick(svg, x(1e-7), bottom, "1e−7", "axis")
        elif (power % 3 == 0 or power == high) and abs(power + 7) > 1:
            tick(svg, x(10**power), bottom, "1" if power == 0 else f"1e{power}".replace("-", "−"))
    label(svg, x(1e-7), TOP - 8, "modelling tolerance", "middle")
    for cx, style, title in [(18, "stock", "stock OCCT"), (146, "ext", "occt-ext")]:
        element(svg, "circle", cx=cx, cy=49, r=5, **{"class": style})
        label(svg, cx + 12, 54, title)
    for i, (key, stock, ext) in enumerate(rows):
        y = row_label(svg, key, i)
        line(svg, x(stock), y - 3, x(ext), y + 3, "join")
        for value, dy, style in [(stock, -3, "stock"), (ext, 3, "ext")]:
            dot = element(svg, "circle", cx=x(value), cy=y + dy, r=4.6, **{"class": style + " dot"})
            element(dot, "title").text = f"{key[1]} · {style}: {value:.4g}"
    return svg


def cost(data):
    rows = sorted(((v["extension"][0] / v["stock"][0], key) for key, v in data.items()))
    svg, bottom = canvas("CPU time per call · occt-ext divided by stock OCCT", len(rows))
    extent = max(1, math.ceil(max(abs(math.log2(r)) for r, _ in rows)))

    def x(ratio):
        return (LEFT + RIGHT) / 2 + math.log2(ratio) * (RIGHT - LEFT) / (2 * extent)

    for power in range(-extent, extent + 1):
        ratio = 2**power
        title = "same" if power == 0 else (f"1/{2**-power}×" if power < 0 else f"{ratio}×")
        tick(svg, x(ratio), bottom, title, "axis" if power == 0 else "grid")
    label(svg, x(1) - 12, TOP - 12, "← faster", "end")
    label(svg, x(1) + 12, TOP - 12, "slower →")
    for i, (ratio, key) in enumerate(rows):
        y = row_label(svg, key, i)
        end = x(ratio)
        element(svg, "rect", x=min(x(1), end), y=y - 6, width=max(1, abs(x(1) - end)),
                height=12, rx=2, **{"class": "ext"})
        label(svg, end + (-5 if ratio < 1 else 5), y + 5, f"{ratio:.2f}×",
              "end" if ratio < 1 else "start")
    return svg


def read_profiles(path):
    rows = {}
    for line_text in path.read_text().splitlines():
        if not line_text.startswith("# Profile | "):
            continue
        _, name, stock, extension, *stages = line_text.split(" | ")
        stock, extension = float(stock), float(extension)
        shares = [float(stage) for stage in stages]
        if (name in rows or not all(math.isfinite(t) and t > 0 for t in (stock, extension))
                or len(shares) != 5 or not all(0 <= share <= 100 for share in shares)
                or not math.isclose(sum(shares), 100, abs_tol=0.00001)):
            raise ValueError(f"Invalid profile for {name}")
        rows[name] = (extension / stock, sum(shares[1:]) / sum(shares))
    return rows


def cost_parts(rows):
    svg, bottom = canvas("Building and checking each operation · multiples of stock CPU time", len(rows))
    element(svg, "style").text = """
    .check {fill: #f2a600} .reference {stroke: #24292f; stroke-dasharray: 3 3}
    @media (prefers-color-scheme: dark) {
      .check {fill: #d28e05} .reference {stroke: #e6edf3}
    }
    """
    step = max(1, math.ceil(max(ratio for ratio, _ in rows.values()) / 4))
    scale = (WIDTH - LEFT - 145) / (4 * step)

    def x(ratio):
        return LEFT + scale * ratio

    for cx, style, title in [(12, "ext", "building the result"), (171, "check", "checking it")]:
        element(svg, "rect", x=cx, y=42, width=14, height=12, **{"class": style})
        label(svg, cx + 20, 53, title)
    for ratio in range(0, 4 * step + 1, step):
        tick(svg, x(ratio), bottom, f"{ratio}×")
    for i, (name, (total, checking)) in enumerate(rows.items()):
        y = TOP + (i + 0.5) * ROW
        label(svg, LEFT - 12, y + 5, name, "end")
        split = x(total * (1 - checking))
        for start, end, style in [(LEFT, split, "ext"), (split, x(total), "check")]:
            element(svg, "rect", x=start, y=y - 6, width=end - start, height=12, **{"class": style})
        label(svg, x(total) + 6, y + 5, f"{total:.2f}× · {checking:.0%} checks", **{"font-size": 14})
    line(svg, x(1), TOP - 3, x(1), bottom, "reference")
    label(svg, x(1), TOP - 10, "1× stock OCCT", "middle")
    return svg


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("output_directory", type=Path)
    args = parser.parse_args()
    data = measurements(read_runs(args.results))
    charts = [("accuracy", accuracy(data)), ("cost", cost(data))]
    profiles = read_profiles(args.results)
    if profiles:
        charts.append(("cost-parts", cost_parts(profiles)))
    for name, chart in charts:
        ET.indent(chart)
        path = args.output_directory / f"operation-{name}.svg"
        path.write_text(ET.tostring(chart, encoding="unicode") + "\n")
