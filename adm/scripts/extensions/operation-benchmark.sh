#!/usr/bin/env bash
# Copyright (c) 2026 Timon Gentzsch
# SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
# Whole-operation comparison of TKAlgoExt with stock OCCT (see operation-benchmark.cxx).
#   operation-benchmark.sh NATIVE_BUILD_DIRECTORY [GROUP [INPUT_FILTER]]
# NATIVE_BUILD_DIRECTORY is a static Release build of this tree with the toolkits TKAlgoExt,
# TKGeomAlgo, TKMesh, TKFillet, TKOffset, TKHLR and TKBO built (their dependencies come along).
# Use the comparison group for the accuracy and cost charts.
# Requires a C++17 compiler. Prints one row per operation, input and implementation.
set -euo pipefail
build="${1:?usage: operation-benchmark.sh NATIVE_BUILD_DIRECTORY}"
shift
here="$(cd "$(dirname "$0")" && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
"$here/compile-benchmark.sh" "$build" "$here/operation-benchmark.cxx" "$work/operation-benchmark"
"$work/operation-benchmark" "$@"
