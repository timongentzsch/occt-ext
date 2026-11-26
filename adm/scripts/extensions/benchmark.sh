#!/usr/bin/env bash
# Copyright (c) 2026 Timon Gentzsch
# SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
# Build this revision with native CMake first, then pass its build directory.
set -euo pipefail
build="$(cd "${1:?Usage: benchmark.sh BUILD_DIRECTORY}" && pwd)"
here="$(cd "$(dirname "$0")" && pwd)"
"$here/compile-benchmark.sh" "$build" "$here/benchmark.cxx" "$build/extensions-benchmark"
"$build/extensions-benchmark"
