#!/usr/bin/env bash
# Copyright (c) 2026 Timon Gentzsch
# SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
set -euo pipefail
build="$(cd "${1:?Usage: utilities.sh BUILD_DIRECTORY}" && pwd)"
here="$(cd "$(dirname "$0")" && pwd)"
"$here/compile-benchmark.sh" "$build" "$here/utilities.cxx" "$build/extensions-utilities"
"$build/extensions-utilities"
