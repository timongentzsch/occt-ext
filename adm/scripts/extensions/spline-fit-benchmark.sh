#!/usr/bin/env bash
# Copyright (c) 2026 Timon Gentzsch
# SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
# Runs the spline-fit benchmark against this tree and against a stock OCCT build.
#   spline-fit-benchmark.sh FORK_BUILD STOCK_BASE_BUILD
# Both are native static Release builds with TKGeomAlgo; the stock one is of the base commit 83f9abe947.
set -euo pipefail

here="$(cd "$(dirname "$0")" && pwd)"
exec "$here/module-benchmark.sh" spline-fit "$@"
