#!/usr/bin/env bash
# Copyright (c) 2026 Timon Gentzsch
# SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
# Compile a standalone driver against the static toolkits in a native OCCT build.
set -euo pipefail

build="${1:?Usage: compile-benchmark.sh BUILD SOURCE OUTPUT [CXX_FLAGS...]}"
source_file="${2:?Supply the driver source}"
output="${3:?Supply the output path}"
shift 3
archives=()
while IFS= read -r archive; do
  archives+=("$archive")
done < <(find "$build" -type f -name 'libTK*.a' -print | LC_ALL=C sort)
if [[ ${#archives[@]} -eq 0 ]]; then
  echo "No static OCCT archives in $build" >&2
  exit 1
fi
# Apple's linker already searches archives repeatedly. ELF linkers need an explicit group.
if [[ "$(uname -s)" != Darwin ]]; then
  archives=(-Wl,--start-group "${archives[@]}" -Wl,--end-group -ldl)
fi
"${CXX:-c++}" -std=c++17 -O3 "$@" -I"$build/include/opencascade" "$source_file" \
  "${archives[@]}" -pthread -o "$output"
