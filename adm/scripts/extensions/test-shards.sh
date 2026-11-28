#!/usr/bin/env bash
# Copyright (c) 2026 Timon Gentzsch
# SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
# Run GoogleTest in parallel. Each shard has its own working directory and log.
set -euo pipefail
binary="${1:?usage: test-shards.sh GTEST_BINARY OUTPUT_DIRECTORY [GTEST_FLAGS...]}"
output="${2:?supply the output directory}"
shift 2
binary="$(cd "$(dirname "$binary")" && pwd)/$(basename "$binary")"
[[ -x "$binary" ]] || { echo "Missing GoogleTest executable: $binary" >&2; exit 2; }
export GTEST_TOTAL_SHARDS="${GTEST_TOTAL_SHARDS:-4}"
[[ "$GTEST_TOTAL_SHARDS" =~ ^[1-9][0-9]*$ ]] || { echo "GTEST_TOTAL_SHARDS must be positive" >&2; exit 2; }
mkdir -p "$output"
run=$(mktemp -d "$output/gtest.XXXXXXXX")
echo "GoogleTest logs in $run"

pids=()
for ((i=0; i<GTEST_TOTAL_SHARDS; i++)); do
  shard="$run/$i"
  mkdir "$shard"
  (cd "$shard" && GTEST_SHARD_INDEX="$i" exec "$binary" "$@") >"$shard/gtest.log" 2>&1 &
  pids+=("$!")
done

status=0
for i in "${!pids[@]}"; do
  if ! wait "${pids[i]}"; then
    echo "Shard $i failed. See $run/$i/gtest.log" >&2
    tail -n 20 "$run/$i/gtest.log" >&2
    status=1
  fi
done
exit "$status"
