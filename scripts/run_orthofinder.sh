#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 2 ]]; then
  printf 'Usage: %s MANIFEST OUTPUT_DIR [additional plantm6a orthology run options]\n' "$0" >&2
  exit 2
fi

MANIFEST=$1
OUTPUT_DIR=$2
shift 2

exec plantm6a orthology run \
  --manifest "$MANIFEST" \
  --output-dir "$OUTPUT_DIR" \
  "$@"
