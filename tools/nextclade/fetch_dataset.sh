#!/usr/bin/env bash
set -euo pipefail

OUT_DIR="${1:-db/nextclade}"
TAG="${2:-}"
TAG_ARG=()
if [ -n "$TAG" ]; then
    TAG_ARG=(--tag "$TAG")
fi

mkdir -p "$OUT_DIR"
echo "Fetching nextstrain/sars-cov-2 -> ${OUT_DIR}"
nextclade dataset get \
    --name "nextstrain/sars-cov-2" \
    "${TAG_ARG[@]}" \
    --output-dir "${OUT_DIR}"

echo "Done. Pass --nextclade_dir ${OUT_DIR} to COVtoFHIR."
