#!/usr/bin/env bash
# Copy the SwissProt reference map into www/public/, gzipped.
#
# Produce it first, from the crate folder, with the encoder the site ships. The flat file
# (uniprot_sprot.dat.gz, from ftp.uniprot.org) is streamed, never unpacked to disk:
#   gunzip -c ../../www/public/esm2_umap_encoder.bpkz > model/generated/esm2_umap_encoder.bpk
#   zcat <path>/uniprot_sprot.dat.gz | cargo run --release --bin train_umap -- reference --dat -
# Run both again after retraining the encoder: the map is valid only with the encoder that drew it.

set -euo pipefail
cd "$(dirname "$0")/.."

SRC="${1:-model/generated/esm2_swissprot_reference.json}"
DEST="../../www/public/esm2_swissprot_reference.json.gz"

if [ ! -f "$SRC" ]; then
    echo "$SRC not found; produce it with train_umap reference first (see this script's header)" >&2
    exit 1
fi

mkdir -p "$(dirname "$DEST")"
gzip -9 -c "$SRC" > "$DEST.tmp"
mv "$DEST.tmp" "$DEST"

printf 'staged %s\n  raw     %s\n  gzipped %s\n' \
    "$DEST" "$(du -h "$SRC" | cut -f1)" "$(du -h "$DEST" | cut -f1)"
