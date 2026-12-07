#!/usr/bin/env bash
# Run from any directory. Install python-flint==0.8.0 and mpmath==1.3.0 first.
set -euo pipefail
cd "$(dirname "$0")/.."
python=${PYTHON:-python3}
features=${VOLFI_PROOF_FEATURES:-volfi_book}
tmpdir=$(mktemp -d)
trap 'rm -rf "$tmpdir"' EXIT

"$python" -m unittest discover -s scripts -p test_verify_volfi_b17.py
VOLFI_PROOF=1 cargo test --locked --release --features "$features" \
    --test experimental_adaptive_seeds volfi_book_b17_final_independent_reference_seams \
    -- --exact --nocapture > "$tmpdir/seam.txt"
"$python" scripts/verify_volfi_b17.py "$tmpdir/seam.txt" --expect 495
"$python" scripts/volfi_book_stress.py --prices-only --output "$tmpdir/stress-input.tsv"
cargo run --locked --release --features "$features" --example volfi_book_stress -- --proof-tsv \
    < "$tmpdir/stress-input.tsv" > "$tmpdir/stress.txt"
"$python" scripts/verify_volfi_b17.py "$tmpdir/stress.txt" --expect 832
