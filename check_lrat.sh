#!/usr/bin/env bash
# usage: check_lrat.sh OUTPREFIX   (existing OUTPREFIX.cnf and OUTPREFIX.drat)
set -euo pipefail
out=${1:?usage: check_lrat.sh OUTPREFIX}
DRAT_TRIM=${DRAT_TRIM:-drat-trim}
CAKE_LPR=${CAKE_LPR:-cake_lpr}
command -v "$DRAT_TRIM" >/dev/null || { echo "Missing drat-trim; set DRAT_TRIM or add it to PATH" >&2; exit 1; }
command -v "$CAKE_LPR" >/dev/null || { echo "Missing cake_lpr; set CAKE_LPR or add it to PATH" >&2; exit 1; }
[[ -f "$out.cnf" && -f "$out.drat" ]] || { echo "Missing CNF or DRAT proof" >&2; exit 1; }
# Never accept a stale LRAT proof.
rm -f -- "$out.lrat"
"$DRAT_TRIM" "$out.cnf" "$out.drat" -L "$out.lrat" -t "${DRAT_TIMEOUT:-50000}" > "$out.drattrim.log" 2>&1
tr '\r' '\n' < "$out.drattrim.log" | grep -Fx 's VERIFIED'
[[ -s "$out.lrat" ]] || { echo "Missing LRAT proof" >&2; exit 1; }
"$CAKE_LPR" --CML_HEAP_SIZE="${CML_HEAP_SIZE:-3000}" --CML_STACK_SIZE="${CML_STACK_SIZE:-1000}" "$out.cnf" "$out.lrat" > "$out.cake.log" 2>&1
tr '\r' '\n' < "$out.cake.log" | grep -Fx 's VERIFIED UNSAT'
