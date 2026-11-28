#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/autoref_common.sh"
run_autoref "$HERE" "${COMMON[@]}" --precision-gate=strict --denovo-concordance "${OUTPUTS[@]}"
