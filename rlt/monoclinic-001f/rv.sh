#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
ws="$1"
function rv_run() { python3 -B -m rlt_rv "$@"; }
rv_run init "$ws" --requirements "$here/requirements.json"
rv_run -w "$ws" import submission "$here/submission" --reviewer codex
rv_run -w "$ws" import checks "$here/checks.json"
rv_run -w "$ws" validate
rv_run -w "$ws" reconcile --allow-exec
rv_run -w "$ws" report
cat "$ws/reports/matrix.tsv"
