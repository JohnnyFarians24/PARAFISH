#!/usr/bin/env bash
# Known vulnerabilities in the locked Python packages (plan 4.4). Fails on any that is not
# accepted, with its reason, in .github/pip-audit-ignore.txt. Needs: pip install pip-audit
set -euo pipefail
cd "$(dirname "$0")/.."
ignored=()
while read -r id _; do
  case "$id" in ''|'#'*) continue ;; esac
  ignored+=(--ignore-vuln "$id")
done < .github/pip-audit-ignore.txt
for lock in requirements.lock requirements-dev.lock docs/requirements.lock; do
  echo "== $lock"
  pip-audit -r "$lock" --require-hashes --disable-pip "${ignored[@]}"
done
