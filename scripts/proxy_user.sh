#!/usr/bin/env bash
# Plan 4.3: who may open PARAFISH through the HTTPS proxy.
#
#   scripts/proxy_user.sh add <name>       asks for the password (also changes an existing one)
#   scripts/proxy_user.sh remove <name>
#   scripts/proxy_user.sh list
#
# Only a hash of each password is kept, in $HOST_PROXY_DIR/users (default data/proxy/users).
# The password is read without showing it and never appears in a command line.
set -euo pipefail
cd "$(dirname "$0")/.."
umask 077

setting() {  # from the environment, else from .env, else the default
  local value="${!1:-}"
  if [ -z "$value" ] && [ -f .env ]; then
    value=$(sed -n "s/^$1=//p" .env | tail -1 | tr -d '\r' | sed 's/[[:space:]]*$//')
  fi
  printf '%s' "${value:-$2}"
}

usage() { sed -n '4,6p' "$0" | sed 's/^# *//' >&2; exit 2; }
fail() { echo "$1" >&2; exit 1; }

folder=$(setting HOST_PROXY_DIR ./data/proxy)
users="$folder/users"
# PARAFISH_CADDY: a caddy program to use instead of the container (tests).
caddy() {
  if [ -n "${PARAFISH_CADDY:-}" ]; then "$PARAFISH_CADDY" "$@"; else docker compose run --rm -T --no-deps proxy caddy "$@"; fi
}
restart() {
  [ -n "${PARAFISH_CADDY:-}" ] && return 0
  if [ -n "$(docker compose ps -q proxy 2>/dev/null)" ]; then
    docker compose restart proxy >/dev/null 2>&1 || fail "Saved, but the proxy did not restart: docker compose restart proxy"
  fi
}
without() { grep -v "^$1 " "$users" || true; }

command="${1:-}"; name="${2:-}"
case "$command" in
  add|remove)
    [ $# -eq 2 ] || usage
    [[ "$name" =~ ^[A-Za-z0-9][A-Za-z0-9._@-]{0,63}$ ]] || fail "The name can have letters, digits and . _ @ - (no spaces or accents)."
    ;;
  list) ;;
  *) usage ;;
esac

mkdir -p "$folder/data" "$folder/config" "$folder/certs"
touch "$users"

case "$command" in
  list)
    cut -d' ' -f1 "$users"
    ;;
  remove)
    grep -q "^$name " "$users" || fail "$name is not in the list."
    without "$name" > "$users.new"
    mv "$users.new" "$users"
    restart
    echo "$name can no longer log in."
    ;;
  add)
    if [ -t 0 ]; then
      read -rsp "Password for $name (12 characters or more): " password; echo >&2
      read -rsp "Again: " again; echo >&2
      [ "$password" = "$again" ] || fail "The two are different. Nothing was changed."
    else
      IFS= read -r password || true
    fi
    [ "${#password}" -ge 12 ] || fail "The password needs 12 characters or more. Nothing was changed."
    # bcrypt reads 72 bytes and no more.
    [ "$(printf '%s' "$password" | wc -c)" -le 72 ] || fail "The password is too long (72 bytes at most). Nothing was changed."
    hash=$(printf '%s\n' "$password" | caddy hash-password | tr -d '\r' | tail -1)
    [[ "$hash" =~ ^\$2[aby]\$[0-9]{2}\$[./A-Za-z0-9]{53}$ ]] || fail "The password could not be hashed. Nothing was changed."
    { without "$name"; printf '%s %s\n' "$name" "$hash"; } > "$users.new"
    mv "$users.new" "$users"
    restart
    echo "$name can log in."
    ;;
esac
