#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
case "$#" in
    0) exec python reproduce.py quick ;;
    1) if [[ "$1" == "--replay" ]]; then exec python reproduce.py replay; fi ;;
esac
echo 'Usage: bash verify.sh [--replay]' >&2
exit 2
