#!/bin/sh
set -eu
cd "$(dirname "$0")"
if [ "${1:-}" = stop ]; then exec docker compose down; fi
exec docker compose up -d --build --wait
