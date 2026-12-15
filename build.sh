#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

# Prefer the local release preset when available on this machine.
presets=$(cmake --list-presets=configure)
preset=default
if grep -Eq '^[[:space:]]*"release"([[:space:]]|$)' <<< "$presets"; then
    preset=release
fi

cmake --preset "$preset"
cmake --build --preset "$preset"
