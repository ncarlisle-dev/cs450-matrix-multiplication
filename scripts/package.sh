#!/usr/bin/env bash
#
# Builds the submission archive required by the project handout: a single
# top-level directory named CS550_project_NAME containing the source only,
# with no binaries or other compiled output.
#
# Usage:
#   ./scripts/package.sh <nau-username>

set -euo pipefail

if [ $# -ne 1 ]; then
    echo "usage: $0 <nau-username>" >&2
    exit 1
fi

NAME="$1"
DIR="CS550_project_${NAME}"
ARCHIVE="${DIR}.tar.gz"

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$REPO_ROOT"

# Compiled output must not ship.
make clean >/dev/null 2>&1 || true

STAGE="$(mktemp -d)"
trap 'rm -rf "$STAGE"' EXIT
mkdir -p "$STAGE/$DIR"

for item in src include scripts docs makefile README.md LICENSE; do
    [ -e "$item" ] && cp -r "$item" "$STAGE/$DIR/"
done

# Belt and braces: drop anything compiled, VCS metadata, or generated.
find "$STAGE/$DIR" \
    \( -name '*.o' -o -name '*.d' -o -name '*.a' -o -name '*.so' \
       -o -name '*.gz' -o -name 'results.csv' -o -name 'verification.csv' \
       -o -name 'cachegrind.out.*' -o -name '.git*' \) \
    -exec rm -rf {} + 2>/dev/null || true
rm -rf "$STAGE/$DIR/build"

rm -f "$ARCHIVE"
tar -czf "$ARCHIVE" -C "$STAGE" "$DIR"

echo "wrote $ARCHIVE"
echo
echo "contents:"
tar -tzf "$ARCHIVE" | sed 's/^/  /'

echo
if tar -tzf "$ARCHIVE" | grep -qE '\.(o|d|a|so)$|/build/|mat_mult_prog'; then
    echo "WARNING: archive appears to contain compiled output" >&2
    exit 1
fi
echo "check: no binaries or compiled output found"

TOP=$(tar -tzf "$ARCHIVE" | cut -d/ -f1 | sort -u)
if [ "$(echo "$TOP" | wc -l)" -ne 1 ]; then
    echo "WARNING: archive has more than one top-level entry:" >&2
    echo "$TOP" >&2
    exit 1
fi
echo "check: single top-level directory '$TOP'"
