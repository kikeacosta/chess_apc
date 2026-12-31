#!/bin/bash
# Header tags of one Lumbra archive, one line per game; nothing is unpacked to disk.
# Usage: py/lumbra_headers.sh ARCHIVES/LumbrasGigabase_OTB_1990-1999.7z OUT/lumbra/1990-1999.tsv.gz
set -o pipefail
/c/Windows/System32/tar.exe -xOf "$1" | LC_ALL=C grep -a '^\[' | LC_ALL=C awk -f "$(dirname "$0")/lumbra_headers.awk" | gzip -1 > "$2"
