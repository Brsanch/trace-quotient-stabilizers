#!/bin/sh
# Reproduces the replay and the PDF. Needs Python 3, pdfLaTeX (TeX Live) and Poppler (pdftotext).
set -eu
cd "$(dirname "$0")/.."
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 -I -B verify.py >"$tmp/results.txt"
diff -u expected.txt "$tmp/results.txt"
python3 -I -B check_distance.py >"$tmp/distance.txt"
diff -u expected_distance.txt "$tmp/distance.txt"
export SOURCE_DATE_EPOCH=1797249600
export FORCE_SOURCE_DATE=1
for n in init settle 1 2 3
do
    pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode -file-line-error -output-directory="$tmp" trace-quotients.tex >"$tmp/$n.out"
    case "$n" in
        init|settle) continue ;;
    esac
    cp "$tmp/trace-quotients.log" "$tmp/$n.log"
    python3 -I -B - "$tmp/$n.log" <<'PY'
import pathlib, re, sys
log = pathlib.Path(sys.argv[1]).read_text(errors="replace")
bad = re.findall(r"^.*(?:warning(?:[:\s]|$)|overfull|underfull|^!).*$", log, re.I | re.M)
if bad or "Output written on " not in log:
    raise SystemExit("Unclean TeX log\n" + "\n".join(bad))
PY
done
pdftotext "$tmp/trace-quotients.pdf" "$tmp/new.txt"
pdftotext trace-quotients.pdf "$tmp/shipped.txt"
diff "$tmp/shipped.txt" "$tmp/new.txt"
if cmp -s trace-quotients.pdf "$tmp/trace-quotients.pdf"; then
    echo "PDF bytes identical to the shipped PDF."
else
    echo "PDF text identical; bytes differ (expected on a different TeX installation)."
fi
python3 -I -B - <<'PY'
import re
from pathlib import Path
s = Path('trace-quotients.tex').read_text()
def keys(cmd):
    return {key for block in re.findall(r'\\'+cmd+r'(?:\[[^]]*\])?\{([^}]+)\}',s)
            for key in block.split(',')}
if keys('bibitem') != keys('cite') or keys('label') != (keys('ref') | keys('eqref')):
    raise SystemExit("Check reference and citation coverage")
PY
if grep -q '??' "$tmp/new.txt"; then
    echo "Unresolved PDF reference" >&2
    exit 1
fi
if command -v shasum >/dev/null 2>&1; then shasum -a 256 -c SHA256SUMS; else sha256sum -c SHA256SUMS; fi
echo "Replay matches, three clean TeX passes, references resolved, checksums verified."
