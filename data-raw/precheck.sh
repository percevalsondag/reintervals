#!/bin/sh
# data-raw/precheck.sh -- pre-commit name check of the package repository.
# Reads two lists kept outside the repository (so the names never enter it):
#   ${REINTERVALS_PRECHECK_TERMS:-$HOME/.config/reintervals-precheck/terms.txt}
#     one name per line, a fixed string matched case-insensitively anywhere
#     (the same list as the study repository's precheck);
#   ${REINTERVALS_PRECHECK_WORDS:-$HOME/.config/reintervals-precheck/words.txt}
#     one name per line, matched case-insensitively as a WHOLE WORD (for short
#     names that occur inside ordinary identifiers, e.g. a three-letter
#     vendor name inside a base R argument name); a hyphen or punctuation
#     delimits a word.
# Blank lines and surrounding whitespace are ignored. Searches every tracked
# file and every untracked file that is not ignored, plus the message of the
# last commit, and fails (exit 1) on any match.
# Exit: 0 pass, 1 match found, 2 setup error (a list missing or empty).
# Run from the package root:  sh data-raw/precheck.sh
set -u
TERMS=${REINTERVALS_PRECHECK_TERMS:-$HOME/.config/reintervals-precheck/terms.txt}
WORDS=${REINTERVALS_PRECHECK_WORDS:-$HOME/.config/reintervals-precheck/words.txt}
cd "$(dirname "$0")/.." || exit 2
[ -f DESCRIPTION ] || { echo "precheck: run from the package repository" >&2; exit 2; }
tmp=$(mktemp -d "${TMPDIR:-/tmp}/precheck.XXXXXX") || exit 2
trap 'rm -rf "$tmp"' EXIT
for f in "$TERMS" "$WORDS"; do
  [ -f "$f" ] || { echo "precheck: list not found: $f" >&2; exit 2; }
done
clean() { sed -e 's/\r$//' -e 's/^[[:space:]]*//' -e 's/[[:space:]]*$//' "$1" | grep -v '^$'; }
clean "$TERMS" > "$tmp/terms"; clean "$WORDS" > "$tmp/words"
nt=$(grep -c . "$tmp/terms"); nw=$(grep -c . "$tmp/words")
[ "$nt" -gt 0 ] && [ "$nw" -gt 0 ] || { echo "precheck: a list is empty" >&2; exit 2; }
{ git ls-files; git ls-files --others --exclude-standard; } | sort -u > "$tmp/files"
git log -1 --format=%B > "$tmp/last-commit-message" 2>/dev/null
echo "$tmp/last-commit-message" >> "$tmp/files"
fail=0
while IFS= read -r f; do
  [ -f "$f" ] || continue
  if grep -qaiF -f "$tmp/terms" "$f" || grep -qaiw -f "$tmp/words" "$f"; then
    fail=1
    { grep -naiF -f "$tmp/terms" "$f"; grep -naiw -f "$tmp/words" "$f"; } |
      cut -c1-200 | sed "s|^|$f:|"
  fi
done < "$tmp/files"
if [ "$fail" -ne 0 ]; then echo "precheck FAILED"; exit 1; fi
echo "precheck passed: $nt name(s) and $nw word(s), $(grep -c . "$tmp/files") files"
