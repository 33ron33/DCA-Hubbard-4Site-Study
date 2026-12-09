#!/bin/bash
# Restore the 46 upstream DCA++ HDF5 test baselines that are omitted from this repository.
#
# The files are listed, with size, sha256 and git blob id, in DCA++/UPSTREAM_TEST_DATA_OMITTED.tsv. They are
# fetched from the exact upstream revision recorded there, checked against the recorded size and sha256, and
# written to their original locations under DCA++/. No other file is created or changed. The restored files
# match the pattern *.hdf5 in .gitignore, so they stay out of version control.
#
# They are needed only for upstream DCA++ tests (see build/README.md, "Upstream test data"). The study's
# executable and the regression tests of the three corrections (build/run_regression_tests.sh) do not use them.
#
# Usage:
#   build/restore_upstream_test_data.sh                      # download from GitHub (curl), verify, install
#   build/restore_upstream_test_data.sh --git DIR            # read blobs from a local clone of CompFUSE/DCA
#   build/restore_upstream_test_data.sh --only PATTERN       # restrict to listed paths matching PATTERN (grep -E)
#   build/restore_upstream_test_data.sh --check              # only report the state of the listed files
#   build/restore_upstream_test_data.sh --dest DIR           # target tree instead of DCA++/ (default: ../DCA++)
#
# An existing file with the recorded checksum is left alone; an existing file with a different checksum is
# reported and left unchanged unless --force is given.
set -euo pipefail

REV=1377e599f7463f01511d200d6c360767c50a9430
URL_BASE="https://raw.githubusercontent.com/CompFUSE/DCA/$REV"
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DEST="$REPO/DCA++"
LIST=""
GIT_DIR_SRC=""
ONLY=""
CHECK=0
FORCE=0

while [ $# -gt 0 ]; do
  case "$1" in
    --git)   GIT_DIR_SRC="$2"; shift 2 ;;
    --only)  ONLY="$2"; shift 2 ;;
    --dest)  DEST="$(cd "$2" && pwd)"; shift 2 ;;
    --list)  LIST="$2"; shift 2 ;;
    --check) CHECK=1; shift ;;
    --force) FORCE=1; shift ;;
    -h|--help) sed -n '2,22p' "$0"; exit 0 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done
LIST="${LIST:-$DEST/UPSTREAM_TEST_DATA_OMITTED.tsv}"
[ -f "$LIST" ] || { echo "list not found: $LIST" >&2; exit 2; }
head -1 "$LIST" | grep -q "git_blob_${REV:0:8}" || { echo "list does not refer to revision ${REV:0:8}" >&2; exit 2; }

if [ -n "$GIT_DIR_SRC" ]; then
  git -C "$GIT_DIR_SRC" cat-file -e "$REV^{commit}" 2>/dev/null \
    || { echo "$GIT_DIR_SRC does not contain revision $REV (git -C DIR fetch origin $REV)" >&2; exit 2; }
elif [ "$CHECK" = 0 ]; then
  command -v curl >/dev/null || { echo "curl not found; use --git DIR" >&2; exit 2; }
fi

TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT
n_ok=0; n_restored=0; n_missing=0; n_bad=0; n_fail=0

while IFS=$'\t' read -r path size sha blob; do
  [ "$path" = "path" ] && continue
  [ -n "$ONLY" ] && ! grep -qE -- "$ONLY" <<<"$path" && continue
  case "$path" in
    /*|*..*|*$'\n'*) echo "refusing unsafe path: $path" >&2; exit 3 ;;
    test/*.hdf5) ;;
    *) echo "refusing path outside test/*.hdf5: $path" >&2; exit 3 ;;
  esac
  target="$DEST/$path"
  if [ -f "$target" ]; then
    if [ "$(sha256sum "$target" | cut -d' ' -f1)" = "$sha" ]; then
      n_ok=$((n_ok + 1)); continue
    fi
    if [ "$FORCE" = 0 ] || [ "$CHECK" = 1 ]; then
      echo "DIFFERS  $path (left unchanged; --force to replace)"; n_bad=$((n_bad + 1)); continue
    fi
  elif [ "$CHECK" = 1 ]; then
    echo "MISSING  $path"; n_missing=$((n_missing + 1)); continue
  fi
  [ -d "$(dirname "$target")" ] || { echo "directory missing (not a DCA++ tree?): $(dirname "$path")" >&2; exit 3; }

  tmpf="$TMP/file"
  if [ -n "$GIT_DIR_SRC" ]; then
    git -C "$GIT_DIR_SRC" cat-file blob "$REV:$path" > "$tmpf" || { echo "FAILED   $path (git)"; n_fail=$((n_fail + 1)); continue; }
  else
    curl -fsSL --retry 3 -o "$tmpf" "$URL_BASE/$path" || { echo "FAILED   $path (download)"; n_fail=$((n_fail + 1)); continue; }
  fi
  got_size=$(stat -c %s "$tmpf"); got_sha=$(sha256sum "$tmpf" | cut -d' ' -f1)
  if [ "$got_size" != "$size" ] || [ "$got_sha" != "$sha" ]; then
    echo "FAILED   $path (size $got_size, sha256 $got_sha; expected $size, $sha)"; n_fail=$((n_fail + 1)); continue
  fi
  install -m 644 "$tmpf" "$target"
  echo "RESTORED $path"; n_restored=$((n_restored + 1))
done < "$LIST"

if [ "$CHECK" = 1 ]; then
  echo "present and verified: $n_ok; missing: $n_missing; different: $n_bad"
else
  echo "restored: $n_restored; already present and verified: $n_ok; left unchanged (different): $n_bad; failed: $n_fail"
fi
[ "$n_fail" = 0 ] && [ "$n_bad" = 0 ]
