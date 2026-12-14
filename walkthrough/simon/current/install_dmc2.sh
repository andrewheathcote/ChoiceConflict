#!/bin/sh
# Install the current-route DMC2 (main at 2542b2b611886c0ee5b10089eb4ee22375f65b77, package DMC2 1.0.0) from its
# source tarball into its own library, as builds/install_builds.sh does for the historical EMC2 builds:
#   sh walkthrough/simon/current/install_dmc2.sh <path to DMC2_2542b2b6.tar.gz>
# The tarball is checked against current/DMC2_SOURCE.txt (MD5 and size) before installing. It is the git archive of that
# commit (README.md, "Current-DMC2 route", says where to obtain it). Writes <CC_LIB, default lib>/dmc2-2542b2b6/DMC2
# and DMC2_SHA.txt, and keeps a copy of the verified tarball there, against which guard.R compares the loaded namespace's
# R code (check_current.R, fit_current.R, diagnose_fit.R). Needs a POSIX sh (macOS, Linux; on Windows untested, e.g. the
# sh of Rtools or Git for Windows), R >= 4.4, a C++17 compiler and DMC2's CRAN dependencies (check_prereqs.R lists
# them); compiling takes a few minutes.
set -e
tarball=$1; [ -n "$tarball" ] && [ -f "$tarball" ] || { echo "usage: install_dmc2.sh <DMC2_2542b2b6.tar.gz>"; exit 2; }
here=$(cd "$(dirname "$0")" && pwd); root=$(cd "$here/../../.." && pwd); LIB=${CC_LIB:-$root/lib}
want_md5=$(awk -F= '$1 == "md5" {print $2}' "$here/DMC2_SOURCE.txt"); want_bytes=$(awk -F= '$1 == "bytes" {print $2}' "$here/DMC2_SOURCE.txt")
sha=$(awk -F= '$1 == "commit" {print $2}' "$here/DMC2_SOURCE.txt")
got_md5=$(Rscript --vanilla -e 'cat(tools::md5sum(commandArgs(TRUE)[1]))' "$tarball")
got_bytes=$(Rscript --vanilla -e 'cat(format(file.size(commandArgs(TRUE)[1]), scientific = FALSE))' "$tarball")
[ "$got_md5" = "$want_md5" ] && [ "$got_bytes" = "$want_bytes" ] || { echo "$tarball does not match DMC2_SOURCE.txt (md5 $got_md5, $got_bytes bytes): not installed"; exit 1; }
dest=$LIB/dmc2-$(echo "$sha" | cut -c1-8); [ -d "$dest/DMC2" ] && { echo "$dest/DMC2 exists: remove it to reinstall"; exit 1; }
mkdir -p "$dest"; tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
tar xzf "$tarball" -C "$tmp"
if R CMD INSTALL --no-test-load -l "$dest" "$tmp/DMC2" > "$dest/install.log" 2>&1; then
  echo "$sha" > "$dest/DMC2_SHA.txt"; cp "$tarball" "$dest/DMC2_$(echo "$sha" | cut -c1-8).tar.gz"
  echo "installed DMC2 $sha in $dest"
else
  echo "FAILED (see $dest/install.log)"; exit 1
fi
