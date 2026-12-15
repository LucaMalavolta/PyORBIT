#!/bin/bash
# Copy this tree (code and tests, no git data) to $DEV/snapshots/NAME and print the path, so that a test started on a
# compute node keeps reading one fixed version while the tree is edited.
#     tests_fast/snapshot.sh NAME
. "$(dirname "$(readlink -f "$0")")/env.sh"
dst=$DEV/snapshots/$1
mkdir -p "$dst" && rsync -a --delete --exclude .git --exclude __pycache__ --exclude .numba_cache "$TREE/" "$dst/" && echo "$dst"
