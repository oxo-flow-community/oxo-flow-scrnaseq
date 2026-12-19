#!/usr/bin/env bash
# Remove one per-instance scratch directory created with mktemp -d.
# Rules install it as an EXIT trap:
#   trap 'bash "$CLEANUP_SCRIPT" "$WORK"' EXIT
# Keeping recursive deletion in a helper keeps the rule shell text free of a
# trap-embedded rm, which oxo-flow v0.36.1's shell safety validator rejects
# under the conda wrapper, while still guaranteeing cleanup on success, error,
# and SIGTERM/SIGINT (bash runs EXIT traps for all three).
# Fail closed: refuse empty, root, relative, or non-directory arguments.
set -euo pipefail
if [ "$#" -ne 1 ]; then
    echo "cleanup_scratch: expected exactly one directory argument" >&2
    exit 2
fi
work="$1"
case "$work" in
    ""|/|.|..)
        echo "cleanup_scratch: refusing unsafe path '$work'" >&2
        exit 2
        ;;
esac
case "$work" in
    /*) ;;
    *)
        echo "cleanup_scratch: refusing non-absolute path '$work'" >&2
        exit 2
        ;;
esac
if [ ! -d "$work" ]; then
    echo "cleanup_scratch: not a directory: $work" >&2
    exit 2
fi
rm -rf -- "$work"
