#!/usr/bin/env bash
# Safety tests for test/lib_preserve.sh and its wiring in test/run.sh.
# Runs entirely in private mktemp sandboxes; never touches the real tree.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
LIB="$ROOT/test/lib_preserve.sh"
RUN="$ROOT/test/run.sh"
SANDBOX="$(mktemp -d "${TMPDIR:-/tmp}/oxo-preserve-test.XXXXXX")"
REAL_MKTEMP="$(command -v mktemp)"
trap 'chmod -R u+rwX "$SANDBOX" 2>/dev/null || true; rm -rf "$SANDBOX"' EXIT

fail() { echo "FAIL: $*" >&2; exit 1; }
note() { echo "note: $*" >&2; }

# 1. Static wiring: run.sh sources the helper, preserves before its first
#    cleanup, restores from an EXIT trap, and does not mask restore failures.
grep -qE '^[[:space:]]*source[[:space:]]+test/lib_preserve\.sh|^[[:space:]]*\.[[:space:]]+test/lib_preserve\.sh' "$RUN" \
    || fail "test/run.sh does not source test/lib_preserve.sh"
preserve_line=$(grep -nE '^[[:space:]]*preserve_outputs[[:space:]]' "$RUN" | head -1 | cut -d: -f1 || true)
[ -n "$preserve_line" ] || fail "test/run.sh does not call preserve_outputs"
rm_line=$(grep -nE '^[[:space:]]*rm[[:space:]]+-rf[[:space:]].*(results|\.oxo-flow|logs|refs)' "$RUN" | head -1 | cut -d: -f1 || true)
[ -n "$rm_line" ] || fail "expected destructive cleanup line not found in test/run.sh"
[ "$preserve_line" -lt "$rm_line" ] || fail "preserve_outputs (line $preserve_line) must precede rm -rf (line $rm_line)"
grep -qE 'restore_outputs' "$RUN" || fail "test/run.sh does not call restore_outputs"
grep -qE 'trap .*EXIT' "$RUN" || fail "test/run.sh has no EXIT trap restoring outputs"
if grep -qE 'restore_outputs[[:space:]]*\|\|[[:space:]]*true' "$RUN"; then
    fail "test/run.sh masks restore_outputs failures with '|| true'"
fi

# 2. Unit: preserve moves all four dirs out; restore brings originals back,
#    removes test-generated files, and leaves no backup/staging directory.
mkdir -p "$SANDBOX/repo/results/sub" "$SANDBOX/repo/.oxo-flow" "$SANDBOX/repo/logs" "$SANDBOX/repo/refs"
printf 'keep-a\n' > "$SANDBOX/repo/results/sub/out.txt"
printf 'keep-b\n' > "$SANDBOX/repo/.oxo-flow/state"
printf 'keep-c\n' > "$SANDBOX/repo/logs/run.log"
printf 'keep-d\n' > "$SANDBOX/repo/refs/index"
(
    cd "$SANDBOX/repo"
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs results .oxo-flow logs refs
    [ ! -e results ] && [ ! -e .oxo-flow ] && [ ! -e logs ] && [ ! -e refs ] \
        || { echo "preserve did not move dirs aside" >&2; exit 1; }
    mkdir -p results .oxo-flow logs refs
    printf 'test\n' > results/new.txt
    restore_outputs
    [ "$(cat results/sub/out.txt)" = "keep-a" ] || { echo "results not restored" >&2; exit 1; }
    [ "$(cat .oxo-flow/state)" = "keep-b" ] || { echo ".oxo-flow not restored" >&2; exit 1; }
    [ "$(cat logs/run.log)" = "keep-c" ] || { echo "logs not restored" >&2; exit 1; }
    [ "$(cat refs/index)" = "keep-d" ] || { echo "refs not restored" >&2; exit 1; }
    [ ! -e results/new.txt ] || { echo "test-generated output not removed" >&2; exit 1; }
    [ -z "$OXO_PRESERVE_BACKUP" ] || { echo "backup path not cleared" >&2; exit 1; }
)
if find "$SANDBOX" -maxdepth 1 -name '.oxo-test-backup.*' | grep -q .; then
    fail "backup directory left behind"
fi
if find "$SANDBOX/repo" -name '.oxo-restore.*' | grep -q .; then
    fail "restore staging directory left behind"
fi

# 2b. Nested preserve paths are stored/restored by their relative path, never
#     collapsed to a basename that could delete or shadow unrelated data.
mkdir -p "$SANDBOX/nested/repo/sub/results" "$SANDBOX/nested/repo/results"
printf 'nested-orig\n' > "$SANDBOX/nested/repo/sub/results/orig.txt"
printf 'unrelated\n' > "$SANDBOX/nested/repo/results/other.txt"
(
    cd "$SANDBOX/nested/repo"
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs ./sub/results/
    [ ! -e sub/results ] || { echo "nested path not moved" >&2; exit 1; }
    mkdir -p sub/results
    printf 'test-generated\n' > sub/results/new.txt
    restore_outputs
    [ "$(cat sub/results/orig.txt)" = "nested-orig" ] \
        || { echo "nested path not restored to original location" >&2; exit 1; }
    [ ! -e sub/results/new.txt ] || { echo "nested test output not removed" >&2; exit 1; }
    [ "$(cat results/other.txt)" = "unrelated" ] \
        || { echo "unrelated top-level results/ was deleted or modified" >&2; exit 1; }
    [ ! -e results/orig.txt ] || { echo "nested original restored to wrong basename path" >&2; exit 1; }
    [ -z "$OXO_PRESERVE_BACKUP" ] || { echo "nested backup path not cleared" >&2; exit 1; }
)
if find "$SANDBOX/nested" -maxdepth 2 -name '.oxo-test-backup.*' | grep -q .; then
    fail "nested backup directory left behind"
fi
if find "$SANDBOX/nested/repo" -name '.oxo-restore.*' | grep -q .; then
    fail "nested restore staging directory left behind"
fi

# 3. Missing paths are a no-op and leave no backup dir.
mkdir -p "$SANDBOX/empty"
(
    cd "$SANDBOX/empty"
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs results .oxo-flow logs refs
    restore_outputs
    [ -z "$OXO_PRESERVE_BACKUP" ] || { echo "backup created for missing dirs" >&2; exit 1; }
)
if find "$SANDBOX" -maxdepth 1 -name '.oxo-test-backup.*' | grep -q .; then
    fail "backup directory created for missing paths"
fi

# 4. Unsupported paths (absolute, traversal, dot components, empty) fail
#    closed before anything is moved; a valid path earlier in the same call
#    is also left untouched.
mkdir -p "$SANDBOX/invalid/repo/results" "$SANDBOX/invalid/repo/sub"
printf 'safe\n' > "$SANDBOX/invalid/repo/results/orig.txt"
printf 'safe-sub\n' > "$SANDBOX/invalid/repo/sub/keep.txt"
for bad in "../outside" "$SANDBOX/invalid/abs" "sub/../results" "." "./" "a//b" "" "sub/./results"; do
    set +e
    (
        cd "$SANDBOX/invalid/repo"
        # shellcheck disable=SC1090
        source "$LIB"
        preserve_outputs "$bad"
    ) >/dev/null 2>&1
    rc=$?
    set -e
    [ "$rc" -ne 0 ] || fail "unsupported preserve path accepted: '$bad'"
    [ "$(cat "$SANDBOX/invalid/repo/results/orig.txt")" = "safe" ] \
        || fail "unsupported path damaged results/ (bad='$bad')"
    [ ! -e "$SANDBOX/invalid/repo/results.orig" ] || fail "unexpected backup artifact"
done
set +e
(
    cd "$SANDBOX/invalid/repo"
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs results ../outside
) >/dev/null 2>&1
rc=$?
set -e
[ "$rc" -ne 0 ] || fail "mixed valid+traversal call accepted"
[ "$(cat "$SANDBOX/invalid/repo/results/orig.txt")" = "safe" ] \
    || fail "mixed valid+traversal call moved results/ before validation"
for pair in "results results" "sub sub/results" "sub/results sub"; do
    set -- $pair
    set +e
    (
        cd "$SANDBOX/invalid/repo"
        # shellcheck disable=SC1090
        source "$LIB"
        preserve_outputs "$1" "$2"
    ) >/dev/null 2>&1
    rc=$?
    set -e
    [ "$rc" -ne 0 ] || fail "overlapping preserve paths accepted: $pair"
    [ "$(cat "$SANDBOX/invalid/repo/results/orig.txt")" = "safe" ] \
        || fail "overlapping paths moved results/ before validation: $pair"
done
if find "$SANDBOX/invalid" -maxdepth 2 -name '.oxo-test-backup.*' | grep -q .; then
    fail "backup directory created for invalid paths"
fi

# 5. Failure status is preserved and originals are restored via the EXIT trap.
mkdir -p "$SANDBOX/repo-fail/results"
printf 'keep-fail\n' > "$SANDBOX/repo-fail/results/orig.txt"
set +e
(
    cd "$SANDBOX/repo-fail"
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs results
    cleanup_on_exit() {
        local rc=$?
        local restore_rc=0
        restore_outputs || restore_rc=$?
        if [ "$restore_rc" -ne 0 ]; then
            echo "ERROR: failed to restore preserved outputs (restore rc=$restore_rc)" >&2
            if [ "$rc" -eq 0 ]; then rc=$restore_rc; fi
        fi
        exit "$rc"
    }
    trap cleanup_on_exit EXIT
    rm -rf results
    mkdir -p results
    printf 'partial\n' > results/partial.txt
    exit 7
)
rc=$?
set -e
[ "$rc" -eq 7 ] || fail "failure exit status was not preserved (got $rc)"
[ "$(cat "$SANDBOX/repo-fail/results/orig.txt")" = "keep-fail" ] \
    || fail "originals not restored on non-zero exit"
[ ! -e "$SANDBOX/repo-fail/results/partial.txt" ] \
    || fail "partial test output leaked after failure restore"

# 6. Backup failure must not delete the original directory. Deterministic,
#    root-safe: a failing mktemp makes backup creation fail everywhere.
mkdir -p "$SANDBOX/nobackup/repo/results" "$SANDBOX/nobackup/bin" "$SANDBOX/nobackup/tmp"
printf 'keep-safe\n' > "$SANDBOX/nobackup/repo/results/safe.txt"
cat > "$SANDBOX/nobackup/bin/mktemp" <<'EOF'
#!/bin/sh
echo "injected mktemp failure" >&2
exit 1
EOF
chmod +x "$SANDBOX/nobackup/bin/mktemp"
set +e
(
    cd "$SANDBOX/nobackup/repo"
    export PATH="$SANDBOX/nobackup/bin:$PATH"
    hash -r
    export TMPDIR="$SANDBOX/nobackup/tmp"
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs results
) 2>"$SANDBOX/nobackup/err.txt"
backup_rc=$?
set -e
[ "$backup_rc" -ne 0 ] || fail "preserve_outputs succeeded despite backup failure"
grep -q "could not create a backup directory" "$SANDBOX/nobackup/err.txt" \
    || fail "backup failure diagnostic missing"

[ "$(cat "$SANDBOX/nobackup/repo/results/safe.txt")" = "keep-safe" ] \
    || fail "original deleted despite backup failure"
if find "$SANDBOX/nobackup" -maxdepth 2 -name '.oxo-test-backup.*' | grep -q .; then
    fail "backup directory left behind after backup failure"
fi

# 6b. Copy-fallback failure to remove the original must also fail closed and
#     leave the original in place (deterministic mv/rm failure wrappers).
mkdir -p "$SANDBOX/copyfail/repo/results" "$SANDBOX/copyfail/bin"
printf 'keep-copyfail\n' > "$SANDBOX/copyfail/repo/results/orig.txt"
cat > "$SANDBOX/copyfail/bin/mv" <<'EOF'
#!/bin/sh
echo "injected mv failure" >&2
exit 1
EOF
cat > "$SANDBOX/copyfail/bin/rm" <<'EOF'
#!/bin/sh
echo "injected rm failure" >&2
exit 1
EOF
chmod +x "$SANDBOX/copyfail/bin/mv" "$SANDBOX/copyfail/bin/rm"
set +e
(
    cd "$SANDBOX/copyfail/repo"
    export PATH="$SANDBOX/copyfail/bin:$PATH"
    hash -r
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs results
) 2>"$SANDBOX/copyfail/err.txt"
copyfail_rc=$?
set -e
[ "$copyfail_rc" -ne 0 ] || fail "preserve_outputs succeeded despite copy-fallback rm failure"
[ "$(cat "$SANDBOX/copyfail/repo/results/orig.txt")" = "keep-copyfail" ] \
    || fail "copy-fallback rm failure deleted/changed original"
grep -q "could not remove it before test cleanup" "$SANDBOX/copyfail/err.txt" \
    || fail "copy-fallback rm failure diagnostic missing"

# 7a. Restore failure is fail-closed: return nonzero, keep backup intact, do
#     not delete the current target, and report where the backup lives. A
#     deterministic mktemp wrapper fails restore staging (root-safe).
mkdir -p "$SANDBOX/restore-fail/repo/results" "$SANDBOX/restore-fail/bin"
printf 'restore-orig\n' > "$SANDBOX/restore-fail/repo/results/orig.txt"
cat > "$SANDBOX/restore-fail/bin/mktemp" <<EOF
#!/bin/sh
case "\$*" in
    *.oxo-restore.*) echo "injected restore mktemp failure" >&2; exit 1 ;;
esac
exec "$REAL_MKTEMP" "\$@"
EOF
chmod +x "$SANDBOX/restore-fail/bin/mktemp"
(
    cd "$SANDBOX/restore-fail/repo"
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs results
    mkdir -p results
    printf 'partial\n' > results/partial.txt
    SAVED_PATH="$PATH"
    export PATH="$SANDBOX/restore-fail/bin:$PATH"
    hash -r
    set +e
    restore_outputs >"$SANDBOX/restore-fail/out.txt" 2>&1
    rc=$?
    set -e
    [ "$rc" -ne 0 ] || { echo "restore failure returned 0" >&2; cat "$SANDBOX/restore-fail/out.txt" >&2; exit 1; }
    [ -n "$OXO_PRESERVE_BACKUP" ] || { echo "backup path cleared on failure" >&2; exit 1; }
    [ -d "$OXO_PRESERVE_BACKUP" ] || { echo "backup directory deleted on failure" >&2; exit 1; }
    [ "$(cat "$OXO_PRESERVE_BACKUP/results/orig.txt")" = "restore-orig" ] \
        || { echo "backup content lost on failure" >&2; exit 1; }
    [ "$(cat results/partial.txt)" = "partial" ] \
        || { echo "current target was modified despite restore failure" >&2; exit 1; }
    grep -q "restore_outputs failed" "$SANDBOX/restore-fail/out.txt" \
        || { echo "restore failure summary missing" >&2; exit 1; }
    grep -qF "$OXO_PRESERVE_BACKUP" "$SANDBOX/restore-fail/out.txt" \
        || { echo "backup path not reported on restore failure" >&2; exit 1; }
    export PATH="$SAVED_PATH"
    hash -r
    restore_outputs
    [ "$(cat results/orig.txt)" = "restore-orig" ] \
        || { echo "retry restore did not restore originals" >&2; exit 1; }
    [ ! -e results/partial.txt ] || { echo "retry restore kept partial output" >&2; exit 1; }
    [ -z "$OXO_PRESERVE_BACKUP" ] || { echo "backup path not cleared after retry" >&2; exit 1; }
)
if find "$SANDBOX/restore-fail" -maxdepth 2 -name '.oxo-test-backup.*' | grep -q .; then
    fail "backup directory left behind after successful retry restore"
fi

# 7b. Permission-based restore failure (skipped explicitly when the filesystem
#     ignores mode bits, e.g. root); verifies fail-closed and retry recovery.
mkdir -p "$SANDBOX/perm/probe"
chmod 0555 "$SANDBOX/perm/probe"
if ( touch "$SANDBOX/perm/probe/probe" ) 2>/dev/null; then
    chmod 0755 "$SANDBOX/perm/probe"
    note "running as root or mode bits ignored; permission-based restore test skipped (deterministic test 7a still ran)"
else
    chmod 0755 "$SANDBOX/perm/probe"
    mkdir -p "$SANDBOX/perm/repo/results"
    printf 'perm-orig\n' > "$SANDBOX/perm/repo/results/orig.txt"
    (
        cd "$SANDBOX/perm/repo"
        # shellcheck disable=SC1090
        source "$LIB"
        preserve_outputs results
        mkdir -p results
        printf 'partial\n' > results/partial.txt
        chmod 0555 "$SANDBOX/perm/repo"
        set +e
        restore_outputs >"$SANDBOX/perm/out.txt" 2>&1
        rc=$?
        set -e
        chmod 0755 "$SANDBOX/perm/repo"
        [ "$rc" -ne 0 ] || { echo "unwritable-target restore returned 0" >&2; exit 1; }
        [ -n "$OXO_PRESERVE_BACKUP" ] && [ -d "$OXO_PRESERVE_BACKUP" ] \
            || { echo "backup not retained after permission failure" >&2; exit 1; }
        [ "$(cat "$OXO_PRESERVE_BACKUP/results/orig.txt")" = "perm-orig" ] \
            || { echo "backup content lost after permission failure" >&2; exit 1; }
        restore_outputs
        [ "$(cat results/orig.txt)" = "perm-orig" ] \
            || { echo "restore retry after chmod did not restore originals" >&2; exit 1; }
        [ -z "$OXO_PRESERVE_BACKUP" ] || { echo "backup path not cleared after retry" >&2; exit 1; }
    )
fi

# 8. Bash 3.2 + `set -u`: an empty OXO_PRESERVE_PATHS array must not abort
#    cleanup, and an empty backup directory must be removed on restore.
(
    cd "$SANDBOX"
    # shellcheck disable=SC1090
    source "$LIB"
    mkdir -p "$SANDBOX/empty-backup"
    OXO_PRESERVE_BACKUP="$SANDBOX/empty-backup"
    OXO_PRESERVE_PATHS=()
    restore_outputs
    [ -z "$OXO_PRESERVE_BACKUP" ] || { echo "empty backup state not cleared" >&2; exit 1; }
    [ ! -e "$SANDBOX/empty-backup" ] || { echo "empty backup directory not removed" >&2; exit 1; }
)
mkdir -p "$SANDBOX/empty-paths/repo/results" "$SANDBOX/empty-paths/bin"
printf 'keep-empty\n' > "$SANDBOX/empty-paths/repo/results/orig.txt"
cat > "$SANDBOX/empty-paths/bin/mv" <<'EOF'
#!/bin/sh
exit 1
EOF
cat > "$SANDBOX/empty-paths/bin/cp" <<'EOF'
#!/bin/sh
exit 1
EOF
chmod +x "$SANDBOX/empty-paths/bin/mv" "$SANDBOX/empty-paths/bin/cp"
set +e
(
    cd "$SANDBOX/empty-paths/repo"
    export PATH="$SANDBOX/empty-paths/bin:$PATH"
    hash -r
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs results 2>"$SANDBOX/empty-paths/err.txt"
    preserve_rc=$?
    [ "$preserve_rc" -ne 0 ] || exit 2
    [ "${#OXO_PRESERVE_PATHS[@]}" -eq 0 ] || exit 3
    [ -n "$OXO_PRESERVE_BACKUP" ] && [ -d "$OXO_PRESERVE_BACKUP" ] || exit 4
    restore_outputs 2>>"$SANDBOX/empty-paths/err.txt"
)
empty_rc=$?
set -e
[ "$empty_rc" -eq 0 ] || fail "empty OXO_PRESERVE_PATHS restore failed (rc=$empty_rc)"
[ "$(cat "$SANDBOX/empty-paths/repo/results/orig.txt")" = "keep-empty" ] \
    || fail "empty-paths backup failure deleted original"
if grep -q "unbound variable" "$SANDBOX/empty-paths/err.txt"; then
    fail "empty OXO_PRESERVE_PATHS triggered bash unbound-variable error"
fi
if find "$SANDBOX/empty-paths" -maxdepth 2 -name '.oxo-test-backup.*' | grep -q .; then
    fail "empty backup directory leaked after failed preserve"
fi

# 9. Restore-failure injection through the actual test/run.sh (isolated stub
#    sandbox): (a) an otherwise-successful suite must exit nonzero when restore
#    fails and keep the backup; (b) a failing suite's nonzero exit status is
#    preserved while the backup is retained.
make_runsh_sandbox() {
    local sb="$1" py_fail_rc="${2:-0}"
    mkdir -p "$sb/repo/test" "$sb/repo/results" "$sb/repo/.oxo-flow" \
        "$sb/repo/logs" "$sb/bin"
    cp "$RUN" "$sb/repo/test/run.sh"
    cp "$LIB" "$sb/repo/test/lib_preserve.sh"
    printf 'suite-preserved\n' > "$sb/repo/results/orig.txt"
    printf 'state\n' > "$sb/repo/.oxo-flow/state"
    printf 'log\n' > "$sb/repo/logs/run.log"
    : > "$sb/repo/.inject-restore-fail"
    cat > "$sb/repo/test/preserve_outputs_test.sh" <<'EOF'
#!/usr/bin/env bash
exit 0
EOF
    for stub in check_contract.py env_audit.py real_scripts_test.py run_branches.py mutation_test.py; do
        : > "$sb/repo/test/$stub"
    done
    : > "$sb/repo/main.oxoflow"
    cat > "$sb/bin/oxo-flow" <<'EOF'
#!/bin/sh
cmd="${1:-}"
shift || true
case "$cmd" in
    validate|lint) exit 0 ;;
    dry-run)
        echo "would run: stub plan"
        has_arc=0; arc_prebuilt=0; has_cr=0; cr_multi=0; cr_pre=0; sa_pre=0
        for a in "$@"; do
            case "$a" in
                aligner=cellrangerarc) has_arc=1 ;;
                build_cellranger_index=false) arc_prebuilt=1 ;;
                aligner=cellranger) has_cr=1 ;;
                cellranger_multi=true) cr_multi=1 ;;
                cellranger_multi_gex_reference=*) cr_pre=1 ;;
                simpleaf_index=*) sa_pre=1 ;;
            esac
        done
        if [ "$has_arc" -eq 1 ]; then
            if [ "$arc_prebuilt" -eq 1 ]; then
                echo "  1. cellrangerarc_mkgtf  [skip: when condition false]"
                echo "  2. cellrangerarc_mkref  [skip: when condition false]"
                echo "  3. cellrangerarc_count_cohort_S1  [run: stub]"
            else
                echo "  1. cellrangerarc_mkgtf  [run: stub]"
                echo "  2. cellrangerarc_mkref  [run: stub]"
            fi
        elif [ "$has_cr" -eq 1 ] && [ "$cr_pre" -eq 1 ]; then
            echo "  1. cellranger_mkgtf  [run: stub]"
            echo "  2. cellranger_mkref  [skip: when condition false]"
            echo "  3. cellranger_mkvdjref  [run: stub]"
            echo "  4. cellranger_multi_cohort_S1  [run: stub]"
        elif [ "$has_cr" -eq 1 ] && [ "$cr_multi" -eq 1 ]; then
            echo "  1. cellranger_multi_cohort_S1  [run: stub]"
            echo "  2. cellranger_count_cohort_S1  [skip: when condition false]"
        elif [ "$sa_pre" -eq 1 ]; then
            echo "  1. simpleaf_index  [skip: when condition false]"
            echo "  2. simpleaf_quant_cohort_S1  [run: stub]"
        else
            echo "  1. simpleaf_index  [run: stub]"
            echo "  2. simpleaf_quant_cohort_S1  [run: stub]"
            echo "  3. qcatch_cohort_S1  [run: stub]"
            echo "  4. multiqc  [run: stub]"
        fi
        exit 0
        ;;
    debug)
        case " $* " in
            *" -r cellranger_count "*)
                echo '        10XV2) CHEM="SC3Pv2"'
                echo '        --chemistry "$CHEM"'
                ;;
            *) echo "stub debug output" ;;
        esac
        exit 0
        ;;
esac
exit 0
EOF
    if [ "$py_fail_rc" -eq 0 ]; then
        cat > "$sb/bin/python-stub" <<'EOF'
#!/bin/sh
exit 0
EOF
    else
        cat > "$sb/bin/python-stub" <<EOF
#!/bin/sh
case "\${1:-}" in
    *check_contract.py) exit $py_fail_rc ;;
esac
exit 0
EOF
    fi
    chmod +x "$sb/bin/oxo-flow" "$sb/bin/python-stub" "$sb/repo/test/run.sh"
    cat > "$sb/bin/mktemp" <<EOF
#!/bin/sh
case "\$*" in
    *.oxo-restore.*)
        if [ -f "$sb/repo/.inject-restore-fail" ]; then
            echo "injected mktemp failure during restore" >&2
            exit 1
        fi
        ;;
esac
exec "$REAL_MKTEMP" "\$@"
EOF
    chmod +x "$sb/bin/mktemp"
}

# 9a. Successful suite + restore failure => nonzero exit, backup retained.
make_runsh_sandbox "$SANDBOX/run-inject-ok" 0
set +e
(
    cd "$SANDBOX/run-inject-ok/repo"
    export PATH="$SANDBOX/run-inject-ok/bin:$PATH"
    export OXO="$SANDBOX/run-inject-ok/bin/oxo-flow"
    export PYTHON="$SANDBOX/run-inject-ok/bin/python-stub"
    export REAL_H5AD_PYTHON="$SANDBOX/run-inject-ok/bin/python-stub"
    bash test/run.sh
) >"$SANDBOX/run-inject-ok/out.txt" 2>&1
run_ok_rc=$?
set -e
[ "$run_ok_rc" -ne 0 ] || fail "test/run.sh returned 0 despite restore failure"
grep -q "PASS" "$SANDBOX/run-inject-ok/out.txt" \
    || fail "stub suite did not reach PASS before injected restore failure"
grep -q "restore_outputs failed" "$SANDBOX/run-inject-ok/out.txt" \
    || fail "run.sh did not surface restore failure"
grep -q "backup retained" "$SANDBOX/run-inject-ok/out.txt" \
    || fail "run.sh did not report retained backup"
backup_ok=$(find "$SANDBOX/run-inject-ok" -maxdepth 1 -name '.oxo-test-backup.*' | head -1)
[ -n "$backup_ok" ] && [ -d "$backup_ok" ] \
    || fail "backup directory not retained by run.sh on restore failure"
grep -qF "$(basename "$backup_ok")" "$SANDBOX/run-inject-ok/out.txt" \
    || fail "run.sh did not report retained backup path"
[ "$(cat "$backup_ok/results/orig.txt")" = "suite-preserved" ] \
    || fail "retained backup from run.sh lost preserved results"
[ ! -e "$SANDBOX/run-inject-ok/repo/results/orig.txt" ] \
    || fail "restore unexpectedly succeeded under injected failure"
[ "$(cat "$backup_ok/.oxo-flow/state")" = "state" ] \
    && [ "$(cat "$backup_ok/logs/run.log")" = "log" ] \
    || fail "retained backup missing other preserved directories"
chmod -R u+rwX "$SANDBOX/run-inject-ok" 2>/dev/null || true

# 9b. Failing suite status preserved while restore also fails.
make_runsh_sandbox "$SANDBOX/run-inject-fail" 7
set +e
(
    cd "$SANDBOX/run-inject-fail/repo"
    export PATH="$SANDBOX/run-inject-fail/bin:$PATH"
    export OXO="$SANDBOX/run-inject-fail/bin/oxo-flow"
    export PYTHON="$SANDBOX/run-inject-fail/bin/python-stub"
    export REAL_H5AD_PYTHON="$SANDBOX/run-inject-fail/bin/python-stub"
    bash test/run.sh
) >"$SANDBOX/run-inject-fail/out.txt" 2>&1
run_fail_rc=$?
set -e
[ "$run_fail_rc" -eq 7 ] || fail "test/run.sh did not preserve failing suite status (got $run_fail_rc)"
grep -q "restore_outputs failed" "$SANDBOX/run-inject-fail/out.txt" \
    || fail "run.sh did not report restore failure alongside suite failure"
backup_fail=$(find "$SANDBOX/run-inject-fail" -maxdepth 1 -name '.oxo-test-backup.*' | head -1)
[ -n "$backup_fail" ] && [ -d "$backup_fail" ] \
    || fail "backup not retained when both suite and restore failed"
grep -qF "$(basename "$backup_fail")" "$SANDBOX/run-inject-fail/out.txt" \
    || fail "run.sh did not report retained backup path after suite failure"
[ "$(cat "$backup_fail/results/orig.txt")" = "suite-preserved" ] \
    || fail "retained backup lost results after suite+restore failure"

echo "PASS: preserve_outputs safety checks (bash ${BASH_VERSION})"
