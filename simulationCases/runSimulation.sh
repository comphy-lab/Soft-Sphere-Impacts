#!/usr/bin/env bash
set -euo pipefail

usage () {
    cat >&2 <<'EOF'
Usage: runSimulation.sh CASE ARGS...
  bounce We | bounce-ve We Ec De | bounce-ve-wi We El Wi | bounce-kv We Ec
  takeoff-kv Oh Ec [MAXlevel] [tmax] [hstar]
  takeoff-newtonian Oh 0 [MAXlevel] [tmax] [hstar]
Environment: OPENMP=1 (OMP_NUM_THREADS), MPI=1 (NP ranks, default 4),
CPUSET=list to pin the launch with taskset. EXTRA_FLAGS adds compile flags. RESTART=1 continues a takeoff run
from ./dump in the current directory and writes manifest-restart-<UTC>.json.
EOF
    exit 2
}

case "${1:-}" in
    bounce|bounce-ve|bounce-kv|takeoff-kv)
        executable=$1
        source_name=$1.c
        flags=()
        ;;
    bounce-ve-wi)
        executable=$1
        source_name=bounce-ve.c
        flags=(-DBOUNCE_VE_EL_WI)
        ;;
    takeoff-newtonian)
        executable=$1
        source_name=takeoff-kv.c
        flags=(-DNEWTONIAN)
        ;;
    *) usage ;;
esac
shift

if [[ "${OPENMP:-0}" == 1 && "${MPI:-0}" == 1 ]]; then
    echo "Choose OPENMP=1 or MPI=1, not both." >&2
    exit 2
fi
if [[ "${OPENMP:-0}" == 1 ]]; then
    flags+=(-fopenmp)
    export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
fi
if [[ "${MPI:-0}" == 1 ]]; then
    flags+=(-D_MPI=1)
    export CC99=${CC99:-"mpicc -std=c99 -D_GNU_SOURCE=1"}
fi

# Extra compile flags, e.g. EXTRA_FLAGS="-DVelErr=1e-2 -pg"; recorded in the manifest.
if [[ -n "${EXTRA_FLAGS:-}" ]]; then
    read -r -a extra <<< "$EXTRA_FLAGS"
    flags+=("${extra[@]}")
fi

source_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
repo_root=$(cd "$source_dir/.." && pwd -P)
# shellcheck source=src-local/build.sh
source "$source_dir/../src-local/build.sh"

# Provenance manifest for the takeoff drivers, written before the build.
write_manifest=0
manifest=manifest.json
case "$executable" in takeoff-*) write_manifest=1 ;; esac
if [[ $write_manifest == 1 ]]; then
    if [[ "${RESTART:-0}" == 1 ]]; then
        [[ -r dump && -r takeoff-state ]] || { echo "RESTART=1 needs dump and takeoff-state here." >&2; exit 1; }
        manifest=manifest-restart-$(date -u +%Y%m%dT%H%M%SZ).json
    elif [[ -e manifest.json || -e log || -e dump ]]; then
        echo "This directory already holds a run. Use a new directory." >&2
        exit 1
    fi
    commit=$(git -C "$repo_root" rev-parse HEAD)
    if [[ -n "$(git -C "$repo_root" status --porcelain --untracked-files=no)" ]]; then
        commit="$commit-dirty"
    fi
    python3 -I - "$manifest" "$commit" "$repo_root" "$executable" "$source_name" \
        "${MPI:-0}" "${NP:-4}" "${CPUSET:-}" "${flags[*]+"${flags[*]}"}" "$@" <<'PY'
import json, sys, datetime, platform, subprocess
out, commit, root, exe, src, mpi, np_, cpuset, flags, *args = sys.argv[1:]
ref = dict(l.split("=", 1) for l in open(f"{root}/basilisk/.comphy-lock").read().split())["ref"]
qcc = subprocess.run([f"{root}/basilisk/src/qcc", "--version"], capture_output=True,
                     text=True).stdout.splitlines()[:1]
json.dump({
    "schema": "basilisk-run-manifest-v1",
    "case": exe, "source": f"simulationCases/{src}", "arguments": args,
    "component_commit": commit, "basilisk_ref": ref,
    "qcc_version": qcc[0] if qcc else None,
    "compile_command": f"qcc -O2 -Wall -disable-dimensions {flags} {src} -o {exe} -lm",
    "mpi_ranks": int(np_) if mpi == "1" else None, "cpuset": cpuset or None,
    "host": platform.node(),
    "started_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
    "executable_sha256": None,
}, open(out, "w"), indent=1)
PY
fi

build_basilisk "$source_dir/$source_name" "$executable" "${flags[@]+"${flags[@]}"}"

if [[ $write_manifest == 1 ]]; then
    python3 -I - "$manifest" "$executable" <<'PY'
import hashlib, json, sys
out, exe = sys.argv[1:]
m = json.load(open(out))
m["executable_sha256"] = hashlib.sha256(open(exe, "rb").read()).hexdigest()
json.dump(m, open(out, "w"), indent=1)
PY
fi

launch=()
if [[ -n "${CPUSET:-}" ]]; then
    launch+=(taskset -c "$CPUSET")
fi
if [[ "${MPI:-0}" == 1 ]]; then
    launch+=(mpirun --bind-to none -np "${NP:-4}")
fi
exec "${launch[@]+"${launch[@]}"}" "./$executable" "$@"
