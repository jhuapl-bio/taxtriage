#!/usr/bin/env bash
# Build the TaxTriage Python image from docker/taxtriage_confidence/Dockerfile.
# It replaces jhuaplbio/reportlab-pdf:4.0.9 and jhuaplbio/taxtriage_confidence:2.2.
# Builds locally only; nothing is pushed. Runs from any directory.
#
# Usage: scripts/build_image.sh [options] [-- extra build args]
#   -t, --tag TAG         image tag            (default: $TAG or quay.io/jhuaplbio/taxtriage_confidence:2.3,
#                         the name the pipeline runs, so a local build is used as-is)
#   -e, --engine NAME     docker or podman     (default: $ENGINE or docker)
#   -p, --platform PLAT   e.g. linux/amd64     (default: the host's platform)
#   -n, --dry-run         print the build command without running it
#   -h, --help            show this help
#
# Examples:
#   scripts/build_image.sh
#   scripts/build_image.sh -t taxtriage_confidence:dev -p linux/amd64
#   scripts/build_image.sh -- --no-cache
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CONTEXT="$REPO_ROOT/docker/taxtriage_confidence"

TAG="${TAG:-quay.io/jhuaplbio/taxtriage_confidence:2.3}"
ENGINE="${ENGINE:-docker}"
PLATFORM=""
DRY_RUN=0
EXTRA=()

usage() { sed -n '2,/^set -euo/p' "${BASH_SOURCE[0]}" | sed '$d; s/^# \{0,1\}//'; }

while [[ $# -gt 0 ]]; do
    case "$1" in
        -t|--tag)      TAG="${2:?--tag needs a value}"; shift 2 ;;
        -e|--engine)   ENGINE="${2:?--engine needs a value}"; shift 2 ;;
        -p|--platform) PLATFORM="${2:?--platform needs a value}"; shift 2 ;;
        -n|--dry-run)  DRY_RUN=1; shift ;;
        -h|--help)     usage; exit 0 ;;
        --)            shift; EXTRA+=("$@"); break ;;
        *)             echo "build_image.sh: unknown option '$1' (see --help)" >&2; exit 2 ;;
    esac
done

[[ -f "$CONTEXT/Dockerfile" ]] || { echo "build_image.sh: no Dockerfile at $CONTEXT" >&2; exit 1; }

CMD=("$ENGINE" build -t "$TAG" -f "$CONTEXT/Dockerfile")
[[ -n "$PLATFORM" ]] && CMD+=(--platform "$PLATFORM")
CMD+=(${EXTRA[@]+"${EXTRA[@]}"} "$CONTEXT")

echo "+ ${CMD[*]}"
if [[ $DRY_RUN -eq 1 ]]; then exit 0; fi
command -v "$ENGINE" >/dev/null || { echo "build_image.sh: '$ENGINE' not found on PATH" >&2; exit 127; }
"${CMD[@]}"
echo "Built $TAG"
