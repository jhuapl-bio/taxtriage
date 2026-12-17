#!/usr/bin/env bash
# Same as scripts/build_image.sh (all options pass through); kept beside the Dockerfile.
exec "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/build_image.sh" "$@"
