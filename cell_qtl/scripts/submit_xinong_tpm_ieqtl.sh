#!/usr/bin/env bash

set -euo pipefail

# TPM ieQTL uses the same preparation and OmiGA execution logic as count,
# but points at the TPM deconvolution root and writes to the TPM namespaces.
: "${MODE:=tpm}"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export MODE

bash "${SCRIPT_DIR}/submit_xinong_count_ieqtl.sh"
