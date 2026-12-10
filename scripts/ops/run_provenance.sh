#!/usr/bin/env bash
# Sourced by LSF run.sh recipes; not executed. Measures run provenance at run time.
# Follows docs/conventions.md ("Run provenance"): the run starts from a clean deployed
# checkout ($WF/otipulae-break-site-evolution) and records its commit. The job refuses to run otherwise, so
# the recorded commit identifies the recipe text. Submit as:
#   bsub < $WF/otipulae-break-site-evolution/scripts/<analysis>/run.sh
#
# Usage in a recipe:
#   source "${WF:?}/otipulae-break-site-evolution/scripts/ops/run_provenance.sh"
#   prov_start scripts/<analysis>/run.sh
#   ... do the work ...
#   prov_write <sidecar> <container|-> "<tool version>" <input>... -- <output>...
#
# The sidecar is written last, so its existence means the run succeeded.
# Not recorded: who submitted which file. A job submitted from a different file than the
# checked-out recipe is not detected.

prov_start() {
    PROV_RECIPE="$1"
    PROV_REPO="${WF:?WF is required}/otipulae-break-site-evolution"
    local dirty
    dirty="$(git -C "${PROV_REPO}" status --porcelain)"
    if [[ -n "${dirty}" ]]; then
        echo "[ERROR] deployed checkout ${PROV_REPO} is not clean:" >&2
        echo "${dirty}" >&2
        exit 1
    fi
    PROV_COMMIT="$(git -C "${PROV_REPO}" rev-parse HEAD)"
    PROV_BRANCH="$(git -C "${PROV_REPO}" rev-parse --abbrev-ref HEAD)"
    PROV_RECIPE_BLOB="$(git -C "${PROV_REPO}" rev-parse "HEAD:${PROV_RECIPE}")"
}

prov_write() {
    local sidecar="$1" container="$2" tool_version="$3"
    shift 3
    local f
    {
        printf 'job\t%s\n' "${LSB_JOBID:-none}${LSB_JOBINDEX:+[${LSB_JOBINDEX}]}"
        printf 'host\t%s\n' "$(hostname)"
        printf 'date\t%s\n' "$(date -u +%FT%TZ)"
        printf 'repo_commit\t%s\n' "${PROV_COMMIT}"
        printf 'repo_branch\t%s\n' "${PROV_BRANCH}"
        printf 'recipe\t%s\t%s\n' "${PROV_RECIPE}" "${PROV_RECIPE_BLOB}"
        if [[ "${container}" != "-" ]]; then
            printf 'container\t%s\t%s\n' "${container}" "$(sha256sum "${container}" | cut -d' ' -f1)"
        fi
        printf 'tool_version\t%s\n' "${tool_version}"
        while [[ $# -gt 0 && "$1" != "--" ]]; do
            printf 'input\t%s\t%s\n' "$1" "$(sha256sum "$1" | cut -d' ' -f1)"
            shift
        done
        shift
        for f in "$@"; do
            printf 'output\t%s\t%s\n' "${f}" "$(sha256sum "${f}" | cut -d' ' -f1)"
        done
    } > "${sidecar}.tmp"
    mv "${sidecar}.tmp" "${sidecar}"
}
