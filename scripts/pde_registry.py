#!/usr/bin/env python3
"""
pde_registry.py: Programmatic Registry Manager & Compiler for PDE_origin.

Backward-compatible CLI entrypoint and public API facade delegating to `pde_registry_core`.
"""

import sys
from pathlib import Path

# Ensure scripts directory is on sys.path
SCRIPTS_DIR = Path(__file__).resolve().parent
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from pde_registry_core import (
    REPO_ROOT,
    REGISTRY_DIR,
    TAXA_DIR,
    SEAL_FILE,
    MANIFEST_FILE,
    TREE_TIP_ANNOTATIONS_FILE,
    SAMPLESHEETS_DIR,
    DOC_FILE,
    SCHEMA_FILE,
    CLADE_GROUPS,
    PDE_STATUSES,
    EVOLUTIONARY_ROLES,
    ASSAYS,
    PLATFORMS,
    SOURCES,
    LIFECYCLE_STATES,
    SCOPE_TIERS,
    ASSEMBLY_LEVELS,
    PIPELINE_STATUSES,
    infer_clade_group,
    compute_sha256,
    compute_content_sha256,
    update_seal,
    verify_seal,
    validate_record,
    load_all_taxa,
    save_taxon,
    validate_alignment,
    compile_manifest,
    write_manifest,
    compile_samplesheet_for_batch,
    export_samplesheet,
    compile_tree_tip_annotations,
    write_tree_tip_annotations,
    compile_all,
    register_cohort,
    sync_status,
    is_tol_sdk_available,
    ToLIDClient,
    get_tolid_client,
    validate_registry_tolids,
    main,
    build_parser,
)

__all__ = [
    "REPO_ROOT",
    "REGISTRY_DIR",
    "TAXA_DIR",
    "SEAL_FILE",
    "MANIFEST_FILE",
    "TREE_TIP_ANNOTATIONS_FILE",
    "SAMPLESHEETS_DIR",
    "DOC_FILE",
    "SCHEMA_FILE",
    "CLADE_GROUPS",
    "PDE_STATUSES",
    "EVOLUTIONARY_ROLES",
    "ASSAYS",
    "PLATFORMS",
    "SOURCES",
    "LIFECYCLE_STATES",
    "SCOPE_TIERS",
    "ASSEMBLY_LEVELS",
    "PIPELINE_STATUSES",
    "infer_clade_group",
    "compute_sha256",
    "compute_content_sha256",
    "update_seal",
    "verify_seal",
    "validate_record",
    "load_all_taxa",
    "save_taxon",
    "validate_alignment",
    "compile_manifest",
    "write_manifest",
    "compile_samplesheet_for_batch",
    "export_samplesheet",
    "compile_tree_tip_annotations",
    "write_tree_tip_annotations",
    "compile_all",
    "register_cohort",
    "sync_status",
    "is_tol_sdk_available",
    "ToLIDClient",
    "get_tolid_client",
    "validate_registry_tolids",
    "main",
    "build_parser",
]

if __name__ == "__main__":
    main()
