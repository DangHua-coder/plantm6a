"""Manifest-driven longest-protein and OrthoFinder workflow."""

from .manifest import (
    ManifestError,
    SampleSpec,
    TaxonSpec,
    OrthologyConfig,
    load_manifest,
    resolve_manifest,
    validate_manifest,
)
from .prepare import (
    choose_longest_per_gene,
    prepare_taxon_proteome,
    parse_fasta,
)
from .orthofinder import (
    OrthoFinderError,
    run_orthofinder,
    validate_orthofinder_result,
    find_result_dir,
)
from .species_tree import register_species_tree, plot_species_tree
from .workflow import run_workflow, prepare_workflow, validate_workflow

__all__ = [
    "ManifestError", "SampleSpec", "TaxonSpec", "OrthologyConfig",
    "load_manifest", "resolve_manifest", "validate_manifest",
    "choose_longest_per_gene", "prepare_taxon_proteome", "parse_fasta",
    "OrthoFinderError", "run_orthofinder", "validate_orthofinder_result",
    "find_result_dir", "register_species_tree", "plot_species_tree",
    "run_workflow", "prepare_workflow", "validate_workflow",
]
