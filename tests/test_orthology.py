import json
from pathlib import Path

import pytest
import yaml

from plantm6a.analysis.orthology.manifest import ManifestError, resolve_manifest
from plantm6a.analysis.orthology.orthofinder import (
    OrthoFinderError,
    find_result_dir,
    validate_orthofinder_result,
)
from plantm6a.analysis.orthology.prepare import (
    PreparationError,
    choose_longest_per_gene,
    parse_fasta,
)
from plantm6a.analysis.orthology.runner import CommandResult
from plantm6a.analysis.orthology.species_tree import (
    TreeError,
    parse_newick,
    plot_species_tree,
    register_species_tree,
)
from plantm6a.analysis.orthology.workflow import run_workflow


def _inputs(tmp_path):
    genome = tmp_path / "genome.fa"
    annotation = tmp_path / "annotation.gtf"
    m6a = tmp_path / "sites.bed6"
    genome.write_text(">chr1\n" + "ATG" * 100 + "\n")
    annotation.write_text(
        'chr1\ttest\ttranscript\t1\t120\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
        'chr1\ttest\tCDS\t1\t120\t.\t+\t0\tgene_id "g1"; transcript_id "t1";\n'
    )
    m6a.write_text("chr1\t3\t4\tsite\t0.2\t+\n")
    return genome, annotation, m6a


def test_manifest_groups_samples_sharing_taxon(tmp_path):
    genome, annotation, m6a = _inputs(tmp_path)
    manifest = tmp_path / "manifest.yaml"
    manifest.write_text(yaml.safe_dump({
        "samples": [
            {"sample": "moss_f", "canonical_species": "Moss", "genome": str(genome), "annotation": str(annotation), "annotation_fmt": "gtf", "bed6": str(m6a)},
            {"sample": "moss_m", "canonical_species": "Moss", "genome": str(genome), "annotation": str(annotation), "annotation_fmt": "gtf", "bed6": str(m6a)},
        ]
    }))
    config = resolve_manifest(manifest, tmp_path / "out")
    assert len(config.samples) == 2
    assert len(config.taxa) == 1
    assert config.taxa[0].sample_ids == ("moss_f", "moss_m")


def test_manifest_rejects_incompatible_shared_taxon(tmp_path):
    genome, annotation, m6a = _inputs(tmp_path)
    other = tmp_path / "other.gtf"
    other.write_text(annotation.read_text())
    manifest = tmp_path / "manifest.yaml"
    manifest.write_text(yaml.safe_dump({"samples": [
        {"sample": "a", "taxon": "Moss", "genome": str(genome), "annotation": str(annotation), "m6a": str(m6a)},
        {"sample": "b", "taxon": "Moss", "genome": str(genome), "annotation": str(other), "m6a": str(m6a)},
    ]}))
    with pytest.raises(ManifestError, match="incompatible references"):
        resolve_manifest(manifest, tmp_path / "out")


def test_choose_longest_preserves_transcript_and_breaks_ties():
    proteins = {
        "t2": {"header": ">t2", "sequence": "M" * 40},
        "t1": {"header": ">t1", "sequence": "M" * 40},
        "short": {"header": ">short", "sequence": "M" * 10},
        "stop": {"header": ">stop", "sequence": "M" * 35 + "*M"},
    }
    cds = {key: {"sequence": "ATG" * 45} for key in proteins}
    info = {
        "t1": {"gene_id": "g1", "gene_name": "G1"},
        "t2": {"gene_id": "g1", "gene_name": "G1"},
        "short": {"gene_id": "g2", "gene_name": "G2"},
        "stop": {"gene_id": "g3", "gene_name": "G3"},
    }
    selected, qc = choose_longest_per_gene(proteins, cds, info, min_aa=30)
    assert [record["transcript_id"] for record in selected] == ["t1"]
    assert qc["skipped_short"] == 1
    assert qc["skipped_stop"] == 1


def test_parse_fasta_rejects_duplicate_ids(tmp_path):
    path = tmp_path / "duplicate.fa"
    path.write_text(">t1\nM\n>t1 description\nMM\n")
    with pytest.raises(PreparationError, match="duplicate FASTA ID"):
        parse_fasta(path)


def _orthofinder_result(root, taxa=("Ara", "Moss"), ids=("a1", "m1")):
    result = root / "Results_mock"
    orthogroups = result / "Orthogroups"
    orthologues = result / "Orthologues" / "Orthologues_Ara"
    tree = result / "Species_Tree"
    orthogroups.mkdir(parents=True)
    orthologues.mkdir(parents=True)
    tree.mkdir(parents=True)
    orthogroups.joinpath("Orthogroups.tsv").write_text(
        "Orthogroup\t{}\t{}\nOG0001\t{}\t{}\n".format(taxa[0], taxa[1], ids[0], ids[1])
    )
    orthologues.joinpath("{}__v__{}.tsv".format(*taxa)).write_text(
        "Orthogroup\t{}\t{}\nOG0001\t{}\t{}\n".format(taxa[0], taxa[1], ids[0], ids[1])
    )
    tree.joinpath("SpeciesTree_rooted.txt").write_text("({}:1,{}:1);\n".format(*taxa))
    return result


def test_find_and_validate_orthofinder_result(tmp_path):
    proteins = tmp_path / "proteins"
    proteins.mkdir()
    proteins.joinpath("Ara.fa").write_text(">a1\nMMMM\n")
    proteins.joinpath("Moss.fa").write_text(">m1\nMMMM\n")
    result = _orthofinder_result(tmp_path / "orthofinder")
    assert find_result_dir(tmp_path / "orthofinder") == result.resolve()
    validation = validate_orthofinder_result(result, proteins, ["Ara", "Moss"])
    assert validation["orthogroup_count"] == 1


def test_orthofinder_validation_rejects_unknown_ids(tmp_path):
    proteins = tmp_path / "proteins"
    proteins.mkdir()
    proteins.joinpath("Ara.fa").write_text(">a1\nMMMM\n")
    proteins.joinpath("Moss.fa").write_text(">m1\nMMMM\n")
    result = _orthofinder_result(tmp_path / "orthofinder", ids=("unknown", "m1"))
    with pytest.raises(OrthoFinderError, match="unknown IDs"):
        validate_orthofinder_result(result, proteins, ["Ara", "Moss"])


def test_tree_registration_and_svg(tmp_path):
    result = _orthofinder_result(tmp_path / "orthofinder")
    registered = register_species_tree(result, tmp_path / "tree", ["Ara", "Moss"])
    svg = plot_species_tree(registered["tree"], tmp_path / "tree")
    assert registered["tree_type"] == "rooted"
    assert "Ara" in svg.read_text()
    assert "Moss" in svg.read_text()
    with pytest.raises(TreeError):
        parse_newick("(Ara,Moss)")


def test_mocked_workflow_prepares_unique_taxa_and_runs_once(tmp_path):
    genome, annotation, m6a = _inputs(tmp_path)
    annotation_b = tmp_path / "annotation_b.gtf"
    annotation_b.write_text(annotation.read_text().replace("g1", "g2").replace("t1", "u1"))
    manifest = tmp_path / "manifest.yaml"
    output = tmp_path / "run"
    fake_gffread = tmp_path / "gffread"
    fake_orthofinder = tmp_path / "orthofinder"
    fake_gffread.write_text("")
    fake_orthofinder.write_text("")
    manifest.write_text(yaml.safe_dump({
        "samples": [
            {"sample": "moss_f", "taxon": "Moss", "genome": str(genome), "annotation": str(annotation), "format": "gtf", "m6a": str(m6a)},
            {"sample": "moss_m", "taxon": "Moss", "genome": str(genome), "annotation": str(annotation), "format": "gtf", "m6a": str(m6a)},
            {"sample": "ara", "taxon": "Ara", "genome": str(genome), "annotation": str(annotation_b), "format": "gtf", "m6a": str(m6a)},
        ],
        "tools": {"gffread": str(fake_gffread), "orthofinder": str(fake_orthofinder)},
    }))
    calls = []

    def fake_runner(command, cwd=None):
        calls.append(command)
        if command[0] == str(fake_gffread):
            tid = "u1" if "u1" in Path(command[1]).read_text() else "t1"
            Path(command[command.index("-x") + 1]).write_text(">{}\n{}\n".format(tid, "ATG" * 40))
            Path(command[command.index("-y") + 1]).write_text(">{}\n{}\n".format(tid, "M" * 40))
        else:
            out = Path(command[command.index("-o") + 1])
            _orthofinder_result(out, taxa=("Ara", "Moss"), ids=("u1", "t1"))
        return CommandResult(command, 0, "ok", "")

    result = run_workflow(manifest, output, runner=fake_runner, run_conservation=False)
    assert sorted(path.name for path in (output / "preparation" / "proteomes").glob("*.fa")) == ["Ara.fa", "Moss.fa"]
    assert len([call for call in calls if call[0] == str(fake_gffread)]) == 2
    assert len([call for call in calls if call[0] == str(fake_orthofinder)]) == 1
    assert (result["pairwise"] / "Ara_vs_Moss.tsv").is_file()
    assert (output / "species_tree" / "species_tree.svg").is_file()
    assert json.loads((output / "status.json").read_text())["state"] == "DONE"

    calls.clear()
    run_workflow(manifest, output, runner=fake_runner, run_conservation=False, resume=True)
    assert calls == []


def test_sanitize_id_replaces_colons_for_orthofinder():
    from plantm6a.analysis.orthology.prepare import sanitize_id_for_orthofinder

    assert sanitize_id_for_orthofinder("transcript:EER87676") == "transcript_EER87676"
    assert sanitize_id_for_orthofinder("gene:SORBI_3010G000100") == "gene_SORBI_3010G000100"
    assert sanitize_id_for_orthofinder("AT1G01010.1") == "AT1G01010.1"
    assert sanitize_id_for_orthofinder("simple_id") == "simple_id"
    assert sanitize_id_for_orthofinder("multi:colon:id") == "multi_colon_id"
