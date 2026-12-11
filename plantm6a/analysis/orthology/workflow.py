"""Manifest-driven orthology workflow orchestration."""

import csv
import hashlib
import json
import os
import tempfile
from datetime import datetime, timezone
from pathlib import Path

import yaml

from .manifest import resolve_manifest
from .orthofinder import find_result_dir, run_orthofinder, validate_orthofinder_result
from .prepare import parse_fasta, prepare_taxon_proteome
from .species_tree import plot_species_tree, register_species_tree


def _now():
    return datetime.now(timezone.utc).isoformat()


def _write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temp = tempfile.mkstemp(prefix=path.name + ".", dir=str(path.parent))
    try:
        with os.fdopen(fd, "w") as handle:
            json.dump(value, handle, indent=2, sort_keys=True)
            handle.write("\n")
        os.replace(temp, path)
    finally:
        if os.path.exists(temp):
            os.unlink(temp)


def _input_fingerprint(config):
    records = []
    paths = set()
    for sample in config.samples:
        paths.update((sample.genome, sample.annotation))
        if sample.m6a:
            paths.add(sample.m6a)
    for path in sorted(paths, key=str):
        stat = path.stat()
        records.append((str(path), stat.st_size, stat.st_mtime_ns))
    payload = json.dumps(records, separators=(",", ":"))
    return hashlib.sha256(payload.encode()).hexdigest()


def _load_status(path):
    path = Path(path)
    return json.loads(path.read_text()) if path.is_file() else None


def _set_stage(status_path, status, stage, state, **details):
    status["updated_at"] = _now()
    status.setdefault("stages", {})[stage] = {"state": state, "updated_at": status["updated_at"], **details}
    if state == "FAILED":
        status["state"] = "FAILED"
    _write_json(status_path, status)


def _initialize(config, resume=False):
    output = config.output_dir
    output.mkdir(parents=True, exist_ok=True)
    status_path = output / "status.json"
    fingerprint = _input_fingerprint(config)
    prior = _load_status(status_path)
    if prior:
        if not resume:
            raise ValueError("output directory already contains workflow state; use --resume: {}".format(status_path))
        if prior.get("manifest_digest") != config.digest or prior.get("input_fingerprint") != fingerprint:
            raise ValueError("existing workflow state does not match the manifest or inputs: {}".format(status_path))
        status = prior
    else:
        status = {"state": "RUNNING", "created_at": _now(), "manifest_digest": config.digest, "input_fingerprint": fingerprint, "stages": {}}
        _write_json(status_path, status)
    resolved = output / "manifest.resolved.yaml"
    resolved.write_text(yaml.safe_dump(config.canonical_dict(), sort_keys=True))
    return status_path, status


def _stage_done(status, name, outputs):
    info = status.get("stages", {}).get(name, {})
    return info.get("state") == "DONE" and all(Path(path).is_file() and Path(path).stat().st_size for path in outputs)


def _write_preparation_qc(rows, path):
    fields = ["taxon", "safe_name", "sample_ids", "protein_records", "selected_records", "skipped_short", "skipped_stop", "missing_cds", "unmapped_transcripts", "status"]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def _prepare_config(config, resume=False, runner=None):
    status_path, status = _initialize(config, resume=resume)
    preparation = config.output_dir / "preparation"
    qc_path = config.output_dir / "qc" / "preparation_qc.tsv"
    expected = [preparation / "proteomes" / (taxon.safe_name + ".fa") for taxon in config.taxa] + [qc_path]
    if _stage_done(status, "prepare", expected):
        return config, {taxon.safe_name: preparation / "proteomes" / (taxon.safe_name + ".fa") for taxon in config.taxa}
    _set_stage(status_path, status, "prepare", "RUNNING")
    try:
        outputs = {}
        qc_rows = []
        for taxon in config.taxa:
            result = prepare_taxon_proteome(
                taxon, preparation, gffread=config.gffread, min_aa=config.min_aa,
                runner=runner, log_prefix=config.output_dir / "logs" / ("gffread." + taxon.safe_name),
            )
            outputs[taxon.safe_name] = result["protein"]
            qc_rows.append(result["qc"])
        _write_preparation_qc(qc_rows, qc_path)
        _set_stage(status_path, status, "prepare", "DONE", taxa=len(config.taxa), proteins={key: str(value) for key, value in outputs.items()})
        return config, outputs
    except Exception as exc:
        _set_stage(status_path, status, "prepare", "FAILED", error=str(exc))
        raise


def prepare_workflow(manifest, output_dir=None, gffread=None, min_aa=None, resume=False, runner=None):
    overrides = {"gffread": gffread, "min_aa": min_aa}
    config = resolve_manifest(manifest, output_dir, overrides)
    return _prepare_config(config, resume=resume, runner=runner)


def validate_workflow(manifest, output_dir=None):
    config = resolve_manifest(manifest, output_dir)
    preparation = config.output_dir / "preparation" / "proteomes"
    expected_taxa = [taxon.safe_name for taxon in config.taxa]
    proteome_counts = {}
    for taxon in expected_taxa:
        path = preparation / (taxon + ".fa")
        if not path.is_file():
            raise ValueError("prepared proteome missing: {}".format(path))
        records = parse_fasta(path)
        if not records:
            raise ValueError("prepared proteome is empty: {}".format(path))
        proteome_counts[taxon] = len(records)
    result_dir = find_result_dir(config.output_dir / "orthofinder")
    validation = validate_orthofinder_result(result_dir, preparation, expected_taxa)
    tree = register_species_tree(result_dir, config.output_dir / "species_tree", expected_taxa)
    return {"taxa": expected_taxa, "proteome_counts": proteome_counts, "orthofinder": validation, "tree": tree}


def _run_conservation(config, pairwise_dir):
    if not config.conservation_pairs:
        return []
    from plantm6a.analysis.conservation.conserved_sites import analyze_species_pair

    samples = {sample.sample_id: sample for sample in config.samples}
    taxon_safe = {taxon.taxon: taxon.safe_name for taxon in config.taxa}
    output_dir = config.output_dir / "conserved"
    output_dir.mkdir(parents=True, exist_ok=True)
    outputs = []
    for sample_a_id, sample_b_id in config.conservation_pairs:
        a, b = samples[sample_a_id], samples[sample_b_id]
        if a.m6a is None or b.m6a is None:
            raise ValueError("conservation pair {} vs {} requires m6A files".format(sample_a_id, sample_b_id))
        safe_a, safe_b = taxon_safe[a.taxon], taxon_safe[b.taxon]
        if safe_a == safe_b:
            raise ValueError("within-taxon conservation pair is not supported: {} vs {}".format(sample_a_id, sample_b_id))
        ordered = sorted((safe_a, safe_b))
        pair_file = pairwise_dir / (ordered[0] + "_vs_" + ordered[1] + ".tsv")
        if not pair_file.is_file():
            raise ValueError("pairwise ortholog table not found: {}".format(pair_file))
        if safe_a == ordered[0]:
            first, second = a, b
            first_id, second_id = sample_a_id, sample_b_id
        else:
            first, second = b, a
            first_id, second_id = sample_b_id, sample_a_id
        output = output_dir / (first_id + "_vs_" + second_id + "_conserved_m6A.tsv")
        analyze_species_pair(
            spA=ordered[0], spB=ordered[1], genome_A=str(first.genome), genome_B=str(second.genome),
            annot_A=str(first.annotation), annot_B=str(second.annotation), fmt_A=first.annotation_format,
            fmt_B=second.annotation_format, m6a_A_file=str(first.m6a), m6a_B_file=str(second.m6a),
            ortholog_file=str(pair_file), output_file=str(output), orthologs_only=not config.include_inparalogs,
            verbose=True,
        )
        outputs.append(output)
    return outputs


def run_workflow(manifest, output_dir=None, orthofinder=None, gffread=None, threads=None, analysis_threads=None, search_method=None, resume=False, runner=None, run_conservation=True):
    overrides = {"orthofinder": orthofinder, "gffread": gffread, "threads": threads, "analysis_threads": analysis_threads, "search_method": search_method}
    config = resolve_manifest(manifest, output_dir, overrides)
    config, proteomes = _prepare_config(config, resume=resume, runner=runner)
    status_path = config.output_dir / "status.json"
    status = _load_status(status_path)
    expected_taxa = [taxon.safe_name for taxon in config.taxa]
    orthofinder_root = config.output_dir / "orthofinder"
    orthofinder_done = resume and status.get("stages", {}).get("orthofinder", {}).get("state") == "DONE"
    _set_stage(status_path, status, "orthofinder", "RUNNING")
    try:
        if orthofinder_done:
            result_dir = find_result_dir(orthofinder_root)
        else:
            result_dir = run_orthofinder(
                config.output_dir / "preparation" / "proteomes", orthofinder_root,
                executable=config.orthofinder, threads=config.threads, analysis_threads=config.analysis_threads,
                search_method=config.search_method, extra_args=config.extra_args, runner=runner,
                log_prefix=config.output_dir / "logs" / "orthofinder",
            )
        validation = validate_orthofinder_result(result_dir, config.output_dir / "preparation" / "proteomes", expected_taxa)
        _set_stage(status_path, status, "orthofinder", "DONE", result_dir=str(result_dir), orthogroups=validation["orthogroup_count"])
    except Exception as exc:
        _set_stage(status_path, status, "orthofinder", "FAILED", error=str(exc))
        raise

    from plantm6a.analysis.conservation.extract_orthologs import extract_pairwise_orthologs
    pairwise = config.output_dir / "pairwise"
    _set_stage(status_path, status, "pairwise", "RUNNING")
    try:
        stats = extract_pairwise_orthologs(str(validation["orthogroups"]), str(validation["orthologues"]), str(pairwise), verbose=True)
        _set_stage(status_path, status, "pairwise", "DONE", species_pairs=len(stats))
    except Exception as exc:
        _set_stage(status_path, status, "pairwise", "FAILED", error=str(exc))
        raise

    _set_stage(status_path, status, "species_tree", "RUNNING")
    try:
        tree = register_species_tree(result_dir, config.output_dir / "species_tree", expected_taxa)
        svg = plot_species_tree(tree["tree"], config.output_dir / "species_tree")
        _set_stage(status_path, status, "species_tree", "DONE", tree=str(tree["tree"]), plot=str(svg), tree_type=tree["tree_type"])
    except Exception as exc:
        _set_stage(status_path, status, "species_tree", "FAILED", error=str(exc))
        raise

    conserved = []
    if run_conservation and config.conservation_pairs:
        _set_stage(status_path, status, "conservation", "RUNNING")
        try:
            conserved = _run_conservation(config, pairwise)
            from plantm6a.analysis.conservation.summarize import summarize_conserved_m6a
            summarize_conserved_m6a(str(config.output_dir / "conserved"), str(config.output_dir / "summary"), verbose=True)
            _set_stage(status_path, status, "conservation", "DONE", outputs=[str(path) for path in conserved])
        except Exception as exc:
            _set_stage(status_path, status, "conservation", "FAILED", error=str(exc))
            raise
    status["state"] = "DONE"
    status["updated_at"] = _now()
    _write_json(status_path, status)
    return {"config": config, "result_dir": result_dir, "pairwise": pairwise, "tree": tree, "conserved": conserved}
