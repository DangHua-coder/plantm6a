"""Load and validate orthology workflow manifests."""

import csv
import hashlib
import json
import re
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import yaml


class ManifestError(ValueError):
    """Raised when an orthology manifest is invalid."""


@dataclass(frozen=True)
class SampleSpec:
    sample_id: str
    taxon: str
    genome: Path
    annotation: Path
    annotation_format: str
    m6a: Optional[Path] = None


@dataclass(frozen=True)
class TaxonSpec:
    taxon: str
    safe_name: str
    genome: Path
    annotation: Path
    annotation_format: str
    sample_ids: Tuple[str, ...]


@dataclass
class OrthologyConfig:
    manifest_path: Path
    output_dir: Path
    samples: List[SampleSpec]
    taxa: List[TaxonSpec]
    min_aa: int = 30
    gffread: str = "gffread"
    orthofinder: str = "orthofinder"
    threads: int = 8
    analysis_threads: int = 8
    search_method: str = "diamond"
    extra_args: List[str] = field(default_factory=list)
    conservation_pairs: List[Tuple[str, str]] = field(default_factory=list)
    include_inparalogs: bool = False

    def canonical_dict(self):
        def convert(value):
            if isinstance(value, Path):
                return str(value)
            if isinstance(value, tuple):
                return [convert(v) for v in value]
            if isinstance(value, list):
                return [convert(v) for v in value]
            if isinstance(value, dict):
                return {k: convert(v) for k, v in value.items()}
            return value

        return convert(asdict(self))

    @property
    def digest(self):
        payload = json.dumps(self.canonical_dict(), sort_keys=True, separators=(",", ":"))
        return hashlib.sha256(payload.encode()).hexdigest()


def sanitize_taxon(label):
    safe = re.sub(r"[^A-Za-z0-9_]+", "_", label.strip()).strip("_")
    if not safe:
        raise ManifestError("taxon label is empty after sanitization: {!r}".format(label))
    return safe


def _resolve_path(value, base, required=True):
    if value in (None, ""):
        if required:
            raise ManifestError("required path is missing")
        return None
    path = Path(str(value)).expanduser()
    if not path.is_absolute():
        path = base / path
    return path.resolve()


def _read_tsv(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def load_manifest(path):
    path = Path(path).expanduser().resolve()
    if not path.is_file():
        raise ManifestError("manifest not found: {}".format(path))
    if path.suffix.lower() in (".yaml", ".yml"):
        with path.open() as handle:
            raw = yaml.safe_load(handle)
        if not isinstance(raw, dict):
            raise ManifestError("YAML manifest must be a mapping")
        return raw
    return {"samples": _read_tsv(path)}


def _sample_from_row(row, base):
    sample_id = row.get("sample_id") or row.get("sample") or row.get("id")
    taxon = row.get("taxon") or row.get("canonical_species") or row.get("species")
    if not sample_id or not taxon:
        raise ManifestError("each sample requires sample/sample_id and taxon/canonical_species")
    fmt = (row.get("annotation_format") or row.get("annotation_fmt") or row.get("format") or "auto").lower()
    if fmt not in ("auto", "gtf", "gff"):
        raise ManifestError("invalid annotation format for {}: {}".format(sample_id, fmt))
    return SampleSpec(
        sample_id=str(sample_id),
        taxon=str(taxon),
        genome=_resolve_path(row.get("genome") or row.get("fasta"), base),
        annotation=_resolve_path(row.get("annotation") or row.get("annot"), base),
        annotation_format=fmt,
        m6a=_resolve_path(row.get("m6a") or row.get("bed6") or row.get("bed"), base, required=False),
    )


def _parse_pairs(raw_pairs):
    pairs = []
    for item in raw_pairs or []:
        if isinstance(item, dict):
            a = item.get("sample_a") or item.get("a")
            b = item.get("sample_b") or item.get("b")
        elif isinstance(item, (list, tuple)) and len(item) == 2:
            a, b = item
        else:
            raise ManifestError("conservation pairs must contain two sample IDs")
        if not a or not b or a == b:
            raise ManifestError("invalid conservation pair: {!r}".format(item))
        pairs.append((str(a), str(b)))
    return pairs


def resolve_manifest(path, output_dir=None, overrides=None):
    raw = load_manifest(path)
    manifest_path = Path(path).expanduser().resolve()
    base = manifest_path.parent
    rows = raw.get("samples") or raw.get("species")
    if isinstance(rows, dict):
        rows = [dict(value or {}, sample_id=key) for key, value in rows.items()]
    if not isinstance(rows, list) or not rows:
        raise ManifestError("manifest must contain a non-empty samples list")
    samples = [_sample_from_row(row, base) for row in rows]

    orth = raw.get("orthology") or {}
    tools = raw.get("tools") or {}
    project = raw.get("project") or {}
    conservation = raw.get("conservation") or {}
    out = output_dir or project.get("output_dir") or raw.get("output_dir")
    if not out:
        raise ManifestError("output directory is required via --output-dir or manifest")
    out_path = _resolve_path(out, base)

    config = OrthologyConfig(
        manifest_path=manifest_path,
        output_dir=out_path,
        samples=samples,
        taxa=[],
        min_aa=int(orth.get("min_aa", 30)),
        gffread=str(tools.get("gffread", "gffread")),
        orthofinder=str(tools.get("orthofinder", "orthofinder")),
        threads=int(tools.get("threads", orth.get("threads", 8))),
        analysis_threads=int(tools.get("analysis_threads", orth.get("analysis_threads", tools.get("threads", 8)))),
        search_method=str(orth.get("search_method", "diamond")),
        extra_args=[str(value) for value in orth.get("extra_args", tools.get("orthofinder_args", []))],
        conservation_pairs=_parse_pairs(conservation.get("pairs")),
        include_inparalogs=bool(conservation.get("include_inparalogs", False)),
    )
    for key, value in (overrides or {}).items():
        if value is not None:
            setattr(config, key, value)
    config.taxa = _group_taxa(config.samples)
    validate_manifest(config)
    return config


def _group_taxa(samples):
    grouped = {}
    safe_to_taxon = {}
    for sample in samples:
        signature = (sample.genome, sample.annotation, sample.annotation_format)
        if sample.taxon in grouped and grouped[sample.taxon]["signature"] != signature:
            raise ManifestError("samples sharing taxon {} use incompatible references".format(sample.taxon))
        safe = sanitize_taxon(sample.taxon)
        prior = safe_to_taxon.get(safe)
        if prior and prior != sample.taxon:
            raise ManifestError("taxon labels collide after sanitization: {} and {}".format(prior, sample.taxon))
        safe_to_taxon[safe] = sample.taxon
        grouped.setdefault(sample.taxon, {"signature": signature, "safe": safe, "samples": []})["samples"].append(sample.sample_id)
    taxa = []
    for taxon, info in grouped.items():
        genome, annotation, fmt = info["signature"]
        taxa.append(TaxonSpec(taxon, info["safe"], genome, annotation, fmt, tuple(sorted(info["samples"]))))
    return sorted(taxa, key=lambda item: item.safe_name)


def validate_manifest(config):
    sample_ids = [sample.sample_id for sample in config.samples]
    duplicates = sorted({value for value in sample_ids if sample_ids.count(value) > 1})
    if duplicates:
        raise ManifestError("duplicate sample IDs: {}".format(", ".join(duplicates)))
    if config.min_aa < 0:
        raise ManifestError("min_aa must be non-negative")
    if config.threads < 1 or config.analysis_threads < 1:
        raise ManifestError("thread counts must be positive")
    for sample in config.samples:
        for label, path in (("genome", sample.genome), ("annotation", sample.annotation)):
            if not path.is_file():
                raise ManifestError("{} for {} not found: {}".format(label, sample.sample_id, path))
        if sample.m6a is not None and not sample.m6a.is_file():
            raise ManifestError("m6A file for {} not found: {}".format(sample.sample_id, sample.m6a))
    known = set(sample_ids)
    for a, b in config.conservation_pairs:
        missing = [value for value in (a, b) if value not in known]
        if missing:
            raise ManifestError("unknown sample in conservation pair: {}".format(", ".join(missing)))
    return config
