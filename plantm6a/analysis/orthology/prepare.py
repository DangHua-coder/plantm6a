"""Prepare one longest valid protein isoform per gene for OrthoFinder."""

import csv
import re
import tempfile
from collections import defaultdict
from pathlib import Path

from ...utils.sequence_utils import clean_protein_sequence, validate_protein_sequence
from .runner import resolve_executable, run_command


class PreparationError(ValueError):
    """Raised when a taxon proteome cannot be prepared safely."""


def parse_gtf_attrs(text):
    result = {}
    for token in text.split(";"):
        token = token.strip()
        if not token:
            continue
        if " " in token:
            key, value = token.split(None, 1)
            result[key] = value.strip().strip('"')
        elif "=" in token:
            key, value = token.split("=", 1)
            result[key] = value.strip().strip('"')
    return result


def parse_gff_attrs(text):
    result = {}
    for token in text.split(";"):
        if "=" in token:
            key, value = token.strip().split("=", 1)
            result[key] = value.strip().strip('"')
    return result


def infer_format(path, fmt):
    if fmt != "auto":
        return fmt
    lower = str(path).lower()
    return "gff" if lower.endswith((".gff", ".gff3", ".gff.gz", ".gff3.gz")) else "gtf"


def build_transcript_info(annotation, fmt):
    records = []
    transcript_info = {}
    transcript_to_gene = {}
    transcript_to_name = {}
    with Path(annotation).open() as handle:
        for line_number, line in enumerate(handle, 1):
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            records.append((line_number, fields[2], fields[8]))
            if fmt == "gff" and fields[2] in ("mRNA", "transcript"):
                attrs = parse_gff_attrs(fields[8])
                tid = attrs.get("ID") or attrs.get("transcript_id")
                if tid:
                    transcript_to_gene[tid] = (attrs.get("Parent") or attrs.get("gene_id") or attrs.get("gene") or tid).split(",")[0]
                    transcript_to_name[tid] = attrs.get("Name") or attrs.get("gene_name") or transcript_to_gene[tid]
    for _, feature, text in records:
        attrs = parse_gtf_attrs(text) if fmt == "gtf" else parse_gff_attrs(text)
        if fmt == "gtf":
            tid = attrs.get("transcript_id")
            gene_id = attrs.get("gene_id") or tid
            gene_name = attrs.get("gene_name") or attrs.get("gene") or gene_id
        elif feature in ("mRNA", "transcript"):
            tid = attrs.get("ID") or attrs.get("transcript_id")
            gene_id = transcript_to_gene.get(tid) if tid else None
            gene_name = transcript_to_name.get(tid) if tid else None
        else:
            parent = attrs.get("Parent", "").split(",")[0] or None
            tid = attrs.get("transcript_id") or parent
            gene_id = attrs.get("gene_id") or attrs.get("gene") or transcript_to_gene.get(tid) or tid
            gene_name = attrs.get("gene_name") or transcript_to_name.get(tid) or gene_id
        if tid:
            transcript_info[tid] = {"transcript_id": tid, "gene_id": gene_id or tid, "gene_name": gene_name or gene_id or tid}
    return transcript_info


def parse_fasta(path):
    records = {}
    header = None
    sequence = []
    with Path(path).open() as handle:
        for line_number, line in enumerate(handle, 1):
            text = line.strip()
            if not text:
                continue
            if text.startswith(">"):
                if header is not None:
                    _store_record(records, header, sequence, path)
                header, sequence = text, []
            elif header is None:
                raise PreparationError("sequence before FASTA header in {} at line {}".format(path, line_number))
            else:
                sequence.append(text)
    if header is not None:
        _store_record(records, header, sequence, path)
    return records


def _store_record(records, header, sequence, path):
    rid = header[1:].split()[0]
    if not rid:
        raise PreparationError("empty FASTA ID in {}".format(path))
    if rid in records:
        raise PreparationError("duplicate FASTA ID {} in {}".format(rid, path))
    records[rid] = {"id": rid, "header": header, "sequence": "".join(sequence)}


def _header_gene(header):
    text = header.lstrip(">")
    match = re.search(r'gene_id[=\s]+"?([^";,\s]+)', text) or re.search(r'gene[=:]([^\s;,]+)', text)
    return match.group(1) if match else None


def choose_longest_per_gene(protein_records, cds_records, transcript_info, min_aa=30):
    by_gene = defaultdict(list)
    qc = {"protein_records": len(protein_records), "selected_records": 0, "skipped_short": 0, "skipped_stop": 0, "missing_cds": 0, "unmapped_transcripts": 0, "cleaned_invalid_chars": 0}
    for tid, protein_record in sorted(protein_records.items()):
        # First remove trailing stop codons
        original_protein = protein_record["sequence"]
        protein = original_protein.rstrip('*')

        # Check for internal stop codons BEFORE cleaning other characters
        if '*' in protein:
            qc["skipped_stop"] += 1
            continue

        # Check minimum length before cleaning
        if len(protein) < min_aa:
            qc["skipped_short"] += 1
            continue

        # Now clean other invalid characters (., lowercase, etc.)
        # This replaces them with X, which won't fail DIAMOND
        cleaned_protein = re.sub(r'[^ARNDCQEGHILKMFPSTWYVBZX\-]', 'X', protein)
        if cleaned_protein != protein:
            qc["cleaned_invalid_chars"] += 1

        protein = cleaned_protein
        info = transcript_info.get(tid)
        if info is None:
            qc["unmapped_transcripts"] += 1
            info = {"gene_id": _header_gene(protein_record["header"]) or tid, "gene_name": tid}
        cds = cds_records.get(tid, {}).get("sequence", "")
        if not cds:
            qc["missing_cds"] += 1
            continue
        by_gene[info["gene_id"]].append({
            "transcript_id": tid,
            "gene_id": info["gene_id"],
            "gene_name": info.get("gene_name") or info["gene_id"],
            "cds_seq": cds,
            "protein": protein,
        })
    selected = [sorted(values, key=lambda item: (-len(item["protein"]), item["transcript_id"]))[0] for values in by_gene.values()]
    selected.sort(key=lambda item: item["transcript_id"])
    qc["selected_records"] = len(selected)
    return selected, qc


def _wrap(sequence, width=60):
    return "\n".join(sequence[index:index + width] for index in range(0, len(sequence), width))


def sanitize_id_for_orthofinder(identifier):
    """Replace characters that OrthoFinder changes in sequence IDs.

    OrthoFinder replaces ':' with '_' in sequence IDs.
    We do this upfront so our maps match OrthoFinder's output.
    """
    return identifier.replace(":", "_")


def write_prepared(records, taxon, cds_out, protein_out, map_out):
    if not records:
        raise PreparationError("no valid proteins selected for {}".format(taxon))
    with Path(cds_out).open("w") as cds_handle, Path(protein_out).open("w") as protein_handle:
        for record in records:
            # Sanitize IDs to match OrthoFinder's behavior (replaces : with _)
            tid_sanitized = sanitize_id_for_orthofinder(record["transcript_id"])
            gene_sanitized = sanitize_id_for_orthofinder(record["gene_id"])
            name_sanitized = sanitize_id_for_orthofinder(record["gene_name"])
            header = ">{tid} gene={gene} gene_name={name} species={species}".format(
                tid=tid_sanitized, gene=gene_sanitized, name=name_sanitized, species=taxon)
            cds_handle.write(header + "\n" + _wrap(record["cds_seq"]) + "\n")
            protein_handle.write(header + "\n" + _wrap(record["protein"]) + "\n")
    with Path(map_out).open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["taxon", "gene_id", "gene_name", "transcript_id", "cds_length", "protein_length"], delimiter="\t")
        writer.writeheader()
        for record in records:
            # Store sanitized IDs in the map so they match OrthoFinder output
            tid_sanitized = sanitize_id_for_orthofinder(record["transcript_id"])
            gene_sanitized = sanitize_id_for_orthofinder(record["gene_id"])
            name_sanitized = sanitize_id_for_orthofinder(record["gene_name"])
            writer.writerow({"taxon": taxon, "gene_id": gene_sanitized, "gene_name": name_sanitized, "transcript_id": tid_sanitized, "cds_length": len(record["cds_seq"]), "protein_length": len(record["protein"])})


def prepare_taxon_proteome(taxon, output_dir, gffread="gffread", min_aa=30, runner=None, log_prefix=None):
    output_dir = Path(output_dir)
    cds_out = output_dir / "cds" / (taxon.safe_name + ".cds.fa")
    protein_out = output_dir / "proteomes" / (taxon.safe_name + ".fa")
    map_out = output_dir / "maps" / (taxon.safe_name + ".transcript_map.tsv")
    for path in (cds_out, protein_out, map_out):
        path.parent.mkdir(parents=True, exist_ok=True)
    fmt = infer_format(taxon.annotation, taxon.annotation_format)
    transcript_info = build_transcript_info(taxon.annotation, fmt)
    executable = resolve_executable(gffread, "gffread")
    with tempfile.TemporaryDirectory(prefix="plantm6a_prepare_", dir=str(output_dir)) as tmp:
        all_cds = Path(tmp) / "all.cds.fa"
        all_protein = Path(tmp) / "all.protein.fa"
        gffread_annotation = taxon.annotation
        if fmt == "gtf":
            gffread_annotation = Path(tmp) / "valid_transcripts.gtf"
            with Path(taxon.annotation).open() as source, gffread_annotation.open("w") as target:
                for line in source:
                    if line.startswith("#"):
                        target.write(line)
                        continue
                    fields = line.rstrip("\n").split("\t")
                    if (
                        len(fields) >= 9
                        and fields[2] in ("transcript", "exon", "CDS", "start_codon", "stop_codon")
                        and re.search(r'transcript_id "[^"]+"', fields[8])
                        and 'transcript_id ""' not in fields[8]
                    ):
                        target.write(line)
        command = [executable, str(gffread_annotation), "-g", str(taxon.genome), "-x", str(all_cds), "-y", str(all_protein)]
        run_command(command, log_prefix=log_prefix, runner=runner)
        cds_records = parse_fasta(all_cds)
        protein_records = parse_fasta(all_protein)
        selected, qc = choose_longest_per_gene(protein_records, cds_records, transcript_info, min_aa=min_aa)
        staged_cds = Path(tmp) / cds_out.name
        staged_protein = Path(tmp) / protein_out.name
        staged_map = Path(tmp) / map_out.name
        write_prepared(selected, taxon.taxon, staged_cds, staged_protein, staged_map)
        staged_cds.replace(cds_out)
        staged_protein.replace(protein_out)
        staged_map.replace(map_out)
    qc.update({"taxon": taxon.taxon, "safe_name": taxon.safe_name, "sample_ids": ",".join(taxon.sample_ids), "status": "PASS"})
    return {"cds": cds_out, "protein": protein_out, "map": map_out, "qc": qc}
