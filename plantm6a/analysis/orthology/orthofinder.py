"""Run OrthoFinder and validate its output artifacts."""

import csv
from pathlib import Path

from .prepare import parse_fasta
from .runner import ExternalToolError, resolve_executable, run_command


class OrthoFinderError(ValueError):
    """Raised when OrthoFinder output is missing or inconsistent."""


def build_command(executable, input_dir, output_dir, threads=8, analysis_threads=8, search_method="diamond", extra_args=None):
    command = [str(executable), "-f", str(input_dir), "-o", str(output_dir), "-t", str(threads), "-a", str(analysis_threads)]
    if search_method:
        command.extend(["-S", str(search_method)])
    command.extend(str(value) for value in (extra_args or []))
    return command


def _is_result_dir(path):
    return (path / "Orthogroups" / "Orthogroups.tsv").is_file() and (path / "Orthologues").is_dir()


def find_result_dir(output_dir):
    output_dir = Path(output_dir)
    candidates = []
    if _is_result_dir(output_dir):
        candidates.append(output_dir)
    if output_dir.is_dir():
        candidates.extend(path for path in sorted(output_dir.glob("Results_*")) if path.is_dir() and _is_result_dir(path))
    unique = []
    for candidate in candidates:
        resolved = candidate.resolve()
        if resolved not in unique:
            unique.append(resolved)
    if not unique:
        raise OrthoFinderError("no valid OrthoFinder result directory under {}".format(output_dir))
    if len(unique) > 1:
        raise OrthoFinderError("multiple valid OrthoFinder result directories under {}: {}".format(output_dir, ", ".join(map(str, unique))))
    return unique[0]


def _orthogroup_rows(path):
    with Path(path).open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or reader.fieldnames[0] != "Orthogroup":
            raise OrthoFinderError("invalid Orthogroups.tsv header: {}".format(path))
        return reader.fieldnames[1:], list(reader)


def validate_orthofinder_result(result_dir, proteome_dir=None, expected_taxa=None):
    result_dir = Path(result_dir)
    orthogroups = result_dir / "Orthogroups" / "Orthogroups.tsv"
    orthologues = result_dir / "Orthologues"
    if not orthogroups.is_file() or orthogroups.stat().st_size == 0:
        raise OrthoFinderError("missing or empty Orthogroups.tsv: {}".format(orthogroups))
    if not orthologues.is_dir():
        raise OrthoFinderError("missing Orthologues directory: {}".format(orthologues))
    pair_files = sorted(orthologues.rglob("*__v__*.tsv"))
    taxa, rows = _orthogroup_rows(orthogroups)
    expected = sorted(expected_taxa or taxa)
    if sorted(taxa) != expected:
        raise OrthoFinderError("Orthogroups taxa do not match prepared taxa: expected {}; found {}".format(",".join(expected), ",".join(sorted(taxa))))
    ids_by_taxon = {}
    if proteome_dir is not None:
        for taxon in expected:
            path = Path(proteome_dir) / (taxon + ".fa")
            if not path.is_file():
                raise OrthoFinderError("prepared proteome not found for {}: {}".format(taxon, path))
            ids_by_taxon[taxon] = set(parse_fasta(path))
        for row_number, row in enumerate(rows, 2):
            for taxon in expected:
                observed = [value.strip() for value in (row.get(taxon) or "").split(",") if value.strip()]
                unknown = sorted(set(observed) - ids_by_taxon[taxon])
                if unknown:
                    raise OrthoFinderError("unknown IDs in {} row {} for {}: {}".format(orthogroups, row_number, taxon, ", ".join(unknown[:10])))
    if len(expected) > 1 and not pair_files:
        raise OrthoFinderError("no pairwise Orthologues TSV files found in {}".format(orthologues))
    return {
        "result_dir": result_dir,
        "orthogroups": orthogroups,
        "orthologues": orthologues,
        "pair_files": pair_files,
        "taxa": taxa,
        "orthogroup_count": len(rows),
    }


def run_orthofinder(input_dir, output_dir, executable="orthofinder", threads=8, analysis_threads=8, search_method="diamond", extra_args=None, runner=None, log_prefix=None):
    executable = resolve_executable(executable, "orthofinder")
    output_dir = Path(output_dir)
    output_dir.parent.mkdir(parents=True, exist_ok=True)
    command = build_command(executable, input_dir, output_dir, threads, analysis_threads, search_method, extra_args)
    try:
        run_command(command, log_prefix=log_prefix, runner=runner)
    except ExternalToolError as exc:
        raise OrthoFinderError(str(exc)) from exc
    return find_result_dir(output_dir)
