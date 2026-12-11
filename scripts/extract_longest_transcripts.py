#!/usr/bin/env python3
"""Compatibility wrapper for PlantM6A longest-protein preparation."""

import argparse
import shutil
import tempfile
from pathlib import Path

from plantm6a.analysis.orthology.manifest import TaxonSpec
from plantm6a.analysis.orthology.prepare import prepare_taxon_proteome


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--species", required=True)
    parser.add_argument("--genome", required=True)
    parser.add_argument("--annotation", required=True)
    parser.add_argument("--format", choices=["auto", "gtf", "gff"], default="auto")
    parser.add_argument("--cds-out", required=True)
    parser.add_argument("--protein-out", required=True)
    parser.add_argument("--map-out", required=True)
    parser.add_argument("--min-aa", type=int, default=30)
    parser.add_argument("--gffread", default="gffread")
    args = parser.parse_args(argv)

    safe = args.species.replace(" ", "_")
    taxon = TaxonSpec(
        taxon=args.species,
        safe_name=safe,
        genome=Path(args.genome).resolve(),
        annotation=Path(args.annotation).resolve(),
        annotation_format=args.format,
        sample_ids=(args.species,),
    )
    destinations = [Path(args.cds_out), Path(args.protein_out), Path(args.map_out)]
    for destination in destinations:
        destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="plantm6a_longest_") as tmp:
        result = prepare_taxon_proteome(taxon, tmp, gffread=args.gffread, min_aa=args.min_aa)
        shutil.copyfile(result["cds"], destinations[0])
        shutil.copyfile(result["protein"], destinations[1])
        shutil.copyfile(result["map"], destinations[2])
    print("{}: prepared longest proteins -> {}".format(args.species, destinations[1]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
