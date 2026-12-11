"""Sequence cleaning and validation utilities."""

import re


def clean_protein_sequence(sequence, replace_char='X'):
    """Clean protein sequence by replacing invalid characters.

    DIAMOND and other bioinformatics tools require valid amino acid characters.
    This function:
    1. Removes trailing stop codons (*)
    2. Replaces invalid characters (e.g., '.', lowercase letters) with a placeholder

    Valid amino acids:
    - Standard 20: ARNDCQEGHILKMFPSTWYV
    - Ambiguous: BZX (B=Asx, Z=Glx, X=unknown)
    - Stop: * (allowed only at the end)
    - Gap: - (allowed in alignments)

    Args:
        sequence: Protein sequence string
        replace_char: Character to use for invalid residues (default: 'X')

    Returns:
        Cleaned protein sequence string

    Examples:
        >>> clean_protein_sequence("ACGT.EF*")
        'ACGTXEF'
        >>> clean_protein_sequence("acgt")
        'XXXX'
        >>> clean_protein_sequence("AC-GT")
        'AC-GT'
    """
    # Remove trailing stop codons
    sequence = sequence.rstrip('*')

    # Replace invalid characters with X (unknown amino acid)
    # Valid: standard 20 + BZX (ambiguous) + - (gap, for alignments)
    sequence = re.sub(r'[^ARNDCQEGHILKMFPSTWYVBZX\-]', replace_char, sequence)

    return sequence


def validate_protein_sequence(sequence, min_length=30, allow_internal_stops=False):
    """Validate a protein sequence for common quality issues.

    Args:
        sequence: Protein sequence string (should be pre-cleaned)
        min_length: Minimum acceptable length in amino acids
        allow_internal_stops: Whether to allow stop codons (*) within the sequence

    Returns:
        Tuple of (is_valid: bool, reason: str or None)

    Examples:
        >>> validate_protein_sequence("ACDEFGHIKLMNPQRSTVWY")
        (True, None)
        >>> validate_protein_sequence("ACT")
        (False, 'too_short')
        >>> validate_protein_sequence("ACT*EF")
        (False, 'internal_stop')
    """
    if len(sequence) < min_length:
        return False, 'too_short'

    if not allow_internal_stops and '*' in sequence:
        return False, 'internal_stop'

    # Check for excessive unknown residues (>50% X)
    if sequence.count('X') > len(sequence) * 0.5:
        return False, 'excessive_unknown'

    return True, None


def sanitize_transcript_id(identifier):
    """Normalize a transcript/gene ID the way OrthoFinder rewrites FASTA IDs.

    OrthoFinder replaces ':' with '_' in sequence IDs. Annotations that use
    colon-prefixed IDs (e.g. Ensembl Sorghum ``transcript:EER90453``) therefore
    appear as ``transcript_EER90453`` in OrthoFinder-derived ortholog tables.
    Any code that joins an ortholog table against a raw annotation must apply
    the same normalization on both sides or the join silently yields nothing.

    Args:
        identifier: Transcript or gene ID from an annotation or ortholog table

    Returns:
        The ID with ':' replaced by '_' (unchanged if it contains no colon)

    Examples:
        >>> sanitize_transcript_id("transcript:EER90453")
        'transcript_EER90453'
        >>> sanitize_transcript_id("AT1G01010.1")
        'AT1G01010.1'
    """
    if not identifier:
        return identifier
    return identifier.replace(":", "_")


def count_invalid_chars(sequence):
    """Count non-standard characters in a protein sequence.

    Args:
        sequence: Raw protein sequence string

    Returns:
        Dictionary mapping character -> count
    """
    valid_chars = set('ARNDCQEGHILKMFPSTWYVBZX*-')
    invalid = {}
    for char in sequence:
        if char not in valid_chars:
            invalid[char] = invalid.get(char, 0) + 1
    return invalid
