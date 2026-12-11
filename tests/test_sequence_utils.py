"""Tests for sequence cleaning and validation utilities."""

import pytest

from plantm6a.utils import (
    clean_protein_sequence,
    count_invalid_chars,
    sanitize_transcript_id,
    validate_protein_sequence,
)


def test_clean_protein_removes_trailing_stops():
    assert clean_protein_sequence("ACDEFG*") == "ACDEFG"
    assert clean_protein_sequence("ACDEFG***") == "ACDEFG"


def test_clean_protein_replaces_periods_with_x():
    assert clean_protein_sequence("AC.EF.GH") == "ACXEFXGH"
    assert clean_protein_sequence("PGHT.QELTSFCES.") == "PGHTXQELTSFCESX"


def test_clean_protein_replaces_lowercase_with_x():
    assert clean_protein_sequence("acdefg") == "XXXXXX"
    assert clean_protein_sequence("ACdef") == "ACXXX"


def test_clean_protein_preserves_standard_amino_acids():
    standard = "ARNDCQEGHILKMFPSTWYV"
    assert clean_protein_sequence(standard) == standard


def test_clean_protein_preserves_ambiguous_codes():
    assert clean_protein_sequence("ACBZX") == "ACBZX"


def test_clean_protein_preserves_gaps():
    assert clean_protein_sequence("AC-EF-GH") == "AC-EF-GH"


def test_clean_protein_complex_case():
    # Real example from OrthoFinder failure
    test = "PGHT.QELTSFCES.SSNPNHKPTTFCCSTERSQSER.TERYSLFKELRQQTDSV.FSGI*"
    expected = "PGHTXQELTSFCESXSSNPNHKPTTFCCSTERSQSERXTERYSLFKELRQQTDSVXFSGI"
    assert clean_protein_sequence(test) == expected


def test_validate_protein_accepts_valid_long_sequence():
    seq = "ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY"  # 42 aa
    is_valid, reason = validate_protein_sequence(seq)
    assert is_valid
    assert reason is None


def test_validate_protein_rejects_short_sequence():
    seq = "ACDEFGHIKLMNPQRSTVWY"  # 20 aa, default min is 30
    is_valid, reason = validate_protein_sequence(seq)
    assert not is_valid
    assert reason == "too_short"


def test_validate_protein_accepts_short_with_lower_threshold():
    seq = "ACDEFGHIKLMNPQRSTVWY"  # 20 aa
    is_valid, reason = validate_protein_sequence(seq, min_length=15)
    assert is_valid
    assert reason is None


def test_validate_protein_rejects_internal_stop():
    seq = "ACDEFGHIKLMNPQRSTVWYACDEFGHIKLM*NPQRSTVWY"
    is_valid, reason = validate_protein_sequence(seq)
    assert not is_valid
    assert reason == "internal_stop"


def test_validate_protein_allows_internal_stop_if_flag_set():
    seq = "ACDEFGHIKLMNPQRSTVWYACDEFGHIKLM*NPQRSTVWY"
    is_valid, reason = validate_protein_sequence(seq, allow_internal_stops=True)
    assert is_valid
    assert reason is None


def test_validate_protein_rejects_excessive_unknown():
    # More than 50% X
    seq = "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"  # 38 X
    is_valid, reason = validate_protein_sequence(seq)
    assert not is_valid
    assert reason == "excessive_unknown"


def test_validate_protein_accepts_some_unknown():
    # Less than 50% X
    seq = "ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQXXXXXX"  # 40 aa, 6 X = 15%
    is_valid, reason = validate_protein_sequence(seq)
    assert is_valid
    assert reason is None


def test_count_invalid_chars_empty_for_valid():
    seq = "ARNDCQEGHILKMFPSTWYV"
    assert count_invalid_chars(seq) == {}


def test_count_invalid_chars_counts_periods():
    seq = "AC.T.EF..GH"
    invalid = count_invalid_chars(seq)
    assert invalid == {".": 4}


def test_count_invalid_chars_counts_multiple_types():
    seq = "AC.t.EF12GH"
    invalid = count_invalid_chars(seq)
    assert invalid == {".": 2, "t": 1, "1": 1, "2": 1}


def test_count_invalid_chars_allows_ambiguous_and_gaps():
    seq = "AC-B-Z-X-"
    assert count_invalid_chars(seq) == {}


def test_sanitize_transcript_id_replaces_colon():
    assert sanitize_transcript_id("transcript:EER90453") == "transcript_EER90453"
    assert sanitize_transcript_id("gene:SORBI_3001G000100") == "gene_SORBI_3001G000100"


def test_sanitize_transcript_id_leaves_plain_ids_untouched():
    assert sanitize_transcript_id("AT1G01010.1") == "AT1G01010.1"
    assert sanitize_transcript_id("Os01t0175850-00") == "Os01t0175850-00"
    assert sanitize_transcript_id("FBtr0113321") == "FBtr0113321"


def test_sanitize_transcript_id_handles_empty():
    assert sanitize_transcript_id("") == ""
    assert sanitize_transcript_id(None) is None
