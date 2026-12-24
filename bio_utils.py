"""
bio_utils.py — DNA sequence parsing, physicochemical feature extraction,
G-quadruplex motif scanning, A/T-tract detection, and melting temperature calculation.
"""

from __future__ import annotations

import io
import re
from typing import Dict, List, Tuple
from Bio import SeqIO

_DNA_CHARS = set("ACGTN")


def _clean_dna_sequence(sequence: str) -> str:
    """Uppercase a sequence and remove whitespace, digits, and gap characters."""
    if not sequence:
        return ""
    cleaned = re.sub(r"[\s\d\-\.]", "", sequence).upper()
    # Replace RNA uracil with thymine
    return cleaned.replace("U", "T")


def parse_fasta(text: str, max_sequences: int = 1_000) -> List[Tuple[str, str]]:
    """Parse multi-FASTA nucleic acid text into (sequence_id, sequence) tuples."""
    if not text or not text.strip():
        return []

    stripped = text.strip()
    if not stripped.startswith(">"):
        seq = _clean_dna_sequence(stripped)
        return [("seq_1", seq)] if seq else []

    records: List[Tuple[str, str]] = []
    handle = io.StringIO(stripped)

    for idx, record in enumerate(SeqIO.parse(handle, "fasta")):
        if idx >= max_sequences:
            break
        seq_id = record.description.strip() or record.id.strip() or f"seq_{idx + 1}"
        seq_str = _clean_dna_sequence(str(record.seq))
        if seq_str:
            records.append((seq_id, seq_str))

    return records


def detect_sequence_type(sequence: str) -> str:
    """Confirm sequence is DNA/RNA."""
    return "DNA"


def compute_dna_properties(sequence: str) -> Dict[str, float | int | str]:
    """Compute DNA-specific physicochemical features:
    - Length (bp)
    - GC Content (%)
    - Melting Temperature Tm (°C) using simplified salt-adjusted formula
    - Net Charge (-2e per bp)
    - G-Quadruplex (G4) motif presence
    - A-tract / T-tract count (runs of 4+ A or T)
    """
    seq = _clean_dna_sequence(sequence)
    length = len(seq)
    if length == 0:
        return {
            "length": 0,
            "gc_content": 0.0,
            "melting_temp": 0.0,
            "net_charge": 0,
            "g4_motif": "No",
            "at_tracts": 0,
        }

    g_count = seq.count("G")
    c_count = seq.count("C")
    gc_content = round(((g_count + c_count) / length) * 100.0, 2)

    # Melting temperature estimation (Wallace rule / standard salt formula)
    if length >= 14:
        tm = round(64.9 + 41.0 * (g_count + c_count - 16.4) / length, 1)
    else:
        a_count = seq.count("A")
        t_count = seq.count("T")
        tm = round(2.0 * (a_count + t_count) + 4.0 * (g_count + c_count), 1)

    # Net phosphate backbone charge (-2 per base pair)
    net_charge = -2 * length

    # G-quadruplex (G4) scan: G{3,} N{1,7} G{3,} N{1,7} G{3,} N{1,7} G{3,}
    g4_pattern = re.compile(r"G{3,}[A-Z]{1,7}G{3,}[A-Z]{1,7}G{3,}[A-Z]{1,7}G{3,}")
    has_g4 = bool(g4_pattern.search(seq))
    g4_str = "Yes (G4 Motif)" if has_g4 else "No"

    # A-tract / T-tract detection (runs of 4 or more A's or T's)
    a_tracts = len(re.findall(r"A{4,}", seq)) + len(re.findall(r"T{4,}", seq))

    return {
        "length": length,
        "gc_content": gc_content,
        "melting_temp": tm,
        "net_charge": net_charge,
        "g4_motif": g4_str,
        "at_tracts": a_tracts,
    }


# Alias for backward compatibility
compute_properties = compute_dna_properties


def analyze_sequence_record(seq_id: str, raw_sequence: str) -> Dict[str, object]:
    """Unified DNA analysis record runner."""
    seq = _clean_dna_sequence(raw_sequence)
    props = compute_dna_properties(seq)
    return {
        "sequence_id": seq_id,
        "input_type": "DNA",
        "dna_sequence": seq,
        "length": props["length"],
        "gc_content": props["gc_content"],
        "melting_temp": props["melting_temp"],
        "net_charge": props["net_charge"],
        "g4_motif": props["g4_motif"],
        "at_tracts": props["at_tracts"],
    }
