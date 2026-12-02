import math
import random
from typing import Any

CODON_TABLE: dict[str, str] = {
    "UUU": "F", "UUC": "F", "UUA": "L", "UUG": "L",
    "CUU": "L", "CUC": "L", "CUA": "L", "CUG": "L",
    "AUU": "I", "AUC": "I", "AUA": "I", "AUG": "M",
    "GUU": "V", "GUC": "V", "GUA": "V", "GUG": "V",
    "UCU": "S", "UCC": "S", "UCA": "S", "UCG": "S",
    "CCU": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACU": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCU": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "UAU": "Y", "UAC": "Y", "UAA": "*", "UAG": "*",
    "CAU": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAU": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAU": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "UGU": "C", "UGC": "C", "UGA": "*", "UGG": "W",
    "CGU": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGU": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGU": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

PRESETS: dict[str, str] = {
    "High-Selectivity Kill-Switch": "AUGUUUUUUAUAAUGGCUGGCUGGCUGGCAUGGCUGGCUAA",
    "Default Slippery Switch": "AUGGCUUUUUUUAAUGGCUGGCUGAUAA",
    "No Slippery Motif (Control)": "AUGGCUACGUACUAAUGGCUGGCUGAUAA",
    "Poly-A Slippery Variant": "AUGGCUAAAAAAUAAUGGCUGGCUGAUAA",
}

# How the kill-switch trigger measures "payload length":
#   "total"     - every residue in the chain (the original rule)
#   "post_slip" - only residues made AFTER the slip, i.e. the shifted-frame part
LENGTH_MODES = ("total", "post_slip")


def clean_rna_sequence(rna: str) -> str:
    return "".join(ch for ch in rna.upper().replace("T", "U") if ch in "ACGU")


def wilson_ci(successes: int, n: int, z: float = 1.96) -> tuple[float, float]:
    """95% Wilson score interval for a proportion (z=1.96)."""
    if n <= 0:
        return (0.0, 0.0)
    p = successes / n
    denom = 1.0 + z * z / n
    centre = (p + z * z / (2 * n)) / denom
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / denom
    return (max(0.0, centre - half), min(1.0, centre + half))


def translate_with_frameshift(
    rna: str,
    slip_prob: float,
    slippery_multiplier: float,
    rng: random.Random,
) -> dict[str, Any]:
    clean_rna = clean_rna_sequence(rna)
    i = 0
    shifted = False
    slip_site: int | None = None
    slip_residue_count = 0  # residues produced up to and including the slip step
    steps: list[dict[str, Any]] = []
    protein: list[str] = []

    while i + 2 < len(clean_rna):
        window = clean_rna[i : i + 7]
        is_slippery = len(set(window)) <= 2 and len(window) >= 6
        slipped_this_step = False

        codon = clean_rna[i : i + 3]
        if len(codon) < 3:
            break

        if not shifted and slip_site is None:
            effective_prob = min(
                max(0.0, slip_prob) * (slippery_multiplier if is_slippery else 1.0),
                0.95,
            )
            if rng.random() < effective_prob:
                shifted = True
                slip_site = i
                slipped_this_step = True

        aa = CODON_TABLE.get(codon, "X")
        protein.append(aa)
        if slipped_this_step:
            slip_residue_count = len(protein)
        steps.append({
            "Pos": i,
            "Codon": codon,
            "AA": aa,
            "Frame": "-1 (Shifted)" if shifted else "0 (Canonical)",
            "Slippery Window": "Yes" if is_slippery else "No",
            "Slipped Here": "Yes" if slipped_this_step else "",
        })

        if aa == "*":
            break

        i += 2 if slipped_this_step else 3

    peptide = "".join(protein)
    payload_length = len(peptide.rstrip("*"))
    # residues made in the shifted frame only (0 if no slip happened)
    shifted_length = max(0, payload_length - slip_residue_count) if shifted else 0
    return {
        "clean_rna": clean_rna,
        "peptide": peptide,
        "payload_length": payload_length,
        "shifted_length": shifted_length,
        "shifted": shifted,
        "slip_site": slip_site,
        "steps": steps,
    }


def run_cohort(
    rna: str,
    slip_prob: float,
    slippery_multiplier: float,
    min_payload_len: int,
    trials: int,
    seed: int,
    length_mode: str = "total",
) -> dict[str, Any]:
    """Monte Carlo cohort.

    length_mode defaults to "total" so existing callers get the original
    numbers. Pass "post_slip" to count only the shifted-frame part.
    """
    if length_mode not in LENGTH_MODES:
        raise ValueError(f"length_mode must be one of {LENGTH_MODES}")
    rng = random.Random(seed)
    triggered = 0
    shifted_count = 0
    lengths: list[int] = []
    shifted_lengths: list[int] = []

    for _ in range(trials):
        res = translate_with_frameshift(rna, slip_prob, slippery_multiplier, rng)
        length = res["shifted_length"] if length_mode == "post_slip" else res["payload_length"]
        if res["shifted"]:
            shifted_count += 1
        if res["shifted"] and length >= min_payload_len:
            triggered += 1
        lengths.append(res["payload_length"])
        shifted_lengths.append(res["shifted_length"])

    return {
        "activation_rate": triggered / trials,
        "shift_rate": shifted_count / trials,
        "avg_length": sum(lengths) / len(lengths) if lengths else 0.0,
        "avg_shifted_length": sum(shifted_lengths) / len(shifted_lengths) if shifted_lengths else 0.0,
        "trials": trials,
        "triggered_count": triggered,
        "shifted_count": shifted_count,
        "activation_ci": wilson_ci(triggered, trials),
        "shift_ci": wilson_ci(shifted_count, trials),
        "length_mode": length_mode,
    }
