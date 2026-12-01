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


def clean_rna_sequence(rna: str) -> str:
    return "".join(ch for ch in rna.upper().replace("T", "U") if ch in "ACGU")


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
    return {
        "clean_rna": clean_rna,
        "peptide": peptide,
        "payload_length": payload_length,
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
) -> dict[str, float]:
    rng = random.Random(seed)
    triggered = 0
    shifted_count = 0
    lengths: list[int] = []

    for _ in range(trials):
        res = translate_with_frameshift(rna, slip_prob, slippery_multiplier, rng)
        if res["shifted"]:
            shifted_count += 1
        if res["shifted"] and res["payload_length"] >= min_payload_len:
            triggered += 1
        lengths.append(res["payload_length"])

    return {
        "activation_rate": triggered / trials,
        "shift_rate": shifted_count / trials,
        "avg_length": sum(lengths) / len(lengths) if lengths else 0.0,
    }
#sim_engine