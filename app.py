import random
import pandas as pd
import streamlit as st

st.set_page_config(page_title="FrameSwitch Sim", page_icon="🧬", layout="wide")

CODON_TABLE = {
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

PRESETS = {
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
):
    clean_rna = clean_rna_sequence(rna)
    i = 0
    shifted = False
    slip_site = None
    steps = []
    protein = []

    while i + 2 < len(clean_rna):
        window = clean_rna[i : i + 7]
        is_slippery = len(set(window)) <= 2 and len(window) >= 6
        slipped_this_step = False

        if not shifted and slip_site is None:
            effective_prob = min(
                slip_prob * (slippery_multiplier if is_slippery else 1.0),
                0.95,
            )
            if rng.random() < effective_prob:
                i = max(0, i - 1)
                shifted = True
                slip_site = i
                slipped_this_step = True

        codon = clean_rna[i : i + 3]
        if len(codon) < 3:
            break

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
        i += 3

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
):
    rng = random.Random(seed)
    triggered = 0
    shifted_count = 0
    lengths = []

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


st.title("🧬 FrameSwitch Sim — Ribosomal Frameshift Kill-Switch Explorer")
st.caption(
    "Interactive toy simulator exploring how -1 ribosomal frameshifting in cancer-like states "
    "can activate a synthetic payload while testing safety margins against healthy-cell leakiness."
)

with st.sidebar:
    st.header("Simulation Parameters")
    preset_name = st.selectbox("Sequence Preset", list(PRESETS.keys()))
    rna_input = st.text_area(
        "RNA Sequence (A, C, G, U/T)",
        value=PRESETS[preset_name],
        height=90,
    )
    healthy_prob = st.slider("Healthy Cell Base Slip Prob", 0.0, 0.25, 0.01, 0.005)
    cancer_prob = st.slider("Cancer Cell Base Slip Prob", 0.0, 0.80, 0.35, 0.01)
    slip_mult = st.slider("Slippery Motif Multiplier", 1.0, 10.0, 4.0, 0.5)
    min_len = st.slider("Min Shifted Peptide Length (Kill Trigger)", 1, 15, 6, 1)
    trials = st.select_slider(
        "Monte Carlo Trials per Group",
        options=[200, 500, 1000, 2500, 5000],
        value=1000,
    )
    seed = st.number_input("Random Seed", min_value=1, max_value=999999, value=42, step=1)

clean_check = clean_rna_sequence(rna_input)
if len(clean_check) < 3:
    st.error("Please enter at least 3 valid nucleotides (A, C, G, U, or T).")
    st.stop()

healthy_stats = run_cohort(clean_check, healthy_prob, slip_mult, min_len, trials, seed)
cancer_stats = run_cohort(clean_check, cancer_prob, slip_mult, min_len, trials, seed + 1)

col1, col2, col3 = st.columns(3)
col1.metric(
    "Healthy Kill-Switch Activation",
    f"{healthy_stats['activation_rate']:.1%}",
    f"Shift rate: {healthy_stats['shift_rate']:.1%}",
)
col2.metric(
    "Cancer Kill-Switch Activation",
    f"{cancer_stats['activation_rate']:.1%}",
    f"Shift rate: {cancer_stats['shift_rate']:.1%}",
)
selectivity = (
    cancer_stats["activation_rate"] / healthy_stats["activation_rate"]
    if healthy_stats["activation_rate"] > 0
    else float("inf")
)
col3.metric(
    "Selectivity Ratio (Cancer / Healthy)",
    "∞ (0% healthy)" if selectivity == float("inf") else f"{selectivity:.2f}x",
)

st.divider()

st.subheader("Safety Margin Stress Test")
max_healthy_pct = st.slider(
    "Max Acceptable Healthy Activation (%)",
    min_value=0.1,
    max_value=10.0,
    value=1.0,
    step=0.1,
)
max_healthy_rate = max_healthy_pct / 100.0

multipliers = [2.0, 4.0, 6.0, 8.0, 10.0]
sweep_rows = []
chart_rows = []

for m in multipliers:
    h = run_cohort(clean_check, healthy_prob, m, min_len, trials, seed)
    c = run_cohort(clean_check, cancer_prob, m, min_len, trials, seed + 1)
    h_rate = h["activation_rate"]
    c_rate = c["activation_rate"]
    margin_pts = (c_rate - h_rate) * 100.0
    ratio = f"{c_rate / h_rate:.1f}x" if h_rate > 0 else "∞ (0% leak)"

    passed = h_rate <= max_healthy_rate
    status = "PASS (Safe)" if passed else "FAIL (Leaky)"

    sweep_rows.append({
        "Status": status,
        "Slippery Multiplier": m,
        "Healthy Activation": f"{h_rate:.2%}",
        "Cancer Activation": f"{c_rate:.2%}",
        "Safety Gap": f"{margin_pts:+.1f} pts",
        "Selectivity Ratio": ratio,
    })
    chart_rows.append({
        "Slippery Multiplier": m,
        "Healthy Activation (%)": h_rate * 100.0,
        "Cancer Activation (%)": c_rate * 100.0,
        "Max Safe Threshold (%)": max_healthy_pct,
    })

st.dataframe(pd.DataFrame(sweep_rows), use_container_width=True, hide_index=True)

safe_count = sum(1 for row in sweep_rows if row["Status"].startswith("PASS"))
st.caption(
    f"Passed {safe_count} of {len(sweep_rows)} stress levels under a {max_healthy_pct:.1f}% healthy-cell leak threshold."
)

chart_df = pd.DataFrame(chart_rows).set_index("Slippery Multiplier")
st.line_chart(chart_df)

st.divider()

st.subheader("Single-Ribosome Trace Inspector")
inspect_mode = st.radio(
    "Simulate Single Ribosome As:",
    ["Cancer Cell", "Healthy Cell"],
    horizontal=True,
)
active_prob = cancer_prob if inspect_mode == "Cancer Cell" else healthy_prob
trace_seed = st.number_input(
    "Trace Seed",
    min_value=1,
    max_value=999999,
    value=101,
    step=1,
)

single = translate_with_frameshift(
    clean_check,
    active_prob,
    slip_mult,
    random.Random(trace_seed),
)
triggered_now = single["shifted"] and single["payload_length"] >= min_len

st.write(
    f"**Peptide Produced:** `{single['peptide']}` "
    f"| **Frameshifted:** `{single['shifted']}` "
    f"| **Slip Position:** `{single['slip_site']}` "
    f"| **Kill Triggered:** `{'YES' if triggered_now else 'NO'}`"
)

if single["steps"]:
    st.dataframe(pd.DataFrame(single["steps"]), use_container_width=True, hide_index=True)

st.subheader("Cohort Comparison Table")
summary_df = pd.DataFrame([
    {
        "Cell State": "Healthy",
        "Base Slip Prob": healthy_prob,
        "Frameshift Rate": f"{healthy_stats['shift_rate']:.1%}",
        "Kill-Switch Activation": f"{healthy_stats['activation_rate']:.1%}",
        "Mean Peptide Length (excl. *)": round(healthy_stats["avg_length"], 2),
    },
    {
        "Cell State": "Cancer",
        "Base Slip Prob": cancer_prob,
        "Frameshift Rate": f"{cancer_stats['shift_rate']:.1%}",
        "Kill-Switch Activation": f"{cancer_stats['activation_rate']:.1%}",
        "Mean Peptide Length (excl. *)": round(cancer_stats["avg_length"], 2),
    },
])
st.dataframe(summary_df, use_container_width=True, hide_index=True)
