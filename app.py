"""FrameSwitch Lab: a kid-friendly experiment lab built on top of sim_engine.

Kids pick an experiment, make a guess, run it, and every run is saved to a
notebook. One click turns the notebook into a plain-language lab report
(HTML, downloadable, printable as PDF).
"""
import random
from datetime import date
from html import escape as esc

import streamlit as st
import streamlit.components.v1 as components

from sim_engine import PRESETS, clean_rna_sequence, run_cohort, translate_with_frameshift

st.set_page_config(page_title="FrameSwitch Lab", page_icon="🧬", layout="wide")

# ----------------------------------------------------------------------------
# Styling
# ----------------------------------------------------------------------------
BAR_CSS = """
.bar-row { display:flex; align-items:center; gap:10px; margin:5px 0; }
.bar-label { width:260px; font-size:0.85rem; }
.bar-track { flex:1; height:18px; background:rgba(148,163,184,0.25); border-radius:9px; overflow:hidden; }
.bar-fill { height:100%; border-radius:9px; }
.bar-healthy { background:#10b981; }
.bar-sneaky { background:#fb7185; }
.bar-val { width:60px; font-weight:700; font-size:0.85rem; text-align:right; }
"""

st.markdown(
    "<style>"
    + """
    .stApp {
        background:
            radial-gradient(circle at 12% 10%, rgba(34, 211, 238, 0.08), transparent 36%),
            radial-gradient(circle at 88% 15%, rgba(251, 113, 133, 0.08), transparent 38%),
            #090d16;
        color: #e2e8f0;
    }
    [data-testid="stSidebar"] { background:#0d1322; border-right:1px solid rgba(148,163,184,0.14); }
    .hero-card {
        background: linear-gradient(135deg, rgba(15,23,42,0.92), rgba(17,24,39,0.78));
        border: 1px solid rgba(56,189,248,0.25); border-radius:16px;
        padding:1.25rem 1.4rem; margin-bottom:1rem; box-shadow:0 12px 32px rgba(0,0,0,0.35);
    }
    .hero-badge {
        display:inline-block; font-size:0.72rem; font-weight:700; letter-spacing:0.08em;
        text-transform:uppercase; color:#22d3ee; background:rgba(34,211,238,0.12);
        border:1px solid rgba(34,211,238,0.3); padding:0.2rem 0.6rem; border-radius:999px; margin-bottom:0.55rem;
    }
    .hero-title { font-size:1.8rem; font-weight:800; margin:0 0 0.35rem 0; color:#f8fafc; }
    .hero-sub { color:#94a3b8; font-size:1.02rem; margin:0; }
    .verdict-pass {
        background:rgba(16,185,129,0.12); border:1px solid rgba(16,185,129,0.4); color:#a7f3d0;
        border-radius:12px; padding:0.85rem 1rem; margin:0.6rem 0 1rem 0; font-size:0.98rem;
    }
    .verdict-warn {
        background:rgba(251,113,133,0.12); border:1px solid rgba(251,113,133,0.4); color:#fecdd3;
        border-radius:12px; padding:0.85rem 1rem; margin:0.6rem 0 1rem 0; font-size:0.98rem;
    }
    .rna-ribbon {
        display:flex; flex-wrap:wrap; gap:4px; padding:0.8rem; background:#0b101d;
        border:1px solid rgba(148,163,184,0.16); border-radius:12px; margin:0.5rem 0 1rem 0;
    }
    .nt-box {
        width:28px; height:36px; border-radius:7px; display:flex; flex-direction:column;
        align-items:center; justify-content:center; font-family:monospace; font-weight:700;
        font-size:0.85rem; border:1px solid rgba(255,255,255,0.08);
    }
    .nt-idx { font-size:0.55rem; opacity:0.65; line-height:1; }
    .nt-A { background:rgba(52,211,153,0.18); color:#6ee7b7; }
    .nt-U { background:rgba(251,191,36,0.18); color:#fcd34d; }
    .nt-G { background:rgba(56,189,248,0.18); color:#7dd3fc; }
    .nt-C { background:rgba(192,132,252,0.18); color:#d8b4fe; }
    .nt-slip { outline:2px solid #fb7185; box-shadow:0 0 10px rgba(251,113,133,0.55); }
    ul.found { font-size:1.02rem; line-height:1.6; }
    """
    + BAR_CSS
    + "</style>",
    unsafe_allow_html=True,
)

# ----------------------------------------------------------------------------
# Helpers
# ----------------------------------------------------------------------------
def out_of_100(rate: float) -> str:
    """Turn a rate (0-1) into words a 10-year-old can picture."""
    v = rate * 100
    if v >= 99.5:
        return "almost all of them (nearly 100 out of every 100)"
    if v < 0.5:
        return "almost none of them (fewer than 1 in every 200)"
    if v < 1.5:
        return "about 1 out of every 100"
    return f"about {round(v)} out of every 100"


def pw(rate: float, noun: str = "cells") -> str:
    """Plain-language count plus exact percent, for the written report."""
    v = rate * 100
    if v >= 99.5:
        return f"almost all {noun} ({v:.1f}%)"
    if v < 0.5:
        return f"almost no {noun} ({v:.1f}%)"
    return f"about {round(v)} in every 100 {noun} ({v:.1f}%)"


def render_rna_ribbon(rna: str, slip_site) -> str:
    tiles = []
    for idx, base in enumerate(rna):
        slip_cls = " nt-slip" if slip_site is not None and idx == slip_site else ""
        tiles.append(
            f'<div class="nt-box nt-{base}{slip_cls}">'
            f'<span class="nt-idx">{idx}</span><span>{base}</span></div>'
        )
    return f'<div class="rna-ribbon">{"".join(tiles)}</div>'


def bars_html(rows) -> str:
    """rows: list of (label, percent, kind) where kind is 'healthy' or 'sneaky'."""
    if not rows:
        return ""
    top = max(r[1] for r in rows) or 1.0
    out = []
    for label, pct, kind in rows:
        width = max(pct / top * 100, 1.5) if pct > 0 else 0.5
        out.append(
            f'<div class="bar-row"><div class="bar-label">{esc(label)}</div>'
            f'<div class="bar-track"><div class="bar-fill bar-{kind}" style="width:{width:.1f}%"></div></div>'
            f'<div class="bar-val">{pct:.1f}%</div></div>'
        )
    return "".join(out)


def li_html(items) -> str:
    return '<ul class="found">' + "".join(f"<li>{esc(i)}</li>" for i in items) + "</ul>"


def save_entry(entry: dict) -> None:
    st.session_state.setdefault("notebook", []).append(entry)
    st.session_state[f"last_{entry['id']}"] = entry


def show_entry(e: dict) -> None:
    ok = e["guess_ok"]
    cls = "verdict-pass" if ok else "verdict-warn"
    head = "✅ Your guess was right!" if ok else "😮 Surprise! Your guess was different."
    st.markdown(
        f'<div class="{cls}"><strong>{head}</strong> You guessed: {esc(e["guess_text"])}. '
        f'{esc(e["answer_text"])}</div>',
        unsafe_allow_html=True,
    )
    st.markdown("#### 👀 What happened")
    st.markdown(li_html(e["findings"]), unsafe_allow_html=True)
    if e.get("ribbon"):
        rna, slip = e["ribbon"]
        st.caption("The message the reader read. The glowing letter is where it slipped.")
        st.markdown(render_rna_ribbon(rna, slip), unsafe_allow_html=True)
    if e.get("bars"):
        st.markdown(bars_html(e["bars"]), unsafe_allow_html=True)
        st.caption("🟢 healthy cells · 🔴 sneaky cells. Bars show how many set off the alarm.")
    st.info("💡 **What it means:** " + e["meaning"])
    st.success("📓 Saved to your notebook!")


def pick_sequence(label: str, key: str, index: int = 0):
    """Preset dropdown plus 'type my own'. Returns (name, cleaned_rna or None)."""
    custom = "✏️ Type my own"
    choice = st.selectbox(label, list(PRESETS.keys()) + [custom], index=index, key=f"{key}_sel")
    if choice == custom:
        raw = st.text_input("My secret message (letters A, C, G, U)", value="AUGGGAAAUUUCCCAAAGGG", key=f"{key}_txt")
        cleaned = clean_rna_sequence(raw)
        name = "My own message"
    else:
        cleaned = clean_rna_sequence(PRESETS[choice])
        name = choice
    if len(cleaned) < 3:
        st.warning("Type at least 3 letters (A, C, G, or U).")
        return name, None
    return name, cleaned


# ----------------------------------------------------------------------------
# Hero + lab bench (sidebar)
# ----------------------------------------------------------------------------
st.markdown(
    """
    <div class="hero-card">
        <div class="hero-badge">Pretend Science Lab</div>
        <h1 class="hero-title">🧬 FrameSwitch Lab</h1>
        <p class="hero-sub">
            Inside every cell, tiny machines called <b>ribosomes</b> read a recipe one 3-letter word at a time.
            Sometimes a reader <b>slips back one letter</b> and the whole message changes.
            Can we use that slip to set off an <b>alarm</b> in sneaky cells (like cancer cells) but not in healthy ones?
            Pick an experiment, make a guess, and find out!
        </p>
    </div>
    """,
    unsafe_allow_html=True,
)

with st.sidebar:
    st.header("🔧 Lab Bench")
    st.caption("Turn the knobs, then run an experiment to see what changes.")
    preset_name = st.selectbox("Recipe message (preset)", list(PRESETS.keys()))
    rna_input = st.text_area("Or edit the message (A, C, G, U)", value=PRESETS[preset_name], height=90)
    healthy_prob = st.slider("Healthy cells: how often does the reader slip?", 0.0, 0.25, 0.01, 0.005)
    cancer_prob = st.slider("Sneaky cells: how often does the reader slip?", 0.0, 0.80, 0.35, 0.01)
    slip_mult = st.slider("Sticky-spot power (makes slips more likely)", 1.0, 10.0, 4.0, 0.5)
    min_len = st.slider("Alarm rings if the odd chain is at least this long", 1, 15, 6, 1)
    trials = st.select_slider("How many pretend cells per group", options=[200, 500, 1000, 2500, 5000], value=1000)
    seed = st.number_input("Dice seed (same seed = same dice rolls)", min_value=1, max_value=999999, value=42, step=1)

seq = clean_rna_sequence(rna_input)
seq_ok = len(seq) >= 3
if not seq_ok:
    st.sidebar.error("Please enter at least 3 valid letters (A, C, G, U).")

# ----------------------------------------------------------------------------
# Experiments
# ----------------------------------------------------------------------------
def exp1():
    st.subheader("🔬 Experiment 1: Meet One Tiny Reader")
    st.write("Watch a single ribosome read the message. Will it slip? Remember: one reader is just one roll of the dice.")
    if not seq_ok:
        st.warning("Fix the message in the Lab Bench first.")
        return
    who = st.radio("Which kind of cell is the reader in?", ["Healthy cell", "Sneaky cell"], index=1, horizontal=True, key="e1_who")
    guess = st.radio("🤔 My guess: will the reader slip?", ["Yes, it will slip", "No, it won't slip"], horizontal=True, key="e1_guess")
    dice = st.number_input("Dice seed for this reader", 1, 999999, 101, 1, key="e1_seed")
    if st.button("▶️ Run Experiment 1", key="e1_run"):
        prob = cancer_prob if who == "Sneaky cell" else healthy_prob
        r = translate_with_frameshift(seq, prob, slip_mult, random.Random(int(dice)))
        shifted = bool(r["shifted"])
        alarm = shifted and r["payload_length"] >= min_len
        peptide = r["peptide"] or "(nothing)"
        findings = [
            f"The reader was inside a {who.lower()} that slips about {prob * 100:.1f}% of the time at normal spots.",
            ("The reader SLIPPED back one letter" + (f" at spot {r['slip_site']}." if r["slip_site"] is not None else "."))
            if shifted else "The reader did NOT slip. It read the message the normal way.",
            f"The chain of tiny building blocks it made: {peptide}",
            "The alarm RANG! 🚨" if alarm else "The alarm stayed quiet. 😴",
        ]
        if "*" in peptide:
            findings.insert(3, "The * is a stop sign. It tells the reader to stop building the chain.")
        if shifted:
            meaning = ("When the reader slips back one letter, every 3-letter word after that spot changes. That is called a "
                       "frameshift. ")
            meaning += ("The odd chain was long enough, so it rang the alarm." if alarm
                        else "But the odd chain was too short, so no alarm this time.")
        else:
            meaning = ("No slip this time, so the message was read normally. But that's only one try! "
                       "That's why we need Experiment 2: lots of cells at once.")
        kind = "cancer cell" if who == "Sneaky cell" else "healthy cell"
        plain_res = [f"The chance of a slip at a normal spot was {prob * 100:.1f}%.",
                     (f"The reader slipped back one letter at position {r['slip_site']}." if shifted
                      else "The reader did not slip.")]
        if r["peptide"]:
            plain_res.append(f"It built a chain {r['payload_length']} building blocks long: {r['peptide']}")
        plain_res.append(f"The alarm {'turned on' if alarm else 'stayed off'}. It needs a slip plus a chain of at least {min_len} blocks.")
        if shifted and alarm:
            bottom = "The slip changed how the rest of the message was read, and the chain was long enough to turn the alarm on."
        elif shifted:
            bottom = "The slip changed how the rest of the message was read, but the chain was too short to turn the alarm on."
        else:
            bottom = "There was no slip, so the alarm stayed off. This is only one cell, so it is just one roll of the dice. The many-cell runs give a more reliable picture."
        save_entry({
            "id": "e1",
            "plain": {"test": f"We followed one reader (ribosome) through the message in a {kind}.", "results": plain_res, "bottom": bottom}, "title": "Meet One Tiny Reader",
            "question": "Will one tiny reader slip while reading the message?",
            "guess_text": guess, "guess_ok": guess.startswith("Yes") == shifted,
            "answer_text": "The reader slipped." if shifted else "The reader did not slip.",
            "settings": [("Kind of cell", who), ("Slip chance", f"{prob * 100:.1f}%"),
                         ("Sticky-spot power", f"{slip_mult:g}x"), ("Dice seed", str(int(dice)))],
            "findings": findings, "meaning": meaning, "bars": None, "ribbon": (seq, r["slip_site"]),
        })
    if st.session_state.get("last_e1"):
        show_entry(st.session_state["last_e1"])


def exp2():
    st.subheader("🏁 Experiment 2: The Big Race")
    st.write("Now we test lots and lots of pretend cells. Which group rings the alarm more: healthy cells or sneaky cells? "
             "Try changing the Lab Bench knobs and running it again!")
    if not seq_ok:
        st.warning("Fix the message in the Lab Bench first.")
        return
    guess = st.radio("🤔 My guess: which group rings the alarm more?",
                     ["Healthy cells", "Sneaky cells", "Both the same"], horizontal=True, key="e2_guess")
    if st.button("▶️ Run Experiment 2", key="e2_run"):
        h = run_cohort(seq, healthy_prob, slip_mult, min_len, trials, seed)
        c = run_cohort(seq, cancer_prob, slip_mult, min_len, trials, seed + 1)
        ha, ca = h["activation_rate"], c["activation_rate"]
        if abs(ca - ha) < 0.01:
            truth, answer = "Both the same", "Both groups rang the alarm about equally."
        elif ca > ha:
            truth, answer = "Sneaky cells", "Sneaky cells rang the alarm more."
        else:
            truth, answer = "Healthy cells", "Healthy cells rang the alarm more."
        ratio = (f"Sneaky cells rang the alarm {ca / ha:.1f} times as often as healthy cells." if ha > 0 and ca > ha
                 else "No healthy cell rang the alarm at all." if ha == 0 else "The two groups were close.")
        findings = [
            f"We tested {trials} pretend cells in each group.",
            f"Healthy cells: the reader slipped in {out_of_100(h['shift_rate'])}, and the alarm rang for {out_of_100(ha)}.",
            f"Sneaky cells: the reader slipped in {out_of_100(c['shift_rate'])}, and the alarm rang for {out_of_100(ca)}.",
            ratio,
        ]
        if ca > ha and ha <= 0.03 and ca - ha >= 0.10:
            meaning = ("This is a pretty good alarm! It rings a lot in sneaky cells and hardly ever in healthy ones, "
                       "so it can tell them apart.")
        elif ca > ha and ca - ha >= 0.10:
            meaning = ("The alarm rings MUCH more in sneaky cells, which is great. But some healthy cells ring it by mistake "
                       "(a false alarm). Scientists want that number as small as possible, so they would keep improving the design.")
        elif ca > ha:
            meaning = ("The alarm rings a little more in sneaky cells, but the gap is small. Scientists would want to make it bigger.")
        else:
            meaning = "This alarm can't tell sneaky cells from healthy ones, so it would not be useful yet."
        gap = (ca - ha) * 100
        if ca > ha and ha <= 0.03 and ca - ha >= 0.10:
            bottom = "The alarm turns on mostly in cancer cells and rarely in healthy ones, so it separates the two groups well."
        elif ca > ha and ca - ha >= 0.10:
            bottom = (f"The alarm turns on far more in cancer cells, but it also turns on by mistake in {pw(ha, 'healthy cells')}. "
                      "If this were real, that would mean harming healthy cells, so the design needs improving.")
        elif ca > ha:
            bottom = "The alarm turns on only slightly more in cancer cells. The gap is too small to be useful."
        else:
            bottom = "The alarm does not separate cancer cells from healthy cells."
        save_entry({
            "id": "e2",
            "plain": {"test": f"We simulated {trials} healthy cells and {trials} cancer cells and counted how many turned the alarm on.",
                      "results": [f"Healthy cells: the reader slipped in {pw(h['shift_rate'])}. The alarm turned on in {pw(ha)}.",
                                  f"Cancer cells: the reader slipped in {pw(c['shift_rate'])}. The alarm turned on in {pw(ca)}.",
                                  f"The gap between the groups is {gap:.0f} percentage points. " + ratio],
                      "bottom": bottom}, "title": "The Big Race",
            "question": "Which group rings the alarm more, healthy cells or sneaky cells?",
            "guess_text": guess, "guess_ok": guess == truth, "answer_text": answer,
            "settings": [("Pretend cells per group", str(trials)),
                         ("Healthy slip chance", f"{healthy_prob * 100:.1f}%"),
                         ("Sneaky slip chance", f"{cancer_prob * 100:.1f}%"),
                         ("Sticky-spot power", f"{slip_mult:g}x"),
                         ("Alarm needs a chain of at least", f"{min_len} blocks")],
            "findings": findings, "meaning": meaning, "ribbon": None,
            "bars": [("Healthy cells ring the alarm", ha * 100, "healthy"),
                     ("Sneaky cells ring the alarm", ca * 100, "sneaky")],
        })
    if st.session_state.get("last_e2"):
        show_entry(st.session_state["last_e2"])


def exp3():
    st.subheader("🍯 Experiment 3: The Sticky Spot")
    st.write("Some places in the message are extra slippery. What happens to the alarm if we make that spot stickier and stickier? "
             "We also set a **false-alarm limit**: the most healthy cells we are OK with ringing the alarm by mistake.")
    if not seq_ok:
        st.warning("Fix the message in the Lab Bench first.")
        return
    limit = st.slider("False-alarm limit (% of healthy cells)", 0.1, 50.0, 15.0, 0.1, key="e3_limit")
    guess = st.radio("🤔 My guess: if the spot gets stickier, what happens to healthy cells?",
                     ["More healthy cells will false-alarm", "About the same", "Fewer healthy cells will false-alarm"],
                     key="e3_guess")
    if st.button("▶️ Run Experiment 3", key="e3_run"):
        mults = [1.0, 2.0, 4.0, 6.0, 8.0, 10.0]
        rows, bars, passes, gaps = [], [], [], []
        for m in mults:
            h = run_cohort(seq, healthy_prob, m, min_len, trials, seed)["activation_rate"]
            c = run_cohort(seq, cancer_prob, m, min_len, trials, seed + 1)["activation_rate"]
            rows.append((m, h, c))
            bars.append((f"Power {m:g}x: healthy", h * 100, "healthy"))
            bars.append((f"Power {m:g}x: sneaky", c * 100, "sneaky"))
            ok = h * 100 <= limit
            passes.append(ok)
            gaps.append((c - h) * 100 if ok else None)
        diff = rows[-1][1] - rows[0][1]
        truth = ("More healthy cells will false-alarm" if diff > 0.005
                 else "Fewer healthy cells will false-alarm" if diff < -0.005 else "About the same")
        answer = (f"At power 1x, {out_of_100(rows[0][1])} healthy cells false-alarmed. "
                  f"At power 10x, it was {out_of_100(rows[-1][1])}.")
        n_pass = sum(passes)
        findings = [f"Our false-alarm limit was {limit:.1f}% of healthy cells.",
                    f"{n_pass} of {len(mults)} sticky-spot levels stayed under the limit."]
        fails = [m for m, ok in zip(mults, passes) if not ok]
        if fails:
            findings.append(f"The first level over the limit was power {fails[0]:g}x.")
        valid = [(g, m) for g, m in zip(gaps, mults) if g is not None]
        if valid:
            g, m = max(valid)
            findings.append(f"The best safe level was power {m:g}x, where sneaky cells rang the alarm {g:.0f} percentage points more than healthy ones.")
        else:
            findings.append("No level was safe enough. Try a lower healthy slip chance or a higher limit.")
        meaning = ("A stickier spot makes healthy readers slip more too, so false alarms can creep up. "
                   "Scientists look for the sweet spot: loud in sneaky cells, quiet in healthy ones."
                   if diff > 0.005 else
                   "In this run, making the spot stickier barely changed the false alarms in healthy cells. "
                   "Try a higher healthy slip chance in the Lab Bench and run it again.")
        if rows[-1][2] < rows[0][2] - 0.05:
            meaning += (" Interesting: the alarm also got QUIETER in sneaky cells! A slip at the wrong spot can make a "
                        "chain that is too short to ring the alarm, so more sticky is not always better.")
        best = max(valid) if valid else None
        bottom = (f"Raising the sticky-spot power raised false alarms in healthy cells, from {rows[0][1] * 100:.1f}% at 1x to "
                  f"{rows[-1][1] * 100:.1f}% at 10x." if diff > 0.005 else
                  "Raising the sticky-spot power barely changed false alarms in healthy cells.")
        if best is None:
            bottom += " No level stayed within the limit."
        else:
            bottom += f" The best level within the limit was {best[1]:g}x."
        if rows[-1][2] < rows[0][2] - 0.05:
            bottom += (" The alarm also got weaker in cancer cells at higher power, because a slip at the wrong spot can make "
                       "a chain that is too short to count.")
        save_entry({
            "id": "e3",
            "plain": {"test": (f"We raised the sticky-spot power from 1x to 10x and checked healthy and cancer cells at each level. "
                               f"Safety limit: no more than {limit:.1f}% of healthy cells should turn the alarm on."),
                      "results": findings, "bottom": bottom,
                      "table": {"head": ["Sticky-spot power", "Healthy cells: alarm on", "Cancer cells: alarm on", "Within safety limit?"],
                                "rows": [[f"{m:g}x", f"{h * 100:.1f}%", f"{c * 100:.1f}%", "Yes" if ok else "No"]
                                         for (m, h, c), ok in zip(rows, passes)]}}, "title": "The Sticky Spot",
            "question": "What happens to false alarms in healthy cells when the sticky spot gets stickier?",
            "guess_text": guess, "guess_ok": guess == truth, "answer_text": answer,
            "settings": [("Sticky-spot powers tested", ", ".join(f"{m:g}x" for m in mults)),
                         ("False-alarm limit", f"{limit:.1f}%"),
                         ("Pretend cells per group", str(trials)),
                         ("Healthy slip chance", f"{healthy_prob * 100:.1f}%"),
                         ("Sneaky slip chance", f"{cancer_prob * 100:.1f}%")],
            "findings": findings, "meaning": meaning, "bars": bars, "ribbon": None,
        })
    if st.session_state.get("last_e3"):
        show_entry(st.session_state["last_e3"])


def exp4():
    st.subheader("🧩 Experiment 4: Message Showdown")
    st.write("Two different messages, same cells. Which message makes the better alarm? A better alarm has a **bigger gap** "
             "between sneaky cells and healthy cells.")
    col_a, col_b = st.columns(2)
    with col_a:
        name_a, seq_a = pick_sequence("Message A", "e4a")
    with col_b:
        name_b, seq_b = pick_sequence("Message B", "e4b", index=min(2, len(PRESETS) - 1))
    guess = st.radio("🤔 My guess: which message makes the better alarm?",
                     ["Message A", "Message B", "They're about the same"], horizontal=True, key="e4_guess")
    if st.button("▶️ Run Experiment 4", key="e4_run"):
        if seq_a is None or seq_b is None:
            st.error("Both messages need at least 3 letters.")
            return
        res = {}
        for tag, s in (("A", seq_a), ("B", seq_b)):
            h = run_cohort(s, healthy_prob, slip_mult, min_len, trials, seed)["activation_rate"]
            c = run_cohort(s, cancer_prob, slip_mult, min_len, trials, seed + 1)["activation_rate"]
            res[tag] = (h, c, (c - h) * 100)
        ga, gb = res["A"][2], res["B"][2]
        if abs(ga - gb) < 2:
            truth, answer = "They're about the same", "The two messages made about the same alarm."
        elif ga > gb:
            truth, answer = "Message A", "Message A made the better alarm."
        else:
            truth, answer = "Message B", "Message B made the better alarm."
        findings = []
        for tag, nm in (("A", name_a), ("B", name_b)):
            h, c, g = res[tag]
            findings.append(f"Message {tag} ({nm}): healthy cells rang the alarm for {out_of_100(h)}, "
                            f"sneaky cells for {out_of_100(c)}. The gap is {g:.0f} percentage points.")
        meaning = ("The gap tells us how well the alarm picks out sneaky cells. A bigger gap is better. "
                   "Because the two messages gave different gaps, the letters in the message really do matter!"
                   if abs(ga - gb) >= 2 else
                   "Both messages gave nearly the same gap, so the letters did not matter much here. Try two very different messages!")
        win = ("Message A" if ga > gb else "Message B")
        bottom = (f"{win} separates cancer cells from healthy cells better (gap of {max(ga, gb):.0f} points versus {min(ga, gb):.0f}). "
                  "So the letters in the message change how well the alarm works."
                  if abs(ga - gb) >= 2 else
                  "Both messages separate the two cell types about equally well.")
        if abs(ga - gb) >= 2:
            lo = "Message A" if res["A"][0] < res["B"][0] else "Message B"
            if lo != win and abs(res["A"][0] - res["B"][0]) >= 0.02:
                bottom += (f" However, {lo} has fewer false alarms in healthy cells "
                           f"({min(res['A'][0], res['B'][0]) * 100:.1f}% versus {max(res['A'][0], res['B'][0]) * 100:.1f}%).")
        plain_res4 = [f"Message {t} ({nm}): the alarm turned on in {pw(res[t][0], 'healthy cells')} and in {pw(res[t][1], 'cancer cells')}. "
                      f"The gap is {res[t][2]:.0f} percentage points."
                      for t, nm in (("A", name_a), ("B", name_b))]
        save_entry({
            "id": "e4",
            "plain": {"test": "We compared two different messages using the same simulated cells. A bigger gap between cancer and healthy cells means a better alarm.",
                      "results": plain_res4, "bottom": bottom}, "title": "Message Showdown",
            "question": "Which message makes the better alarm?",
            "guess_text": guess, "guess_ok": guess == truth, "answer_text": answer,
            "settings": [("Message A", name_a), ("Message B", name_b),
                         ("Pretend cells per group", str(trials)),
                         ("Healthy slip chance", f"{healthy_prob * 100:.1f}%"),
                         ("Sneaky slip chance", f"{cancer_prob * 100:.1f}%"),
                         ("Sticky-spot power", f"{slip_mult:g}x")],
            "findings": findings, "meaning": meaning, "ribbon": None,
            "bars": [(f"A: healthy", res["A"][0] * 100, "healthy"), (f"A: sneaky", res["A"][1] * 100, "sneaky"),
                     (f"B: healthy", res["B"][0] * 100, "healthy"), (f"B: sneaky", res["B"][1] * 100, "sneaky")],
        })
    if st.session_state.get("last_e4"):
        show_entry(st.session_state["last_e4"])


# ----------------------------------------------------------------------------
# Lab report (HTML, kid friendly, printable)
# ----------------------------------------------------------------------------
REPORT_CSS = """
body { font-family: Georgia, 'Times New Roman', serif; font-size:17px; line-height:1.6;
       color:#1f2937; background:#fff; max-width:800px; margin:0 auto; padding:28px; }
h1 { font-size:1.8rem; margin-bottom:0; color:#111827; }
h2 { font-size:1.25rem; margin:0 0 4px 0; color:#111827; }
h3 { font-size:1rem; margin:14px 0 4px 0; color:#374151; text-transform:uppercase; letter-spacing:0.04em; }
.date { color:#6b7280; margin-top:2px; }
.key { background:#f3f4f6; border-radius:8px; padding:8px 18px; margin:16px 0 8px 0; font-size:0.95rem; }
.run { border-top:2px solid #d1d5db; padding-top:14px; margin-top:22px; }
.settings { color:#6b7280; font-size:0.9rem; }
.bottom { background:#eff6ff; border-left:4px solid #3b82f6; padding:8px 14px; margin-top:12px; }
table { border-collapse:collapse; width:100%; margin:8px 0; font-size:0.95rem; }
th, td { border:1px solid #d1d5db; padding:6px 10px; text-align:left; }
th { background:#f3f4f6; }
.rna-ribbon { display:flex; flex-wrap:wrap; gap:3px; padding:8px; background:#f3f4f6; border-radius:8px; }
.nt-box { width:26px; height:34px; border-radius:6px; display:flex; flex-direction:column;
          align-items:center; justify-content:center; font-family:monospace; font-weight:700; font-size:0.85rem; }
.nt-idx { font-size:0.5rem; opacity:0.6; line-height:1; }
.nt-A { background:#bbf7d0; color:#166534; } .nt-U { background:#fde68a; color:#92400e; }
.nt-G { background:#bae6fd; color:#075985; } .nt-C { background:#e9d5ff; color:#6b21a8; }
.nt-slip { outline:3px solid #e11d48; }
@media print { .run { page-break-inside:avoid; } }
""" + BAR_CSS


REPORT_TITLES = {"e1": "One cell, up close", "e2": "Healthy cells vs. cancer cells",
                 "e3": "Raising the sticky-spot power", "e4": "Comparing two messages"}


def adult(text: str) -> str:
    """Swap the lab's playful words for plain ones in the written report."""
    for a, b in (("Sneaky", "Cancer"), ("sneaky", "cancer"), ("Pretend", "Simulated"), ("pretend", "simulated"),
                 ("rang the alarm", "turned on the alarm"), ("ring the alarm", "turn on the alarm"),
                 ("false-alarmed", "turned on the alarm by mistake")):
        text = text.replace(a, b)
    return text


def build_report(title: str, notebook: list) -> str:
    """Plain-language report of the simulation results only."""
    parts = [
        f"<!DOCTYPE html><html><head><meta charset='utf-8'><title>{esc(title)}</title><style>{REPORT_CSS}</style></head><body>",
        f"<h1>{esc(title)}</h1><p class='date'>{date.today():%B %d, %Y}</p>",
        "<div class='key'><b>How to read these results</b><ul>"
        "<li><b>Slip:</b> the cell's reading machine steps back one letter and reads the rest of the message differently.</li>"
        "<li><b>Alarm:</b> the kill switch turning on. It needs a slip and a long enough chain of building blocks.</li>"
        "<li><b>False alarm:</b> the alarm turning on in a healthy cell.</li>"
        "<li>These numbers come from a computer simulation, not from a real lab test.</li></ul></div>",
    ]
    if not notebook:
        parts.append("<p>No results yet. Run an experiment first.</p>")
    for i, e in enumerate(notebook, 1):
        pl = e["plain"]
        parts.append(f"<div class='run'><h2>Result {i}: {esc(REPORT_TITLES.get(e['id'], e['title']))}</h2>")
        parts.append(f"<p>{esc(pl['test'])}</p>")
        parts.append("<p class='settings'>Settings: " + " · ".join(f"{esc(adult(k))}: {esc(adult(v))}" for k, v in e["settings"]) + "</p>")
        parts.append("<h3>What we found</h3><ul>" + "".join(f"<li>{esc(adult(x))}</li>" for x in pl["results"]) + "</ul>")
        if pl.get("table"):
            t = pl["table"]
            parts.append("<table><tr>" + "".join(f"<th>{esc(h)}</th>" for h in t["head"]) + "</tr>" +
                         "".join("<tr>" + "".join(f"<td>{esc(c)}</td>" for c in row) + "</tr>" for row in t["rows"]) + "</table>")
        if e.get("ribbon"):
            rna, slip = e["ribbon"]
            parts.append("<p class='settings'>The message that was read. The circled letter is where the slip happened.</p>"
                         + render_rna_ribbon(rna, slip))
        if e.get("bars"):
            parts.append("<p class='settings'>Green = healthy cells, red = cancer cells. Longer bar = more alarms.</p>" + bars_html([(adult(l), v, k) for l, v, k in e["bars"]]))
        parts.append(f"<div class='bottom'><b>In plain words:</b> {esc(adult(pl['bottom']))}</div></div>")
    parts.append("</body></html>")
    return "".join(parts)


def notebook_tab():
    st.subheader("📓 Results Report")
    nb = st.session_state.get("notebook", [])
    if not nb:
        st.info("No results yet. Run an experiment and it will show up here automatically.")
    title = st.text_input("Report title", value="FrameSwitch Simulation: Results in Plain Language", key="rep_title")
    report = build_report(title or "FrameSwitch Simulation Results", nb)
    c1, c2 = st.columns([1, 1])
    with c1:
        st.download_button("📄 Download results report", data=report.encode("utf-8"),
                           file_name="frameswitch_results.html", mime="text/html", disabled=not nb)
        st.caption("Open the file, then use Print → Save as PDF if you want a PDF.")
    with c2:
        if st.button("🗑️ Clear results", disabled=not nb):
            st.session_state["notebook"] = []
            for k in [k for k in st.session_state if k.startswith("last_")]:
                del st.session_state[k]
            st.rerun()
    if nb:
        st.markdown("##### Preview")
        components.html(report, height=800, scrolling=True)


# ----------------------------------------------------------------------------
# Layout
# ----------------------------------------------------------------------------
tabs = st.tabs(["🔬 1. One Reader", "🏁 2. The Big Race", "🍯 3. Sticky Spot", "🧩 4. Message Showdown", "📓 Results Report"])
with tabs[0]:
    exp1()
with tabs[1]:
    exp2()
with tabs[2]:
    exp3()
with tabs[3]:
    exp4()
with tabs[4]:
    notebook_tab()