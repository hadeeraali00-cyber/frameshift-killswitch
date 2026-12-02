"""FrameSwitch Lab v3: a kid-friendly experiment lab built on sim_engine, now with 3D views.

Pick an experiment, make a guess, run it. Every run is saved. The Results tab
turns the runs into (1) a plain-language report and (2) a CSV of all numbers
and settings so every table and figure can be reproduced.

v3: interactive 3D scenes (mRNA helix, 3D result bars, animated ribosome
walk-through). The printable report stays 2D.
"""
import csv
import io
import json
import math
import random
from datetime import date, datetime
from functools import lru_cache
from html import escape as esc

import streamlit as st
import streamlit.components.v1 as components

from sim_engine import PRESETS, clean_rna_sequence, run_cohort, translate_with_frameshift

st.set_page_config(page_title="FrameSwitch Lab", page_icon="🧬", layout="wide")

Z = 1.96  # 95% confidence
LENGTH_LABEL = {"post_slip": "after the slip only", "total": "whole chain"}
REPORT_TITLES = {"e1": "One cell, up close", "e2": "Healthy cells vs. cancer cells",
                 "e3": "Raising the sticky-spot power", "e4": "Comparing two messages"}

# ----------------------------------------------------------------------------
# Styling
# ----------------------------------------------------------------------------
BAR_CSS = """
.bar-row { display:flex; align-items:center; gap:10px; margin:5px 0; }
.bar-label { width:240px; font-size:0.85rem; }
.bar-track { flex:1; height:18px; background:rgba(148,163,184,0.25); border-radius:9px; overflow:hidden; }
.bar-fill { height:100%; border-radius:9px; }
.bar-healthy { background:#10b981; }
.bar-sneaky { background:#fb7185; }
.bar-val { width:170px; font-weight:700; font-size:0.85rem; text-align:right; }
.bar-ci { font-weight:400; opacity:0.7; font-size:0.75rem; }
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
# Helpers: wording, statistics, rendering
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


def pw(rate: float, noun: str = "cells", ci=None) -> str:
    """Plain-language count plus exact percent (and optional 95% range), for the written report."""
    v = rate * 100
    extra = f"; 95% range {ci_txt(ci)}" if ci else ""
    if v >= 99.5:
        return f"almost all {noun} ({v:.1f}%{extra})"
    if v < 0.5:
        return f"almost no {noun} ({v:.1f}%{extra})"
    return f"about {round(v)} in every 100 {noun} ({v:.1f}%{extra})"


def ci_txt(ci) -> str:
    return f"{ci[0] * 100:.1f}%–{ci[1] * 100:.1f}%"


def ci_pct(ci):
    return (ci[0] * 100, ci[1] * 100)


def se_of(*rates, n: int) -> float:
    """Standard error of a sum/difference of independent proportions, each from n trials."""
    return math.sqrt(sum(p * (1 - p) / n for p in rates))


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
    """rows: (label, percent, kind[, (ci_low_pct, ci_high_pct)]); kind is 'healthy' or 'sneaky'."""
    if not rows:
        return ""
    top = max(r[1] for r in rows) or 1.0
    out = []
    for row in rows:
        label, pct, kind = row[:3]
        ci = row[3] if len(row) > 3 else None
        width = max(pct / top * 100, 1.5) if pct > 0 else 0.5
        val = f"{pct:.1f}%" + (f' <span class="bar-ci">({ci[0]:.1f}–{ci[1]:.1f})</span>' if ci else "")
        out.append(
            f'<div class="bar-row"><div class="bar-label">{esc(label)}</div>'
            f'<div class="bar-track"><div class="bar-fill bar-{kind}" style="width:{width:.1f}%"></div></div>'
            f'<div class="bar-val">{val}</div></div>'
        )
    return "".join(out)


def li_html(items) -> str:
    return '<ul class="found">' + "".join(f"<li>{esc(i)}</li>" for i in items) + "</ul>"


# ----------------------------------------------------------------------------
# 3D views (three.js inside components.html)
# ----------------------------------------------------------------------------
THREE_SRC = "https://cdnjs.cloudflare.com/ajax/libs/three.js/r128/three.min.js"

_THREE_JS = """
const D = __DATA__;
const el = document.getElementById('c');
const W = el.clientWidth, H = el.clientHeight;
const renderer = new THREE.WebGLRenderer({antialias:true, alpha:true});
renderer.setSize(W, H); renderer.setPixelRatio(window.devicePixelRatio);
el.appendChild(renderer.domElement);
const scene = new THREE.Scene();
const cam = new THREE.PerspectiveCamera(50, W/H, 0.1, 1000);
scene.add(new THREE.AmbientLight(0xffffff, 0.75));
const dl = new THREE.DirectionalLight(0xffffff, 0.8); dl.position.set(10, 20, 15); scene.add(dl);
const g = new THREE.Group(); scene.add(g);
const hooks = [];

function label(t, color, s) {
  const c = document.createElement('canvas'); c.width = 384; c.height = 64;
  const x = c.getContext('2d'); x.font = 'bold 30px sans-serif'; x.fillStyle = color;
  x.textAlign = 'center'; x.textBaseline = 'middle'; x.fillText(t, 192, 32);
  const m = new THREE.SpriteMaterial({map: new THREE.CanvasTexture(c), transparent: true, depthTest: false});
  const sp = new THREE.Sprite(m); sp.scale.set(s * 6, s, 1); return sp;
}

if (D.mode === 'helix') {
  const COL = {A: 0x34d399, U: 0xfbbf24, G: 0x38bdf8, C: 0xc084fc};
  const n = D.rna.length, pts = [];
  for (let i = 0; i < n; i++) {
    const a = i * 0.6, p = new THREE.Vector3(i * 0.6 - n * 0.3, 3 * Math.sin(a), 3 * Math.cos(a));
    pts.push(p);
    const slip = (i === D.slip);
    const s = new THREE.Mesh(new THREE.SphereGeometry(slip ? 0.6 : 0.36, 24, 24),
      new THREE.MeshStandardMaterial({color: slip ? 0xfb7185 : COL[D.rna[i]],
        emissive: slip ? 0xfb7185 : 0x000000, emissiveIntensity: slip ? 0.7 : 0}));
    s.position.copy(p); g.add(s);
    if (n <= 60) { const l = label(D.rna[i], '#ffffff', 0.55); l.position.set(p.x, p.y * 1.0 + 0.9, p.z); g.add(l); }
    if (slip) {
      const r = new THREE.Mesh(new THREE.TorusGeometry(0.95, 0.06, 12, 40),
        new THREE.MeshBasicMaterial({color: 0xfb7185}));
      r.position.copy(p); r.rotation.y = Math.PI / 2; g.add(r);
    }
  }
  g.add(new THREE.Line(new THREE.BufferGeometry().setFromPoints(pts),
    new THREE.LineBasicMaterial({color: 0x94a3b8})));
  cam.position.set(0, 4, Math.max(14, n * 0.55));
} else if (D.mode === 'bars') {
  const COL = {healthy: 0x10b981, sneaky: 0xfb7185};
  const n = D.rows.length, top = Math.max(...D.rows.map(r => r[1]), 1), gap = 1.8;
  D.rows.forEach((r, i) => {
    const h = Math.max(r[1] / top * 10, 0.1), x = (i - (n - 1) / 2) * gap;
    const b = new THREE.Mesh(new THREE.BoxGeometry(1.2, h, 1.2),
      new THREE.MeshStandardMaterial({color: COL[r[2]]}));
    b.position.set(x, h / 2, 0); g.add(b);
    const v = label(r[1].toFixed(1) + '%', '#ffffff', 0.7); v.position.set(x, h + 0.8, 0); g.add(v);
    const t = label(r[0], '#94a3b8', 0.5); t.position.set(x, -0.9, 1.6); g.add(t);
  });
  const floor = new THREE.GridHelper(n * gap + 2, n + 1, 0x475569, 0x1e293b); g.add(floor);
  g.position.y = -4; g.rotation.x = 0.35;
  cam.position.set(0, 4, Math.max(16, n * 1.7));
} else if (D.mode === 'ribosome') {
  const COL = {A: 0x34d399, U: 0xfbbf24, G: 0x38bdf8, C: 0xc084fc};
  const n = D.rna.length, sp = 0.8, x0 = -n * sp / 2, X = i => x0 + i * sp;
  for (let i = 0; i < n; i++) {
    const b = new THREE.Mesh(new THREE.SphereGeometry(0.3, 20, 20),
      new THREE.MeshStandardMaterial({color: COL[D.rna[i]]}));
    b.position.set(X(i), 0, 0); g.add(b);
    if (n <= 60) { const l = label(D.rna[i], '#ffffff', 0.45); l.position.set(X(i), -0.7, 0); g.add(l); }
  }
  g.add(new THREE.Line(
    new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(X(0), 0, 0), new THREE.Vector3(X(n - 1), 0, 0)]),
    new THREE.LineBasicMaterial({color: 0x94a3b8})));

  const mat = c => new THREE.MeshStandardMaterial({color: c, transparent: true, opacity: 0.55});
  const rib = new THREE.Group();
  const big = new THREE.Mesh(new THREE.SphereGeometry(1.5, 28, 28), mat(0x64748b));
  big.scale.set(1.5, 0.9, 1); big.position.y = 1.0;
  const small = new THREE.Mesh(new THREE.SphereGeometry(1.1, 28, 28), mat(0x94a3b8));
  small.scale.set(1.4, 0.7, 1); small.position.y = -0.9;
  rib.add(big, small); g.add(rib);

  const chain = new THREE.Group(); g.add(chain);
  const cap = document.createElement('canvas'); cap.width = 768; cap.height = 80;
  const cx = cap.getContext('2d'), tex = new THREE.CanvasTexture(cap);
  const capSp = new THREE.Sprite(new THREE.SpriteMaterial({map: tex, transparent: true, depthTest: false}));
  capSp.scale.set(14, 1.46, 1); capSp.position.set(0, -3.6, 0); g.add(capSp);
  function caption(t, color) {
    cx.clearRect(0, 0, 768, 80); cx.font = 'bold 34px sans-serif'; cx.fillStyle = color;
    cx.textAlign = 'center'; cx.textBaseline = 'middle'; cx.fillText(t, 384, 40); tex.needsUpdate = true;
  }

  const S = D.steps; let s = -1, last = 0, targetX = X(1) - sp * 2; rib.position.x = targetX;
  caption('Ready to read…', '#94a3b8');
  function advance() {
    if (s >= S.length - 1) {
      s = -1; while (chain.children.length) chain.remove(chain.children[0]);
      targetX = X(1) - sp * 2; rib.position.x = targetX; caption('Ready to read…', '#94a3b8'); return;
    }
    s++; const st = S[s];
    targetX = X(st.pos + 1);
    const k = chain.children.length;
    const color = st.aa === '*' ? 0x334155 : st.slip ? 0xfbbf24 : st.shifted ? 0xfb7185 : 0x10b981;
    const m = new THREE.Mesh(new THREE.SphereGeometry(0.34, 20, 20), new THREE.MeshStandardMaterial({color}));
    m.position.set(x0 + k * 0.75, 4.5, 0); chain.add(m);
    caption(st.slip ? st.codon + ' → ' + st.aa + '   SLIP! stepped back 1 letter' : st.codon + ' → ' + st.aa,
            st.slip ? '#fb7185' : '#ffffff');
  }
  hooks.push(() => {
    const now = performance.now();
    if (now - last > (s >= S.length - 1 ? 3000 : 1100)) { last = now; advance(); }
    rib.position.x += (targetX - rib.position.x) * 0.12;
  });
  cam.position.set(0, 3, Math.max(18, n * 0.9));
}
cam.lookAt(0, 0, 0);

let drag = false, px = 0, py = 0, auto = true;
if (D.mode === 'ribosome') auto = false;
el.addEventListener('pointerdown', e => { drag = true; auto = false; px = e.clientX; py = e.clientY; });
window.addEventListener('pointerup', () => drag = false);
window.addEventListener('pointermove', e => {
  if (!drag) return;
  g.rotation.y += (e.clientX - px) * 0.01; g.rotation.x += (e.clientY - py) * 0.01;
  px = e.clientX; py = e.clientY;
});
el.addEventListener('wheel', e => { e.preventDefault(); cam.position.z *= (e.deltaY > 0 ? 1.06 : 0.94); }, {passive: false});
(function loop() { if (auto) g.rotation.y += 0.004; hooks.forEach(f => f()); renderer.render(scene, cam); requestAnimationFrame(loop); })();
"""


def three_view(payload: dict, height: int = 460) -> None:
    data = json.dumps(payload).replace("</", "<\\/")
    html = (f"<div id='c' style='width:100%;height:{height}px;cursor:grab;"
            f"border:1px solid rgba(148,163,184,0.16);border-radius:12px;background:#0b101d'></div>"
            f"<script src='{THREE_SRC}'></script>"
            f"<script>{_THREE_JS.replace('__DATA__', data)}</script>")
    components.html(html, height=height + 8)


class _ForcedSlip:
    """Stand-in RNG that forces a slip at the k-th decision and never otherwise."""

    def __init__(self, k: int):
        self.k, self.n = k, -1

    def random(self) -> float:
        self.n += 1
        return 0.0 if self.n == self.k else 1.0


@lru_cache(maxsize=256)
def max_after_slip(rna: str) -> int:
    """Longest chain the message can make after a slip (the ceiling for the alarm length)."""
    best = 0
    for k in range(len(rna) // 3 + 2):
        best = max(best, translate_with_frameshift(rna, 0.5, 1.0, _ForcedSlip(k))["shifted_length"])
    return best


# ----------------------------------------------------------------------------
# Data rows, notebook, CSV
# ----------------------------------------------------------------------------
CSV_COLUMNS = [
    "run", "experiment", "timestamp", "sequence_name", "sequence", "cell_type", "slip_prob",
    "slip_multiplier", "min_length", "length_mode", "trials", "seed",
    "shifted_count", "shift_rate", "shift_ci_low", "shift_ci_high",
    "activated_count", "activation_rate", "activation_ci_low", "activation_ci_high",
    "mean_chain_length", "mean_length_after_slip",
]


def cohort_row(name, rna, cell, prob, mult, sd, r) -> dict:
    f = lambda x: round(float(x), 6)  # noqa: E731
    return {
        "sequence_name": name, "sequence": rna, "cell_type": cell, "slip_prob": prob,
        "slip_multiplier": mult, "min_length": min_len, "length_mode": length_mode,
        "trials": r["trials"], "seed": sd,
        "shifted_count": r["shifted_count"], "shift_rate": f(r["shift_rate"]),
        "shift_ci_low": f(r["shift_ci"][0]), "shift_ci_high": f(r["shift_ci"][1]),
        "activated_count": r["triggered_count"], "activation_rate": f(r["activation_rate"]),
        "activation_ci_low": f(r["activation_ci"][0]), "activation_ci_high": f(r["activation_ci"][1]),
        "mean_chain_length": f(r["avg_length"]), "mean_length_after_slip": f(r["avg_shifted_length"]),
    }


def save_entry(entry: dict) -> None:
    nb = st.session_state.setdefault("notebook", [])
    stamp = datetime.now().isoformat(timespec="seconds")
    for row in entry.get("data_rows", []):
        row.update({"run": len(nb) + 1, "experiment": REPORT_TITLES[entry["id"]], "timestamp": stamp})
    nb.append(entry)
    st.session_state[f"last_{entry['id']}"] = entry


def build_csv(nb: list) -> str:
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=CSV_COLUMNS, extrasaction="ignore")
    w.writeheader()
    for e in nb:
        for row in e.get("data_rows", []):
            w.writerow(row)
    return buf.getvalue()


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

    view3d = st.toggle("🧊 3D view", value=True, key=f"v3d_{e['id']}")

    if e.get("ribbon"):
        rna, slip = e["ribbon"]
        slip3d = slip if slip is not None else -1
        if view3d and e.get("steps3d"):
            mode = st.radio("3D scene", ["Ribosome walk-through", "Helix"], horizontal=True, key=f"scene_{e['id']}")
            st.caption("Watch the reader move along the message. Drag to rotate, scroll to zoom.")
            if mode == "Ribosome walk-through":
                three_view({"mode": "ribosome", "rna": rna, "steps": e["steps3d"]}, 420)
            else:
                three_view({"mode": "helix", "rna": rna, "slip": slip3d})
        elif view3d:
            st.caption("The message the reader read. The glowing red ball is where it slipped. Drag to rotate, scroll to zoom.")
            three_view({"mode": "helix", "rna": rna, "slip": slip3d})
        else:
            st.caption("The message the reader read. The glowing letter is where it slipped.")
            st.markdown(render_rna_ribbon(rna, slip), unsafe_allow_html=True)

    if e.get("bars"):
        if view3d:
            three_view({"mode": "bars", "rows": [[r[0], r[1], r[2]] for r in e["bars"]]})
        else:
            st.markdown(bars_html(e["bars"]), unsafe_allow_html=True)
        st.caption("🟢 healthy cells · 🔴 sneaky cells. Bars show how many set off the alarm. "
                   "Numbers in brackets (2D view) are the 95% range: where the true value most likely is.")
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
    min_len = st.slider("Alarm needs an odd chain at least this long", 1, 15, 6, 1,
                        help="Counts only the building blocks made after the slip (unless you change it in Advanced).")
    trials = st.select_slider("How many pretend cells per group", options=[200, 500, 1000, 2500, 5000, 10000], value=1000,
                              help="More cells = a smaller margin of error, but a slower run.")
    seed = st.number_input("Dice seed (same seed = same dice rolls)", min_value=1, max_value=999999, value=42, step=1)
    with st.expander("🔬 Advanced (scientist) settings"):
        count_whole = st.checkbox("Count the whole chain, not just the part after the slip (original app rule)", value=False)

length_mode = "total" if count_whole else "post_slip"
seq = clean_rna_sequence(rna_input)
seq_ok = len(seq) >= 3
seq_name = preset_name if seq == clean_rna_sequence(PRESETS[preset_name]) else "Edited message"
if not seq_ok:
    st.sidebar.error("Please enter at least 3 valid letters (A, C, G, U).")


def cohort(rna, prob, mult, n, sd):
    return run_cohort(rna, prob, mult, min_len, n, sd, length_mode=length_mode)


def chain_len(r) -> int:
    return r["shifted_length"] if length_mode == "post_slip" else r["payload_length"]


def dead_cap(rna):
    """Ceiling on the after-slip chain if the alarm can never reach min_len, else None."""
    if length_mode != "post_slip":
        return None
    cap = max_after_slip(rna)
    return cap if cap < min_len else None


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
        length = chain_len(r)
        alarm = shifted and length >= min_len
        peptide = r["peptide"] or "(nothing)"
        counted = "after the slip" if length_mode == "post_slip" else "in total"
        findings = [
            f"The reader was inside a {who.lower()} that slips about {prob * 100:.1f}% of the time at normal spots.",
            ("The reader SLIPPED back one letter" + (f" at spot {r['slip_site']}." if r["slip_site"] is not None else "."))
            if shifted else "The reader did NOT slip. It read the message the normal way.",
            f"The chain of tiny building blocks it made: {peptide}",
        ]
        if "*" in peptide:
            findings.append("The * is a stop sign. It tells the reader to stop building the chain.")
        if shifted and length_mode == "post_slip":
            findings.append(f"{r['shifted_length']} of those blocks were made after the slip. Only those count toward the alarm.")
        findings.append("The alarm RANG! 🚨" if alarm else "The alarm stayed quiet. 😴")
        if shifted:
            meaning = ("When the reader slips back one letter, every 3-letter word after that spot changes. That is called a "
                       "frameshift. ")
            meaning += ("The odd chain was long enough, so it rang the alarm." if alarm
                        else f"But the odd chain ({length} blocks counted {counted}) was shorter than the {min_len} the alarm needs, so no alarm this time.")
        else:
            meaning = ("No slip this time, so the message was read normally. But that's only one try! "
                       "That's why we need Experiment 2: lots of cells at once.")
        kind = "cancer cell" if who == "Sneaky cell" else "healthy cell"
        plain_res = [f"The chance of a slip at a normal spot was {prob * 100:.1f}%.",
                     (f"The reader slipped back one letter at position {r['slip_site']}." if shifted else "The reader did not slip.")]
        if r["peptide"]:
            plain_res.append(f"It built a chain {r['payload_length']} building blocks long: {r['peptide']}")
        if shifted and length_mode == "post_slip":
            plain_res.append(f"{r['shifted_length']} of those blocks came after the slip, and only those count toward the alarm.")
        plain_res.append(f"The alarm {'turned on' if alarm else 'stayed off'}. It needs a slip plus a chain of at least {min_len} blocks ({LENGTH_LABEL[length_mode]}).")
        if shifted and alarm:
            bottom = "The slip changed how the rest of the message was read, and the chain was long enough to turn the alarm on."
        elif shifted:
            bottom = "The slip changed how the rest of the message was read, but the chain was too short to turn the alarm on."
        else:
            bottom = "There was no slip, so the alarm stayed off. This is only one cell, so it is just one roll of the dice. The many-cell runs give a more reliable picture."
        row = {"sequence_name": seq_name, "sequence": seq, "cell_type": "cancer" if who == "Sneaky cell" else "healthy",
               "slip_prob": prob, "slip_multiplier": slip_mult, "min_length": min_len, "length_mode": length_mode,
               "trials": 1, "seed": int(dice), "shifted_count": int(shifted), "shift_rate": float(shifted),
               "shift_ci_low": "", "shift_ci_high": "", "activated_count": int(alarm), "activation_rate": float(alarm),
               "activation_ci_low": "", "activation_ci_high": "", "mean_chain_length": r["payload_length"],
               "mean_length_after_slip": r["shifted_length"]}
        save_entry({
            "id": "e1", "title": "Meet One Tiny Reader",
            "plain": {"test": f"We followed one reader (ribosome) through the message in a {kind}.", "results": plain_res, "bottom": bottom},
            "question": "Will one tiny reader slip while reading the message?",
            "guess_text": guess, "guess_ok": guess.startswith("Yes") == shifted,
            "answer_text": "The reader slipped." if shifted else "The reader did not slip.",
            "settings": [("Kind of cell", who), ("Message", seq_name), ("Slip chance", f"{prob * 100:.1f}%"),
                         ("Sticky-spot power", f"{slip_mult:g}x"), ("Chain length counted", LENGTH_LABEL[length_mode]),
                         ("Dice seed", str(int(dice)))],
            "findings": findings, "meaning": meaning, "bars": None, "ribbon": (seq, r["slip_site"]),
            "steps3d": [{"pos": s_["Pos"], "codon": s_["Codon"], "aa": s_["AA"],
                         "slip": s_["Slipped Here"] == "Yes", "shifted": s_["Frame"].startswith("-1")}
                        for s_ in r["steps"]],
            "data_rows": [row],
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
        h = cohort(seq, healthy_prob, slip_mult, trials, seed)
        c = cohort(seq, cancer_prob, slip_mult, trials, seed + 1)
        ha, ca = h["activation_rate"], c["activation_rate"]
        d = ca - ha
        se = se_of(ha, ca, n=trials)
        sig = abs(d) > Z * se
        if not sig:
            truth, answer = "Both the same", "Both groups rang the alarm about equally (any difference is small enough to be luck)."
        elif d > 0:
            truth, answer = "Sneaky cells", "Sneaky cells rang the alarm more."
        else:
            truth, answer = "Healthy cells", "Healthy cells rang the alarm more."
        cap = dead_cap(seq)
        if ha == 0 and ca == 0:
            ratio = "The alarm did not turn on in either group."
        elif ha == 0:
            ratio = "No healthy cell rang the alarm at all."
        elif ca > ha and sig:
            ratio = f"Sneaky cells rang the alarm {ca / ha:.1f} times as often as healthy cells."
        else:
            ratio = "The two groups were close."
        gap_txt = f"{d * 100:.0f} points (95% range: {(d - Z * se) * 100:.0f} to {(d + Z * se) * 100:.0f} points)"
        findings = [
            f"We tested {trials} pretend cells in each group.",
            f"Healthy cells: the reader slipped in {out_of_100(h['shift_rate'])}, and the alarm rang for {out_of_100(ha)}, with a 95% range of {ci_txt(h['activation_ci'])}.",
            f"Sneaky cells: the reader slipped in {out_of_100(c['shift_rate'])}, and the alarm rang for {out_of_100(ca)}, with a 95% range of {ci_txt(c['activation_ci'])}.",
            f"The gap between the groups is {gap_txt}.",
            ratio,
        ]
        if cap is not None:
            findings.append(f"Heads up: with this message, the chain after a slip can be at most {cap} blocks long, which is shorter "
                            f"than the {min_len} the alarm needs, so the alarm can never turn on. Lower the length in the Lab Bench or pick a longer message.")
        if cap is not None:
            meaning = "This message is too short after its slip spot for the alarm to ever turn on with these settings."
            bottom = (f"The alarm can never turn on with this message and these settings: the chain after a slip can be at most {cap} blocks, "
                      f"shorter than the {min_len} needed. A longer message or a lower length requirement is needed.")
        elif d > 0 and sig and ha <= 0.03 and d >= 0.10:
            meaning = ("This is a pretty good alarm! It rings a lot in sneaky cells and hardly ever in healthy ones, "
                       "so it can tell them apart.")
            bottom = "The alarm turns on mostly in cancer cells and rarely in healthy ones, so it separates the two groups well."
        elif d > 0 and sig and d >= 0.10:
            meaning = ("The alarm rings MUCH more in sneaky cells, which is great. But some healthy cells ring it by mistake "
                       "(a false alarm). Scientists want that number as small as possible, so they would keep improving the design.")
            bottom = (f"The alarm turns on far more in cancer cells, but it also turns on by mistake in {pw(ha, 'healthy cells')}. "
                      "If this were real, that would mean harming healthy cells, so the design needs improving.")
        elif d > 0 and sig:
            meaning = "The alarm rings a little more in sneaky cells, but the gap is small. Scientists would want to make it bigger."
            bottom = "The alarm turns on only slightly more in cancer cells. The gap is too small to be useful."
        else:
            meaning = "This alarm can't tell sneaky cells from healthy ones, so it would not be useful yet."
            bottom = "The alarm does not separate cancer cells from healthy cells."
        plain_res = [
            f"Healthy cells: the reader slipped in {pw(h['shift_rate'])}. The alarm turned on in {pw(ha, 'cells', h['activation_ci'])}.",
            f"Cancer cells: the reader slipped in {pw(c['shift_rate'])}. The alarm turned on in {pw(ca, 'cells', c['activation_ci'])}.",
            f"The gap between the groups is {gap_txt}. " + ratio,
        ]
        save_entry({
            "id": "e2", "title": "The Big Race",
            "plain": {"test": f"We simulated {trials} healthy cells and {trials} cancer cells and counted how many turned the alarm on.",
                      "results": plain_res, "bottom": bottom},
            "question": "Which group rings the alarm more, healthy cells or sneaky cells?",
            "guess_text": guess, "guess_ok": guess == truth, "answer_text": answer,
            "settings": [("Message", seq_name), ("Pretend cells per group", str(trials)),
                         ("Healthy slip chance", f"{healthy_prob * 100:.1f}%"),
                         ("Sneaky slip chance", f"{cancer_prob * 100:.1f}%"),
                         ("Sticky-spot power", f"{slip_mult:g}x"),
                         ("Alarm needs a chain of at least", f"{min_len} blocks"),
                         ("Chain length counted", LENGTH_LABEL[length_mode]), ("Dice seed", str(int(seed)))],
            "findings": findings, "meaning": meaning, "ribbon": None,
            "bars": [("Healthy cells ring the alarm", ha * 100, "healthy", ci_pct(h["activation_ci"])),
                     ("Sneaky cells ring the alarm", ca * 100, "sneaky", ci_pct(c["activation_ci"]))],
            "data_rows": [cohort_row(seq_name, seq, "healthy", healthy_prob, slip_mult, int(seed), h),
                          cohort_row(seq_name, seq, "cancer", cancer_prob, slip_mult, int(seed) + 1, c)],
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
        rows, bars, data_rows = [], [], []
        for m in mults:
            h = cohort(seq, healthy_prob, m, trials, seed)
            c = cohort(seq, cancer_prob, m, trials, seed + 1)
            lo, hi = h["activation_ci"]
            status = "within" if hi * 100 <= limit else "over" if lo * 100 > limit else "borderline"
            rows.append((m, h["activation_rate"], c["activation_rate"], h, c, status))
            bars.append((f"Power {m:g}x: healthy", h["activation_rate"] * 100, "healthy", ci_pct(h["activation_ci"])))
            bars.append((f"Power {m:g}x: sneaky", c["activation_rate"] * 100, "sneaky", ci_pct(c["activation_ci"])))
            data_rows.append(cohort_row(seq_name, seq, "healthy", healthy_prob, m, int(seed), h))
            data_rows.append(cohort_row(seq_name, seq, "cancer", cancer_prob, m, int(seed) + 1, c))
        h1, h10 = rows[0][1], rows[-1][1]
        dh = h10 - h1
        seh = se_of(h1, h10, n=trials)
        direction = "more" if dh > Z * seh else "less" if dh < -Z * seh else "same"
        truth = {"more": "More healthy cells will false-alarm", "less": "Fewer healthy cells will false-alarm",
                 "same": "About the same"}[direction]
        answer = (f"Healthy cells that false-alarmed: {out_of_100(h1)} at power 1x, and {out_of_100(h10)} at power 10x"
                  + ("." if direction != "same" else " (a difference small enough to be luck)."))
        n_in = sum(1 for r_ in rows if r_[5] == "within")
        n_over = sum(1 for r_ in rows if r_[5] == "over")
        n_bord = sum(1 for r_ in rows if r_[5] == "borderline")
        within = [(r_[0], r_[1], r_[2]) for r_ in rows if r_[5] == "within"]
        best = max(within, key=lambda t: t[2] - t[1]) if within else None
        first_over = next((r_[0] for r_ in rows if r_[5] == "over"), None)
        core = [f"Our false-alarm limit was {limit:.1f}% of healthy cells.",
                f"Clearly within the limit: {n_in} of {len(rows)} levels. Over the limit: {n_over}. Too close to call: {n_bord}."]
        if first_over is not None:
            core.append(f"The first level over the limit was power {first_over:g}x.")
        if best is not None:
            core.append(f"The best level within the limit was power {best[0]:g}x, where sneaky cells rang the alarm "
                        f"{(best[2] - best[1]) * 100:.0f} points more than healthy ones.")
        else:
            core.append("No level was clearly within the limit. Try a lower healthy slip chance or a higher limit.")
        c1, c10 = rows[0][2], rows[-1][2]
        dropped = (c10 - c1) < -Z * se_of(c1, c10, n=trials)
        cap = dead_cap(seq)
        findings = list(core)
        plain_core = list(core)
        if cap is not None:
            findings.append(f"Heads up: with this message the chain after a slip is at most {cap} blocks, shorter than the {min_len} the alarm needs, "
                            "so the alarm can never turn on. Lower the length in the Lab Bench or pick a longer message.")
            plain_core.append(f"With this message the chain after a slip is at most {cap} blocks, shorter than the {min_len} needed, so the alarm can never turn on.")
        if direction == "more":
            meaning = ("A stickier spot makes healthy readers slip more too, so false alarms can creep up. "
                       "Scientists look for the sweet spot: loud in sneaky cells, quiet in healthy ones.")
            bottom = (f"Raising the sticky-spot power increased false alarms in healthy cells, from {h1 * 100:.1f}% at 1x to "
                      f"{h10 * 100:.1f}% at 10x, a change larger than random chance would explain.")
        elif direction == "less":
            meaning = "Surprise: a stickier spot made fewer healthy cells false-alarm in this run."
            bottom = (f"Raising the sticky-spot power decreased false alarms in healthy cells, from {h1 * 100:.1f}% at 1x to "
                      f"{h10 * 100:.1f}% at 10x, a change larger than random chance would explain.")
        else:
            meaning = ("In this run, making the spot stickier did not change healthy-cell false alarms by more than luck would. "
                       "Try a higher healthy slip chance in the Lab Bench and run it again.")
            bottom = "Raising the sticky-spot power did not change false alarms in healthy cells by more than random chance would explain."
        bottom += (" No level was clearly within the limit." if best is None else f" The best level clearly within the limit was {best[0]:g}x.")
        if dropped:
            extra = ("the alarm also got QUIETER in sneaky cells! A slip at the wrong spot can make a chain that is too short "
                     "to ring the alarm, so more sticky is not always better.")
            meaning += " Interesting: " + extra
            bottom += (" The alarm also got weaker in cancer cells at higher power, because a slip at the wrong spot can make "
                       "a chain that is too short to count.")
        word = {"within": "Yes", "over": "No", "borderline": "Too close to call"}
        table = {"head": ["Sticky-spot power", "Healthy cells: alarm on (95% range)", "Cancer cells: alarm on (95% range)", "Within safety limit?"],
                 "rows": [[f"{m:g}x",
                           f"{hh * 100:.1f}% ({hs['activation_ci'][0] * 100:.1f}–{hs['activation_ci'][1] * 100:.1f})",
                           f"{cc * 100:.1f}% ({cs['activation_ci'][0] * 100:.1f}–{cs['activation_ci'][1] * 100:.1f})",
                           word[stt]] for (m, hh, cc, hs, cs, stt) in rows]}
        save_entry({
            "id": "e3", "title": "The Sticky Spot",
            "plain": {"test": (f"We raised the sticky-spot power from 1x to 10x and checked healthy and cancer cells at each level. "
                               f"Safety limit: no more than {limit:.1f}% of healthy cells should turn the alarm on."),
                      "results": plain_core, "bottom": bottom, "table": table},
            "question": "What happens to false alarms in healthy cells when the sticky spot gets stickier?",
            "guess_text": guess, "guess_ok": guess == truth, "answer_text": answer,
            "settings": [("Message", seq_name), ("Sticky-spot powers tested", ", ".join(f"{m:g}x" for m in mults)),
                         ("False-alarm limit", f"{limit:.1f}%"), ("Pretend cells per group", str(trials)),
                         ("Healthy slip chance", f"{healthy_prob * 100:.1f}%"),
                         ("Sneaky slip chance", f"{cancer_prob * 100:.1f}%"),
                         ("Alarm needs a chain of at least", f"{min_len} blocks"),
                         ("Chain length counted", LENGTH_LABEL[length_mode]), ("Dice seed", str(int(seed)))],
            "findings": findings, "meaning": meaning, "bars": bars, "ribbon": None, "data_rows": data_rows,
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
        res, stats, drows = {}, {}, []
        for tag, nm, s_ in (("A", name_a, seq_a), ("B", name_b, seq_b)):
            h = cohort(s_, healthy_prob, slip_mult, trials, seed)
            c = cohort(s_, cancer_prob, slip_mult, trials, seed + 1)
            stats[tag] = (h, c)
            hh, cc = h["activation_rate"], c["activation_rate"]
            res[tag] = (hh, cc, cc - hh, se_of(hh, cc, n=trials))
            drows += [cohort_row(nm, s_, "healthy", healthy_prob, slip_mult, int(seed), h),
                      cohort_row(nm, s_, "cancer", cancer_prob, slip_mult, int(seed) + 1, c)]
        ga, gb = res["A"][2], res["B"][2]
        se_d = math.sqrt(res["A"][3] ** 2 + res["B"][3] ** 2)
        sig = abs(ga - gb) > Z * se_d
        if not sig:
            truth, answer = "They're about the same", "The two messages made about the same alarm (any difference is small enough to be luck)."
        elif ga > gb:
            truth, answer = "Message A", "Message A made the better alarm."
        else:
            truth, answer = "Message B", "Message B made the better alarm."
        findings, plain_res = [], []
        for tag, nm in (("A", name_a), ("B", name_b)):
            h, c = stats[tag]
            hh, cc, g, se_g = res[tag]
            gtxt = f"{g * 100:.0f} points (95% range: {(g - Z * se_g) * 100:.0f} to {(g + Z * se_g) * 100:.0f})"
            findings.append(f"Message {tag} ({nm}): the alarm rang for {out_of_100(hh)} of the healthy cells and {out_of_100(cc)} of the sneaky cells. The gap is {gtxt}.")
            plain_res.append(f"Message {tag} ({nm}): the alarm turned on in {pw(hh, 'healthy cells', h['activation_ci'])} and in {pw(cc, 'cancer cells', c['activation_ci'])}. The gap is {gtxt}.")
        for tag, s_ in (("A", seq_a), ("B", seq_b)):
            cap = dead_cap(s_)
            if cap is not None:
                note = f"Message {tag} can make at most {cap} blocks after a slip, so an alarm needing {min_len} can never turn on for it."
                findings.append("Heads up: " + note)
                plain_res.append(note)
        if sig:
            win = "Message A" if ga > gb else "Message B"
            meaning = ("The gap tells us how well the alarm picks out sneaky cells. A bigger gap is better. "
                       "Because the two messages gave clearly different gaps, the letters in the message really do matter!")
            bottom = (f"{win} separates cancer cells from healthy cells better (gap of {max(ga, gb) * 100:.0f} points versus "
                      f"{min(ga, gb) * 100:.0f}), a difference larger than random chance would explain. "
                      "So the letters in the message change how well the alarm works.")
            hA, hB = res["A"][0], res["B"][0]
            lo_msg = "Message A" if hA < hB else "Message B"
            if lo_msg != win and abs(hA - hB) > Z * se_of(hA, hB, n=trials):
                bottom += (f" However, {lo_msg} has fewer false alarms in healthy cells "
                           f"({min(hA, hB) * 100:.1f}% versus {max(hA, hB) * 100:.1f}%).")
        else:
            meaning = ("The two gaps were too close to tell apart from luck. Try two very different messages, "
                       "or run with more pretend cells!")
            bottom = "The two messages separate the two cell types about equally well. Any difference is small enough to be random chance."
        save_entry({
            "id": "e4", "title": "Message Showdown",
            "plain": {"test": "We compared two different messages using the same simulated cells. A bigger gap between cancer and healthy cells means a better alarm.",
                      "results": plain_res, "bottom": bottom},
            "question": "Which message makes the better alarm?",
            "guess_text": guess, "guess_ok": guess == truth, "answer_text": answer,
            "settings": [("Message A", name_a), ("Message B", name_b), ("Pretend cells per group", str(trials)),
                         ("Healthy slip chance", f"{healthy_prob * 100:.1f}%"),
                         ("Sneaky slip chance", f"{cancer_prob * 100:.1f}%"),
                         ("Sticky-spot power", f"{slip_mult:g}x"),
                         ("Alarm needs a chain of at least", f"{min_len} blocks"),
                         ("Chain length counted", LENGTH_LABEL[length_mode]), ("Dice seed", str(int(seed)))],
            "findings": findings, "meaning": meaning, "ribbon": None,
            "bars": [("A: healthy", res["A"][0] * 100, "healthy", ci_pct(stats["A"][0]["activation_ci"])),
                     ("A: sneaky", res["A"][1] * 100, "sneaky", ci_pct(stats["A"][1]["activation_ci"])),
                     ("B: healthy", res["B"][0] * 100, "healthy", ci_pct(stats["B"][0]["activation_ci"])),
                     ("B: sneaky", res["B"][1] * 100, "sneaky", ci_pct(stats["B"][1]["activation_ci"]))],
            "data_rows": drows,
        })
    if st.session_state.get("last_e4"):
        show_entry(st.session_state["last_e4"])


# ----------------------------------------------------------------------------
# Results report (plain-language HTML, stays 2D for printing) + CSV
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
table { border-collapse:collapse; width:100%; margin:8px 0; font-size:0.9rem; }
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
        "<li><b>95% range:</b> every percentage comes from random trials, so it has a margin of error. "
        "The range shows where the true value most likely lies.</li>"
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
            parts.append("<p class='settings'>Green = healthy cells, red = cancer cells. Longer bar = more alarms. "
                         "Numbers in brackets are the 95% range.</p>"
                         + bars_html([(adult(r[0]),) + tuple(r[1:]) for r in e["bars"]]))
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
    c1, c2, c3 = st.columns([1, 1, 1])
    with c1:
        st.download_button("📄 Download results report", data=report.encode("utf-8"),
                           file_name="frameswitch_results.html", mime="text/html", disabled=not nb)
        st.caption("Open the file, then Print → Save as PDF for a PDF.")
    with c2:
        st.download_button("📊 Download data (CSV)", data=build_csv(nb).encode("utf-8"),
                           file_name="frameswitch_data.csv", mime="text/csv", disabled=not nb)
        st.caption("Every row lists its message, settings and seed, so the run can be reproduced.")
    with c3:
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