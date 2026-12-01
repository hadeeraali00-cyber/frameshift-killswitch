import random
from sim_engine import PRESETS, clean_rna_sequence, run_cohort, translate_with_frameshift


def test_clean_rna_normalizes_t_to_u_and_strips_invalid_chars():
    assert clean_rna_sequence("atg-cgu 123") == "AUGCGU"


def test_zero_slip_prob_never_frameshifts():
    res = translate_with_frameshift(
        PRESETS["Default Slippery Switch"],
        slip_prob=0.0,
        slippery_multiplier=10.0,
        rng=random.Random(42),
    )
    assert res["shifted"] is False
    assert res["slip_site"] is None
    assert all(step["Frame"] == "0 (Canonical)" for step in res["steps"])


def test_cohort_is_deterministic_for_same_seed():
    rna = PRESETS["Default Slippery Switch"]
    run_a = run_cohort(rna, 0.25, 4.0, min_payload_len=5, trials=300, seed=123)
    run_b = run_cohort(rna, 0.25, 4.0, min_payload_len=5, trials=300, seed=123)
    assert run_a == run_b


def test_slippery_motif_increases_shift_rate_over_control():
    slippery_stats = run_cohort(
        PRESETS["Default Slippery Switch"],
        slip_prob=0.15,
        slippery_multiplier=5.0,
        min_payload_len=4,
        trials=1000,
        seed=7,
    )
    control_stats = run_cohort(
        PRESETS["No Slippery Motif (Control)"],
        slip_prob=0.15,
        slippery_multiplier=5.0,
        min_payload_len=4,
        trials=1000,
        seed=7,
    )
    assert slippery_stats["shift_rate"] > control_stats["shift_rate"]
