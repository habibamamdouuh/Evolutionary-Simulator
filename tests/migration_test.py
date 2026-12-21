"""Tests for population_simulator.population.migration."""
import numpy as np
import pytest

from population_simulator.models import PopulationState
from population_simulator.population.migration import (
    ContinuousMigration, MigrationConfig, MigrationPulse, apply_migration,
)

REPS = 2000


# ---------- helpers ----------
def make_state(sizes, counts, gen=0):
    return PopulationState(gen, dict(sizes), {p: dict(c) for p, c in counts.items()})


def two_pop_state(gen=0, ns=100, nd=100):
    """S is all 'A', D is all 'B'."""
    return make_state({"S": ns, "D": nd}, {"S": {"A": ns, "B": 0}, "D": {"A": 0, "B": nd}}, gen)


def freq(state, pop, allele):
    return state.allele_counts[pop].get(allele, 0) / state.population_sizes[pop]


def mean_and_se(values):
    v = np.asarray(values, dtype=float)
    return v.mean(), v.std(ddof=1) / np.sqrt(len(v))


def check_conserved(state):
    for pop, size in state.population_sizes.items():
        counts = state.allele_counts[pop]
        assert all(c >= 0 for c in counts.values()), f"negative count in {pop}"
        assert sum(counts.values()) == size, f"{pop} counts do not sum to size"


def run_reps(config, make, pop, allele, reps=REPS, seed=3):
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(reps):
        s = apply_migration(make(), config, rng)
        check_conserved(s)
        out.append(freq(s, pop, allele))
    return out


# ---------- 1. conservation ----------
def test_counts_conserved_many_seeds():
    cfg = MigrationConfig([ContinuousMigration("S", "D", 0.3), ContinuousMigration("D", "S", 0.2)])
    for seed in range(200):
        s = apply_migration(two_pop_state(ns=37, nd=211), cfg, np.random.default_rng(seed))
        check_conserved(s)


def test_input_state_not_mutated():
    st = two_pop_state()
    before = {p: dict(c) for p, c in st.allele_counts.items()}
    apply_migration(st, MigrationConfig([ContinuousMigration("S", "D", 0.5)]), np.random.default_rng(0))
    assert st.allele_counts == before


def test_sizes_unchanged():
    st = two_pop_state(ns=10, nd=1000)
    out = apply_migration(st, MigrationConfig([ContinuousMigration("S", "D", 0.5)]), np.random.default_rng(0))
    assert out.population_sizes == st.population_sizes


# ---------- 2. zero rate / empty config ----------
def test_zero_rate_unchanged():
    st = two_pop_state()
    out = apply_migration(st, MigrationConfig([ContinuousMigration("S", "D", 0.0)]), np.random.default_rng(0))
    assert out.allele_counts == st.allele_counts


def test_empty_config_unchanged():
    st = two_pop_state()
    out = apply_migration(st, MigrationConfig(), np.random.default_rng(0))
    assert out.allele_counts == st.allele_counts


# ---------- 3. rate 1 ----------
def test_rate_one_dest_becomes_source():
    st = two_pop_state()
    out = apply_migration(st, MigrationConfig([ContinuousMigration("S", "D", 1.0)]), np.random.default_rng(0))
    assert out.allele_counts["D"] == {"A": 100, "B": 0}
    assert out.allele_counts["S"] == st.allele_counts["S"]  # source unaffected


def test_rate_one_matches_source_frequency_statistically():
    # source has A at 0.3
    mk = lambda: make_state({"S": 100, "D": 100}, {"S": {"A": 30, "B": 70}, "D": {"A": 0, "B": 100}})
    vals = run_reps(MigrationConfig([ContinuousMigration("S", "D", 1.0)]), mk, "D", "A")
    m, se = mean_and_se(vals)
    assert abs(m - 0.3) < 4 * se


# ---------- 4. mean frequency equals the equation ----------
@pytest.mark.parametrize("rate", [0.05, 0.25, 0.5, 0.9])
def test_expected_frequency_continuous(rate):
    # p'_D = (1-m) p_D + m p_S ; p_S = 1, p_D = 0 -> p' = m
    vals = run_reps(MigrationConfig([ContinuousMigration("S", "D", rate)]), two_pop_state, "D", "A")
    m, se = mean_and_se(vals)
    assert abs(m - rate) < 4 * se


def test_expected_frequency_mixed_start():
    # p_S = 0.8, p_D = 0.2, m = 0.4 -> p' = 0.6*0.2 + 0.4*0.8 = 0.44
    mk = lambda: make_state({"S": 100, "D": 100}, {"S": {"A": 80, "B": 20}, "D": {"A": 20, "B": 80}})
    vals = run_reps(MigrationConfig([ContinuousMigration("S", "D", 0.4)]), mk, "D", "A")
    m, se = mean_and_se(vals)
    assert abs(m - 0.44) < 4 * se


def test_simultaneous_swap_uses_premigration_counts():
    # S all A, D all B, symmetric rate 0.3: D' -> 0.3 A, S' -> 0.7 A.
    cfg = MigrationConfig([ContinuousMigration("S", "D", 0.3), ContinuousMigration("D", "S", 0.3)])
    rng = np.random.default_rng(5)
    d, s = [], []
    for _ in range(REPS):
        out = apply_migration(two_pop_state(), cfg, rng)
        d.append(freq(out, "D", "A"))
        s.append(freq(out, "S", "A"))
    md, sed = mean_and_se(d)
    ms, ses = mean_and_se(s)
    assert abs(md - 0.3) < 4 * sed
    assert abs(ms - 0.7) < 4 * ses


# ---------- 5. unequal sizes ----------
def test_small_source_large_dest_no_crash_and_mean_ok():
    cfg = MigrationConfig([ContinuousMigration("S", "D", 0.5)])
    mk = lambda: two_pop_state(ns=10, nd=1000)
    vals = run_reps(cfg, mk, "D", "A")
    m, se = mean_and_se(vals)
    assert abs(m - 0.5) < 4 * se


def test_large_source_small_dest():
    cfg = MigrationConfig([ContinuousMigration("S", "D", 0.5)])
    vals = run_reps(cfg, lambda: two_pop_state(ns=1000, nd=10), "D", "A")
    m, se = mean_and_se(vals)
    assert abs(m - 0.5) < 4 * se


def test_size_one_populations():
    cfg = MigrationConfig([ContinuousMigration("S", "D", 0.5)])
    for seed in range(50):
        check_conserved(apply_migration(two_pop_state(ns=1, nd=1), cfg, np.random.default_rng(seed)))


# ---------- 6. alleles carry ----------
def test_allele_only_in_source_reaches_dest():
    st = make_state({"S": 100, "D": 100}, {"S": {"A": 100}, "D": {"B": 100}})
    out = apply_migration(st, MigrationConfig([ContinuousMigration("S", "D", 0.5)]), np.random.default_rng(0))
    assert out.allele_counts["D"].get("A", 0) > 0
    check_conserved(out)


def test_allele_absent_from_source_never_appears():
    st = make_state({"S": 100, "D": 100}, {"S": {"A": 100, "C": 0}, "D": {"A": 0, "B": 100, "C": 0}})
    cfg = MigrationConfig([ContinuousMigration("S", "D", 0.5)])
    rng = np.random.default_rng(0)
    for _ in range(200):
        out = apply_migration(st, cfg, rng)
        assert out.allele_counts["D"].get("C", 0) == 0


def test_dest_only_allele_can_only_decrease():
    st = two_pop_state()
    out = apply_migration(st, MigrationConfig([ContinuousMigration("S", "D", 0.5)]), np.random.default_rng(0))
    assert out.allele_counts["D"]["B"] <= 100


# ---------- 7. time windows ----------
def test_inactive_before_start():
    cfg = MigrationConfig([ContinuousMigration("S", "D", 1.0, start_gen=5, end_gen=10)])
    st = two_pop_state(gen=4)
    assert apply_migration(st, cfg, np.random.default_rng(0)).allele_counts == st.allele_counts


def test_active_at_start_inclusive():
    cfg = MigrationConfig([ContinuousMigration("S", "D", 1.0, start_gen=5, end_gen=10)])
    out = apply_migration(two_pop_state(gen=5), cfg, np.random.default_rng(0))
    assert out.allele_counts["D"]["A"] == 100


def test_active_at_last_gen_before_end():
    cfg = MigrationConfig([ContinuousMigration("S", "D", 1.0, start_gen=5, end_gen=10)])
    out = apply_migration(two_pop_state(gen=9), cfg, np.random.default_rng(0))
    assert out.allele_counts["D"]["A"] == 100


def test_inactive_at_end_exclusive():
    cfg = MigrationConfig([ContinuousMigration("S", "D", 1.0, start_gen=5, end_gen=10)])
    st = two_pop_state(gen=10)
    assert apply_migration(st, cfg, np.random.default_rng(0)).allele_counts == st.allele_counts


# ---------- 8. pulses ----------
def test_pulse_only_at_its_generation():
    cfg = MigrationConfig(pulses=[MigrationPulse(7, "D", ("S",), (1.0,))])
    for g in (6, 8):
        st = two_pop_state(gen=g)
        assert apply_migration(st, cfg, np.random.default_rng(0)).allele_counts == st.allele_counts
    out = apply_migration(two_pop_state(gen=7), cfg, np.random.default_rng(0))
    assert out.allele_counts["D"]["A"] == 100


def test_pulse_expected_proportion():
    cfg = MigrationConfig(pulses=[MigrationPulse(0, "D", ("S",), (0.2,))])
    vals = run_reps(cfg, two_pop_state, "D", "A")
    m, se = mean_and_se(vals)
    assert abs(m - 0.2) < 4 * se


def test_pulse_multiple_sources():
    # three pops: X all A, Y all C, D all B. Pulse 0.2 from X, 0.3 from Y -> A .2, C .3, B .5
    def mk():
        return make_state({"X": 100, "Y": 100, "D": 100},
                          {"X": {"A": 100}, "Y": {"C": 100}, "D": {"B": 100}})
    cfg = MigrationConfig(pulses=[MigrationPulse(0, "D", ("X", "Y"), (0.2, 0.3))])
    rng = np.random.default_rng(3)
    a, c, b = [], [], []
    for _ in range(REPS):
        out = apply_migration(mk(), cfg, rng)
        check_conserved(out)
        a.append(freq(out, "D", "A")); c.append(freq(out, "D", "C")); b.append(freq(out, "D", "B"))
    for vals, exp in ((a, 0.2), (c, 0.3), (b, 0.5)):
        m, se = mean_and_se(vals)
        assert abs(m - exp) < 4 * se


def test_pulse_after_continuous_same_generation_conserves():
    cfg = MigrationConfig([ContinuousMigration("S", "D", 0.1)],
                          [MigrationPulse(0, "D", ("S",), (0.3,))])
    for seed in range(100):
        check_conserved(apply_migration(two_pop_state(), cfg, np.random.default_rng(seed)))


# ---------- 9. validation ----------
NAMES = {"S", "D"}


def test_validate_ok():
    MigrationConfig([ContinuousMigration("S", "D", 0.1)],
                    [MigrationPulse(3, "D", ("S",), (0.5,))]).validate(NAMES)


@pytest.mark.parametrize("bad", [
    ContinuousMigration("X", "D", 0.1),                     # unknown source
    ContinuousMigration("S", "X", 0.1),                     # unknown dest
    ContinuousMigration("S", "S", 0.1),                     # source == dest
    ContinuousMigration("S", "D", 1.5),                     # rate > 1
    ContinuousMigration("S", "D", -0.1),                    # rate < 0
    ContinuousMigration("S", "D", 0.1, start_gen=5, end_gen=5),  # empty window
])
def test_validate_bad_continuous(bad):
    with pytest.raises(ValueError):
        MigrationConfig([bad]).validate(NAMES)


def test_validate_incoming_sum_over_one():
    names = {"A", "B", "D"}
    cfg = MigrationConfig([ContinuousMigration("A", "D", 0.6), ContinuousMigration("B", "D", 0.6)])
    with pytest.raises(ValueError):
        cfg.validate(names)


def test_validate_incoming_sum_over_one_only_when_overlapping():
    names = {"A", "B", "D"}
    cfg = MigrationConfig([ContinuousMigration("A", "D", 0.6, 0, 5),
                           ContinuousMigration("B", "D", 0.6, 5, 10)])
    cfg.validate(names)  # never active together -> fine


def test_validate_incoming_sum_over_one_with_later_overlap():
    names = {"A", "B", "D"}
    cfg = MigrationConfig([ContinuousMigration("A", "D", 0.6, 0, 20),
                           ContinuousMigration("B", "D", 0.6, 10, 20)])
    with pytest.raises(ValueError):
        cfg.validate(names)


@pytest.mark.parametrize("bad", [
    MigrationPulse(1, "X", ("S",), (0.1,)),             # unknown dest
    MigrationPulse(1, "D", ("X",), (0.1,)),             # unknown source
    MigrationPulse(1, "D", ("S",), (0.1, 0.2)),         # length mismatch
    MigrationPulse(1, "D", ("D",), (0.1,)),             # dest in sources
    MigrationPulse(1, "D", ("S",), (-0.1,)),            # negative
    MigrationPulse(1, "D", ("S",), (1.2,)),             # >1
])
def test_validate_bad_pulse(bad):
    with pytest.raises(ValueError):
        MigrationConfig(pulses=[bad]).validate(NAMES)


def test_validate_pulse_sum_over_one():
    names = {"A", "B", "D"}
    with pytest.raises(ValueError):
        MigrationConfig(pulses=[MigrationPulse(1, "D", ("A", "B"), (0.6, 0.6))]).validate(names)


# ---------- 10. reproducibility ----------
def test_same_seed_same_result():
    cfg = MigrationConfig([ContinuousMigration("S", "D", 0.3)],
                          [MigrationPulse(0, "D", ("S",), (0.2,))])
    a = apply_migration(two_pop_state(), cfg, np.random.default_rng(42))
    b = apply_migration(two_pop_state(), cfg, np.random.default_rng(42))
    assert a.allele_counts == b.allele_counts


def test_different_seed_can_differ():
    cfg = MigrationConfig([ContinuousMigration("S", "D", 0.3)])
    outs = {apply_migration(two_pop_state(), cfg, np.random.default_rng(s)).allele_counts["D"]["A"]
            for s in range(20)}
    assert len(outs) > 1


# ---------- 11. misc ----------
def test_three_populations_two_sources():
    def mk():
        return make_state({"X": 100, "Y": 100, "D": 100},
                          {"X": {"A": 100}, "Y": {"C": 100}, "D": {"B": 100}})
    cfg = MigrationConfig([ContinuousMigration("X", "D", 0.2), ContinuousMigration("Y", "D", 0.3)])
    rng = np.random.default_rng(9)
    a, c = [], []
    for _ in range(REPS):
        out = apply_migration(mk(), cfg, rng)
        check_conserved(out)
        a.append(freq(out, "D", "A")); c.append(freq(out, "D", "C"))
    assert abs(mean_and_se(a)[0] - 0.2) < 4 * mean_and_se(a)[1]
    assert abs(mean_and_se(c)[0] - 0.3) < 4 * mean_and_se(c)[1]


def test_zero_size_source_is_skipped():
    st = make_state({"S": 0, "D": 100}, {"S": {"A": 0}, "D": {"A": 0, "B": 100}})
    out = apply_migration(st, MigrationConfig([ContinuousMigration("S", "D", 0.5)]), np.random.default_rng(0))
    assert out.allele_counts["D"] == {"A": 0, "B": 100}


def test_generation_preserved():
    out = apply_migration(two_pop_state(gen=13), MigrationConfig(), np.random.default_rng(0))
    assert out.generation == 13

# ---------- 12. size changes and long runs ----------
@pytest.mark.parametrize("new_size", [50, 200])
def test_source_resized_before_migration_keeps_its_frequencies(new_size):
    mk = lambda: PopulationState(0, {"S": new_size, "D": 100},
                                 {"S": {"A": 50, "B": 50}, "D": {"A": 0, "B": 100}})
    cfg = MigrationConfig([ContinuousMigration("S", "D", 1.0)])
    rng = np.random.default_rng(1)
    vals = [freq(apply_migration(mk(), cfg, rng), "D", "A") for _ in range(REPS)]
    m, se = mean_and_se(vals)
    assert abs(m - 0.5) < 4 * se


def test_dest_counts_not_matching_size_raises():
    st = PopulationState(0, {"S": 100, "D": 200}, {"S": {"A": 100}, "D": {"B": 100}})
    cfg = MigrationConfig([ContinuousMigration("S", "D", 0.1)])
    with pytest.raises(ValueError):
        apply_migration(st, cfg, np.random.default_rng(0))


def test_many_generations_match_island_model():
    # one-way migration: p_D(t) = p_S + (p_D(0) - p_S) * (1 - m)^t
    m, t = 0.05, 20
    cfg = MigrationConfig([ContinuousMigration("S", "D", m)])
    rng = np.random.default_rng(11)
    vals = []
    for _ in range(500):
        st = two_pop_state()
        for g in range(t):
            st.generation = g
            st = apply_migration(st, cfg, rng)
        vals.append(freq(st, "D", "A"))
    mean, se = mean_and_se(vals)
    assert abs(mean - (1 - (1 - m) ** t)) < 4 * se


def test_zero_rate_does_not_resample_mixed_residents():
    # residents who stay keep their alleles: migration alone adds no drift
    st = make_state({"S": 100, "D": 100}, {"S": {"A": 100, "B": 0}, "D": {"A": 37, "B": 63}})
    cfg = MigrationConfig([ContinuousMigration("S", "D", 0.0)])
    for seed in range(20):
        assert apply_migration(st, cfg, np.random.default_rng(seed)).allele_counts == st.allele_counts


def test_two_entries_for_same_pair_add_up():
    cfg = MigrationConfig([ContinuousMigration("S", "D", 0.2), ContinuousMigration("S", "D", 0.3)])
    vals = run_reps(cfg, two_pop_state, "D", "A")
    m, se = mean_and_se(vals)
    assert abs(m - 0.5) < 4 * se