from pathlib import Path
import numpy as np
import pytest

from population_simulator import Demography, run_demographic_simulation

EXAMPLE = Path(__file__).parent.parent / "examples" / "example_demes.yaml"


def test_runs_entire_demographic_history_and_keeps_sizes():
    result = run_demographic_simulation(EXAMPLE, initial_frequencies={
        "Ancestor": {"wild_type": 0.9, "A": 0.1}
    }, seed=17)
    assert len(result["states"]) == 1001
    assert result["states"][0].generation == 1000
    assert result["final_state"].generation == 0
    assert result["final_state"].population_sizes == {
        "Population_A": 8000,
        "Population_B": 3000,
        "Population_C": 6000,
    }
    for state in result["states"]:
        for population, n in state.population_sizes.items():
            assert sum(state.allele_counts[population].values()) == n


def test_reproducible_with_same_seed():
    a = run_demographic_simulation(EXAMPLE, seed=123)
    b = run_demographic_simulation(EXAMPLE, seed=123)
    assert a["final_state"].allele_counts == b["final_state"].allele_counts


def test_split_and_admixture_population_are_created():
    result = run_demographic_simulation(EXAMPLE, seed=9)
    state_999 = next(s for s in result["states"] if s.generation == 999)
    assert set(state_999.population_sizes) == {"Population_A", "Population_B"}
    state_199 = next(s for s in result["states"] if s.generation == 199)
    assert set(state_199.population_sizes) == {
        "Population_A", "Population_B", "Population_C"
    }


def test_initial_counts_must_match_ancestral_size():
    with pytest.raises(ValueError, match="sum to"):
        run_demographic_simulation(
            EXAMPLE, initial_counts={"Ancestor": {"wild_type": 9999, "A": 1}}, seed=1
        )


def test_initial_frequencies_must_sum_to_one():
    with pytest.raises(ValueError, match="sum to 1"):
        run_demographic_simulation(
            EXAMPLE, initial_frequencies={"Ancestor": {"wild_type": 0.8, "A": 0.3}}, seed=1
        )
