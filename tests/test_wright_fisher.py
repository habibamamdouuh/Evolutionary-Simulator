
import numpy as np
import pytest

from population_simulator.models import PopulationState
from population_simulator.initialization.manual_setup import create_initial_state
from population_simulator.population.wright_fisher import (
    calculate_frequencies,
    sample_allele_counts,
    simulate_one_generation,
    get_allele_status,
    run_simulation,
)


def test_calculate_frequencies():
    frequencies = calculate_frequencies({"wild_type": 70, "A": 30})

    assert frequencies["wild_type"] == pytest.approx(0.7)
    assert frequencies["A"] == pytest.approx(0.3)
    assert sum(frequencies.values()) == pytest.approx(1)


def test_sample_allele_counts():
    rng = np.random.default_rng(42)
    frequencies = {"wild_type": 0.7, "A": 0.3}

    counts = sample_allele_counts(100, frequencies, rng)

    assert sum(counts.values()) == 100
    assert counts["A"] >= 0
    assert counts["wild_type"] >= 0


def test_simulate_one_generation():
    rng = np.random.default_rng(42)
    state = create_initial_state(100, 0.3)

    new_state = simulate_one_generation(state, rng)

    assert new_state.generation == 1
    assert new_state.population_sizes == {"pop1": 100}
    assert sum(new_state.allele_counts["pop1"].values()) == 100

    assert state.generation == 0
    assert state.allele_counts["pop1"] == {"wild_type": 70, "A": 30}


def test_multiple_alleles_and_populations():
    rng = np.random.default_rng(42)

    state = PopulationState(
        generation=0,
        population_sizes={"pop1": 100, "pop2": 50},
        allele_counts={
            "pop1": {"wild_type": 50, "A": 30, "B": 20},
            "pop2": {"wild_type": 25, "A": 25},
        },
    )

    new_state = simulate_one_generation(state, rng)

    assert sum(new_state.allele_counts["pop1"].values()) == 100
    assert sum(new_state.allele_counts["pop2"].values()) == 50
    assert "B" in new_state.allele_counts["pop1"]


def test_simulation_replicates_and_history():
    state = create_initial_state(100, 0.3)
    results = run_simulation(state, 10, 5, seed=42)

    assert len(results) == 5

    for result in results:
        history = result["frequency_history"]["pop1"]

        assert len(history["A"]) == 11
        assert len(history["wild_type"]) == 11
        assert history["A"][0] == pytest.approx(0.3)
        assert history["wild_type"][0] == pytest.approx(0.7)
        assert result["final_state"].generation == 10
        assert sum(result["final_state"].allele_counts["pop1"].values()) == 100


def test_reproducibility():
    state = create_initial_state(100, 0.3)

    results_1 = run_simulation(state, 10, 3, seed=42)
    results_2 = run_simulation(state, 10, 3, seed=42)

    assert results_1 == results_2


def test_fixation():
    state = create_initial_state(100, 1)
    results = run_simulation(state, 10, 1, seed=42)

    history = results[0]["frequency_history"]["pop1"]["A"]

    for p in history:
        assert p == 1

    assert results[0]["status"]["pop1"] == "fixed"


def test_loss():
    state = create_initial_state(100, 0)
    results = run_simulation(state, 10, 1, seed=42)

    history = results[0]["frequency_history"]["pop1"]["A"]

    for p in history:
        assert p == 0

    assert results[0]["status"]["pop1"] == "lost"


def test_allele_status():
    assert get_allele_status(1) == "fixed"
    assert get_allele_status(0) == "lost"
    assert get_allele_status(0.5) == "polymorphic"


def test_invalid_simulation_inputs():
    state = create_initial_state(100, 0.3)

    with pytest.raises(ValueError):
        run_simulation(state, 0, 5)

    with pytest.raises(ValueError):
        run_simulation(state, 10, 0)

    with pytest.raises(TypeError):
        run_simulation(state, 10, 2.5)
