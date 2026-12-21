
import matplotlib

matplotlib.use("Agg")

import pytest

from population_simulator.initialization.manual_setup import create_initial_state
from population_simulator.population.wright_fisher import run_simulation
from population_simulator.visualization.plots import (
    plot_replicates,
    plot_alleles_in_replicate,
    summarize_status,
)


def test_plot_replicates(tmp_path):
    state = create_initial_state(100, 0.3)
    results = run_simulation(state, 10, 5, seed=42)

    image_path = tmp_path / "replicates.png"

    plot_replicates(results, save_path=image_path, show=False)

    assert image_path.exists()


def test_plot_alleles(tmp_path):
    state = create_initial_state(100, 0.3)
    results = run_simulation(state, 10, 1, seed=42)

    image_path = tmp_path / "alleles.png"

    plot_alleles_in_replicate(results, save_path=image_path, show=False)

    assert image_path.exists()


def test_summarize_status():
    state = create_initial_state(100, 1)
    results = run_simulation(state, 10, 3, seed=42)

    summary = summarize_status(results)

    assert summary == {"fixed": 3, "lost": 0, "polymorphic": 0}

    state = create_initial_state(100, 0)
    results = run_simulation(state, 10, 3, seed=42)

    summary = summarize_status(results)

    assert summary == {"fixed": 0, "lost": 3, "polymorphic": 0}


def test_invalid_plot_inputs():
    state = create_initial_state(100, 0.3)
    results = run_simulation(state, 10, 3, seed=42)

    with pytest.raises(ValueError):
        plot_replicates(results, population_name="pop9", show=False)

    with pytest.raises(ValueError):
        plot_replicates(results, allele_name="B", show=False)

    with pytest.raises(ValueError):
        plot_alleles_in_replicate(results, replicate_number=10, show=False)
