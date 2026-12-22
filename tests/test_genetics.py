from pathlib import Path

import numpy as np
import pytest

from population_simulator.initialization.manual_setup import (
    create_initial_state
)

from population_simulator.genetics import (
    introduce_allele,
    apply_mutation,
    apply_selection
)

from population_simulator.genetics.genetics_simulation import (
    run_genetics_simulation
)

from population_simulator.simulator import simulate_demes


MODEL = (
    Path(__file__).resolve().parents[1]
    / "examples"
    / "cont_migration.yaml"
)


# Test allele introduction
def test_introduction():

    state = create_initial_state(100, 0)

    assert introduce_allele(
        state, "pop1", "B", 2, 5
    ) == state

    result = introduce_allele(
        state, "pop1", "B", 0, 5
    )

    assert result.allele_counts["pop1"] == {
        "wild_type": 95,
        "A": 0,
        "B": 5
    }

    assert state.allele_counts["pop1"]["wild_type"] == 100


# Test invalid introduction inputs
@pytest.mark.parametrize(
    "name,count",
    [
        ("wild_type", 1),
        ("", 1),
        ("B", 101),
        ("B", 0)
    ]
)

def test_bad_introduction(name, count):

    with pytest.raises(ValueError):

        introduce_allele(
            create_initial_state(100, 0),
            "pop1",
            name,
            0,
            count
        )


# Test forward and backward mutation
def test_mutation_both_directions():

    state = create_initial_state(100, 0.3)

    rates = {
        "wild_type": {"A": 1},
        "A": {"wild_type": 1}
    }

    result = apply_mutation(
        state,
        rates,
        np.random.default_rng(42)
    )

    assert result.allele_counts["pop1"] == {
        "wild_type": 30,
        "A": 70
    }


# Test invalid mutation probabilities
def test_bad_rates():

    with pytest.raises(ValueError):

        apply_mutation(
            create_initial_state(100, 0),
            {
                "wild_type": {
                    "A": 0.8,
                    "B": 0.3
                }
            },
            np.random.default_rng(1)
        )


# Test beneficial, neutral and deleterious selection
def test_selection():

    state = introduce_allele(
        create_initial_state(300, 1/3),
        "pop1",
        "B",
        0,
        100
    )

    p = apply_selection(
        state,
        {
            "A": 0.1,
            "B": -0.1
        }
    )["pop1"]

    assert p == pytest.approx({
        "A": 110/300,
        "wild_type": 100/300,
        "B": 90/300
    })


# Test invalid selection coefficients
@pytest.mark.parametrize(
    "s",
    [-1.1, float("nan"), float("inf")]
)

def test_bad_selection(s):

    with pytest.raises(ValueError):

        apply_selection(
            create_initial_state(100, 0.5),
            {"A": s}
        )


# Test scheduled introduction with fixed population
def test_fixed_timing():

    result = run_genetics_simulation(
        create_initial_state(100, 0),
        6,
        1,
        seed=42,
        introductions=[
            {
                "allele": "B",
                "population": "pop1",
                "generation": 5,
                "count": 10
            }
        ],
        mutation_rates={
            "wild_type": {"B": 1}
        }
    )

    assert (
        result[0]["frequency_history"]["pop1"]["B"]
        == [0] * 5 + [0.1, 1]
    )


# Test origin population and introduction timing
def test_demes_origin_and_mutation():

    result = simulate_demes(
        MODEL,
        100,
        1,
        42,
        [("B", "PopB", 20, 50)],
        {"wild_type": {"B": 1}}
    )[0]

    history = result["frequency_history"]

    assert history["PopA"]["B"][:22] == (
        [0] * 21 + [1]
    )

    assert history["PopB"]["B"][:22] == (
        [0] * 20 + [0.05, 1]
    )


# Test selection inside demography
def test_demes_selection():

    result = simulate_demes(
        MODEL,
        100,
        1,
        42,
        [("A", "PopA", 0, 500)],
        selection_coefficients={"A": -1}
    )[0]

    assert (
        result["frequency_history"]["PopA"]["A"]
        == [0.5] + [0] * 100
    )