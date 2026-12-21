
import pytest
from population_simulator.initialization.manual_setup import (check_inputs, calculate_starting_counts, create_initial_state,
)
def test_starting_counts():
    N_A, N_wildtype = calculate_starting_counts(100, 0.3)

    assert N_A == 30
    assert N_wildtype == 70
def test_rounding():
    N_A, N_wildtype = calculate_starting_counts(7, 0.3)
    assert N_A == 2
    assert N_wildtype == 5
    assert N_A + N_wildtype == 7
def test_boundary_frequencies():
    assert calculate_starting_counts(50, 0) == (0, 50)
    assert calculate_starting_counts(50, 1) == (50, 0)
def test_invalid_population_size():
    with pytest.raises(ValueError):
        check_inputs(0, 0.5)
    with pytest.raises(ValueError):
        check_inputs(-10, 0.5)
    with pytest.raises(TypeError):
        check_inputs(10.5, 0.5)
def test_invalid_frequency():
    with pytest.raises(ValueError):
        check_inputs(100, -0.1)
    with pytest.raises(ValueError):
        check_inputs(100, 1.5)
    with pytest.raises(TypeError):
        check_inputs(100, "0.3")
def test_initial_state():
    state = create_initial_state(100, 0.3)
    assert state.generation == 0
    assert state.population_sizes == {"pop1": 100}
    assert state.allele_counts == {
        "pop1": {"wild_type": 70, "A": 30}
    }
