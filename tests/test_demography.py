import os
import demes
from population_simulator import Demography

EX = os.path.join(os.path.dirname(__file__), "..", "examples", "example_demes.yaml")


def test_sizes_and_epochs():
    d = Demography.from_file(EX)
    A, C = d.index["Population_A"], d.index["Population_C"]
    assert d.size(A, 500) == 5000 and d.size(A, 499) == 8000
    assert d.size(C, 0) == 6000 and 2000 < d.size(C, 100) < 6000
    assert d.min_start_time == 1000


def test_existence_split_and_merge():
    d = Demography.from_file(EX)
    n = d.names
    assert [n[i] for i in d.alive_demes(1000)] == ["Ancestor"]
    assert [n[i] for i in d.alive_demes(999)] == ["Population_A", "Population_B"]
    assert [n[i] for i in d.alive_demes(199)] == ["Population_A", "Population_B", "Population_C"]


def test_parent_weights():
    d = Demography.from_file(EX)
    A, B, C = (d.index[x] for x in ("Population_A", "Population_B", "Population_C"))
    assert d.parent_weights(C, 199) == {A: 0.7, B: 0.3}
    w = d.parent_weights(B, 300)
    assert abs(w[B] - 0.99) < 1e-12 and abs(w[A] - 0.01) < 1e-12
    assert abs(d.parent_weights(B, 50)[B] - 0.995) < 1e-12
    assert abs(sum(d.parent_weights(B, 50).values()) - 1) < 1e-12


def test_pulse():
    d = Demography.from_file(EX)
    A, B = d.index["Population_A"], d.index["Population_B"]
    assert d.pulse_weights(50) == [(B, {A: 0.1})]
    assert d.pulse_weights(51) == []


def test_timeline():
    d = Demography.from_file(EX)
    times, sizes = d.timeline()
    assert sizes.shape == (1001, 4) and times[0] == 1000 and times[-1] == 0
    assert sizes[0].tolist() == [10000, 0, 0, 0]
    assert sizes[-1].tolist() == [0, 8000, 3000, 6000]
