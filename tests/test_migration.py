import os
import warnings
import pytest
import demes
from population_simulator import (MigrationConfig, ContinuousMigration,
                                  MigrationPulse, parse_migration_config)

EX = os.path.join(os.path.dirname(__file__), "..", "examples")


def test_agreed_two_deme_example():
    c = parse_migration_config(os.path.join(EX, "two_demes_migration.yaml"))
    assert c.n_generations == 100
    assert c.continuous == [ContinuousMigration("A", "B", 0.01, 0, 100)]
    assert c.pulses == [MigrationPulse(60, "A", ("B",), (0.2,))]


def test_full_example_symmetric_expanded_and_forward_gens():
    c = parse_migration_config(os.path.join(EX, "example_demes.yaml"))
    assert c.n_generations == 1000
    got = {(m.source, m.dest, m.rate, m.start_gen, m.end_gen) for m in c.continuous}
    assert got == {
        ("Population_A", "Population_B", 0.01, 600, 900),
        ("Population_B", "Population_A", 0.01, 600, 900),
        ("Population_A", "Population_B", 0.005, 900, 1000),
        ("Population_B", "Population_A", 0.005, 900, 1000),
    }
    assert c.pulses == [MigrationPulse(950, "Population_B", ("Population_A",), (0.1,))]


def test_defaults_and_infinite_times_capped():
    b = demes.Builder(time_units="generations", defaults=dict(migration=dict(rate=0.02)))
    b.add_deme("A", epochs=[dict(start_size=100)])
    b.add_deme("B", epochs=[dict(start_size=100)])
    b.add_migration(demes=["A", "B"])                 # symmetric, no times, default rate
    c = parse_migration_config(b.resolve(), start_time=30)
    assert {(m.source, m.dest) for m in c.continuous} == {("A", "B"), ("B", "A")}
    assert all(m.rate == 0.02 and m.start_gen == 0 and m.end_gen == 30 for m in c.continuous)


def test_units_converted_with_generation_time():
    b = demes.Builder(time_units="years", generation_time=25)
    b.add_deme("X", epochs=[dict(start_size=100)])
    b.add_deme("Y", epochs=[dict(start_size=100)])
    b.add_migration(source="X", dest="Y", rate=0.01, start_time=500)   # 20 generations
    b.add_pulse(sources=["X"], dest="Y", time=250, proportions=[0.3])  # 10 generations
    c = parse_migration_config(b.resolve())
    assert c.n_generations == 20
    assert c.continuous == [ContinuousMigration("X", "Y", 0.01, 0, 20)]
    assert c.pulses == [MigrationPulse(10, "Y", ("X",), (0.3,))]


def test_pulse_order_kept():
    b = demes.Builder(time_units="generations")
    for n in "ABC":
        b.add_deme(n, epochs=[dict(start_size=100)])
    b.add_pulse(sources=["A"], dest="C", time=5, proportions=[0.3])
    b.add_pulse(sources=["B"], dest="C", time=5, proportions=[0.4])
    c = parse_migration_config(b.resolve())
    assert [p.sources for p in c.pulses] == [("A",), ("B",)]


def test_validate_catches_errors():
    names = ["A", "B"]
    with pytest.raises(ValueError):
        MigrationConfig([ContinuousMigration("A", "Z", 0.1, 0, 5)]).validate(names)
    with pytest.raises(ValueError):
        MigrationConfig([ContinuousMigration("A", "B", 0.1, 5, 5)]).validate(names)
    with pytest.raises(ValueError):   # inflow into B exceeds 1
        MigrationConfig([ContinuousMigration("A", "B", 0.7, 0, 5),
                         ContinuousMigration("C", "B", 0.7, 0, 5)]).validate(["A", "B", "C"])
    with pytest.raises(ValueError):
        MigrationConfig(pulses=[MigrationPulse(1, "B", ("A",), (1.5,))]).validate(names)
    with pytest.raises(ValueError):
        MigrationConfig(pulses=[MigrationPulse(1, "A", ("A",), (0.5,))]).validate(names)
