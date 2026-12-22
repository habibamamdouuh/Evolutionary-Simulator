"""Forward-time allele-count simulation driven by a standard Demes graph.

Demes time is measured backwards (generations ago). The simulator walks
from the oldest modeled generation T toward generation 0 (the present).
Each transition mixes ancestry and continuous migration, then performs
Wright-Fisher multinomial reproduction at the destination deme sizes.
Migration pulses are applied after all demes have been sampled for that
forward generation.
"""
from __future__ import annotations

from collections import defaultdict
import numpy as np

from .demography import Demography
from population_simulator.models import PopulationState


def _normalise_weights(weights):
    weights = {k: float(v) for k, v in weights.items() if v > 0}
    total = sum(weights.values())
    if total <= 0:
        raise ValueError("Ancestry/migration weights must sum to a positive value")
    if abs(total - 1.0) > 1e-8:
        raise ValueError(f"Ancestry/migration weights sum to {total}, not 1")
    return weights


def _transition_weights(dem, deme_index, older_time, younger_time):
    """Return source-deme contributions keyed by deme NAME.

    The simulation's ``counts`` dictionary is keyed by population names, not
    Demes integer indices. Keeping the same key type here prevents KeyError
    when ancestry or migration weights are used to mix allele frequencies.
    """
    deme = dem._demes[deme_index]
    if not dem.alive(deme_index, older_time):
        # A newly founded deme inherits the specified ancestral mixture.
        weights = {
            parent: float(proportion)
            for parent, proportion in zip(deme.ancestors, deme.proportions)
        }
        if not weights:
            raise ValueError(
                f"Deme {deme.name!r} appears at time {younger_time} without an ancestor."
            )
        return _normalise_weights(weights)

    weights = {deme.name: 1.0}
    for migration in dem.graph.migrations:
        if migration.dest != deme.name:
            continue
        if migration.end_time <= younger_time and older_time <= migration.start_time:
            source_index = dem.index[migration.source]
            if dem.alive(source_index, older_time):
                rate = float(migration.rate)
                weights[deme.name] -= rate
                weights[migration.source] = weights.get(migration.source, 0.0) + rate
    return _normalise_weights(weights)


def _mixture_frequencies(source_counts, weights, allele_names):
    frequencies = defaultdict(float)
    for source, weight in weights.items():
        source_total = sum(source_counts[source].values())
        if source_total <= 0:
            raise ValueError("Cannot derive ancestry from an empty population")
        for allele in allele_names:
            frequencies[allele] += weight * source_counts[source].get(allele, 0) / source_total
    probs = np.array([frequencies[a] for a in allele_names], dtype=float)
    probs = np.clip(probs, 0.0, 1.0)
    probs /= probs.sum()
    return probs


def _apply_pulse(counts, sizes, pulse, rng, allele_names):
    """Replace pulse proportions of a destination with source individuals."""
    dest = pulse.dest
    if dest not in counts:
        return
    proportions = list(map(float, pulse.proportions))
    incoming = sum(proportions)
    if incoming > 1 + 1e-10:
        raise ValueError(f"Pulse into {dest} has proportions summing to > 1")

    mixture = np.zeros(len(allele_names), dtype=float)
    for source, proportion in zip(pulse.sources, proportions):
        if source not in counts:
            raise ValueError(
                f"Pulse source {source!r} is not alive at generation {pulse.generation}"
            )
        source_total = sum(counts[source].values())
        if source_total <= 0:
            raise ValueError(f"Pulse source {source!r} has no individuals")
        mixture += proportion * np.array(
            [counts[source].get(a, 0) / source_total for a in allele_names]
        )

    dest_total = sum(counts[dest].values())
    mixture += (1.0 - incoming) * np.array(
        [counts[dest].get(a, 0) / dest_total for a in allele_names]
    )
    mixture /= mixture.sum()
    sampled = rng.multinomial(int(sizes[dest]), mixture)
    counts[dest] = {a: int(n) for a, n in zip(allele_names, sampled)}


def run_demographic_simulation(
    demography, initial_frequencies=None, initial_counts=None, seed=None, start_time=None
):
    """Run a complete Wright-Fisher simulation under a Demes demographic graph.

    ``demography`` may be a Demography, ``demes.Graph``, or YAML path.
    Supply either ``initial_frequencies`` or ``initial_counts`` keyed by the
    oldest deme name. Unspecified oldest demes start as 100% ``wild_type``.
    Frequencies must sum to one; exact counts must sum to that deme's size.

    Returns a dictionary with ``states``, ``final_state``, ``times`` and
    ``frequency_history``. States are ordered oldest to present (T ... 0).
    """
    dem = demography if isinstance(demography, Demography) else Demography(demography)
    if initial_frequencies is not None and initial_counts is not None:
        raise ValueError("Provide initial_frequencies or initial_counts, not both")

    times, _ = dem.timeline(start_time)
    T = int(times[0])
    rng = np.random.default_rng(seed)
    oldest = dem.alive_demes(T)
    if not oldest:
        raise ValueError(f"No populations exist at model start time {T}")

    allele_names = {"wild_type"}
    specification = initial_counts if initial_counts is not None else initial_frequencies
    if specification:
        for values in specification.values():
            allele_names.update(values)
    allele_names = sorted(allele_names)

    sizes, counts = {}, {}
    for deme_idx in oldest:
        name = dem.names[deme_idx]
        n = dem.size(deme_idx, T)
        sizes[name] = n
        if initial_counts is not None and name in initial_counts:
            raw = initial_counts[name]
            if any(int(v) < 0 for v in raw.values()) or sum(raw.values()) != n:
                raise ValueError(f"Initial counts for {name} must be nonnegative and sum to {n}")
            counts[name] = {a: int(raw.get(a, 0)) for a in allele_names}
        else:
            freq = (initial_frequencies or {}).get(name, {"wild_type": 1.0})
            probs = np.array([float(freq.get(a, 0.0)) for a in allele_names])
            if np.any(probs < 0) or not np.isclose(probs.sum(), 1.0):
                raise ValueError(f"Initial frequencies for {name} must be nonnegative and sum to 1")
            sampled = rng.multinomial(n, probs)
            counts[name] = {a: int(v) for a, v in zip(allele_names, sampled)}

    states = []
    history = defaultdict(lambda: defaultdict(list))

    def record(generation, pop_sizes, pop_counts):
        state = PopulationState(
            generation=int(generation),
            population_sizes=dict(pop_sizes),
            allele_counts={p: dict(c) for p, c in pop_counts.items()},
        )
        states.append(state)
        for pop, allele_counts in state.allele_counts.items():
            total = sum(allele_counts.values())
            for allele in allele_names:
                history[pop][allele].append(
                    allele_counts.get(allele, 0) / total if total else 0.0
                )
        return state

    final_state = record(T, sizes, counts)

    # Walk forward in time: T generations ago, T-1, ..., present (0).
    for row in range(1, len(times)):
        older_time, younger_time = int(times[row - 1]), int(times[row])
        next_sizes, next_counts = {}, {}
        for deme_idx in dem.alive_demes(younger_time):
            name = dem.names[deme_idx]
            n_new = dem.size(deme_idx, younger_time)
            weights = _transition_weights(dem, deme_idx, older_time, younger_time)
            missing = [source for source in weights if source not in counts]
            if missing:
                raise ValueError(
                    f"Cannot create {name!r} at time {younger_time}; unavailable sources: {missing}"
                )
            probs = _mixture_frequencies(counts, weights, allele_names)
            sampled = rng.multinomial(n_new, probs)
            next_sizes[name] = n_new
            next_counts[name] = {a: int(v) for a, v in zip(allele_names, sampled)}

        # Apply pulses after all populations have been generated, so pulse
        # sources and destinations refer to the same generation snapshot.
        for pulse in dem.pulses_at(younger_time):
            _apply_pulse(next_counts, next_sizes, pulse, rng, allele_names)

        sizes, counts = next_sizes, next_counts
        final_state = record(younger_time, sizes, counts)

    return {
        "demography": dem,
        "times": times.copy(),
        "states": states,
        "final_state": final_state,
        "frequency_history": {
            pop: {allele: list(values) for allele, values in by_allele.items()}
            for pop, by_allele in history.items()
        },
        "seed": seed,
    }
