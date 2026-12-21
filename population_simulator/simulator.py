"""Connect the existing evolutionary processes into one simulation."""
from copy import deepcopy
import numpy as np
from .models import PopulationState
from .genetics import introduce_allele, apply_mutation, apply_selection
from .population.wright_fisher import (
    sample_allele_counts, calculate_frequencies, get_allele_status,
    check_simulation_inputs,
)


def run_simulation(initial_state, max_generations, num_replicates=1,
                   seed=None, demography=None, start_time=None,
                   introductions=None, mutation_rates=None,
                   selection_coefficients=None, allele_name="A"):
    """Generation 0 is the initial state; Demes time decreases each step."""
    check_simulation_inputs(max_generations, num_replicates)
    introductions = introductions or []
    mutation_rates = mutation_rates or {}
    selection_coefficients = selection_coefficients or {}
    if demography is not None:
        start_time = demography.min_start_time if start_time is None else start_time
        if start_time < max(demography.min_start_time, max_generations):
            raise ValueError("Invalid demography start time")
    for event in introductions:
        if not 0 <= event['generation'] <= max_generations:
            raise ValueError("Introduction outside simulation")
    names = sorted(set(initial_state.population_sizes) | (set(demography.names) if demography else set()))
    alleles = {allele_name, 'wild_type'}
    for counts in initial_state.allele_counts.values():
        alleles.update(counts)
    for event in introductions:
        alleles.add(event['allele'])
    for source, targets in mutation_rates.items():
        alleles.add(source)
        alleles.update(targets)
    alleles = sorted(alleles)
    rng = np.random.default_rng(seed)
    results = []
    for replicate in range(1, num_replicates + 1):
        state = deepcopy(initial_state)
        history = {p: {a: [] for a in alleles} for p in names}
        for generation in range(max_generations + 1):
            if generation > 0:
                state = next_generation(state, rng, mutation_rates,
                                        selection_coefficients, demography,
                                        None if demography is None else start_time - generation)
            for event in introductions:
                if event['generation'] == generation:
                    state = introduce_allele(state, **event)
            for p in names:
                frequencies = calculate_frequencies(state.allele_counts[p]) if p in state.allele_counts else None
                for a in alleles:
                    history[p][a].append(float('nan') if frequencies is None else frequencies.get(a, 0.0))
        status = {p: get_allele_status(history[p][allele_name][-1]) if p in state.population_sizes else 'absent' for p in names}
        results.append(dict(replicate=replicate, frequency_history=history,
                            final_state=state, status=status))
    return results


def next_generation(state, rng, mutation_rates, selection_coefficients,
                    demography=None, time=None):
    mutated = apply_mutation(state, mutation_rates, rng)
    probabilities = apply_selection(mutated, selection_coefficients)
    if demography is None:
        sizes = dict(state.population_sizes)
        mixed = probabilities
    else:
        sizes, mixed = {}, {}
        for d in demography.alive_demes(time):
            name = demography.names[d]
            sizes[name] = demography.size(d, time)
            mixed[name] = {}
            for parent, weight in demography.parent_weights(d, time).items():
                for allele, probability in probabilities[demography.names[parent]].items():
                    mixed[name][allele] = mixed[name].get(allele, 0.0) + weight * probability
        # Pulses mix ancestry before the single Wright–Fisher draw.
        for dest, sources in demography.pulse_weights(time):
            name = demography.names[dest]
            combined = {a: p * (1 - sum(sources.values())) for a, p in mixed[name].items()}
            for source, weight in sources.items():
                for a, p in mixed[demography.names[source]].items():
                    combined[a] = combined.get(a, 0.0) + weight * p
            mixed[name] = combined
    counts = {p: sample_allele_counts(n, mixed[p], rng) for p, n in sizes.items()}
    return PopulationState(state.generation + 1, sizes, counts)
