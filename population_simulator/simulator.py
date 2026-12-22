"""Connect the existing population, genetics and demography modules."""
from .genetics.mutation import active_rates, validate_rates
import numpy as np
from .models import PopulationState
from .initialization.manual_setup import create_initial_state
from .population.wright_fisher import run_simulation, sample_allele_counts, get_allele_status
from .population.demography import Demography
from .population.migration import MigrationConfig, MigrationPulse, apply_migration
from .genetics import introduce_allele, apply_mutation, apply_selection


def simulate_fixed(N, p, generations, replicates, seed=None):
    return run_simulation(create_initial_state(N, p), generations, replicates, seed)


def simulate_demes(path, start_time, replicates, seed=None, introductions=(),
                   mutation_rates=None, selection_coefficients=None):
    """Introductions are (allele, population, forward generation, copy count)."""
    dem = Demography.from_file(path)
    T = dem.min_start_time if start_time is None else start_time
    # A deme that ends at the oldest event would exist for one generation only,
    # so by default also simulate some history before that event.
    if start_time is None and any(d.end_time >= T for d in dem.graph.demes):
        T += 50
    if T < dem.min_start_time or replicates < 1:
        raise ValueError('Start time must cover all events; replicates must be positive.')
    mutation_rates = mutation_rates or {}
    selection_coefficients = selection_coefficients or {}
    validate_rates(mutation_rates)
    first = {}

    alleles = {'wild_type'}
    for allele, pop, g, count in introductions:
        if type(g) is not int:
            raise ValueError(
                "Generation must be an integer"
            )

        first[allele] = min(g, first.get(allele, g))
        if pop not in dem.index or not 0 <= g <= T or not dem.alive(dem.index[pop], T-g):
            raise ValueError(f'Invalid introduction population/time: {pop}, {g}')
        if allele == 'wild_type' or count <= 0:
            raise ValueError('Use a non-wild-type allele and positive count.')
        alleles.add(allele)
    for source, targets in mutation_rates.items():
        alleles.add(source)
        alleles.update(targets)
    alleles.update(selection_coefficients)
    alleles = sorted(alleles)
    rng = np.random.default_rng(seed)
    times, sizes = dem.timeline(T)
    # Precompute ancestry and migration weights using the existing demography code.
    parents = [{d: dem.parent_weights(d, int(t)) for d in dem.alive_demes(int(t))}
               for t in times[1:]]
    results = []
    for r in range(replicates):
        initial_sizes = {dem.names[d]: int(sizes[0,d]) for d in dem.alive_demes(T)}
        state = PopulationState(0, initial_sizes, {
            pop: {a: n if a == 'wild_type' else 0 for a in alleles}
            for pop, n in initial_sizes.items()})
        history = {
                pop: {a: [] for a in alleles}
                for pop in dem.names
            }
        population_size_history = {
            pop: []
            for pop in dem.names
        }
        for g, t in enumerate(times):
            if g:
                mutated = apply_mutation(state, active_rates(mutation_rates,first,g-1),rng)
                probabilities = apply_selection(mutated, selection_coefficients)
                new_sizes, counts = {}, {}
                for d, weights in parents[g-1].items():
                    pop = dem.names[d]
                    n = int(sizes[g,d])
                    new_sizes[pop] = n
                    if not weights:  # independent root population
                        counts[pop] = {a: n if a == 'wild_type' else 0 for a in alleles}
                    else:
                        mixed = {a: sum(w * probabilities[dem.names[parent]].get(a, 0)
                                        for parent, w in weights.items()) for a in alleles}
                        counts[pop] = sample_allele_counts(n, mixed, rng)
                state = PopulationState(g, new_sizes, counts)
            # Continuous migration is already included in parent_weights.
            # Apply only pulses here to avoid counting migration twice.
            pulses = [MigrationPulse(g, dem.names[d], tuple(dem.names[s] for s in weights),
                       tuple(weights.values())) for d, weights in dem.pulse_weights(int(t))]
            if pulses:
                state = apply_migration(state, MigrationConfig(pulses=pulses), rng)
            for allele, pop, generation, count in introductions:
                if g == generation:
                    state = introduce_allele(state, pop, allele, generation, count)
            for pop in dem.names:
                # Record population size at this generation.
                if pop in state.population_sizes:
                    population_size_history[pop].append(
                        state.population_sizes[pop]
                    )
                else:
                    population_size_history[pop].append(float('nan'))

                # Record allele frequencies.
                for a in alleles:
                    if pop in state.population_sizes:
                        frequency = (
                            state.allele_counts[pop].get(a, 0)
                            / state.population_sizes[pop]
                        )
                    else:
                        frequency = float('nan')
                    history[pop][a].append(frequency)
        results.append({
        'replicate': r + 1,
        'frequency_history': history,
        'population_size_history': population_size_history,
        'final_state': state,
        'status': {
                pop: {
                    a: get_allele_status(
                        state.allele_counts[pop].get(a, 0) / n
                    )
                    for a in alleles
                }
            for pop, n in state.population_sizes.items()
        }
    })
    return results