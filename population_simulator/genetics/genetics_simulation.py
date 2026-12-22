import numpy as np

from copy import deepcopy

from population_simulator.models import PopulationState

from population_simulator.genetics.alleles import (
    introduce_allele
)

from population_simulator.genetics.mutation import (
    apply_mutation,
    active_rates,
    validate_rates
)

from population_simulator.genetics.selection import (
    apply_selection
)

from population_simulator.population.wright_fisher import (
    sample_allele_counts,
    get_allele_status,
    check_simulation_inputs
)


def run_genetics_simulation(
    initial_state,
    max_generations,
    num_replicates,
    seed=None,
    introductions=None,
    mutation_rates=None,
    selection_coefficients=None,
    allele_name="A"
):

    check_simulation_inputs(
        max_generations,
        num_replicates
    )

    rng = np.random.default_rng(seed)

    introductions = introductions or []
    mutation_rates = mutation_rates or {}
    selection_coefficients = selection_coefficients or {}

    validate_rates(mutation_rates)

    if initial_state.generation != 0:
        raise ValueError("Start with generation zero")

    # Store the first generation of each allele
    first = {}

    for event in introductions:

        a = event["allele"]
        g = event["generation"]

        if type(g) is not int or not 0 <= g <= max_generations:

            raise ValueError(
                "Invalid introduction generation"
            )

        if event["population"] not in initial_state.population_sizes:

            raise ValueError(
                "Unknown introduction population"
            )

        # If the allele already exists initially,
        # it is available from generation zero

        if g > 0 and any(
            c.get(a, 0)
            for c in initial_state.allele_counts.values()
        ):
            g = 0

        first[a] = min(g, first.get(a, g))

    results = []

    for replicate in range(num_replicates):

        state = deepcopy(initial_state)

        frequency_history = {}

        # Collect all possible alleles
        all_alleles = {"wild_type"}

        for counts in state.allele_counts.values():
            all_alleles.update(counts.keys())

        for event in introductions:
            all_alleles.add(event["allele"])

        for source, targets in mutation_rates.items():
            all_alleles.add(source)
            all_alleles.update(targets.keys())

        all_alleles = sorted(all_alleles)

        # Initialize frequency history
        for population in state.population_sizes:

            frequency_history[population] = {
                allele: [] for allele in all_alleles
            }

        for generation in range(max_generations + 1):

            # 1. Introduce scheduled alleles
            for event in introductions:

                if event["generation"] == generation:

                    state = introduce_allele(
                        state=state,
                        population=event["population"],
                        allele=event["allele"],
                        generation=generation,
                        count=event.get("count", 1)
                    )

            # 2. Record frequencies
            for population, counts in state.allele_counts.items():

                N = state.population_sizes[population]

                for allele in all_alleles:

                    frequency = counts.get(allele, 0) / N

                    frequency_history[population][allele].append(
                        frequency
                    )

            if generation == max_generations:
                break

            # 3. Apply mutation
            mutated_state = apply_mutation(
                state,
                active_rates(
                    mutation_rates,
                    first,
                    generation
                ),
                rng
            )

            # 4. Apply selection
            probabilities = apply_selection(
                mutated_state,
                selection_coefficients
            )

            # 5. Wright-Fisher sampling
            new_counts = {}

            for population, N in state.population_sizes.items():

                new_counts[population] = sample_allele_counts(
                    N,
                    probabilities[population],
                    rng
                )

            # 6. Advance generation
            state = PopulationState(
                generation=generation + 1,
                population_sizes=dict(state.population_sizes),
                allele_counts=new_counts
            )

        # 7. Determine fixation or loss
        status = {}

        for population in state.population_sizes:

            final_frequency = (
                state.allele_counts[population].get(allele_name, 0)
                / state.population_sizes[population]
            )

            status[population] = get_allele_status(
                final_frequency
            )

        results.append({
            "replicate": replicate + 1,
            "frequency_history": frequency_history,
            "final_state": state,
            "status": status
        })

    return results