import numpy as np
from copy import deepcopy
from population_simulator.models import PopulationState


def validate_rates(mutation_rates):

    # Validate mutation probabilities
    for source, targets in mutation_rates.items():

        for target, rate in targets.items():

            if source == target:
                raise ValueError("Alleles must be different")

            if not 0 <= rate <= 1:
                raise ValueError("Invalid mutation rate")

        if sum(targets.values()) > 1:
            raise ValueError("Total mutation rate exceeds 1")


def active_rates(rates, first_generation, parent_generation):

    # Allow mutation into an allele only after
    # its first scheduled introduction

    return {
        source: {
            target: rate
            for target, rate in targets.items()
            if first_generation.get(target, 0)
            <= parent_generation
        }
        for source, targets in rates.items()
    }


def apply_mutation(
    state: PopulationState,
    mutation_rates: dict,
    rng: np.random.Generator
) -> PopulationState:

    new_state = deepcopy(state)

    validate_rates(mutation_rates)

    # Apply mutation to every population
    for population, alleles in state.allele_counts.items():

        new_alleles = new_state.allele_counts[population]

        for source, targets in mutation_rates.items():

            count = alleles.get(source, 0)

            if count == 0 or not targets:
                continue

            target_names = list(targets.keys())
            probabilities = list(targets.values())

            # Probability of remaining unchanged
            probabilities.append(1 - sum(probabilities))

            # Sample mutation counts
            mutations = rng.multinomial(
                count,
                probabilities
            )

            for target, mutated_count in zip(
                target_names, mutations[:-1]
            ):

                mutated_count = int(mutated_count)

                new_alleles[source] -= mutated_count

                new_alleles[target] = (
                    new_alleles.get(target, 0)
                    + mutated_count
                )

    return new_state