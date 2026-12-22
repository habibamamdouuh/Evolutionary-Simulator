from copy import deepcopy

from population_simulator.genetics.alleles import introduce_allele
from population_simulator.genetics.mutation import apply_mutation
from population_simulator.genetics.selection import apply_selection


def apply_introductions(state, introductions=None):

    current_state = deepcopy(state)

    if introductions is None:
        return current_state

    for event in introductions:

        if event["generation"] == current_state.generation:

            current_state = introduce_allele(
                state=current_state,
                population=event["population"],
                allele=event["allele"],
                generation=event["generation"],
                count=event.get("count", 1)
            )

    return current_state


def calculate_genetic_probabilities(
    state,
    rng,
    mutation_rates=None,
    selection_coefficients=None
):

    if mutation_rates is None:
        mutation_rates = {}

    if selection_coefficients is None:
        selection_coefficients = {}

    mutated_state = apply_mutation(
        state,
        mutation_rates,
        rng
    )

    probabilities = apply_selection(
        mutated_state,
        selection_coefficients
    )

    return probabilities