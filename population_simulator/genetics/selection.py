from math import isfinite
from population_simulator.models import PopulationState


def apply_selection(
    state: PopulationState,
    selection_coefficients: dict
) -> dict:

    probabilities = {}

    # Validate selection coefficients
    for coefficient in selection_coefficients.values():

        if not isfinite(coefficient) or coefficient < -1:
            raise ValueError(
                 "Selection coefficient must be finite and at least -1"
           )
           

    # Calculate probabilities for every population
    for population, alleles in state.allele_counts.items():

        weighted_counts = {}

        for allele, count in alleles.items():

            # Alleles are neutral by default
            s = selection_coefficients.get(allele, 0)

            # Calculate relative fitness
            fitness = 1 + s

            # Weight the allele count by its fitness
            weighted_counts[allele] = count * fitness

        total = sum(weighted_counts.values())

        if total <= 0:
            raise ValueError("Population has no positive fitness")

        # Normalize the weighted counts
        probabilities[population] = {}

        for allele, weight in weighted_counts.items():

            probabilities[population][allele] = weight / total

    return probabilities
