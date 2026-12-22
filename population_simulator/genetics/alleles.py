
from copy import deepcopy
from population_simulator.models import PopulationState


def introduce_allele(
    state: PopulationState,
    population: str,
    allele: str,
    generation: int,
    count: int = 1
) -> PopulationState:

    new_state = deepcopy(state)

    # Introduce the allele only at the specified generation
    if state.generation != generation:
        return new_state

    # Validate the population
    if population not in state.allele_counts:
        raise ValueError("Population does not exist")

    # Validate the allele and count
    if not isinstance(allele, str) or not allele.strip() or allele == "wild_type":
        raise ValueError("Choose a different allele name")

    if type(count) is not int or count <= 0:
        raise ValueError("Count must be a positive integer")

    alleles = new_state.allele_counts[population]

    # Check that enough wild-type copies exist
    if alleles.get("wild_type", 0) < count:
        raise ValueError("Not enough wild-type copies")

    # Replace wild-type copies with the new allele
    alleles["wild_type"] -= count

    alleles[allele] = alleles.get(allele, 0) + count

    return new_state
