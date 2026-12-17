from dataclasses import dataclass


@dataclass
class PopulationState:
    """
    Stores the current state of the population.

    generation: Current generation number.
    population_sizes: Number of individuals in each population.
    allele_counts: Number of copies of each allele in each population.
    """

    generation: int
    population_sizes: dict[str, int]
    allele_counts: dict[str, dict[str, int]]
