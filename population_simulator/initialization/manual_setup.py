from population_simulator.models import PopulationState
def check_inputs(N, p):
    if type(N) != int:
        raise TypeError("Population size must be an integer")
    if N <= 0:
        raise ValueError("Population size must be positive")
    if type(p) != int and type(p) != float:
        raise TypeError("Initial frequency must be a number")
    if not (0 <= p <= 1):
        raise ValueError("Initial frequency must be between 0 and 1.")

    
def calculate_starting_counts(N, p):  #N is the population size and p is the frequency of A
    N_A = round(N * p)
    N_wildtype= N - N_A
    return N_A, N_wildtype


def create_initial_state(N, p, population_name="pop1"):
    check_inputs(N, p)
    N_A, N_wildtype = calculate_starting_counts(N, p)
    population_sizes = {population_name: N}
    allele_counts = {
        population_name: {
            "wild_type": N_wildtype,
            "A": N_A
        }
    }
    initial_state = PopulationState(
        generation=0,
        population_sizes=population_sizes,
        allele_counts=allele_counts
    )
    return initial_state