import numpy as np
from population_simulator.models import PopulationState

#first we want to calculate the frequencies(p,q) of each type 
def calculate_frequencies(counts):
    total = 0
    frequencies = {}
    for allele_name in counts:
        total = total + counts[allele_name]
    if total == 0:
        raise ValueError("Total allele count must be greater than zero.")
    for allele_name in counts:
        frequencies[allele_name] = counts[allele_name] / total
    return frequencies

#Sampling to get next generation (note that this is multinomial)
#Genetic drift where frequencies change randomly with constant popualation size
def sample_allele_counts(N, frequencies, rng): #the rng is a random number generator by numpy
    allele_names = []
    probabilities = []
    new_counts = {}
    for allele_name in frequencies:
        allele_names.append(allele_name)
        probabilities.append(frequencies[allele_name])
    sampled_counts = rng.multinomial(N, probabilities) #handles any number of outcomes, reusable for multiple alleles as well
    for i in range(len(allele_names)):
        new_counts[allele_names[i]] = int(sampled_counts[i])
    return new_counts

#combining sampling and frquency to simulate the first next generation:
def simulate_one_generation(state, rng):
    new_population_sizes = {}
    new_allele_counts = {}
    for population_name in state.population_sizes: 
        #i know we only have one pop now but this'll allow for multiple pops in the rest of the project
        N = state.population_sizes[population_name]
        counts = state.allele_counts[population_name]
        frequencies = calculate_frequencies(counts)
        new_counts = sample_allele_counts(N, frequencies, rng)
        new_population_sizes[population_name] = N
        new_allele_counts[population_name] = new_counts

    new_state = PopulationState(
        generation=state.generation + 1,
        population_sizes=new_population_sizes,
        allele_counts=new_allele_counts
    ) #like the one in manual.py but increase gen by 1
    return new_state

def check_simulation_inputs(max_generations, num_replicates):
    if type(max_generations) != int:
        raise TypeError("Number of generations must be an integer")
    if max_generations <= 0:
        raise ValueError("Number of generations must be positive")
    if type(num_replicates) != int:
        raise TypeError("Number of replicates must be an integer")
    if num_replicates <= 0:
        raise ValueError("Number of replicates must be positive")

#fixation and loss
def get_allele_status(p):
    if p == 1:
        return "fixed"
    elif p == 0:
        return "lost"
    else:
        return "polymorphic"

#population state was storing only current gen, frequency history gives previous gens 
def record_frequencies(state, frequency_history):
    for population_name in state.allele_counts:
        frequencies = calculate_frequencies(
            state.allele_counts[population_name]
        )
        if population_name not in frequency_history:
            frequency_history[population_name] = {}
        for allele_name in frequencies:
            if allele_name not in frequency_history[population_name]:
                frequency_history[population_name][allele_name] = []
            frequency_history[population_name][allele_name].append(
                frequencies[allele_name]
            )

#to run one complete simulation expirement 
def run_one_replicate(initial_state, max_generations, rng):
    frequency_history = {}
    state = initial_state
    record_frequencies(state, frequency_history)
    for step in range(max_generations):
        state = simulate_one_generation(state, rng)
        record_frequencies(state, frequency_history)
    return state, frequency_history

#entire simulation 
def run_simulation(initial_state, max_generations, num_replicates, seed=None, allele_name="A"):
    check_simulation_inputs(max_generations, num_replicates)
    rng = np.random.default_rng(seed)
#we create the rng only once so we can have independent and not one copy of the same experiment
    results = []
    for replicate in range(num_replicates):
        final_state, frequency_history = run_one_replicate(
            initial_state, max_generations, rng
        )

        status = {}

        for population_name in frequency_history:
            if allele_name in frequency_history[population_name]:
             final_p = frequency_history[population_name][allele_name][-1]
            else:
             final_p = 0
            status[population_name] = get_allele_status(final_p)
        result = {

            "replicate": replicate + 1,
            "frequency_history": frequency_history,
            "final_state": final_state,
            "status": status }
        results.append(result)
    return results