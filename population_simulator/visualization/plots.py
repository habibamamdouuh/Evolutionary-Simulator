import matplotlib.pyplot as plt
from population_simulator.population.wright_fisher import get_allele_status
#first we validate that the population exists
def check_population(result, population_name):
    frequency_history = result["frequency_history"]
    if population_name not in frequency_history:
        raise ValueError(
            f"Population '{population_name}' not found. "
            f"Available populations: {list(frequency_history.keys())}" #we display all the available pops if the input is not one of them
        )

def get_frequency_list(result, population_name, allele_name):
    check_population(result, population_name)
    population_history = result["frequency_history"][population_name]

    if allele_name not in population_history:
        raise ValueError(
            f"Allele '{allele_name}' not found in population '{population_name}'. "
            f"Available alleles: {list(population_history.keys())}"
        )
    return population_history[allele_name]

def finish_plot(save_path, show):
    plt.ylim(-0.02, 1.02) #just a margin instead of 0 and 1 so the lost allele is still visible 
    plt.xlabel("Generation")
    plt.ylabel("Allele frequency")
    plt.grid(True)

    if save_path is not None:
        plt.savefig(save_path, dpi=150, bbox_inches="tight")
        print(f"Plot saved to {save_path}")
    if show:
        plt.show() #remember, for automated tests we said no show
    plt.close()

#first two graphs
def plot_replicates(results, population_name="pop1", allele_name="A", save_path=None, show=True):
    if len(results) == 0:
        raise ValueError("results is empty. Run the simulation first.")
    for result in results:
        get_frequency_list(result, population_name, allele_name)
    plt.figure(figsize=(10, 6))
    for result in results: #loops through all run simulation results
        frequencies = get_frequency_list( result, population_name, allele_name)
        
        generations = range(len(frequencies))
        plt.plot( generations, frequencies,
            label=f"Replicate {result['replicate']}")
    plt.title(
        f"Frequency of allele {allele_name} in "
        f"{population_name} ({len(results)} replicates)" )
    if len(results) <= 10:
        plt.legend()
    finish_plot(save_path, show)

def plot_alleles_in_replicate( results, replicate_number=1, population_name="pop1", allele_names=None, save_path=None, show=True):

    selected_result = None
    for result in results:
        if result["replicate"] == replicate_number:
            selected_result = result
    if selected_result is None:
        raise ValueError(
            f"Replicate {replicate_number} not found."
        )

    check_population(selected_result, population_name)

    if allele_names is None: #if no allele names specified, clloect all
        allele_names = []

        for allele_name in selected_result["frequency_history"][population_name]:
            allele_names.append(allele_name)

    for allele_name in allele_names:
        get_frequency_list(
            selected_result, population_name, allele_name
        )

    plt.figure(figsize=(10, 6))

    for allele_name in allele_names:
        frequencies = get_frequency_list( selected_result, population_name, allele_name )
        generations = range(len(frequencies))
        plt.plot(generations, frequencies, label=allele_name)

    plt.title(
        f"Allele frequencies in {population_name}, "
        f"replicate {replicate_number}")

 
    plt.legend()
    finish_plot(save_path, show)

def summarize_status(results, population_name="pop1",allele_name="A"):
    if len(results) == 0:
        raise ValueError("results is empty. Run the simulation first.")

    summary = { "fixed": 0, "lost": 0, "polymorphic": 0}
    for result in results:
        frequencies = get_frequency_list(result, population_name, allele_name)
        final_p = frequencies[-1]
        status = get_allele_status(final_p)
        summary[status] = summary[status] + 1

    num_replicates = len(results)
    last_generation = results[0]["final_state"].generation

    print(
        f"Allele {allele_name} in {population_name} "
        f"after {last_generation} generations "
        f"({num_replicates} replicates):"
    )

    for status in summary:
        percentage = round(
            100 * summary[status] / num_replicates, 1)
        print(f"  {status}: {summary[status]} ({percentage}%)")
    return summary