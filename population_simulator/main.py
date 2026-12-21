import argparse
import json
from pathlib import Path
from .population.demography import Demography
from .initialization.manual_setup import create_initial_state
from .models import PopulationState
from .simulator import run_simulation
from .visualization.plots import plot_replicates, plot_alleles_in_replicate


def main(argv=None):
    parser = argparse.ArgumentParser(description='Evolutionary simulator')
    parser.add_argument('demes_file', nargs='?')
    parser.add_argument('--size', type=int, default=100)
    parser.add_argument('--frequency', type=float, default=0.1)
    parser.add_argument('--generations', type=int)
    parser.add_argument('--replicates', type=int, default=1)
    parser.add_argument('--seed', type=int)
    parser.add_argument('--config', help='JSON file with introductions, mutation_rates, selection_coefficients')
    parser.add_argument('--output', default='plots')
    parser.add_argument('--show', action='store_true')
    args = parser.parse_args(argv)
    config = json.loads(Path(args.config).read_text()) if args.config else {}
    unknown = set(config) - {'introductions', 'mutation_rates', 'selection_coefficients'}
    if unknown:
        parser.error(f'Unknown configuration keys: {unknown}')
    dem = Demography.from_file(args.demes_file) if args.demes_file else None
    generations = args.generations if args.generations is not None else (max(1, dem.min_start_time) if dem else 100)
    start = None
    if dem:
        start = max(generations, dem.min_start_time)
        sizes = {dem.names[d]: dem.size(d, start) for d in dem.alive_demes(start)}
        counts = {p: create_initial_state(n, args.frequency, p).allele_counts[p] for p, n in sizes.items()}
        initial = PopulationState(0, sizes, counts)
    else:
        initial = create_initial_state(args.size, args.frequency)
    results = run_simulation(initial, generations, args.replicates, args.seed,
                             demography=dem, start_time=start, **config)
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    for population, histories in results[0]['frequency_history'].items():
        for allele in histories:
            plot_replicates(results, population, allele,
                            save_path=output / f'{population}_{allele}.png', show=args.show)
        plot_alleles_in_replicate(results, population_name=population,
                                 save_path=output / f'{population}_all.png', show=args.show)
    for result in results:
        print(f"Replicate {result['replicate']}:")
        for p, counts in result['final_state'].allele_counts.items():
            from .population.wright_fisher import get_allele_status, calculate_frequencies
            for a in result['frequency_history'][p]:
                f = calculate_frequencies(counts).get(a, 0.0)
                print(f'  {p}, {a}: {f:.4f} ({get_allele_status(f)})')


if __name__ == '__main__':
    main()
