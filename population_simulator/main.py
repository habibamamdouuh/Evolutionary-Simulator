import argparse
from .population.demography import Demography
from .population.demography_simulation import run_demographic_simulation


def main(argv=None):
    ap = argparse.ArgumentParser(description="Inspect or simulate a Demes demographic model")
    ap.add_argument("demes_file")
    ap.add_argument("--times", type=int, nargs="*", default=None,
                    help="generations ago at which to print deme sizes")
    ap.add_argument("--simulate", action="store_true",
                    help="run allele-frequency simulation through the demographic history")
    ap.add_argument("--initial-frequency", type=float, default=0.01,
                    help="initial frequency of allele A in the oldest populations (default: 0.01)")
    ap.add_argument("--seed", type=int, default=42, help="random seed (default: 42)")
    ap.add_argument("--allele", default="A", help="name of the introduced allele (default: A)")
    a = ap.parse_args(argv)
    dem = Demography.from_file(a.demes_file)
    if not 0 <= a.initial_frequency <= 1:
        ap.error("--initial-frequency must be between 0 and 1")

    if a.simulate:
        result = run_demographic_simulation(
            dem,
            initial_frequencies={
                dem.names[d]: {"wild_type": 1.0 - a.initial_frequency,
                               a.allele: a.initial_frequency}
                for d in dem.alive_demes(dem.min_start_time)
            },
            seed=a.seed,
        )
        print(f"Simulated {len(result['states']) - 1} generations (oldest to present).")
        print(f"Seed: {a.seed}")
        print("Final populations:")
        for name, allele_counts in result["final_state"].allele_counts.items():
            total = sum(allele_counts.values())
            freq = allele_counts.get(a.allele, 0) / total
            print(f"  {name}: N={total}, {a.allele} frequency={freq:.6f}")
        return result

    times = a.times if a.times else sorted({dem.min_start_time, 500, 100, 0}, reverse=True)
    print(f"oldest event: {dem.min_start_time} generations ago")
    for t in times:
        sizes = ", ".join(f"{dem.names[d]}={dem.size(d, t)}" for d in dem.alive_demes(t))
        print(f"t={t:>6}: {sizes}")
    for m in dem.graph.migrations:
        print(f"migration {m.source} -> {m.dest}: rate {m.rate}, {m.start_time} to {m.end_time}")
    for pulse in dem.graph.pulses:
        print(f"pulse at t={pulse.time}: {list(pulse.sources)} -> {pulse.dest}, proportions {list(pulse.proportions)}")


if __name__ == "__main__":
    main()
