import argparse
import json
from pathlib import Path
from .population.demography import Demography


def main(argv=None):
    ap = argparse.ArgumentParser(description="Inspect a demes demography")
    ap.add_argument("demes_file")
    ap.add_argument("--times", type=int, nargs="*", default=None,
                    help="generations ago at which to print deme sizes")
    a = ap.parse_args(argv)
    dem = Demography.from_file(a.demes_file)
    times = a.times if a.times else sorted({dem.min_start_time, 500, 100, 0}, reverse=True)
    print(f"oldest event: {dem.min_start_time} generations ago")
    for t in times:
        sizes = ", ".join(f"{dem.names[d]}={dem.size(d, t)}" for d in dem.alive_demes(t))
        print(f"t={t:>6}: {sizes}")
    for m in dem.graph.migrations:
        print(f"migration {m.source} -> {m.dest}: rate {m.rate}, {m.start_time} to {m.end_time}")
    for p in dem.graph.pulses:
        print(f"pulse at t={p.time}: {list(p.sources)} -> {p.dest}, proportions {list(p.proportions)}")


if __name__ == '__main__':
    main()
