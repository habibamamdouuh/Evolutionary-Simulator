from __future__ import annotations
from dataclasses import dataclass, field
import numpy as np
from population_simulator.models import PopulationState


@dataclass(frozen=True)
class ContinuousMigration:
    """Each generation, a fraction `rate` of `dest` are migrants from `source`."""
    source: str
    dest: str
    rate: float
    start_gen: int = 0
    end_gen: float = float("inf")          # exclusive

    def active(self, gen: int) -> bool:
        return self.start_gen <= gen < self.end_gen


@dataclass(frozen=True)
class MigrationPulse:
    """At `generation`, a fraction proportions[i] of dest is replaced by sources[i]."""
    generation: int
    dest: str
    sources: tuple[str, ...]
    proportions: tuple[float, ...]


@dataclass
class MigrationConfig:
    continuous: list[ContinuousMigration] = field(default_factory=list)
    pulses: list[MigrationPulse] = field(default_factory=list)

    def validate(self, pop_names: set[str]) -> None:
        for m in self.continuous:
            if m.source not in pop_names or m.dest not in pop_names:
                raise ValueError(f"Unknown population in migration {m}")
            if m.source == m.dest:
                raise ValueError("Migration source and dest must differ")
            if not 0 <= m.rate <= 1:
                raise ValueError(f"Rate must be in [0,1]: {m}")
            if m.end_gen <= m.start_gen:
                raise ValueError(f"Empty time window: {m}")
        for p in self.pulses:
            names = {p.dest, *p.sources}
            if not names <= pop_names:
                raise ValueError(f"Unknown population in pulse {p}")
            if len(p.sources) != len(p.proportions) or p.dest in p.sources:
                raise ValueError(f"Malformed pulse {p}")
            if any(x < 0 for x in p.proportions) or sum(p.proportions) > 1:
                raise ValueError(f"Pulse proportions must be >=0 and sum <=1: {p}")
        # total incoming continuous rate per dest, per generation, must be <= 1
        gens = {m.start_gen for m in self.continuous}
        for g in gens:
            incoming: dict[str, float] = {}
            for m in self.continuous:
                if m.active(g):
                    incoming[m.dest] = incoming.get(m.dest, 0) + m.rate
            if any(v > 1 + 1e-12 for v in incoming.values()):
                raise ValueError(f"Incoming migration > 1 at generation {g}")


def _mix_step(counts, sizes, incoming, rng):
    """One simultaneous migration step.
    incoming: {dest: {source: prob}}. All draws use the PRE-migration counts."""
    alleles = sorted({a for pop in counts.values() for a in pop})
    new = {p: dict(c) for p, c in counts.items()}
    for dest, src_probs in incoming.items():
        n = sizes[dest]
        sources = [s for s in src_probs if sizes[s] > 0]
        probs = [src_probs[s] for s in sources]
        draws = rng.multinomial(n, probs + [max(0.0, 1.0 - sum(probs))])
        result = dict.fromkeys(alleles, 0)

        # residents who stay: sampled WITHOUT replacement from dest (k <= n)
        stay = int(draws[-1])
        dest_vec = [counts[dest].get(a, 0) for a in alleles]
        if sum(dest_vec) != n:
            raise ValueError(f"{dest}: allele counts sum to {sum(dest_vec)}, size is {n}")
        for a, k in zip(alleles, rng.multivariate_hypergeometric(dest_vec, stay)):
            result[a] += int(k)

        # migrants: carry the source's allele frequencies (sampled with replacement,
        # since a small source can send more migrants than it has individuals)
        for s, k in zip(sources, draws[:-1]):
            if k == 0:
                continue
            src_vec = np.array([counts[s].get(a, 0) for a in alleles])
            # divide by the copies actually present: demography may have changed
            # sizes[s] before the counts were resampled to match
            freqs = src_vec / src_vec.sum()
            for a, x in zip(alleles, rng.multinomial(int(k), freqs)):
                result[a] += int(x)
        new[dest] = result
    return new


def apply_migration(state: PopulationState, config: MigrationConfig,
                    rng: np.random.Generator) -> PopulationState:
    """Return a new state after continuous migration, then any pulses this generation."""
    g, sizes = state.generation, state.population_sizes
    counts = state.allele_counts

    incoming: dict[str, dict[str, float]] = {}
    for m in config.continuous:
        if m.active(g):
            d = incoming.setdefault(m.dest, {})
            d[m.source] = d.get(m.source, 0.0) + m.rate
    if incoming:
        counts = _mix_step(counts, sizes, incoming, rng)

    for p in config.pulses:
        if p.generation == g:
            counts = _mix_step(counts, sizes,
                               {p.dest: dict(zip(p.sources, p.proportions))}, rng)

    return PopulationState(g, dict(sizes), counts)
"""Migration: continuous rates and one-off pulses, as ancestry weights."""


def migration_weights(dem, d, t, tn, weights):
    """Add continuous migration into deme d to `weights` (dict, modified in place).

    Transition t -> tn (= t-1). A migration is active if
    end_time <= tn and t <= start_time. Parent weights become
    (1 - sum m) for d itself and m for each source s.
    """
    name = dem.names[d]
    for m in dem.graph.migrations:
        if m.dest != name:
            continue
        if m.end_time <= tn and t <= m.start_time:
            s = dem.index[m.source]
            if dem.alive(s, t):
                weights[s] = weights.get(s, 0.0) + m.rate
                weights[d] -= m.rate
    return weights


def pulse_weights(dem, tn):
    """Pulses happening at time tn.

    Returns a list of (dest_index, {source_index: proportion}); the destination
    keeps the remaining 1 - sum(proportions) of its own ancestry.
    """
    return [(dem.index[p.dest],
             {dem.index[s]: q for s, q in zip(p.sources, p.proportions)})
            for p in dem.pulses_at(tn)]
