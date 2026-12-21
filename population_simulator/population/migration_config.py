"""Directed migration configuration in FORWARD generations.

Conventions (T = model start, in generations ago):
    gen = T - time_ago                      (gen 0 is the oldest generation simulated)

ContinuousMigration: active for steps g -> g+1 with  start_gen <= g < end_gen
    (start_gen inclusive, end_gen exclusive). `g` is the index of the PARENT
    generation, so a migration with end_gen = T acts on the last step into the
    present.
MigrationPulse: applied to generation `generation` after it has been sampled
    (generation = T - pulse time). Pulses keep the order demes gives them
    (older first; same-time pulses keep their order in the file).
"""
import warnings
from dataclasses import dataclass, field
from typing import List, Optional, Sequence, Tuple

from .demography import Demography


@dataclass(frozen=True)
class ContinuousMigration:
    source: str
    dest: str
    rate: float
    start_gen: int   # inclusive
    end_gen: int     # exclusive


@dataclass(frozen=True)
class MigrationPulse:
    generation: int
    dest: str
    sources: Tuple[str, ...]
    proportions: Tuple[float, ...]


@dataclass
class MigrationConfig:
    continuous: List[ContinuousMigration] = field(default_factory=list)
    pulses: List[MigrationPulse] = field(default_factory=list)
    n_generations: Optional[int] = None   # model start T; enables range checks

    def validate(self, names: Sequence[str]) -> "MigrationConfig":
        names = set(names)
        T = self.n_generations
        for m in self.continuous:
            for who in (m.source, m.dest):
                if who not in names:
                    raise ValueError(f"migration refers to unknown deme '{who}'")
            if m.source == m.dest:
                raise ValueError(f"migration source and dest are both '{m.source}'")
            if not 0 <= m.rate <= 1:
                raise ValueError(f"migration rate {m.rate} must be in [0, 1]")
            if m.start_gen < 0 or m.start_gen >= m.end_gen:
                raise ValueError(f"migration {m.source}->{m.dest}: need 0 <= start_gen < end_gen, "
                                 f"got [{m.start_gen}, {m.end_gen})")
            if T is not None and m.end_gen > T:
                raise ValueError(f"migration {m.source}->{m.dest}: end_gen {m.end_gen} > {T}")
        # total inflow into any deme must never exceed 1
        for dest in {m.dest for m in self.continuous}:
            ms = [m for m in self.continuous if m.dest == dest]
            cuts = sorted({m.start_gen for m in ms} | {m.end_gen for m in ms})
            for lo in cuts[:-1]:
                total = sum(m.rate for m in ms if m.start_gen <= lo < m.end_gen)
                if total > 1 + 1e-9:
                    raise ValueError(f"total migration rate into '{dest}' is {total} (> 1) "
                                     f"from generation {lo}")
        for p in self.pulses:
            if p.dest not in names:
                raise ValueError(f"pulse refers to unknown deme '{p.dest}'")
            if len(p.sources) != len(p.proportions) or not p.sources:
                raise ValueError("pulse needs equally many sources and proportions (at least 1)")
            for s in p.sources:
                if s not in names:
                    raise ValueError(f"pulse refers to unknown deme '{s}'")
                if s == p.dest:
                    raise ValueError(f"pulse source and dest are both '{s}'")
            if any(q < 0 or q > 1 for q in p.proportions) or sum(p.proportions) > 1 + 1e-9:
                raise ValueError("pulse proportions must be in [0, 1] and sum to <= 1")
            if p.generation < 0 or (T is not None and p.generation > T):
                raise ValueError(f"pulse generation {p.generation} outside [0, {T}]")
        return self


def _as_gen(x, what):
    r = round(x)
    if abs(x - r) > 1e-6:
        warnings.warn(f"{what} = {x} generations is not an integer; rounded to {r}")
    return int(r)


def parse_migration_config(source, start_time=None) -> MigrationConfig:
    """Build a validated MigrationConfig from a demes file, demes.Graph or Demography.

    start_time : model start T in generations ago (default: oldest event).
    The demes library already expands symmetric migrations into directed pairs,
    applies defaults, fills missing start/end times with the overlap of the two
    demes and converts time units using generation_time; here we convert the
    result to forward generations and cap infinite times at T.
    """
    dem = source if isinstance(source, Demography) else Demography(source)
    T = dem.min_start_time if start_time is None else int(start_time)
    if T < dem.min_start_time:
        raise ValueError(f"start_time must be >= {dem.min_start_time}")

    continuous = []
    for m in dem.graph.migrations:
        start = 0 if m.start_time == float("inf") else max(0, T - _as_gen(m.start_time, "migration start_time"))
        end = T - _as_gen(m.end_time, "migration end_time")
        continuous.append(ContinuousMigration(m.source, m.dest, float(m.rate), start, end))

    pulses = [MigrationPulse(T - _as_gen(p.time, "pulse time"), p.dest,
                             tuple(p.sources), tuple(float(q) for q in p.proportions))
              for p in dem.graph.pulses]          # demes order is kept

    return MigrationConfig(continuous, pulses, T).validate(dem.names)
