"""Interprets a demes graph generation by generation.

Time is in generations ago (as in demes). A deme exists at time t when
end_time <= t < start_time. Generation t-1 is produced from generation t.
"""
import math
import numpy as np
import demes
from .migration import migration_weights, pulse_weights


class Demography:
    def __init__(self, graph):
        if not isinstance(graph, demes.Graph):
            graph = demes.load(graph)
        if graph.time_units != "generations":
            graph = graph.in_generations()
        self.graph = graph
        self._demes = list(graph.demes)
        self.names = [d.name for d in self._demes]
        self.index = {n: i for i, n in enumerate(self.names)}

        finite = [0.0]
        for d in self._demes:
            finite.append(d.end_time)
            if math.isfinite(d.start_time):
                finite.append(d.start_time)
        for m in graph.migrations:
            finite.append(m.end_time)
            if math.isfinite(m.start_time):
                finite.append(m.start_time)
        finite += [p.time for p in graph.pulses]
        self.min_start_time = int(math.ceil(max(finite)))  # oldest event

    @classmethod
    def from_file(cls, path):
        return cls(demes.load(path))

    # existence and sizes
    def alive(self, d, t):
        dm = self._demes[d]
        return dm.start_time > t >= dm.end_time

    def alive_demes(self, t):
        return [i for i in range(len(self._demes)) if self.alive(i, t)]

    def size(self, d, t):
        """Integer size of deme index d at time t (constant/exponential/linear)."""
        for e in self._demes[d].epochs:
            if e.start_time > t >= e.end_time:
                if e.size_function == "constant" or e.start_size == e.end_size:
                    n = e.start_size
                else:
                    f = (e.start_time - t) / (e.start_time - e.end_time)
                    if e.size_function == "exponential":
                        n = e.start_size * (e.end_size / e.start_size) ** f
                    else:
                        n = e.start_size + (e.end_size - e.start_size) * f
                return max(1, int(round(n)))
        raise ValueError(f"deme {self.names[d]} does not exist at time {t}")

    def timeline(self, start_time=None):
        """Sizes of every deme at every generation, oldest first.

        Returns (times, sizes): times has length T+1 (T..0 generations ago),
        sizes has shape (T+1, n_demes) with 0 where a deme does not exist.
        """
        T = self.min_start_time if start_time is None else int(start_time)
        if T < self.min_start_time:
            raise ValueError(f"start_time must be >= {self.min_start_time}")
        times = np.arange(T, -1, -1)
        sizes = np.zeros((T + 1, len(self.names)), dtype=np.int64)
        for i, t in enumerate(times):
            for d in self.alive_demes(int(t)):
                sizes[i, d] = self.size(d, int(t))
        return times, sizes

    # ancestry / migration
    def parent_weights(self, d, tn):
        """{parent_deme_index: weight} for deme d at time tn (weights sum to 1).

        First generation of a deme: its ancestors with their proportions
        (split or admixture). Otherwise: itself minus continuous migration inflow.
        """
        t = tn + 1
        dm = self._demes[d]
        if not self.alive(d, t):
            return {self.index[a]: p for a, p in zip(dm.ancestors, dm.proportions)}
        return migration_weights(self, d, t, tn, {d: 1.0})

    def pulses_at(self, tn):
        return [p for p in self.graph.pulses if int(round(p.time)) == tn]

    def pulse_weights(self, tn):
        return pulse_weights(self, tn)
