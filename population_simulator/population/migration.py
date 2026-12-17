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
