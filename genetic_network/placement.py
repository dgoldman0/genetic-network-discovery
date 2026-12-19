"""Apply the currently supported network to all registered starts without issuing work."""
from collections import Counter

from .engine import routes
from .journal import snapshot
from .workflow import coords, SPAN

INTERVAL = "a b seed origin destination path links references".split()+SPAN
PARTICIPANT = "participant entries intervals".split()


def placements(panel, *, state=None):
    pending, decisions = snapshot(state, panel)
    entries, extensions = Counter(), Counter()
    intervals, partners = [], set()
    for route in routes(panel, decisions, all_entries=True):
        e = route.entry
        if not route.references:
            entries.update([e.a,e.b])
            continue
        extensions.update([e.a,e.b])
        partners.add(tuple(sorted((e.a,e.b))))
        intervals.append(dict(a=e.a, b=e.b, seed=e.seed, origin=e.origin, destination=route.last,
                              path=">".join(route.people), links=len(route.references),
                              references=",".join(route.references), **coords(route.span)))
    participants = [dict(participant=k, entries=entries[k], intervals=extensions[k])
                    for k in sorted(panel.modern)]
    summary = dict(panel=panel.name, release=panel.digest, mode="placements",
                   registered=len(panel.modern), with_entry=len(entries), with_extension=len(extensions),
                   modern_pairs=len(partners), intervals=len(intervals), completed=len(decisions),
                   open_requests=len(pending))
    return {"summary":([summary],None), "participants":(participants,PARTICIPANT),
            "intervals":(intervals,INTERVAL)}
