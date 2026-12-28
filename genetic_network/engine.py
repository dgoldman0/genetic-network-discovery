"""Search supported paths and select a bounded set of unanswered measurements."""
from collections import defaultdict, deque
from dataclasses import dataclass
from itertools import chain

from .model import Entry, Panel, Proposal, Span, require
from .observations import pair_key

DEFAULT_PEER_THRESHOLD = 5


@dataclass(frozen=True)
class Route:
    entry: Entry | None
    people: tuple
    span: Span | None
    references: tuple = ()

    @property
    def last(self):
        return self.people[-1]


@dataclass(frozen=True)
class Choice:
    proposal: Proposal
    route: Route
    overlap: Span | None
    own_start: bool


def routes(panel: Panel, decisions, person=None, root=None, *, all_entries=False):
    """Visit each reachable (start, person, surviving interval) once."""
    require(sum((person is not None, root is not None, all_entries)) <= 1,
            "Choose one kind of starting person")
    todo = deque()
    if person is None and not all_entries:
        origins = panel.roots if root is None else {root}
        require(origins and origins <= panel.people.keys() and not origins & panel.reserved,
                "Unknown, missing or reserved origin")
        todo.extend(Route(None, (who,), None) for who in sorted(origins))
    else:
        require(all_entries or person in panel.modern, "Unknown public participant")
        for e in panel.entries:
            if ((all_entries or person in (e.a, e.b))
                    and e.origin not in panel.reserved and e.span.length >= panel.minimum):
                todo.append(Route(e, (e.origin,), e.span))
    edges = defaultdict(list)
    extra = (segment for d in decisions.values() for segment in d.links)
    for link in chain(panel.links, extra):
        if {link.a, link.b} & panel.reserved:
            continue
        for a, b in ((link.a, link.b), (link.b, link.a)):
            if panel.years[b] <= panel.years[a]:
                edges[a].append((b, link.span, link.ref))
    for neighbors in edges.values():
        neighbors.sort()
    seen = set()
    while todo:
        r = todo.popleft()
        key = (r.entry, r.last, r.span)
        if key in seen:
            continue
        seen.add(key)
        yield r
        for target, span, ref in edges[r.last]:
            if target in r.people:
                continue
            common = None
            if r.span is not None:
                common = r.span.intersect(span, panel.minimum)
                if common is None:
                    continue
            todo.append(Route(r.entry, (*r.people, target), common, (*r.references, ref)))


def opportunities(panel, decisions, reachable):
    """Retain one best justification per task. Keep alternate paths in the route list."""
    by_origin = defaultdict(list)
    for p in panel.candidates.values():
        if p.request not in decisions and not {p.origin, p.target} & panel.reserved:
            by_origin[p.origin].append(p)
    selected = {}
    for path in reachable:
        for p in by_origin[path.last]:
            if p.target in path.people:
                continue
            common, own = None, False
            if path.entry is not None:
                common = path.span.intersect(p.span, panel.minimum)
                if common is None:
                    continue
                own = path.entry.seed in p.seeds
            choice = Choice(p, path, common, own)
            current = selected.get(p.request)
            if current is None or placement_key(choice) < placement_key(current):
                selected[p.request] = choice
    return selected


def placement_key(c):
    return (not c.own_start, -c.overlap.length if c.overlap else 0,
            len(c.route.people), c.route.people, c.route.entry.seed if c.route.entry else "",
            c.proposal.request)


def next_targets(panel, decisions, reachable):
    reached = {r.last for r in reachable}
    result = defaultdict(set)
    for p in panel.candidates.values():
        if (p.request not in decisions and p.target not in reached
                and not {p.origin, p.target} & panel.reserved):
            result[p.origin].add(p.target)
    return result


def schedule(choices, reachable, pending, limit, directed, onward, *,
             whole_pairs=False, peer_threshold=DEFAULT_PEER_THRESHOLD):
    """Outstanding work occupies slots. Rerunning an unchanged request is idempotent."""
    require(type(limit) is int and limit > 0, "A batch needs a positive integer number of slots")
    require(type(peer_threshold) is int and peer_threshold >= 0, "A peer threshold must be a nonnegative integer")

    def group(c):
        return pair_key(c.proposal) if whole_pairs else c.proposal.request

    active = {}
    for key in pending:
        if key in choices:
            active.setdefault(group(choices[key]), choices[key])
    used = list(active.values())
    todo = defaultdict(list)
    for c in choices.values():
        if group(c) not in active:
            todo[group(c)].append(c)
    reached = {r.last for r in reachable}
    origins = {x.proposal.origin for x in used}
    targets = {x.proposal.target for x in used}

    def rank(item):
        p = item.proposal
        diversity = (p.target in targets, p.origin in origins)
        # Peer count describes assessability. No numerical scores cross assay protocols.
        coverage = 1 if p.peers is None else (0 if p.peers >= peer_threshold else 2)
        tie = (p.origin, p.target, p.span, p.request)
        if directed:
            return (not item.own_start, -item.overlap.length, diversity, coverage,
                    len(item.route.people), tie)
        return (p.target in reached, diversity, coverage, -len(onward[p.target]),
                len(item.route.people), tie)

    while todo and len(used) < limit:
        c = min(chain.from_iterable(todo.values()), key=rank)
        todo.pop(group(c))
        used.append(c)
        origins.add(c.proposal.origin)
        targets.add(c.proposal.target)
    return used[:limit]
