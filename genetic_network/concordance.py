"""Read-only dual-carrier same-locus concordance and matched-reassignment calibration.

Evaluates closed triangles on a portable `schema: 1` panel (plus optional
read-only SQLite `--state` snapshot): the same modern seed matches two distinct
non-reserved historical people directly, and those two historical people share
a measured segment overlapping the seed interval by at least `minimum`.
"""
from collections import defaultdict
from decimal import Decimal
from itertools import chain
from random import Random
from statistics import mean

from .continuity import MINIMA
from .journal import snapshot
from .model import number, require
from .workflow import SPAN, coords

TRIO = ("seed a b origin_a origin_b " + " ".join(SPAN)
        + " overlap_cm link_cm locus_bin ref").split()
TRIO_WITH_BLOCKS = TRIO + "block_a block_a_size block_b block_b_size both_movable".split()
LOCUS = ("locus_bin chrom bin_start_cm bin_end_cm trios seeds historical_pairs "
         "participants max_overlap_cm earliest_start_bp latest_end_bp "
         "historical_people modern_participants").split()
PARTICIPANT = "participant direct_entries concordant_trios concordant_loci longest_overlap_cm".split()
SENSITIVITY = (
    "minimum_cm movable_only excluded "
    "obs_trios null_trios_mean null_trios_p025 null_trios_p975 null_trios_max trios_ge trios_upper_tail "
    "obs_loci null_loci_mean null_loci_p025 null_loci_p975 null_loci_max loci_ge loci_upper_tail "
    "obs_participants null_participants_mean null_participants_p025 null_participants_p975 "
    "null_participants_max participants_ge participants_upper_tail draws seed"
).split()
BLOCK = "block person".split()


def _parse_excluded(panel, exclude):
    excluded = set()
    for who in exclude:
        require(isinstance(who, str) and who in panel.people, f"Unknown historical person in exclude: {who!r}")
        excluded.add(who)
    return excluded


def _parse_bin_cm(bin_cm):
    val = number(bin_cm)
    require(val > 0, "bin_cm must be strictly positive")
    return val


def _locus_bin(span, bin_cm):
    idx = int(span.start_cm // bin_cm)
    start = idx * bin_cm
    return (span.chrom, idx), f"chr{span.chrom}:{start}", start, start + bin_cm


def _active_graph(panel, decisions, min_cm, excluded):
    """Collect active non-reserved entries and undirected measured historical links."""
    entries = [
        e for e in panel.entries
        if e.origin not in panel.reserved and e.origin not in excluded and e.span.length >= min_cm
    ]
    pair_spans = defaultdict(list)
    seen_links = set()
    extra = (seg for d in decisions.values() for seg in d.links)
    for link in chain(panel.links, extra):
        if ({link.a, link.b} & panel.reserved) or ({link.a, link.b} & excluded):
            continue
        pair = (link.a, link.b) if link.a < link.b else (link.b, link.a)
        key = (pair[0], pair[1], link.span)
        if key in seen_links:
            continue
        seen_links.add(key)
        pair_spans[pair].append((link.span, link.ref))
    for spans in pair_spans.values():
        spans.sort(key=lambda item: (-item[0].length, item[0], item[1]))
    return entries, pair_spans


def _enumerate_trios(entries, pair_spans, min_cm, bin_cm, block_meta=None):
    """Return sorted concordant witness rows, unique quartet count, locus rows, and participant rows."""
    by_seed = defaultdict(list)
    direct_counts = defaultdict(int)
    for e in entries:
        by_seed[e.seed].append(e)
        direct_counts[e.a] += 1
        direct_counts[e.b] += 1

    trio_rows = []
    unique_quartets = set()
    locus_acc = {}
    part_trios = defaultdict(set)
    part_loci = defaultdict(set)
    part_longest = defaultdict(lambda: Decimal(0))

    multi_seeds = 0
    for seed, elist in sorted(by_seed.items()):
        by_origin = {e.origin: e for e in elist}
        if len(by_origin) < 2:
            continue
        multi_seeds += 1
        ordered = [by_origin[o] for o in sorted(by_origin)]
        for i in range(len(ordered)):
            e1 = ordered[i]
            for j in range(i + 1, len(ordered)):
                e2 = ordered[j]
                pair = (e1.origin, e2.origin)
                lks = pair_spans.get(pair)
                if not lks:
                    continue
                s12 = e1.span.intersect(e2.span, min_cm)
                if s12 is None:
                    continue
                best_ov = None
                for lsp, ref in lks:
                    ov = s12.intersect(lsp, min_cm)
                    if ov is None:
                        continue
                    if best_ov is None or (ov.length, -ov.start_bp) > (best_ov.length, -best_ov.start_bp):
                        best_ov = ov
                    b_key, b_label, b_start, b_end = _locus_bin(ov, bin_cm)
                    row = dict(
                        seed=seed,
                        a=e1.a,
                        b=e1.b,
                        origin_a=e1.origin,
                        origin_b=e2.origin,
                        **coords(ov),
                        overlap_cm=str(ov.length),
                        link_cm=str(lsp.length),
                        locus_bin=b_label,
                        ref=ref,
                    )
                    if block_meta is not None:
                        ba, sza = block_meta[e1.origin]
                        bb, szb = block_meta[e2.origin]
                        row.update(
                            block_a=ba,
                            block_a_size=sza,
                            block_b=bb,
                            block_b_size=szb,
                            both_movable=int(sza >= 2 and szb >= 2),
                        )
                    trio_rows.append(row)
                if best_ov is not None:
                    q_key = (seed, e1.origin, e2.origin)
                    unique_quartets.add(q_key)
                    b_key, b_label, b_start, b_end = _locus_bin(best_ov, bin_cm)
                    acc = locus_acc.get(b_key)
                    if acc is None:
                        acc = dict(
                            locus_bin=b_label,
                            chrom=best_ov.chrom,
                            bin_start_cm=str(b_start),
                            bin_end_cm=str(b_end),
                            quartets=set(),
                            seeds=set(),
                            pairs=set(),
                            participants=set(),
                            historical=set(),
                            max_overlap=best_ov.length,
                            min_bp=best_ov.start_bp,
                            max_bp=best_ov.end_bp,
                        )
                        locus_acc[b_key] = acc
                    acc["quartets"].add(q_key)
                    acc["seeds"].add(seed)
                    acc["pairs"].add(f"{e1.origin}|{e2.origin}")
                    acc["participants"].update((e1.a, e1.b))
                    acc["historical"].update((e1.origin, e2.origin))
                    if best_ov.length > acc["max_overlap"]:
                        acc["max_overlap"] = best_ov.length
                    if best_ov.start_bp < acc["min_bp"]:
                        acc["min_bp"] = best_ov.start_bp
                    if best_ov.end_bp > acc["max_bp"]:
                        acc["max_bp"] = best_ov.end_bp
                    for p in (e1.a, e1.b):
                        part_trios[p].add(q_key)
                        part_loci[p].add(b_key)
                        if best_ov.length > part_longest[p]:
                            part_longest[p] = best_ov.length

    trio_rows.sort(
        key=lambda r: (
            int(r["chrom"]),
            int(r["start_bp"]),
            int(r["end_bp"]),
            r["seed"],
            r["origin_a"],
            r["origin_b"],
            r["ref"],
        )
    )
    locus_rows = []
    for _, acc in sorted(locus_acc.items()):
        locus_rows.append(
            dict(
                locus_bin=acc["locus_bin"],
                chrom=acc["chrom"],
                bin_start_cm=acc["bin_start_cm"],
                bin_end_cm=acc["bin_end_cm"],
                trios=len(acc["quartets"]),
                seeds=len(acc["seeds"]),
                historical_pairs=len(acc["pairs"]),
                participants=len(acc["participants"]),
                max_overlap_cm=str(acc["max_overlap"]),
                earliest_start_bp=acc["min_bp"],
                latest_end_bp=acc["max_bp"],
                historical_people=",".join(sorted(acc["historical"])),
                modern_participants=",".join(sorted(acc["participants"])),
            )
        )
    return trio_rows, len(unique_quartets), locus_rows, multi_seeds, direct_counts, part_trios, part_loci, part_longest


def concordance(panel, *, state=None, minimum=None, exclude=(), bin_cm=10):
    """Enumerate direct dual-carrier same-locus concordant quartets without modifying state."""
    min_cm = panel.minimum if minimum is None else number(minimum)
    require(min_cm >= panel.minimum, "Use an overlap length at or above the panel minimum")
    b_cm = _parse_bin_cm(bin_cm)
    excluded = _parse_excluded(panel, exclude)

    pending, decisions = snapshot(state, panel)
    entries, pair_spans = _active_graph(panel, decisions, min_cm, excluded)
    (
        trio_rows,
        n_trios,
        locus_rows,
        multi_seeds,
        direct_counts,
        part_trios,
        part_loci,
        part_longest,
    ) = _enumerate_trios(entries, pair_spans, min_cm, b_cm)

    participants = [
        dict(
            participant=p,
            direct_entries=direct_counts[p],
            concordant_trios=len(part_trios[p]),
            concordant_loci=len(part_loci[p]),
            longest_overlap_cm=str(part_longest[p]),
        )
        for p in sorted(panel.modern)
    ]
    summary = dict(
        panel=panel.name,
        release=panel.digest,
        mode="concordance",
        minimum_cm=str(min_cm),
        bin_cm=str(b_cm),
        registered=len(panel.modern),
        active_entries=len(entries),
        multi_origin_seeds=multi_seeds,
        trios=n_trios,
        loci=len(locus_rows),
        participants=sum(1 for p in part_trios if part_trios[p]),
        excluded=",".join(sorted(excluded)) if excluded else "none",
        completed=len(decisions),
        open_requests=len(pending),
    )
    return {
        "summary": ([summary], None),
        "trios": (trio_rows, TRIO),
        "loci": (locus_rows, LOCUS),
        "participants": (participants, PARTICIPANT),
    }


def _validate_blocks(panel, blocks, excluded):
    members = [who for group in blocks for who in group]
    require(
        blocks and all(blocks) and len(members) == len(set(members))
        and set(members) <= panel.people.keys() - panel.reserved,
        "Repeated, missing or ineligible block member",
    )
    sub_blocks = [sorted(p for p in g if p not in excluded) for g in blocks]
    sub_blocks = [g for g in sub_blocks if g]
    require(sub_blocks, "No eligible block members remain after exclusions")
    width = len(str(len(sub_blocks)))
    block_meta = {}
    for i, g in enumerate(sub_blocks, 1):
        label = str(i).zfill(width)
        sz = len(g)
        for p in g:
            block_meta[p] = (label, sz)
    return sub_blocks, block_meta


def _summarize_null(obs, samples, draws):
    arr = sorted(samples)
    ge = sum(1 for x in arr if x >= obs)
    return (
        obs,
        f"{mean(arr):.4f}",
        arr[(draws - 1) // 40],
        arr[(39 * draws - 1) // 40],
        arr[-1],
        ge,
        f"{(1 + ge) / (1 + draws):.4f}",
    )


def calibrate_concordance(
    panel,
    blocks,
    *,
    state=None,
    minima=MINIMA,
    draws=9999,
    seed=1348,
    movable_only=False,
    exclude=(),
    any_chrom_control=False,
    bin_cm=10,
):
    """Test dual-carrier same-locus concordance against matched-block origin reassignments."""
    require(type(draws) is int and draws > 0 and type(seed) is int, "Invalid permutation settings")
    require(type(movable_only) is bool and type(any_chrom_control) is bool, "Invalid boolean option")
    levels = sorted(set(map(number, minima)))
    require(levels and levels[0] >= panel.minimum, "Use overlap lengths at or above the panel minimum")
    b_cm = _parse_bin_cm(bin_cm)
    excluded = _parse_excluded(panel, exclude)
    sub_blocks, block_meta = _validate_blocks(panel, blocks, excluded)

    pending, decisions = snapshot(state, panel)
    all_entries, pair_spans = _active_graph(panel, decisions, panel.minimum, excluded)
    require(all_entries, "No active non-excluded entries to calibrate")
    require({e.origin for e in all_entries} <= set(block_meta), "Cover all active entry origins")

    if movable_only:
        entries = [e for e in all_entries if block_meta[e.origin][1] >= 2]
    else:
        entries = all_entries

    base_min = levels[0]
    (
        trio_rows,
        n_trios,
        locus_rows,
        multi_seeds,
        direct_counts,
        part_trios,
        part_loci,
        part_longest,
    ) = _enumerate_trios(entries, pair_spans, base_min, b_cm, block_meta=block_meta)

    # Precompute per-entry-pair outcomes across all possible reassigned historical pairs
    # within block(o1) x block(o2) so 9,999 draws stay fast and exact in pure stdlib Python.
    bit = {p: 1 << i for i, p in enumerate(sorted(panel.modern))}
    block_members = {p: sub_blocks[int(block_meta[p][0]) - 1] for p in block_meta}

    by_seed = defaultdict(list)
    for e in entries:
        by_seed[e.seed].append(e)

    # Build list of candidate (o1, o2, p_mask, any_bin, s12_base) tuples from multi-origin seeds.
    candidates = []
    for _, elist in sorted(by_seed.items()):
        by_origin = {e.origin: e for e in elist}
        if len(by_origin) < 2:
            continue
        ordered = [by_origin[o] for o in sorted(by_origin)]
        for i in range(len(ordered)):
            e1 = ordered[i]
            for j in range(i + 1, len(ordered)):
                e2 = ordered[j]
                p_mask = bit[e1.a] | bit[e1.b]
                any_bin = _locus_bin(e1.span, b_cm)[0]
                s12_base = e1.span.intersect(e2.span, base_min)
                candidates.append((e1.origin, e2.origin, p_mask, any_bin, s12_base))

    # Build scenario lookup tables: each scenario maps candidate -> dict[(a1, a2)] -> (bin_key, p_mask).
    # Only store pairs (a1, a2) that actually hit, keeping per-draw work minimal.
    scenario_specs = []
    if any_chrom_control:
        scenario_specs.append(("any_chrom", None))
    for m in levels:
        scenario_specs.append((str(m), m))

    precomp = {label: [] for label, _ in scenario_specs}
    for o1, o2, p_mask, any_bin, s12_base in candidates:
        g1 = block_members[o1]
        g2 = block_members[o2]
        # Candidate linked pairs reachable under block reassignment
        linked_pairs = []
        for a1 in g1:
            for a2 in g2:
                if a1 == a2:
                    continue
                pk = (a1, a2) if a1 < a2 else (a2, a1)
                lks = pair_spans.get(pk)
                if lks:
                    linked_pairs.append((a1, a2, lks))
        if not linked_pairs:
            continue
        for label, thresh in scenario_specs:
            hits = {}
            if thresh is None:
                for a1, a2, _ in linked_pairs:
                    hits[(a1, a2)] = any_bin
            elif s12_base is not None and s12_base.length >= thresh:
                for a1, a2, lks in linked_pairs:
                    best_ov = None
                    for lsp, _ in lks:
                        ov = s12_base.intersect(lsp, thresh)
                        if ov is not None and (best_ov is None or (ov.length, -ov.start_bp) > (best_ov.length, -best_ov.start_bp)):
                            best_ov = ov
                    if best_ov is not None:
                        hits[(a1, a2)] = _locus_bin(best_ov, b_cm)[0]
            if hits:
                precomp[label].append((o1, o2, p_mask, hits))

    def _score_mapping(entries_table, mapping):
        t_cnt = 0
        l_bins = set()
        p_bits = 0
        for o1, o2, p_mask, hits in entries_table:
            b_key = hits.get((mapping[o1], mapping[o2]))
            if b_key is not None:
                t_cnt += 1
                l_bins.add(b_key)
                p_bits |= p_mask
        return t_cnt, len(l_bins), p_bits.bit_count()

    identity = {p: p for g in sub_blocks for p in g}
    observed = {label: _score_mapping(precomp[label], identity) for label, _ in scenario_specs}

    rng = Random(seed)
    null_t = {label: [] for label, _ in scenario_specs}
    null_l = {label: [] for label, _ in scenario_specs}
    null_p = {label: [] for label, _ in scenario_specs}

    for _ in range(draws):
        mapping = {}
        for g in sub_blocks:
            shuffled = list(g)
            rng.shuffle(shuffled)
            for orig, assigned in zip(g, shuffled):
                mapping[orig] = assigned
        for label, _ in scenario_specs:
            t_cnt, l_cnt, p_cnt = _score_mapping(precomp[label], mapping)
            null_t[label].append(t_cnt)
            null_l[label].append(l_cnt)
            null_p[label].append(p_cnt)

    excluded_str = ",".join(sorted(excluded)) if excluded else "none"
    sensitivity = []
    for label, _ in scenario_specs:
        ot, ol, op = observed[label]
        st = _summarize_null(ot, null_t[label], draws)
        sl = _summarize_null(ol, null_l[label], draws)
        sp = _summarize_null(op, null_p[label], draws)
        sensitivity.append(
            dict(
                minimum_cm=label,
                movable_only=int(movable_only),
                excluded=excluded_str,
                obs_trios=st[0],
                null_trios_mean=st[1],
                null_trios_p025=st[2],
                null_trios_p975=st[3],
                null_trios_max=st[4],
                trios_ge=st[5],
                trios_upper_tail=st[6],
                obs_loci=sl[0],
                null_loci_mean=sl[1],
                null_loci_p025=sl[2],
                null_loci_p975=sl[3],
                null_loci_max=sl[4],
                loci_ge=sl[5],
                loci_upper_tail=sl[6],
                obs_participants=sp[0],
                null_participants_mean=sp[1],
                null_participants_p025=sp[2],
                null_participants_p975=sp[3],
                null_participants_max=sp[4],
                participants_ge=sp[5],
                participants_upper_tail=sp[6],
                draws=draws,
                seed=seed,
            )
        )

    participants = [
        dict(
            participant=p,
            direct_entries=direct_counts[p],
            concordant_trios=len(part_trios[p]),
            concordant_loci=len(part_loci[p]),
            longest_overlap_cm=str(part_longest[p]),
        )
        for p in sorted(panel.modern)
    ]
    membership = [
        dict(block=block_meta[p][0], person=p)
        for g in sub_blocks
        for p in g
    ]
    movable_entries = sum(1 for e in all_entries if block_meta[e.origin][1] >= 2)
    summary = dict(
        panel=panel.name,
        release=panel.digest,
        mode="concordance_calibrate",
        minimum_cm=str(base_min),
        bin_cm=str(b_cm),
        seed=seed,
        draws=draws,
        movable_only=int(movable_only),
        any_chrom_control=int(any_chrom_control),
        registered=len(panel.modern),
        active_entries=len(entries),
        movable_entries=movable_entries,
        multi_origin_seeds=multi_seeds,
        blocks=len(sub_blocks),
        trios=n_trios,
        loci=len(locus_rows),
        participants=sum(1 for p in part_trios if part_trios[p]),
        excluded=excluded_str,
        completed=len(decisions),
        open_requests=len(pending),
    )
    return {
        "summary": ([summary], None),
        "sensitivity": (sensitivity, SENSITIVITY),
        "trios": (trio_rows, TRIO_WITH_BLOCKS),
        "loci": (locus_rows, LOCUS),
        "participants": (participants, PARTICIPANT),
        "blocks": (membership, BLOCK),
    }
