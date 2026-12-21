"""Summaries of conditional model comparisons. No automatic promotions or pedigree calls."""
from collections import defaultdict


def review(rows, configurations):
    """Keep DNA fits separate from role and date evidence, including contradictions."""
    possible = {m["model"]:m for m in configurations if int(m["feasible"])}
    groups = defaultdict(dict)
    for row in rows:
        groups[row["markers"],row["view"]][row["model"]] = row
    models = {m["model"]:m for m in configurations}
    def top(block, choices):
        values = {k:float(r["log_ratio"]) for k,r in block.items()
                  if k in choices and r["log_ratio"]!="NA"}
        if not values:
            return set()
        high = max(values.values())
        return {k for k,v in values.items() if high-v<=.00001}
    def degrees(keys):
        return sorted({int(models[k]["degree_ac"]) for k in keys})
    def names(keys):
        return ",".join(map(str,sorted(keys))) or "none"
    all_top = top(groups["all","joint"],models)
    tv_top = top(groups["tv","joint"],models)
    common = all_top & tv_top
    for view in ("direct","arms","joint"):
        allblock,tvblock = (groups[mode,view] for mode in ("all","tv"))
        best,rep = top(allblock,models),top(tvblock,models)
        allowed,allowed_tv = top(allblock,possible),top(tvblock,possible)
        if not possible:
            status = "incompatible_constraints"
        elif not best or not rep:
            status = "insufficient_data"
        elif not best & rep:
            status = "marker_disagreement"
        elif not possible.keys() & best & rep:
            status = "constraint_disagreement"
        elif len(degrees(best | rep))>1:
            status = "ambiguous_degree"
        elif len(best | rep)>1:
            status = "ambiguous_history"
        else:
            status = "consistent_rank_only"
        yield dict(view=view,possible_degrees=names(degrees(possible)),
                   top_all=names(best),top_tv=names(rep),top_if_constrained=names(allowed),
                   tv_if_constrained=names(allowed_tv),status=status,
                   joint_agreement=names(common),decision="review_only")
