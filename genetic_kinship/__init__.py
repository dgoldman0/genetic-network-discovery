"""Single-allele pedigree inference, independent of network search."""
from tempfile import TemporaryDirectory

__version__ = "0.2.6"


def fit_trio(data, models=None):
    """Return score rows and marker selection for three people.

    By default both arms are assumed to be parent–child pairs. Supply named
    histories with a parents() method to compare a different set of trios.
    """
    from .markers import trio_scores
    from .model import engine
    if models is None:
        from .pathmodel import paths
        models = paths(3)
    with TemporaryDirectory() as tmp:
        return trio_scores(engine(tmp), data, models)


def fit_unordered_trio(data, people):
    """Score all possible centres on common joint maps using Discovery's families.

    Supply three distinct identifiers in observation column order. The network
    extra provides the menu. This array interface applies no panel constraints.
    """
    from .unordered import score
    return score(data, people)


def fit_path(data, start=0):
    """Return the three review tables for a parent–child path and target trio."""
    from .diagnostic import path_tables
    with TemporaryDirectory() as tmp:
        return path_tables(tmp, data, start)


def compare_copies(data, windows, *, parent_child=False, split_bp=None):
    """Review local sharing on unspaced observations for two to four people.

    Each window is (chromosome, start_cm, end_cm), half open. With four
    columns, parent_child assumes the first person is the second's parent.
    The array API checks observations only. Use the CLI for panel constraints.
    """
    from .copies import compare
    return compare(data, windows, parent_child=parent_child, split_bp=split_bp)


def review_breakpoints(data, window):
    """Review partner changes for column one across a supplied (chrom, start_cm, end_cm)."""
    from .breakpoints import compare
    return compare(data, window)


def review_carriers(data, core):
    """Review surviving subsets outside a supplied (chrom, start_cm, end_cm) shared core."""
    from .carriers import compare
    return compare(data, core)
