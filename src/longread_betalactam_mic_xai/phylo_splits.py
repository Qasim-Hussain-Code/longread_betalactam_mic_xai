"""Cross-validation splits, both the honest kind and the inflated kind.

Random CV on bacterial genomes leaks: near-clonal isolates land in train and
test at once, so the model is partly scored on genomes it has already seen.
Blocking by lineage removes that. Both are reported side by side, and the gap
between them is the leakage estimate.
"""
import numpy as np
from sklearn.model_selection import GroupKFold, StratifiedKFold


def random_folds(y, n_splits=5, seed=0):
    """Stratified random CV: the optimistic number, kept only for comparison."""
    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    return list(skf.split(np.zeros(len(y)), y))


def blocked_folds(y, groups, n_splits=5):
    """GroupKFold on lineage, so no lineage is ever split across the boundary."""
    groups = np.asarray(groups)
    n_groups = len(set(groups))
    if n_groups < n_splits:
        n_splits = max(2, n_groups)
    gkf = GroupKFold(n_splits=n_splits)
    return list(gkf.split(np.zeros(len(y)), y, groups=groups))


def usable_folds(folds, y, min_per_class=1):
    """Drops folds whose test side has only one class, which makes AUROC undefined."""
    y = np.asarray(y)
    out = []
    for tr, te in folds:
        if len(set(y[te])) < 2:
            continue
        if min(np.bincount(y[te].astype(int), minlength=2)) < min_per_class:
            continue
        if len(set(y[tr])) < 2:
            continue
        out.append((tr, te))
    return out


def singleton_fraction(groups):
    """How much lineage blocking can actually bite.

    If almost every isolate is its own lineage, blocked CV degenerates into
    random CV and the comparison means nothing, so this gets reported.
    """
    groups = list(groups)
    counts = {}
    for g in groups:
        counts[g] = counts.get(g, 0) + 1
    singles = sum(1 for g in groups if counts[g] == 1)
    return singles / len(groups) if groups else float("nan")


def permute_within(y, groups=None, rng=None):
    """Shuffles labels for the negative control.

    Shuffling inside lineage blocks keeps the group structure intact, so the
    control answers 'can the model do better than lineage alone?' rather than
    the easier 'can it beat nothing at all?'.
    """
    rng = rng or np.random.default_rng()
    y = np.asarray(y)
    if groups is None:
        return rng.permutation(y)
    groups = np.asarray(groups)
    out = y.copy()
    for g in set(groups):
        idx = np.where(groups == g)[0]
        out[idx] = rng.permutation(y[idx])
    return out
