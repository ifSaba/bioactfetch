"""The two statistics the analysis needs, without a SciPy dependency.

Author: Saba Iftkhar. Created 2026-12-11.

fisher_exact_greater: the one-sided Fisher exact test for a 2x2 table, used to
ask whether a fragment occurs in more actives than chance would give. The
one-sided form is the right one for enrichment: a fragment that is rarer in the
actives is not of interest here, and a two-sided p-value would halve the
sensitivity for the question actually being asked.

benjamini_hochberg: false discovery rate correction. Thousands of fragments are
tested at once, so uncorrected p-values would produce a list of "enriched"
fragments the size of the test count times alpha. FDR rather than Bonferroni
because the fragments are not independent (a fragment and its substructure
co-occur), and Bonferroni on correlated tests throws away real signal.
"""

from __future__ import annotations

from math import exp, lgamma


def _log_choose(n: int, k: int) -> float:
    """log of n choose k, through lgamma so that large counts do not overflow."""
    if k < 0 or k > n:
        return float("-inf")
    return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1)


def fisher_exact_greater(a: int, b: int, c: int, d: int) -> float:
    """One-sided p-value for the table [[a, b], [c, d]].

    a: actives with the feature      b: actives without it
    c: inactives with the feature    d: inactives without it

    Returns P(X >= a) under the hypergeometric distribution with the margins
    held fixed, so a small value means the feature is over-represented in the
    actives.
    """
    if min(a, b, c, d) < 0:
        raise ValueError("counts cannot be negative")
    n = a + b + c + d
    if n == 0:
        return 1.0
    row1, col1 = a + b, a + c
    total = 0.0
    log_denom = _log_choose(n, col1)
    # sum the hypergeometric tail from the observed count up to the largest
    # value the margins allow
    for x in range(a, min(row1, col1) + 1):
        total += exp(_log_choose(row1, x) + _log_choose(n - row1, col1 - x) - log_denom)
    return min(1.0, total)


def benjamini_hochberg(pvalues: list[float]) -> list[float]:
    """Return BH-adjusted p-values (q-values) in the order the inputs came in."""
    m = len(pvalues)
    if m == 0:
        return []
    order = sorted(range(m), key=lambda i: pvalues[i])
    adjusted = [0.0] * m
    running = 1.0
    # walk from the largest p-value down, keeping the running minimum, which is
    # what makes the adjusted values monotone
    for rank, idx in enumerate(reversed(order), start=1):
        value = pvalues[idx] * m / (m - rank + 1)
        running = min(running, value)
        adjusted[idx] = min(1.0, running)
    return adjusted
