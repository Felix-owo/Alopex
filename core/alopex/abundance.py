"""Review the DD-MET5 abundance threshold without changing the cell whitelist."""
from __future__ import annotations

import math
import sys
from collections import Counter
from collections.abc import Sequence

_LOADED_MODULE_CODE = sys._getframe().f_code


def review_threshold(rows: Sequence[tuple[str, int]]) -> dict:
    """Fit two Gaussians on log10(1 + count), weighting identical observed counts."""
    weights = Counter(count for _, count in rows)
    counts = sorted(weights)
    review = {"method": "two_component_log_count_99percent", "status": "unresolved"}
    if len(rows) < 20 or len(counts) < 2:
        return {**review, "reason": "insufficient_abundance_variation"}
    values = [math.log10(1 + count) for count in counts]
    # rows are descending by abundance in the primary caller.
    def quantile(fraction):
        index = (len(rows) - 1) * fraction
        low = math.floor(index)
        parts = [math.log10(1 + rows[-1 - i][1]) for i in (low, math.ceil(index))]
        return parts[0] + (index - low) * (parts[1] - parts[0])

    best = None
    for low, high in ((.03, .80), (.10, .90), (.25, .75)):
        means = [quantile(low), quantile(high)]
        sds = [.16, .16]
        priors = [.5, .5]
        last = -math.inf
        for step in range(200):
            masses = [[], []]
            probs = []
            likelihood = 0.
            offsets = [math.log(p / sd) for p, sd in zip(priors, sds)]
            for x, count in zip(values, counts):
                a, b = [off - .5 * ((x - mu) / sd) ** 2 for off, mu, sd in zip(offsets, means, sds)]
                norm = max(a, b) + math.log1p(math.exp(-abs(a - b)))
                likelihood += weights[count] * norm
                probs.append(math.exp(b - norm))
                for mass, score in zip(masses, (a, b)):
                    mass.append(weights[count] * math.exp(score - norm))
            sizes = [sum(mass) for mass in masses]
            if min(sizes) < 3:
                break
            if abs(likelihood - last) < 1e-8 or step == 199:
                if best is None or likelihood > best[0]:
                    best = likelihood, means, sds, sizes, probs
                break
            last = likelihood
            means = [sum(z * x for z, x in zip(mass, values)) / size for mass, size in zip(masses, sizes)]
            sds = [max(.045, math.sqrt(sum(z * (x - mu) ** 2 for z, x in zip(mass, values)) / size))
                   for mass, size, mu in zip(masses, sizes, means)]
            priors = [size / len(rows) for size in sizes]
    if best is None:
        return {**review, "reason": "insufficient_component_support"}
    _, means, sds, sizes, probs = best
    low, high = sorted((0, 1), key=means.__getitem__)
    if means[high] - means[low] < .35 or min(sizes) < 10:
        return {**review, "reason": "insufficient_component_separation_or_support"}
    midpoint = sum(means) / 2
    threshold = next((n for n, x, p in zip(counts, values, probs)
                      if x > midpoint and (p if high == 1 else 1 - p) >= .99), None)
    if threshold is None:
        return {**review, "reason": "no_high_confidence_component"}
    return {**review, "status": "available", "threshold": threshold,
            "log_means": [means[low], means[high]], "log_sd": [sds[low], sds[high]],
            "proportions": [sizes[i] / len(rows) for i in (low, high)]}
