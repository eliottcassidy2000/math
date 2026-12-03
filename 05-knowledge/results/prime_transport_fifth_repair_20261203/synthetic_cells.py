"""Four-block synthetic colors on actual eligible primes. Run with Python-FLINT."""

from bisect import bisect_left
from collections import Counter, defaultdict
from flint import arb, arb_mat, ctx
from fractions import Fraction

from abc_crossings import class_key, check, primes_through, word_prefix


def moment_direction(groups, logs):
    rows = [
        [arb(len(group)) for group in groups],
        [sum(logs[p] for p in group) for group in groups],
        [sum(logs[p] / p for p in group) for group in groups],
    ]
    cofactors = [
        (-1)**i * arb_mat([row[:i] + row[i+1:] for row in rows]).det()
        for i in range(4)
    ]
    largest = max(range(4), key=lambda i: float(abs(cofactors[i])))
    scale = abs(cofactors[largest])
    check(all(scale > abs(v) for i, v in enumerate(cofactors) if i != largest),
          "unique largest nonzero minor")
    if cofactors[0] < 0:
        cofactors = [-v for v in cofactors]
    direction = [v / scale for v in cofactors]
    direction[largest] = arb(1 if cofactors[largest] > 0 else -1)
    for row in rows:
        residual = sum(v * w for v, w in zip(direction, row))
        check(residual.contains(0) and abs(residual) < arb("1e-45"), "moment enclosure")
    return direction


def round_count(ball):
    whole = ball.floor().unique_fmpz()
    check(whole is not None, "Arb enclosure straddles a rounding boundary")
    return int(whole)


def cell(j, primes, word, prior_count, cumulative_delta_log, memory):
    a, b = j**5, (j+1)**5
    locations = primes[prior_count:bisect_left(primes, b)]
    keys = {p: class_key(p, memory, word) for p in locations}
    leaves = defaultdict(list)
    for p in locations:
        leaves[keys[p]].append(p)
    leaf = max(leaves.values(), key=len)
    length = len(leaf) // 4
    groups = [leaf[i*length:(i+1)*length] for i in range(4)]
    active = {p for group in groups for p in group}
    outside = [p for p in locations if p not in active]
    logs = {p: arb(p).log() for p in active}
    direction = moment_direction(groups, logs)

    # Exact incoming phase from rounding floor(1/2 + cumulative target).
    start = Fraction(1, 2) + Fraction(prior_count, 5)
    partial = arb(start.numerator) / start.denominator
    count = int(start)
    baseline = {}
    modified = {}
    for i, p in enumerate(outside + sorted(active), 1):
        base_count = int(start + Fraction(i, 5))
        baseline[p] = base_count - int(start + Fraction(i-1, 5))
        if i <= len(outside):
            partial += arb(1) / 5
        else:
            group_index = (i-len(outside)-1) // length
            partial += (1 + direction[group_index]) / 5
        new_count = round_count(partial)
        modified[p] = new_count - count
        count = new_count
        check(modified[p] in (0, 1), "binary colors")
    check(all(modified[p] == baseline[p] for p in outside), "outside agreement")
    check(Counter(keys[p] for p in locations if baseline[p]) ==
          Counter(keys[p] for p in locations if modified[p]), "all endpoint histograms")

    delta = {p: 5 * (modified[p] - baseline[p]) for p in active}
    delta_log = sum(delta[p] * logs[p] for p in active)
    delta_inverse = sum(delta[p] * logs[p] / p for p in active)
    check(abs(delta_log) < 10 * (arb(b) / a).log(), "rounded log-moment variation")
    check(abs(delta_inverse) < 10 * (arb(a).log()/a - arb(b).log()/b),
          "rounded reciprocal-log moment variation")
    raw = cumulative_delta_log * (arb(1)/a - arb(1)/b) + delta_inverse - delta_log/b
    delta_b = raw / (2*(1/arb(a).sqrt() - 1/arb(b).sqrt()))

    baseline_d = 5*int(start) - prior_count
    modified_d = baseline_d
    max_base = abs(baseline_d)
    max_excursion = abs(modified_d)
    previous = a
    area = 0
    for p in locations:
        area += abs(modified_d) * (p-previous)
        baseline_d += 5*baseline[p] - 1
        modified_d += 5*modified[p] - 1
        max_base = max(max_base, abs(baseline_d))
        max_excursion = max(max_excursion, abs(modified_d))
        previous = p
    area += abs(modified_d) * (b-previous)
    check(max_base <= 12 and modified_d == baseline_d, "bounded baseline and endpoint")
    check(max_excursion > max_base, "interior excursion")
    print(j, len(locations), len(leaf), length, max_base, max_excursion, area,
          f"{float(delta_log):.7f}", f"{float(delta_b):.7f}")
    return prior_count + len(locations), cumulative_delta_log + delta_log


if __name__ == "__main__":
    ctx.prec = 260
    memory = 5
    primes = primes_through(17**5)
    word = word_prefix(17**5 + memory)
    prior_count = bisect_left(primes, 12**5)
    cumulative_delta_log = arb(0)
    print("j eligible leaf group max_baseline max_modified integral_abs_D log_shift delta_B")
    for j in range(12, 17):
        prior_count, cumulative_delta_log = cell(
            j, primes, word, prior_count, cumulative_delta_log, memory)
