"""Pythagorean octahedral steps, seven-slot changes and the inherited billion range."""
from itertools import combinations, count
from math import comb, isqrt
from pathlib import Path


def octa(k):
    return (2 * k**3 + k) // 3


def main():
    directory = Path(__file__).resolve().parent
    source = directory.parent / "pollock_graph_cancellation_and_billion_seed_20261203" / "oct.txt"
    rows = source.read_text().splitlines()
    assert rows[2].split() == ["o", "1000000000", "5", "180", "11579"]
    hard = set(map(int, rows[3:]))
    assert len(hard) == 180
    terms = []
    for k in count(1):
        if octa(k) > max(hard):
            break
        terms.append(octa(k))
    costs = [0]
    for n in range(1, max(hard) + 1):
        costs.append(1 + min(costs[n - t] for t in terms if t <= n))
    assert {n for n, c in enumerate(costs) if c > 5} == hard
    exceptional = {}
    for k in count(1):
        hyp = octa(k + 1) - octa(k)
        if hyp > 10**9:
            break
        t = 2 * k + 1
        assert hyp == 2*k*(k+1) + 1 and 2*hyp - 1 == t*t
        if hyp in hard or hyp - 1 in hard:
            exceptional[t] = (hyp - 1 if hyp - 1 in hard else None,
                              hyp if hyp in hard else None)
    assert k-1 == 22360
    assert exceptional == {11: (60, 61), 19: (None, 181), 23: (None, 265),
                           47: (1104, None), 85: (3612, None), 97: (4704, None)}
    for e in (24, 25, 144, 145, 176, 177, 180, 181, 210, 211, 220, 221):
        t = (1 + isqrt(1 + 8*e)) // 2
        assert comb(t, 2) <= e < comb(t+1, 2)
        print(e, "budget gives", t, "octahedral minimum", costs[e])
    fano = {frozenset((a, b, a ^ b)) for a, b in combinations(range(1, 8), 2)}
    for k in (0, 3, 5, 8, 9, 10):
        hyp = octa(k + 1) - octa(k)
        for p in range(1, 8):
            for q in set(range(1, 8)) - {p}:
                changes = sorted(hyp * (p in L) - (q in L) for L in fano)
                assert changes == [-1, -1, 0, 0, hyp-1, hyp, hyp]
    print("Six exceptional odd legs among 22,360 genuine steps in the billion range:", exceptional)


if __name__ == "__main__":
    main()
