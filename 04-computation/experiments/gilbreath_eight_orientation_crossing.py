"""Exhaustive crossing and recursive-probe checks on integer half-gaps."""
from itertools import product


def check(x):
    if not x:
        raise ArithmeticError("crossing check failed")


def audit(g, counts, examples):
    rows = [g]
    while len(rows[-1]) > 1:
        top = rows[-1]
        rows.append([abs(a-b) for a, b in zip(top, top[1:])])
    wall = [row[0] for row in rows]
    w = [x % 2 for x in wall]
    first = next((i for i, x in enumerate(wall) if x > 1), len(g))
    last = longest = run = 0
    R, s = [], []
    for i, gap in enumerate(g):
        check(w[i] == sum(g[j] for j in range(i+1) if j & i == j) % 2)
        if w[i]:
            last = i
        run = run+1 if gap % 4 == 2 else 0
        longest = max(longest, run)
        s.append(last)
        R.append(min(last, longest))
    tau = {}
    for r in range(2, R[-1]+1):
        tau[r] = len(g)
        marker = -1
        for n in range(r, len(g)):
            if rows[r][n-r] % 3:
                marker = n-r
            if not w[n] and r <= s[n]:
                a = n-s[n]
                crosses = marker < a
                check(crosses == all(x % 3 == 0 for x in rows[r][a:n-r+1]))
                if crosses:
                    check(rows[s[n]][a] % 3 == 0 and first <= n)
                    tau[r] = min(tau[r], n)
                    for h in range(r, s[n]+1):
                        check(all(x % 3 == 0 for x in rows[h][a:n-h+1]))
    weak = []
    survivors = []
    for n, r in enumerate(R):
        if r < 2 or w[n] or tau[r] != n:
            continue
        weak.append(n)
        probes = []
        limit = n
        while limit >= 0 and R[limit] >= 2:
            h = R[limit]
            check(not probes or h < probes[-1][0])
            limit = next(i for i in range(h, limit+1) if w[i])-1
            probes.append((h, limit))
        depth = next((j for j, (h, _) in enumerate(probes) if tau[h] < n), len(probes))
        for old in weak[:-1]:
            for _, limit in probes[:depth]:
                check(old <= limit)
        if depth == len(probes):
            survivors.append(n)
        else:
            examples.setdefault("recursive veto", (g, weak.copy(), probes, tau))
        if first == n:
            check(n in survivors)
    check(len(survivors) <= 1)
    if first < len(g) and w[first] == 0 and R[first] >= 2:
        r = R[first]
        a = first-s[first]
        if all(x % 3 == 0 for x in rows[r][a:first-r+1]):
            check(survivors == [first])
            counts[3] += 1
    counts[0] += 1
    counts[1] += len(weak)
    counts[2] += len(survivors)


def main():
    counts = [0]*4
    examples = {}
    for tail in product((1, 2, 5, 6), repeat=9):
        audit((1,) + tail, counts, examples)
    print("words, one probe, full recursion, certified first crossings", counts)
    print(examples)
    check(counts == [262144, 73198, 69273, 14221])
    # Reconstruct the two small integer cones independently by trial division.
    primes = [i for i in range(3, 240) if all(i % j for j in range(2, i))]
    word = [(y-x)//2 for x, y in zip(primes, primes[1:])]
    for r, j in [(16, 30), (2, 6)]:
        row = word[j:j+r+1]
        check(len(row) == r+1)
        for _ in range(r):
            row = [abs(x-y) for x, y in zip(row, row[1:])]
        check(row == [1])
    audit(word[:46], [0]*4, {})


if __name__ == "__main__":
    main()
