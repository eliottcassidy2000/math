"""Small exact checks for the Fermat signed-weight argument, Python 3.10+."""

from collections import deque, defaultdict
from itertools import product


def check(claim):
    if not claim:
        raise AssertionError("finite control failed")


def shortest(k, p):
    # Cayley graph distance, all possible signed terms, in the finite examples only.
    alphabet = [pow(2, j, p) for j in range(2 * k)]
    words = {0: ()}
    queue = deque([0])
    while queue:
        x = queue.popleft()
        for j, bit in enumerate(alphabet):
            z = (x + bit) % p
            if z not in words:
                words[z] = words[x] + (j,)
                queue.append(z)
    check(len(words) == p)
    return words


def compare(k, exponents, u, eps):
    """Track which pair types meet during merges and cancellations."""
    pending = {}
    meetings = set()

    def send(pair, h, a, sign):
        while True:
            wraps, r = divmod(a + h, k)
            value = sign * (-1 if wraps % 2 else 1)
            if r not in pending:
                pending[r] = pair, h, a, sign, value
                return
            pair2, h2, a2, sign2, value2 = pending.pop(r)
            meetings.add((pair, pair2))
            if value != value2:
                return
            if h2 < h:
                pair, h, a, sign = pair2, h2, a2, sign2
            h += 1

    for a, x in enumerate(exponents):
        for b, y in enumerate(exponents):
            for _ in range(3 ** max(-2 * u, 0)):
                send(tuple(sorted((a, b))), 0, x + y, 1)
    for j in (0, k // 2):
        for _ in range(3 ** max(2 * u, 0)):
            send(None, 0, eps + j, -1)
    check(not pending)
    return meetings


def all_rectangles(w, meetings):
    graph = defaultdict(set)
    for a, b in meetings:
        graph[a].add(b)
        graph[b].add(a)
    total = 0
    for labels in product(range(3), repeat=w):
        if 1 not in labels or 2 not in labels:
            continue
        cells = {(a, b) for a in range(w) for b in range(a + 1, w)
                 if labels[a] * labels[b] == 2}
        check(any(graph[pair] - cells for pair in cells))
        total += 1
    check(total == 3**w - 2 * 2**w + 1)
    return total


def main():
    for n in (3, 4):
        k = 1 << n
        p = (1 << k) + 1
        d = k - n - 1
        j0 = 1 << (d - 2)
        i = 1 << (k // 2)
        words = shortest(k, p)
        profile = [len(words[pow(3, 1 << j, p)]) for j in range(d - 2, d + 1)]
        check(profile[-2:] == [2, 1])
        targets = {pow(2, b, p) * (1 + i) % p: b for b in range(2 * k)}
        check(len(targets) == 2 * k)
        totals = 0
        signatures = set()
        for j in range(j0, p - 1, 2 * j0):
            b = targets[pow(3, 2 * j, p)]
            for u in (-1, 0, 1):
                x = pow(3, j + u, p)
                z = x * pow(2, -(b // 2), p) % p
                check(len(words[z]) == len(words[x]))
                signatures.add((u, len(words[x])))
                edges = compare(k, words[z], u, b % 2)
                totals += all_rectangles(len(words[z]), edges)
        print("F", n, "profile", profile, "translated weights", sorted(signatures),
              "ordered rectangles", totals)
    # Composite control. Even allowing all target rotations, the square misses.
    n = 5
    k = 1 << n
    p = (1 << k) + 1
    y = pow(3, 1 << (k - n - 2), p)
    check(all(y != pow(2, b, p) * (1 + (1 << (k // 2))) % p for b in range(2 * k)))
    print("F 5 misses all rotations of the two-term target")


if __name__ == "__main__":
    main()
