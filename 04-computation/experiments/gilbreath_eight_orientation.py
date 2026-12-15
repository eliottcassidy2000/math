"""Exact checks for vertex-disjoint orientation disagreement."""
from itertools import combinations, product
from math import isqrt


def require(condition):
    if not condition:
        raise ValueError("verification failed")


def errors(gaps):
    row = list(gaps)
    for u in range(1, len(gaps) + 1):
        starts = [i for i, x in enumerate(row) if x % 3 != 1]
        count = first = 0
        for i in starts:
            if i >= first:
                first = i + u + 1
                count += 1
        yield count, starts
        row = [abs(a - b) for a, b in zip(row, row[1:])]


def check(gaps, exhaustive):
    packing = [0]
    for u, (count, starts) in enumerate(errors(gaps), 1):
        if exhaustive:
            direct = max(r for r in range(len(starts) + 1)
                         if any(all(b - a > u for a, b in zip(sub, sub[1:]))
                                for sub in combinations(starts, r)))
            require(count == direct)
        for v in range(1, u):
            require(count + packing[v] >= (len(gaps) + 1) // (u + 1))
        packing.append(count)
    return packing


def check_lifts():
    # Strictly separated bins ensure every sign choice is admissible.
    pairs = 0
    for steps in product((1, 2), repeat=5):
        pool = []
        for z in product((0, 1), repeat=6):
            gaps = [3 * d + b - a for d, a, b in zip(steps, z, z[1:])]
            for u, (count, _) in enumerate(errors(gaps), 1):
                if not count:
                    pool.append((u, z))
        for (u, x), (v, y) in combinations(pool, 2):
            size = max(u, v) + int(u != v)
            require(all(x[i:i+size] != y[i:i+size] for i in range(7 - size)))
            pairs += 1
    require(pairs > 0)
    print("pairs of passing lifts", pairs)


def main():
    check_lifts()
    total = 0
    for size in range(1, 8):
        for gaps in product(range(1, 5), repeat=size):
            check(gaps, True)
            total += 1
    for r in range(1, 8):
        v = 2**r
        gaps = ([2] + [1] * (v - 1)) * 4
        packing = check(gaps, False)
        require(packing[1] == 4 and packing[v] == 0)
    print("integer words", total, "dyadic controls", 7)
    n = 100000
    prime = [True] * (n + 1)
    for i in range(2, isqrt(n) + 1):
        if prime[i]:
            for j in range(i * i, n + 1, i):
                prime[j] = False
    vertices = [p for p in range(5, n + 1) if prime[p]]
    for packet, sign in [([4297, 4327], 1), ([69593, 69623, 69653], 0)]:
        start = vertices.index(packet[0])
        require(vertices[start:start + len(packet)] == packet)
        require(all((p + 2 - 4 * sign) % 5 == 0 for p in packet))
        gaps = [(b - a) // 2 for a, b in zip(packet, packet[1:])]
        for u, (_, starts) in enumerate(errors(gaps), 1):
            require(starts == list(range(len(packet) - u)))
    records = []
    for start in range(0, len(vertices) - 255, 256):
        block = vertices[start:start + 256]
        gaps = [(b - a) // 2 for a, b in zip(block, block[1:])]
        records.append(check(gaps, False))
    print("prime blocks", len(records))
    print("minimum disjoint errors over depths 2 through 32",
          min(min(row[2:33]) for row in records))


if __name__ == "__main__":
    main()
