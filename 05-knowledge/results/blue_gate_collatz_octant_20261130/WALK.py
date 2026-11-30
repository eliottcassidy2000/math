"""Hamilton paths of the gate followed by a single signed Collatz itinerary."""
from functools import lru_cache
from itertools import permutations
from math import isqrt

from WORDS import blue, paths, read


def chart(q, sign):
    n = (q + 3) // 2
    exponent = {}
    for y in range(n):
        seen = exponent[y] = {}
        z = 2 * y % q
        k = 1
        while z not in seen:
            seen[z] = k
            k += 1
            z = 2 * z % q

    def cost(x, y):
        return exponent[y].get((3*x + sign) % q)

    return n, cost


def walk_count(q, sign):
    n, cost = chart(q, sign or 1)
    if sign is None:
        plus, minus = cost, chart(q, -1)[1]
        def cost(x, y):
            return plus(x, y) or minus(x, y)

    blocked = [0] * n
    for j in range(1, n):
        blocked[j] = blocked[j-1] + (cost(j-1, j) is None)

    @lru_cache(None)
    def blocks(s, t):
        if blocked[t] != blocked[s]:
            return 0
        if s == 0:
            return 1
        return sum(blocks(j, s-1) for j in range(s)
                   if t-j >= 2 and cost(t, j) is not None)

    return sum(blocks(s, n-1) for s in range(n))


def periodic_count(q, signs):
    """The time of each step is fixed by the endpoints of its interval."""
    n = (q + 3) // 2
    costs = {s: chart(q, s)[1] for s in set(signs)}

    def allows(index, x, y):
        return costs[signs[index % len(signs)]](x, y) is not None

    @lru_cache(None)
    def blocks(s, t):
        if any(not allows(n-1-t+x-s, x, x+1) for x in range(s, t)):
            return 0
        if s == 0:
            return 1
        return sum(blocks(j, s-1) for j in range(s)
                   if t-j >= 2 and allows(n-1-s, t, j))

    return sum(blocks(s, n-1) for s in range(n))


def integer_witness(q, sign, path):
    n, cost = chart(q, sign)
    ks = [cost(x, y) for x, y in zip(path, path[1:])]
    assert all(k is not None for k in ks)
    residue, modulus = 1, 2
    for k in reversed(ks):
        modulus *= 2**k
        residue = (2**k * residue - sign) * pow(3, -1, modulus) % modulus
    start = residue + modulus * ((path[0]-residue) * pow(modulus, -1, q) % q)
    current = start
    for k, target in zip(ks, path[1:]):
        value = 3*current + sign
        assert value % 2**(k+1) == 2**k
        current = value // 2**k
        assert current % q == target
    return start, tuple(ks), current



def check_blue_selection():
    for p in (11, 13, 19, 29):
        n = (p + 3) // 2
        inside = 1 if p % 3 == 1 else -1
        t = (p - inside) // 3
        h = n - t - 1
        selected = tuple(range(t+1, n)) + tuple(range(h, t+1)) + tuple(range(h))
        costs = {eps: chart(p, eps)[1] for eps in (1,-1)}
        for schedule in ((1,), (-1,), (1,-1), (-1,1), (-1,1,1,-1)):
            accepted = [word for word in paths(n) if blue(read(word,p), n,p)
                        and all(costs[schedule[i % len(schedule)]](x,y) is not None
                                for i,(x,y) in enumerate(zip(word, word[1:])))]
            want = selected if schedule[t % len(schedule)] == inside else tuple(range(n))
            assert accepted == [want]

    for q in range(3, 102, 2):
        prime = all(q % p for p in range(2, isqrt(q) + 1))
        primitive_prime = prime and len({pow(2, k, q) for k in range(1, q)}) == q-1
        for sign in (-1,1):
            assert bool(walk_count(q, sign)) == primitive_prime


def main():
    check_blue_selection()
    for q in range(3, 16, 2):
        for sign in (-1, 1):
            n, cost = chart(q, sign)
            if n <= 8:
                direct = sum(all((y-x == 1 or x-y >= 2) and cost(x,y) is not None
                                 for x, y in zip(path, path[1:]))
                             for path in permutations(range(n)))
                assert direct == walk_count(q, sign)
    for q in (3,5,7,9,11,13,15,17,19,21,23,25,27,29,31,37,41,43,47,49,53,59,61,67,71,73):
        print(q, walk_count(q, 1), walk_count(q, -1))
    for q in (5, 7, 9, 11, 13, 17, 19, 21, 23, 25, 31, 35, 49, 55):
        print("alternating", q, *(periodic_count(q, signs) for signs in ((1,-1),(-1,1))))
    assert walk_count(7, None) == 3 and walk_count(17, None) == 2
    assert walk_count(25, None) == 0
    print("modulus 11, plus, ascending:", integer_witness(11, 1, tuple(range(7))))


if __name__ == "__main__":
    main()
