"""Finite arithmetic in the first-failure bounds, and one-window interpolation."""
from math import comb, gcd, isqrt


def require(test, data):
    if not test:
        raise ArithmeticError(data)


def prime(n):
    return n >= 2 and all(n % p for p in range(2, isqrt(n)+1))


def compositions(total):
    if not total:
        yield ()
    for j in range(1, total+1):
        for rest in compositions(total-j):
            yield (j,) + rest


def permitted(G, Y, m):
    # Necessary tests only. The last cut before a delayed second payment
    # contains many gaps in a single residue class.
    if len(m) < 2 or (G % 3 == m[0] % 3 != 0):
        return False
    if len(m) == 2:
        H = G-m[0]
        if gcd(m[1], Y) > 1:
            return False
        if any(prime(p) and H % p == 0 and m[0] % p for p in range(3, H+1, 2)):
            return False
    if G == 14 and Y == 10 and len(m) == 3:
        if m[0] != 1 or gcd(m[-1], Y) != 1:
            return False
    return True


def openings():
    for threshold in (10, 12):
        candidates = [(G, Y, m)
                      for G in range(threshold, 22)
                      for Y in range(threshold, G+1, 2)
                      for m in compositions(G-Y) if permitted(G, Y, m)]
        first = candidates[0][0]
        at_first = [m for G, Y, m in candidates if G == first]
        require(first == (14 if threshold == 10 else 15), candidates[:5])
        require(all(len(m) >= 3 for G, Y, m in candidates), 'delayed')
        if threshold == 10:
            require(set(at_first) == {(1, 2, 1), (1, 1, 1, 1)}, at_first)
        print('even threshold', threshold, 'first candidate', first, at_first)

    for ps, bills in [([2963, 2969, 2971, 2999], (1, 2)),
                      ([10399, 10427, 10429, 10433], (1, 1))]:
        require([p for p in range(ps[0], ps[-1]+1) if prime(p)] == ps, ps)
        row = [(b-a)//2 for a, b in zip(ps, ps[1:])]
        label = [(i, ()) for i in range(len(row))]
        while len(row) > 1:
            label = [(label[i+(a < b)][0], label[i+(a < b)][1] + (min(a, b),))
                     for i, (a, b) in enumerate(zip(row, row[1:]))]
            row = [abs(a-b) for a, b in zip(row, row[1:])]
        i, paid = label[0]
        require(ps[i+1]-ps[i] == 28 and paid == bills, label)
        print('consecutive opening', ps, 'bills', paid)


def masks():
    # For each date j, earlier window start b and displacement h, all
    # order-j terms on a path are covered. Read one full common period.
    tested = 0
    for j in range(1, 65):
        for b in range(1, j+1):
            for h in range(j-b+1):
                orders = [j-z for z in range(h+1) if comb(h, z) % 2]
                require(min(orders) >= b, (j, b, h))
                for i in range(1 << j.bit_length()):
                    lhs = ((j-1-h-i) & j) == j
                    rhs = sum((i & t) == t for t in orders) % 2
                    require(lhs == rhs, (j, b, h, i))
                    tested += 1
    print('window reads', tested)


if __name__ == '__main__':
    openings()
    masks()
