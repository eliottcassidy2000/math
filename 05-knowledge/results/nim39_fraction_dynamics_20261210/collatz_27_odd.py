"""Count signed and odd signed conjugacies by transport on triples of lifts."""
from itertools import permutations

PERMS = tuple(permutations(range(3)))


def count(m, odd, *, probes=(), decimal=False):
    """Order after pointwise stabilizing probes and optionally commuting with x -> 10x."""
    if m % 9:
        return 1
    n = m // 3
    # Doubling generates the same action as inverse doubling.
    generators = (2, -1) if odd else (2,)
    if decimal:
        assert m % 5
        generators += (10,)
    fixed = {x % m for x in probes}
    seen = set()
    total = 1
    for t in range(0, n, 3):
        if t in seen:
            continue
        # paths[y] transports each of the three original lifts to a lift of y.
        paths = {t: (t, t+n, t+2*n)}
        queue = [t]
        loops = set()
        marked_indices = set()
        for y in queue:
            if fixed:
                marked_indices.update(i for i, x in enumerate(paths[y]) if x in fixed)
            for u in generators:
                z = u*y % n
                row = tuple(u*x % m for x in paths[y])
                if z in paths:
                    loops.add(tuple(paths[z].index(x) for x in row))
                else:
                    paths[z] = row
                    queue.append(z)
        seen.update(queue)
        total *= sum(all(all(q[p[i]] == p[q[i]] for i in range(3))
                         for q in loops) and (t != 0 or p[0] == 0)
                     and all(p[i] == i for i in marked_indices)
                     for p in PERMS)
    return total


def marked():
    m = 27
    conjugacies = []
    for j in range(6):
        def image(x):
            power = 1 if x % 3 else (7**j if x % 9 else (-1)**j)
            return (-power*x) % m
        J = tuple(map(image, range(m)))
        assert len(set(J)) == m
        for x in range(m):
            assert J[14*x % m] == 14*J[x] % m
            assert J[14*(3*x+1) % m] == 14*(3*J[x]-1) % m
            assert J[-x] == -J[x] % m
        B = pow(27, j, 19)
        assert B**2 % 19 == pow(7, j, 19)
        assert -J[3] % m == 3*pow(7, j, 9)
        assert -J[9] % m == 9*(-1)**j % m
        assert (B**3 % 19 == 18) == (j % 2 == 1)
        conjugacies.append(J)
    assert len(set(conjugacies)) == count(27, False) == 6


def minus_one_is_power(m):
    x = 1
    while True:
        x = 2*x % m
        if x == m-1:
            return True
        if x == 1:
            return False


if __name__ == "__main__":
    marked()
    for m in range(3, 1001, 2):
        assert (count(m, True) == count(m, False)) == (m % 9 != 0 or minus_one_is_power(m))
    for a, c in [(0, 0), (1, 0), (0, 1), (1, 1), (2, 0), (0, 2), (2, 1), (1, 2)]:
        m = 27*19**a*37**c
        all_signed, signed_odd = count(m, False), count(m, True)
        assert all_signed == 6**(1+3*a+3*c+54*a*c)
        assert signed_odd == 6**(1+3*a+27*a*c)*12**c
        print(m, "all 6^", 1+3*a+3*c+54*a*c, "odd 6^", 1+3*a+27*a*c, "times 12^", c)
