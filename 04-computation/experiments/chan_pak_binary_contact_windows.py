"""Exact checks of the four transitive-spine contact families."""

from collections import Counter
from itertools import combinations, permutations


# H(x,y)=qxy+tx+cy+3(f(x)+f(y))+r[x odd]+e[y odd]+k.
# Both row tuples are (q,t,c,r,e,k). The last tuple records H(n,n) mod 12.
FAMILIES = [
    ("01021", "01121", (96, 63, 27, 3, 1, 23), (96, 51, 39, 3, 1, 25),
     (11, 9, 11, 9)),
    ("20", "30", (12, 9, 0, 3, 0, 3), (12, 6, 3, 2, 1, 5),
     (3, 3, 9, 9)),
    ("10021", "10121", (96, 66, 51, 0, 1, 41), (96, 54, 63, 0, 1, 43),
     (5, 3, 11, 9)),
    ("113032", "112032", (192, 120, 162, 0, 0, 109), (192, 132, 150, 0, 0, 111),
     (1, 7, 1, 7)),
]


def check(predicate, detail):
    if not predicate:
        raise ValueError(detail)


def address(n):
    return bin(n)[2:] if n else ""


def host(core, x, y):
    return address(x) + core + address(y)[::-1].translate(str.maketrans("01", "32"))


def b(n):
    z = 0
    while n:
        if n & 1:
            z -= (n // 2) + (n // 2 % 2)
        n //= 2
    return z


def f(n):
    return n - n % 2 + b(n)


def height(row, x, y):
    q, t, c, r, e, k = row
    return q*x*y + t*x + c*y + 3*(f(x)+f(y)) + r*(x % 2) + e*(y % 2) + k


def beats(w, i, j):
    # Labels -2=a, -1=b and 0..len(w)-1 are spine sites.
    if i > j:
        return not beats(w, j, i)
    if i >= 0 or j < 0:
        return True
    return bool(int(w[j]) & (-i))


def profile(w):
    # Count paths and ordered two-slot covers by actual permutations on D.
    vertices = (-2, *range(len(w)))
    tag = {i: beats(w, -1, i) for i in vertices}
    h = q = t = c = r = e = k = 0
    for path in permutations(vertices):
        fails = [i for i in range(1, len(path)) if not beats(w, path[i-1], path[i])]
        if not fails:
            h += 1
            r += not tag[path[0]]
            e += tag[path[-1]]
        if len(fails) > 1:
            continue
        for split in fails or range(len(path)+1):
            q += 1
            t += (split > 0 and not tag[path[split-1]])
            c += (split < len(path) and tag[path[split]])
            k += ((not split or not tag[path[split-1]])
                  and (split == len(path) or tag[path[split]]))
    return h, (q, t, c, r, e, k)


def by_subsets(w):
    n = len(w)+2
    out = [sum(1 << j for j in range(n) if i != j and beats(w, i-2, j-2))
           for i in range(n)]
    dp = [Counter() for _ in range(1 << n)]
    for i in range(n):
        dp[1 << i][i] = 1
    for mask, row in enumerate(dp):
        for j, count in row.items():
            todo = out[j] & ~mask
            while todo:
                bit = todo & -todo
                todo -= bit
                dp[mask | bit][bit.bit_length()-1] += count
    return sum(dp[-1].values())


def by_slots(w):
    # The two orders of the apices, with each spine site in one of three slots.
    total = 0
    for i, j in [(-2, -1), (-1, -2)]:
        dp = {(True, None, False): 1}
        for v in range(len(w)):
            nxt = Counter()
            for (a, mid, c), n in dp.items():
                nxt[beats(w, v, i), mid, c] += n
                if mid is not None or beats(w, i, v):
                    nxt[a, beats(w, v, j), c] += n
                if c or beats(w, j, v):
                    nxt[a, mid, True] += n
            dp = nxt
        total += sum(h for (a, mid, c), h in dp.items()
                     if a and (i < j if mid is None else mid))
    return total


def cycle_control(w, start, length):
    # Two disjoint cycles, one using only core sites, the other only flanks.
    check(beats(w, -1, 0) and beats(w, len(w)-1, -1), w)
    check(any(beats(w, -2, i) and beats(w, j, -2)
              for i, j in combinations(range(start, start+length), 2)), w)


def check_rows():
    seen = set()
    for lower, upper, left, right, classes in FAMILIES:
        changes = [i for i, (u, v) in enumerate(zip(lower, upper)) if u != v]
        check(len(changes) == 1 and int(lower[changes[0]]) ^ int(upper[changes[0]]) == 1,
              (lower, upper))
        remainder = lower[:changes[0]] + lower[changes[0]+1:]
        has_cycle = any(int(remainder[i]) >= 2 > int(remainder[j])
                        for i, j in combinations(range(len(remainder)), 2))
        check(has_cycle == (lower in {"01021", "10021"}), lower)
        for w, row in [(lower, left), (upper, right)]:
            check(profile(w) == (3, row), (w, profile(w)))
            for x in range(4):
                for y in range(4):
                    full = host(w, x, y)
                    expected = height(row, x, y)
                    check(by_subsets(full) == by_slots(full) == expected, full)
        for n in range(128):
            lo, hi = height(left, n, n), height(right, n, n)
            check(hi == lo+2 and lo % 12 == classes[n % 4], (n, lo, hi))
            for core, h in [(lower, lo), (upper, hi)]:
                full = host(core, n, n)
                check(by_slots(full) == h, (full, h))
                if n:
                    cycle_control(full, n.bit_length(), len(core))
            if lower == "01021":
                check(lo == 24*(2*n+1)**2-1+6*b(n)-2*(n % 2), (n, lo))
        seen.update(classes)
    check(seen == set(range(1, 12, 2)), seen)
    check(by_subsets("1021") == 23 and by_subsets("1121") == 25, "seed")
    # Removing the extra zero from the positive-width lift spoils the difference.
    check(by_subsets("111212") - by_subsets("110212") == 8, "asymmetry control")
    print("four core profiles, unequal arms, equal arms through 127 and controls passed")


def check_ternary():
    row = FAMILIES[0][2]
    for j in range(2, 8):
        q = 3**j
        reached = set()
        for y in (1, 13, 37):
            for i in range(3**(j-2)):
                n = 2*4**i*y
                h = 24*(2*n+1)**2-1+6*b(y)
                check(h == height(row, n, n), (j, i, y))
                reached.add(h % q)
        check(reached == set(range(2, q, 3)), (j, len(reached)))
    print("three doubling rays cover the lower 2 mod 3 classes through 3^7")


if __name__ == "__main__":
    check_rows()
    check_ternary()
