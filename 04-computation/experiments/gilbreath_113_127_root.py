"""Wheel and prime-flank checks for the 113 to 127 contact tape."""

from math import isqrt

LEFT = (79, 83, 89, 97, 101, 103, 107, 109, 113)
OFFSETS = (0, 4, 10, 12, 22)


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def prime(n):
    return n >= 2 and all(n % i for i in range(2, isqrt(n)+1))


def block(h):
    return LEFT + tuple(113 + 2*h + d for d in OFFSETS)


def flanks(h):
    r = block(h)[len(LEFT):]
    return r == tuple(n for n in range(r[0], r[-1]+1) if prime(n))


def fold(h):
    p = block(h)
    row = [(y-x)//2 for x, y in zip(p, p[1:])]
    for _ in range(6):
        row = [abs(a-b) for a, b in zip(row, row[1:])]
    require(row == [0, 1, h-4, 0, h-3, 1, h-7], (h, row))
    row = [abs(a-b) for a, b in zip(row, row[1:])]
    next_row = [abs(a-b) for a, b in zip(row, row[1:])]
    return row[1], next_row[4], next_row[0]


def main():
    require(LEFT == tuple(n for n in range(79, 114) if prime(n)), LEFT)
    allowed = set(range(105))
    for p in (2, 3, 5, 7, 11, 13):
        sizes = [len({n % p for n in block(h)}) for h in range(p)]
        ok = [h for h in range(p) if sizes[h] < p]
        print("prime, maximum occupied, allowed", p, max(sizes), ok)
        if p <= 7:
            allowed = {h for h in allowed if h % p in ok}
        else:
            require(len(ok) == p, p)
    require(allowed == {7, 28, 37, 58}, allowed)
    require([h for h in range(1, 59) if flanks(h)] == [7, 58], "fixed root")
    require([n for n in range(114, 127) if prime(n)] == [], "central gap")
    for h in range(7, 218):
        require(fold(h) == (h-5, 2 if h == 7 else 4, h-6), h)
    for u in range(2):
        for v in range(2):
            h = 7+14954016*u+19532760*v
            require(h % 105 == 7+21*u+30*v and h % 8 == 7 and flanks(h), h)
            require((fold(h)[1] >> 1) & 1 == (1-u)*(1-v), h)
            print(u, v, 113+2*h, fold(h))


if __name__ == "__main__":
    main()
