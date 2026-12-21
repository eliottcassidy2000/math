"""Signed complement and period tests for the odd-word unit boundary."""

from math import gcd


def require(ok, where):
    if not ok:
        raise ValueError(where)


def negabase(x):
    return sum((-2)**i for i in range(x.bit_length()) if x >> i & 1)


def check(r, k):
    p = 2**k+1
    a = 1-3*negabase(r-1)
    mask = (p-2)//3
    require((3*(1+((r-1) ^ mask))-a) % p == 0, (r, k))
    return a


def main():
    for k in (8, 16):
        for v in range(2**k):
            check(v+1, k)
            if not v or bin(v).count("1") % 2:
                continue
            w = v
            for j in range(k):
                rotation = (w >> 1) | ((w & 1) << (k-1))
                if rotation == w:
                    break
                w ^= rotation
            require(w == 2**k-1, (k, v))
        print("all masks OK", k)
    for n, c in [(5, 641), (6, 274177)]:
        k = 1 << n
        p = 2**k+1
        b = c.bit_length()
        require(p % c == 0, n)
        seen = 1
        shifts = [None] + list(range(b, k-b+1))
        for j in shifts:
            power = 0 if j is None else 1 << j
            signed = 0 if j is None else (-2)**j
            a = check(c*(1+power), k)
            require(a == 4-3*negabase(c)*(1+signed), (n, j))
            require(gcd(gcd(p, a), seen) == 1, (n, j))
            seen *= gcd(p, a)
        print(n, len(shifts), "distinct comparisons, disjoint prime supports")


if __name__ == "__main__":
    main()
