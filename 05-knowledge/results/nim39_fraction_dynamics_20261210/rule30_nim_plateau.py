"""Exact prefix tests on the four binary doubled tables, Python 3.10+."""
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3] /
                       "04-computation" / "experiments"))
from eight_rule30_west_doubling import BANK, rank, transport
from rule30_joint_cancellation import costs, deg, gcd, mul


def quotient(x, d):
    out = 0
    while x:
        k = deg(x) - deg(d)
        assert k >= 0
        out ^= 1 << k
        x ^= d << k
    return out


def series(p, q, n):
    assert q & 1
    out = 0
    for i in range(n):
        if (p >> i) & 1:
            out |= 1 << i
            p ^= q << i
    return out


def compatible(u, v, s):
    h = max(deg(u)+1, deg(v)+1, deg(s))
    length = h*(h+1)//2
    c = series(u, s, length+1)
    return (c & (c >> 1)) == series(v, s, length)


def rational(period):
    p = len(period)
    # Apply 1+z^p beyond the two-bit head, then remove shared factors.
    s = 1 | (1 << p)
    c = 3 | sum(period[j % p] << (j+2) for j in range(p+1))
    mask = (1 << (p+2))-1
    u, v = mul(c, s) & mask, mul(c & (c >> 1), s) & mask
    k = gcd(gcd(u, v), s)
    return tuple(quotient(x, k) for x in (u, v, s))


def main():
    d = 24
    n0 = 98*d+322
    total = 0
    for p in range(1, 6):
        for period in product((0, 1), repeat=p):
            u, v, s = rational(period)
            assert compatible(u, v, s)
            base = costs(u, v, s)
            assert max(base) < d
            for delta in (-2, 3):
                t = n0 + delta
                n = t + d + 1
                # First error at t, with a nonconstant edit after it.
                c = series(u, s, n) ^ (0x12d657 << t)
                b = c & (c >> 1)
                for i, price in zip(BANK, base):
                    x = c ^ (c << 1) ^ transport(i, b, n)
                    square = sum(((x >> k) & 1) << (2*k)
                                 for k in range((n+1)//2))
                    cols = [a >> j for w in (x, square)
                            for a in (w ^ (w >> 1),) for j in range(d)]
                    for length in range(n0, n+1):
                        mask = (1 << (length-d))-1
                        measured = rank((v & mask for v in cols), 2*d)-d
                        assert measured == min(d, price + max(0, length-t))
                        total += 1
    assert not compatible(1, 1 ^ (3 << 4), 3)
    print(total, "observer ranks")


if __name__ == "__main__":
    main()
