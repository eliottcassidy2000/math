"""Exact arithmetic for REQUESTS.md. DP over active table counts, no graph input."""
from fractions import Fraction as F
from functools import cache
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"moore57_exact_20261227"))
from check_count import envelope, show


def local_limit(p):
    n = 56-p
    arcs = p*(p-1)
    singles = arcs*(n-p+2)
    pairs = arcs*(arcs-2*p+3)//2
    kills = max(F(2*(s*singles-pairs), s*(s+1)) for s in range(1, p+1))
    return int(56*(n*(n-1)-kills))


def costs(p):
    n, m = 56-p, p+1

    @cache
    def need(k, q):
        """Minimum necessary false count for at least q paid tables among <=k."""
        if q == 0:
            return 0
        if k < m+q-1:
            return 1 + 56*55*n
        if q == 1:
            return 2*m
        x = need(k-1, q-1)
        at_k = max(2*k, (k*x+k-m-1)//(k-m))
        if at_k > 2*k:
            at_k = max(at_k, x+3*m)
        return min(need(k-1, q), at_k)

    cap = local_limit(p)
    return [(need(n, q), q) for q in range(n+1) if need(n, q) <= cap]


def budget(points, x):
    """Largest expected q with mean cost <= x. Extreme points have <=2 atoms."""
    flat = [F(q) for i, q in points if i <= x]
    edges = [(q*(j-x)+r*(x-i))/(j-i)
             for i, q in points for j, r in points if i < x < j]
    return max(flat + edges)


def main():
    total = F(0)
    print("stars | single-source cap | expected paid | cumulative (rounded up)")
    for p in range(4, 28):
        h = 57-p
        average = envelope(p-4)
        pts = costs(p)
        limit = budget(pts, 2*average/h)
        if p >= 15:
            stall = 18780
            via_stall = budget(pts, F(2*stall, h))*average/stall
            limit = min(limit, via_stall)
        total += limit
        print(p, pts[-1][1], show(limit), show(total), sep=" | ")
    assert 262 <= total < 263
    print("Sufficient exterior tables", int(total))


if __name__ == "__main__":
    main()
