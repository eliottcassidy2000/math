"""Exact positive-wing selector for the marked neutral 50 -> 58 flip."""
from collections import Counter
from math import gcd
from pathlib import Path
import sys

RESULTS = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(RESULTS / 'chanpak_movable_exact_windows_20261114'),
                str(RESULTS / 'merged_metagraph_black_quotient_bridges_20261020')]
from census import schema, tournament
from replay_independent import attach, paths, profile, value

CORES = [tournament(t, 6, schema(6)[0]) for t in (50, 58)]


def ceildiv(a, b):
    return -((-a) // b)


def progressions(a, b, c):
    """Nonnegative solutions to a*x+b*y=c for nonzero a,b, once each."""
    if c % gcd(a, b):
        return
    if a * b > 0:
        if c * a < 0:
            return
        for x in range(c // a + 1):
            if (c - a*x) % b == 0:
                yield x, (c-a*x)//b, 0, 0
        return
    g = gcd(a, b)
    dx, dy = abs(b)//g, abs(a)//g
    x = (c//g * pow(a//g, -1, dx)) % dx if dx > 1 else 0
    y = (c - a*x)//b
    t = max(0, ceildiv(-y, dy))
    yield x + t*dx, y + t*dy, dx, dy


def candidate(Z, H, X, Y, dx, dy):
    h, f, P, Q, S, T, K = Z
    def lo(t):
        x, y = X+t*dx, Y+t*dy
        return K + Q*x + P*y + f*x*y + T*(x%2) + S*(y%2)
    if lo(0) > H:
        return None
    t = 0
    if dx:
        hi = 1
        while lo(hi) <= H:
            hi *= 2
        while hi-t > 1:
            mid = (t+hi)//2
            if lo(mid) <= H:
                t = mid
            else:
                hi = mid
    x, y = X+t*dx, Y+t*dy
    if H <= lo(t) + h*(x+y):
        return x, y
    return None


def search(midpoint, profiles, show_candidates=False):
    stats = Counter()
    hits = []
    for u, (A,B) in enumerate(profiles):
        h, f, p, q, s, t, k = (v-w for v,w in zip(B,A))
        assert h == f == 0
        for X0 in (1,2):
            for Y0 in (1,2):
                base = k + q*X0 + p*Y0 + t*(X0%2) + s*(Y0%2)
                for gain in (-2,2):
                    c = gain - base
                    if not (p and q):
                        # These four masks admit no positive-wing solution.
                        if p or q:
                            slope = 2*(p or q)
                            assert c % slope != 0 or c//slope < 0
                        else:
                            assert c != 0
                        continue
                    for x,y,dx,dy in progressions(2*q, 2*p, c):
                        stats['rays' if dx else 'points'] += 1
                        H = midpoint - gain//2
                        xy = candidate(A,H,X0+2*x,Y0+2*y,2*dx,2*dy)
                        if xy is not None:
                            stats['in_bounds'] += 1
                            actual = value(*xy,A)
                            if show_candidates:
                                print('surviving interval', u, xy, 'gain', gain, 'midpoint error', actual-H)
                            if actual == H:
                                assert value(*xy,B) == H + gain
                                hits.append((u,*xy,gain))
    return dict(stats), hits


def main():
    profiles = [[profile(attach(T,u,0,0,0,0)) for T in CORES] for u in range(64)]
    assert all(A[:2] == B[:2] == (29,320) for A,B in profiles)
    A, B = profiles[17]
    print('neutral arc', CORES, 'row 17', A, B)
    for y in (1,2,3,4):
        xy = (2*y,y)
        exact = [sum(paths(attach(T,17,xy[0].bit_length(),y.bit_length(),*xy))[-1])
                 for T in CORES]
        assert exact == [value(*xy,Z) for Z in (A,B)]
        assert exact[0] - exact[1] == 2
        print('widths',xy,'counts',exact)
    targets = [("row 17, x=2, y=1",value(2,1,A)-1)]
    targets.extend((f'E{p}',2**(p-1)*(2**p-1)) for p in (13,17,19,31,61,89,107,127))
    for label,mid in targets:
        stats,hits = search(mid,profiles,show_candidates=label == 'E61')
        print(label,mid,stats,'hits',hits)
        if label.startswith('row'):
            assert (17,2,1,-2) in hits


if __name__ == '__main__':
    main()
