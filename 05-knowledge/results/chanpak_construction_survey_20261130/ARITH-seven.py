"""Invert and optimize all opposite transitive-port charts on up to seven core vertices."""

import argparse
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import runpy


old = runpy.run_path(str(Path(__file__).with_name("ARITH-phase.py")))
power = old["power_form"]


@lru_cache(maxsize=None)
def gain_loci(c, a, b, d):
    return tuple(old["loci"](c, a, b, d))


def seven_catalogue(filename):
    points, rays, planes, endpoints = set(), set(), set(), set()
    with open(filename) as rows:
        for row in rows:
            mask, entry, bit, *values = map(int, row.split())
            src, dst = tuple(values[:4]), tuple(values[4:])
            endpoints.update((src, dst))
            if src >= dst:  # Each profile pair occurs in both directions.
                continue
            before, after = power(src), power(dst)
            c, a, b, d = before
            dc, da, db, dd = (y-x for x, y in zip(before, after))
            for gain in (-2, 2):
                const = d + gain//2
                for locus in gain_loci(dc, da, db, dd-gain):
                    if locus is None:
                        planes.add((c, a, b, const))
                        continue
                    (u, v), (du, dv) = locus
                    coeff = [const, 0, 0]
                    coeff[du+dv] += c << (u+v)
                    coeff[du] += a << u
                    coeff[dv] += b << v
                    shift, linear, quad = coeff
                    if linear or quad:
                        rays.add((quad, linear, shift))
                    else:
                        points.add(shift)
    return points, rays, planes, endpoints


def reduce_planes(points, rays, planes):
    """Extract the nondegenerate planes, identifying exchanges of the two widths."""
    active = set()
    for c, a, b, d in planes:
        if sum(bool(x) for x in (c, a, b)) >= 2:
            active.add((c, min(a, b), max(a, b), d))
        elif c:  # U*V runs through all powers with exponent at least two.
            rays.add((0, 4*c, d))
        elif a or b:
            rays.add((0, 2*(a or b), d))
        else:
            points.add(d)
    return sorted(active)


def nearest(p, points, rays, planes, prefer_high=False):
    tie = -1 if prefer_high else 1
    target = old["euclid_number"](p)
    best = min((abs(m-target), tie*(m-target)) for m in points)
    for a, b, c in rays:
        assert a >= 0 and 3*a+b > 0
        t = 1
        while True:
            error = (a*t+b)*t+c-target
            best = min(best, (abs(error), tie*error))
            if error >= 0:
                break
            t *= 2
    for c, a, b, d in planes:
        # At fixed U the nearest V is one of the two adjacent positive powers.
        assert c > 0 and 2*c+min(a, b) > 0
        u = 2
        while (2*c+a)*u+2*b+d <= target+best[0]:
            slope, fixed = c*u+b, a*u+d
            ideal = max(0, (target-fixed)//slope)
            lower_power = max(1, ideal.bit_length()-1)
            for v in (1 << lower_power, 2 << lower_power):
                error = slope*v+fixed-target
                best = min(best, (abs(error), tie*error))
            u *= 2
    return tie*best[1]


def endpoint_hits(endpoints, p):
    """The first active width above 2p already exceeds either endpoint target."""
    target = old["euclid_number"](p)
    hits = []
    for h, a, b, c in endpoints:
        for u in range(1, 2*p+1):
            x = (1 << u)-2
            base, slope = h+a*x, b+c*x
            for sign in (-1, 1):
                width = old["positive_width"](target+sign-base+2*slope, slope)
                if width or (slope == 0 and base == target+sign):
                    hits.append(((h, a, b, c), u, width, sign))
    return hits


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("six_executable")
    parser.add_argument("seven_output")
    args = parser.parse_args()
    points, rays, planes, endpoints = seven_catalogue(args.seven_output)
    print("At seven, point entries, unary forms, oriented planes, endpoints:",
          len(points), len(rays), len(planes), len(endpoints))
    six_points, six_rays, six_planes, _ = old["census"](args.six_executable, endpoints)
    print("Combined endpoint forms and E61 +/- 1 hits:", len(endpoints), endpoint_hits(endpoints, 61))
    points.update(six_points)
    rays.update(six_rays)
    genuine = reduce_planes(points, rays, planes | set(six_planes))
    print("Genuine planes through seven ordinary vertices:", genuine)
    print("Early closest signed offsets:", [(p, nearest(p, points, rays, genuine)) for p in range(2, 9)])
    for p in range(9, 128):
        assert nearest(p, points, rays, genuine, prefer_high=True) == -(1 << (p-2))
    print("Closest signed offset = -2^(p-2) for each 9 <= p <= 127")

    # Every bounded-width specialization used in the large-p proof has small
    # coefficients. The first free width is one, whence V=2 * 2^k on such a ray.
    for c, a, b, d in genuine:
        for s in range(1, 10):
            u = 1 << s
            rays.add((0, 2*(c*u+b), a*u+d))
            rays.add((0, 2*(c*u+a), b*u+d))
    assert max(points) < 2**20
    assert all(max(map(abs, row)) < 2**20 for row in rays)
    slopes = set()
    for a, b, d in rays:
        if a > 0 and a.bit_count() == 1 and (a.bit_length()-1) % 2:
            shift = a.bit_length()//2
            slope = Fraction(1, 2) + Fraction(b, 1 << shift)
            if abs(slope) <= Fraction(1, 4):
                slopes.add((slope, d))
    print("Competitive normalized (slope, constant) above the finite range:", slopes)
    assert slopes == {(Fraction(-1, 4), 0)}


if __name__ == "__main__":
    main()
