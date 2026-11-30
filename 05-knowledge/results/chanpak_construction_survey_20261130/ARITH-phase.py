"""Classify the physical gain-two midpoint spectrum for cores through order six.

Compile ports.cpp in ../seven_path_fifteen_choices_20261130 first. Pass the
executable and optionally an integer midpoint, or --exponent p, to this script.
"""

import argparse
from dataclasses import dataclass
from math import isqrt
from pathlib import Path
import runpy


previous = Path(__file__).resolve().parents[1] / "seven_path_fifteen_choices_20261130"
ports = runpy.run_path(str(previous / "port-search.py"))
power_form = ports["power_form"]
positive_width = ports["width_of_ratio"]


def valuation(value):
    return (abs(value) & -abs(value)).bit_length() - 1


def loci(c, a, b, d):
    """Yield (initial widths, width increments), or None for the whole plane."""
    if c and a * b == c * d:
        u = positive_width(-b, c)
        v = positive_width(-a, c)
        if u:
            yield (u, 1), (0, 1)
        if v:
            yield (1, v), (1, 0)
    elif c == a == b == 0:
        if d == 0:
            yield None
    elif c == 0 and (a == 0 or b == 0):
        fixed = positive_width(-d, a or b)
        if fixed:
            yield ((fixed, 1), (0, 1)) if a else ((1, fixed), (1, 0))
    elif c == d == 0:
        i, j = valuation(a), valuation(b)
        if a * b < 0 and abs(a) >> i == abs(b) >> j:
            yield (max(1, 1+j-i), max(1, 1+i-j)), (1, 1)
    else:
        for u, v in ports["finite_zeros"](c, a, b, d):
            yield (u, v), (0, 0)


@dataclass(frozen=True)
class Witness:
    core_size: int
    mask: int
    entry: int
    bit: int
    gain: int
    widths: tuple
    steps: tuple

    def describe(self, k):
        u, v = [n + k * j for n, j in zip(self.widths, self.steps)]
        return (self.core_size, self.mask, self.entry, self.bit, u, v, self.gain)


def census(executable, endpoint_set=None):
    points, curves = {}, {}
    planes = set()
    contexts = {}
    for m in range(1, 7):
        rows = ports["load"](executable, m)
        if endpoint_set is not None:
            endpoint_set.update(row[:4] for row in rows.values())
        for (left, right), tags in ports["edge_profiles"](rows, m).items():
            # A run-count difference of (0,-2,1,0) gives twice the fixed
            # arbitrary-module half-gain. Match the swapped and reversed charts.
            raw_gap = tuple(y-x for x, y in zip(left, right))
            for order in ((0, 1, 2, 3), (0, 2, 1, 3)):
                directed = tuple(raw_gap[i] for i in order)
                if directed in ((0, -2, 1, 0), (0, 2, -1, 0)):
                    summed = tuple(left[i]+right[i] for i in order)
                    contexts.setdefault(summed, (m, *tags[:3], order[1] == 2))
            coeffs = power_form(left)
            c, a, b, d = coeffs
            delta = [y-x for x, y in zip(coeffs, power_form(right))]
            for gain in (-2, 2):
                for locus in loci(*delta[:3], delta[3]-gain):
                    mid_const = d + gain // 2
                    if locus is None:
                        planes.add((c, min(a, b), max(a, b), mid_const))
                        assert c == 0 and a * b == 0
                        start, step = (1, 1), (int(a != 0), int(b != 0))
                    else:
                        start, step = locus
                    u, v = start
                    du, dv = step
                    poly = [mid_const, 0, 0]
                    poly[du+dv] += c << (u+v)
                    poly[du] += a << u
                    poly[dv] += b << v
                    const, linear, quad = poly
                    w = Witness(m, *tags[:3], gain, start, step)
                    if linear or quad:
                        curves.setdefault((quad, linear, const), w)
                    else:
                        points.setdefault(const, w)
    return points, curves, sorted(planes), contexts


def inverse(midpoint, points, curves):
    """Return one tournament construction if a gain-two midpoint is represented."""
    if midpoint in points:
        return points[midpoint].describe(0)
    for (a, b, c), witness in curves.items():
        if a == 0:
            roots = [(midpoint-c, b)]
        else:
            disc = b*b + 4*a*(midpoint-c)
            if disc < 0:
                continue
            s = isqrt(disc)
            if s*s != disc:
                continue
            roots = [(s-b, 2*a), (-s-b, 2*a)]
        for num, den in roots:
            x, r = divmod(num, den)
            if r == 0 and x > 0 and x.bit_count() == 1:
                return witness.describe(x.bit_length()-1)
    return None


def dyadic_residues(modulus):
    xs = set()
    x = 1 % modulus
    while x not in xs:
        xs.add(x)
        x = 2 * x % modulus
    return xs


def phase_image(modulus, points, curves):
    xs = dyadic_residues(modulus)
    image = {value % modulus for value in points}
    image.update(((a*x+b)*x+c) % modulus for a, b, c in curves for x in xs)
    return image


def nearest_in_phase(target, modulus, points, curves):
    """Search one complete dyadic residue orbit beyond each increasing ray's crossing."""
    orbit_length = len(dyadic_residues(modulus))
    candidates = [(abs(x-target), x, w.describe(0)) for x, w in points.items()
                  if (x-target) % modulus == 0]
    for (a, b, c), w in curves.items():
        assert a >= 0 and 3*a+b > 0
        k, after = 0, 0
        while after < orbit_length:
            x = 1 << k
            value = (a*x+b)*x+c
            if (value-target) % modulus == 0:
                candidates.append((abs(value-target), value, w.describe(k)))
            if value >= target:
                after += 1
            k += 1
    return min(candidates, default=None)


def growth(curves):
    mixed, single = set(), {}
    for a, b, c in curves:
        if a and b:
            shift = min(valuation(a)//2, valuation(b))
            mixed.add((a >> (2*shift), b >> shift, c))
        else:
            coeff = a or b
            shift = valuation(coeff)
            exponents = single.setdefault((coeff >> shift, c), set())
            exponents.update({shift%2} if a else {0, 1})
    return len(mixed), sum(map(len, single.values()))


def seven_witnesses():
    """Recover the compressed polynomial from four small independent path counts."""
    profile = runpy.run_path(str(Path(__file__).with_name("flanks.py")))["profile"]

    def path_count(mask, entry, low, high):
        rows = [0] * (7+low+high)
        bit = 0
        for i in range(len(rows)):
            for j in range(i+1, len(rows)):
                if j < 7:
                    forward = (mask >> bit) & 1 == 0
                    bit += 1
                elif i < 7:
                    forward = (i != 0) if j < 7+low else (i == entry)
                else:
                    forward = (i < 7+low) == (j < 7+low)
                tail, head = (i, j) if forward else (j, i)
                rows[tail] |= 1 << head
        return profile(rows)[0]

    def coefficients(mask, entry):
        h, left, right, both = [path_count(mask, entry, u, v)
                                for u, v in ((1, 1), (2, 1), (1, 2), (2, 2))]
        return (h, (left-h)//2, (right-h)//2, (both-left-right+h)//4)

    for mask, entry, bit in ((11628, 0, 8), (25879, 1, 19), (18233, 1, 19)):
        before = coefficients(mask, entry)
        after = coefficients(mask ^ (1 << bit), entry)
        print("Seven-core mask, entry, bit, endpoint coefficients:",
              mask, entry, bit, before, after)
        if mask == 18233:
            reads = (1, 14, 30, 14*30)
            endpoints = tuple(sum(x*y for x, y in zip(row, reads)) for row in (before, after))
            assert endpoints == (104897, 104895)
            assert (sum(endpoints)//2 - euclid_number(61)) % 10080 == 0
        else:
            assert after[0]-before[0] == 2 and after[1:] == before[1:]


def euclid_number(p):
    return (1 << (p-1)) * ((1 << p)-1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable")
    which = parser.add_mutually_exclusive_group()
    which.add_argument("--exponent", type=int, default=61)
    which.add_argument("--midpoint", type=int)
    parser.add_argument("--modulus", type=int, default=3)
    parser.add_argument("--flanks", nargs=4, type=int, metavar=("H", "Q", "K", "R"),
                        help="evaluate the fixed-half-gain contexts on these profile coordinates")
    args = parser.parse_args()
    if args.modulus < 1:
        parser.error("--modulus must be positive")
    if args.midpoint is None and args.exponent < 1:
        parser.error("--exponent must be positive")
    seven_witnesses()
    pts, rays, planes, contexts = census(args.executable)
    if args.flanks is not None:
        h, q, k, r = args.flanks
        values = (h*k, 2*(q-h)*k, 2*h*(r-k), 4*(q-h)*(r-k))
        print("Common half-gain:", h*k+h*r-2*q*k)
        for form, tag in sorted(contexts.items()):
            twice_midpoint = sum(a*b for a, b in zip(form, values))
            assert twice_midpoint % 2 == 0
            print("Twice-midpoint form, core context, midpoint:", form, tag, twice_midpoint//2)
    print("Point entries, affine rays, quadratic rays:", len(pts),
          sum(a == 0 for a, b, c in rays), sum(a != 0 for a, b, c in rays))
    print("Plane restrictions (c, sorted a and b, d):", planes)
    print("Mixed and single-power chains per two binary places:", growth(rays))
    print("Even residues covered mod 120:", len(phase_image(120, pts, rays)))
    e = euclid_number(61)
    first = next(m for m in range(2, 253) if e % m not in phase_image(m, pts, rays))
    print("First modulus excluding E61:", first)
    print("Missing even classes mod 252:", sorted(set(range(0, 252, 2))-phase_image(252, pts, rays)))
    for m in (28, 36, 63):
        hit = nearest_in_phase(e % m, m, pts, rays)
        print("Pair of prime powers, target residue, smallest midpoint:", m, e % m, hit[1])
    wheel = phase_image(1440, pts, rays)
    print("Forbidden p mod 12 at p >= 6 for modulus 1440:",
          sorted(p%12 for p in range(6, 18) if euclid_number(p)%1440 not in wheel))
    target = args.midpoint if args.midpoint is not None else euclid_number(args.exponent)
    print("Midpoint:", target)
    print("Inverse (m, mask, entry, ordinary bit, u, v, signed gain):", inverse(target, pts, rays))
    print("Closest in target phase (distance, midpoint, inverse):",
          nearest_in_phase(target, args.modulus, pts, rays))
