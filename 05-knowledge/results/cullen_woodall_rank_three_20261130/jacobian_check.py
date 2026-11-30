"""Exact checks for the rational twists and their primitive graph witnesses."""
from fractions import Fraction
from math import gcd, isqrt, lcm


POINTS = [(7, 25, 120), (65, -25, 300), (65, -16, 252), (455, -441, 2352)]
EXPECTED = [(113, 337, 463, 120), (7, 97, 137, 12),
            (1889, 4481, 6049, 504), (3967, 4097, 4223, 48)]


def check(condition, message):
    if not condition:
        raise ValueError(message)


def graph_certificate(d, x, y):
    check(y * y == x ** 3 - d * d * x, 'source point')
    roots = [abs(Fraction(v, 2 * y)) for v in
             (x*x - 2*d*x - d*d, x*x + d*d, x*x + 2*d*x - d*d)]
    scale = lcm(*(q.denominator for q in roots))
    a, b, c = [int(q * scale) for q in roots]
    check(gcd(a, b, c, scale) == 1, 'primitive scale')
    delta = d * scale ** 2
    check(b*b - a*a == c*c - b*b == delta, 'arithmetic progression')
    pins = [4*t*t - 1 for t in (a,b,c)]
    check(1 < pins[0] < pins[1] < pins[2], 'distinct graph vertices')
    check(all(isqrt(t + 1) ** 2 == t + 1 for t in pins), 'square-sum edges')
    slope = Fraction(3*x*x - d*d, 2*y)
    check(slope*slope - 2*x == Fraction(b*b, scale*scale), 'group-law double')
    return a, b, c, scale


def successive_multiples(d, x0, y0, count):
    x, y = Fraction(x0), Fraction(y0)
    for n in range(1, count + 1):
        yield x, y
        slope = ((3*x*x - d*d) / (2*y) if n == 1
                 else (y-y0) / (x-x0))
        new_x = slope*slope - x - x0
        x, y = new_x, slope*(x - new_x) - y


def scan_by_graph(height):
    # Every positive even square-root neighbor of vertex 1 in the prefix.
    cap = isqrt((height + 1) // 4)
    classes = {d: set() for d in (1, 7, 65, 455)}
    for a in range(1, cap):
        for c in range(a + 1, cap + 1):
            twice_center = a*a + c*c
            if twice_center % 2:
                continue
            b = isqrt(twice_center // 2)
            if 2*b*b != twice_center:
                continue
            delta = c*c - b*b
            for d, certificates in classes.items():
                scale = isqrt(delta // d)
                if delta == d * scale*scale and gcd(a, b, c, scale) == 1:
                    certificates.add((a, b, c, scale))
    return classes


def scan_by_denominator(height, d):
    cap = isqrt((height + 1) // 4)
    certificates = set()
    for scale in range(1, isqrt(cap*cap // (2*d)) + 1):
        delta = d * scale*scale
        for b in range(isqrt(delta) + 1, isqrt(cap*cap - delta) + 1):
            if gcd(scale, b) != 1:
                continue
            a, c = isqrt(b*b - delta), isqrt(b*b + delta)
            if a*a == b*b - delta and c*c == b*b + delta:
                certificates.add((a, b, c, scale))
    return certificates


if __name__ == '__main__':
    for point, expected in zip(POINTS, EXPECTED):
        certificate = graph_certificate(*point)
        check(certificate == expected, 'listed certificate')
        print(point, certificate)
    height = 1_000_000
    for d, certificates in scan_by_graph(height).items():
        check(scan_by_denominator(height, d) == certificates, 'independent scan')
        print('prefix', height, 'class', d, sorted(certificates))

    labels = []
    for x, y in successive_multiples(7, 25, 120, 6):
        quad = graph_certificate(7, x, y)
        check(quad == graph_certificate(7, x, -y), 'Kummer sign')
        labels.append(4 * quad[2]**2 - 1)
    check(len(set(labels)) == 6, 'distinct multiples')
    print('first six pin sizes in bits', [v.bit_length() for v in labels])
