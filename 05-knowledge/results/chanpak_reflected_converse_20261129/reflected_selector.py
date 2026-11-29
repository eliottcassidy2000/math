"""Choose a reflected unit-flip word with midpoint prescribed at 2, 3 and 11."""
from argparse import ArgumentParser
from fractions import Fraction
from functools import cache
from itertools import product
from pathlib import Path
import sys

PREVIOUS = Path(__file__).resolve().parent.parent / "pfaffian_pentagon_boundary_20261129"
sys.path.insert(0, str(PREVIOUS))
from reflected_ports import ports, flip_heights

BASES = (1, 2, 3, 4, 6, 9)


def invert_vandermonde():
    rows = [[Fraction(b**k) for b in BASES] + [Fraction(j == k) for j in range(1, 7)]
            for k in range(1, 7)]
    for i in range(6):
        pivot = rows[i][i]
        rows[i] = [x / pivot for x in rows[i]]
        for j in range(6):
            if i != j:
                scale = rows[j][i]
                rows[j] = [x - scale*y for x, y in zip(rows[j], rows[i])]
    return tuple(tuple(row[6:]) for row in rows)


INVERSE = invert_vandermonde()


@cache
def coefficients(u, v):
    heights = [flip_heights(*ports(u + (1,)*k + v))[0] + 1 for k in range(1, 7)]
    coeffs = [sum(x*y for x, y in zip(row, heights)) for row in INVERSE]
    assert all(c.denominator == 1 for c in coeffs)
    return tuple(map(int, coeffs))


def unit_part(coeffs, k, p, modulus):
    return sum(c * pow(b, k, modulus) for b, c in zip(BASES, coeffs) if b % p) % modulus


def profiles(max_length):
    """Discard redundant choices that move one-bits into the repeated block or add padding."""
    for length in range(max_length + 1):
        for split in range(length + 1):
            for w in product((0, 1), repeat=length):
                u, v = w[:split], w[split:]
                if u and (u[-1] or not u[0]):
                    continue
                if v and v[0]:
                    continue
                yield u, v


def atlas():
    found = {}
    for u, v in profiles(11):
        coeffs = coefficients(u, v)
        a, b, c, d, e, f = coeffs
        for t in range(10):
            if (c + 2*f*3**(t % 2)) % 8 != 4:
                continue
            if (b + 2*d*2**(t % 2)) % 3 == 0:
                continue
            slope = sum(h*pow(z, t, 11)*((pow(z, 10, 121)-1)//11)
                        for z, h in zip(BASES, coeffs))
            if slope % 11 == 0:
                continue
            addresses = tuple(unit_part(coeffs, t, p, q) for p, q in ((2, 32), (3, 3), (11, 11)))
            found.setdefault(addresses, (u, v, t))
        if len(found) == 528:
            break
    assert len(found) == 528
    return found


def lift(coeffs, target, t, powers):
    k = t
    step = 10
    for p, precision, initial in zip((2, 3, 11), powers, (5, 1, 1)):
        assert unit_part(coeffs, k, p, p**initial) == target % p**initial
        for n in range(initial, precision):
            modulus = p**(n+1)
            choices = [k+j*step for j in range(p)
                       if unit_part(coeffs, k+j*step, p, modulus) == target % modulus]
            assert len(choices) == 1
            k = choices[0]
            step *= p
    minimum_width = max(powers[0], powers[1], 1)
    if k < minimum_width:
        k += ((minimum_width-k+step-1)//step)*step
    modulus = 2**powers[0] * 3**powers[1] * 11**powers[2]
    assert sum(c*pow(b, k, modulus) for b, c in zip(BASES, coeffs)) % modulus == target % modulus
    return k, step


def word(s):
    return ''.join(map(str, s)) or 'empty'


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--target', type=int, default=2**60*(2**61-1))
    parser.add_argument('--powers', type=int, nargs=3, default=(60, 20, 11))
    args = parser.parse_args()
    if args.target % 2 or min(args.powers) < 0:
        parser.error("give an even target and nonnegative powers")
    table = atlas()
    print("base cells", len(table), "templates", len({(u,v) for u,v,t in table.values()}))
    # Finite checks of physical midpoint agreement beyond all six interpolation values.
    for u, v in {(u,v) for u,v,t in table.values()}:
        coeffs = coefficients(u, v)
        for k in (7, 8):
            actual = flip_heights(*ports(u + (1,)*k + v))
            predicted = sum(c*b**k for b,c in zip(BASES, coeffs))
            assert actual == (predicted-1, predicted+1)
    if args.target == 2**60*(2**61-1):
        candidates = []
        for u,v in {(u,v) for u,v,t in table.values()}:
            coeffs = coefficients(u,v)
            for width in range(max(1,36-len(u)-len(v)), 59-len(u)-len(v)):
                value = sum(c*b**width for b,c in zip(BASES, coeffs))
                candidates.append((abs(value-args.target), value, u,v,width))
        gap,value,u,v,width = min(candidates)
        assert gap
        candidate = tuple(map(int,"111101111111000000000010000000111111"))
        lo, hi = flip_heights(*ports(candidate))
        assert hi == lo+2 and lo+1-args.target == 438191209289698507158322410892
        print("atlas physical search",len(candidates), "nearest midpoint",value,
              "offset",value-args.target, "word",word(u),width,word(v))
    u,v,t = table[args.target % 32, args.target % 3, args.target % 11]
    coeffs = coefficients(u,v)
    k, period = lift(coeffs, args.target, t, args.powers)
    print("prefix, suffix, initial width",word(u), word(v), t)
    print("six coefficients", coeffs)
    print("width, further period", k, period)
