"""Letter masks and a finite check of the equal-weight edit argument."""
from fractions import Fraction
from functools import reduce
from itertools import combinations
from math import comb

from chan_pak_primitive_port_growth import ONE, join, profile


def append(a, b):
    return [x | (((1 << len(b)) - 1) << len(a)) for x in a] + [
        x << len(a) for x in b]


def height(letter):
    g, _, p, _, s, _, e = letter
    return g + p - s - e


def validate():
    c = [2, 12, 9, 1]
    i = profile(append(append([0], c), [0]), 4)
    j = profile(append(append([0], [0]), c), 2)
    assert i == (5, 128, 14, 113, 0, 5, 0)
    assert j == (5, 128, 32, 113, 0, 5, 0)
    assert i == join(join(ONE[0], profile(c, 2)), ONE[0])
    assert j == join(join(ONE[0], ONE[1]), profile(c, 0))
    print("profiles", i, j)

    prefix = join(ONE[1], ONE[0])
    for r in range(1, 10):
        baseline = [i] * r
        for tail in [ONE[0], ONE[1], i, j, prefix]:
            ref = reduce(join, [prefix] + baseline + [tail])
            c0 = Fraction(-113, 123)
            q = Fraction(tail[3], tail[0])
            readings = set()
            for chosen in combinations(range(r), r // 2):
                word = [j if d in chosen else i for d in reversed(range(r))]
                out = reduce(join, [prefix] + word + [tail])
                assert out[0] == ref[0] and out[1] == ref[1] and out[3] == ref[3]
                expect = Fraction(18, 5) * sum(
                    1 + c0 + Fraction(128, 5)**d * (q - c0) for d in chosen)
                assert Fraction(height(out) - height(ref), out[0]) == expect
                readings.add(height(out))
            assert len(readings) == comb(r, r // 2)

    # Force the second string to be inactive at a real prime.
    p, r = 2147483647, 4
    fixed = (-113 * pow(123, -1, p)) % p
    assert 2 * 128**r < p
    tail = reduce(join, [ONE[1 - int(b)] for b in reversed(bin(fixed)[2:])])
    assert tail[0] == 1 and tail[3] == fixed
    words = [reduce(join, [j if d in chosen else i for d in range(r)])
             for chosen in combinations(range(r), r // 2)]
    for left in words:
        values = {height(reduce(join, [prefix, left, ONE[1], right, tail])) % p
                  for right in words}
        assert len(values) == 1
    for right in words:
        values = {height(reduce(join, [prefix, left, ONE[1], right, tail])) % p
                  for left in words}
        assert len(values) == len(words)
    print("equal-weight edits through length 9 and inactive second string OK")


if __name__ == "__main__":
    validate()
