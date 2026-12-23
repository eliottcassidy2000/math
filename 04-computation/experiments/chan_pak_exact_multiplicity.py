"""Finite certificates for exact simultaneous p and 7p witnesses.

Feed the output of chan_pak_exact_multiplicity.cpp on standard input.
The tiny port checks use the same independent subset DP as the two-coordinate
note. The 415-digit prime uses PARI/GP isprime, not a pseudoprime test.
"""
from collections import Counter
from math import gcd, comb
from subprocess import check_output
import sys
from chan_pak_prescribed_answer import counts, strong, join


def constant_checks():
    atom = [2, 12, 9, 1]
    tail = [46, 60, 56, 48, 1, 16]
    right = [190, 188, 248, 80, 224, 200, 3, 72]
    right7 = [118, 60, 88, 113, 96, 68, 2]
    for t in (atom, tail, right, right7):
        assert strong(t)
        assert all(((t[i] >> j) ^ (t[j] >> i)) & 1
                   for i in range(len(t)) for j in range(i))
    assert counts(atom)[:2] == (5, 32)
    assert counts(tail)[:2] == (17, 224)
    for block, root, h, f, v in [(right, 5, 187, 3736, 312),
                                  (right7, 6, 77, 1048, 78)]:
        assert counts(block)[:2] == (h, f)
        assert counts(block)[2][root] == v
        assert gcd(h, f) == gcd(h, v) == 1
    for suffix, rt, j, scale in [([6, 4, 0], right, 5, 1),
                                  (tail, right7, 6, 7)]:
        # X is one singleton. Prepend one source as the named root.
        left = [(1 << (len(suffix)+2))-2, (1 << (len(suffix)+2))-4]
        left += [x << 2 for x in suffix]
        host = join((left, 0), (rt, j))
        assert strong(host)
        assert counts(host)[0] == scale*(187+4992*2)
    for block, root, factor in [(right, 5, 1), (right7, 6, 7)]:
        n = len(block)
        shifted = [x | (15 << n) for x in block] + [x << n for x in atom]
        a, f, u = counts(shifted)
        b, e, v = counts(block)
        assert (a, f, u[root]) == (5*b, 32*e, 32*v[root])
    print("ports, two direct hosts and both atom transfers passed")


def lower(f):
    # A guaranteed lower approximation to 10^9 times f^(-107/100).
    a, b = 0, 10**9
    while b-a > 1:
        m = (a+b)//2
        if m**100 * f**107 <= 10**900:
            a = m
        else:
            b = m
    return a


def alphabet():
    frequency = Counter({2: 1})
    movable = set()
    for line in sys.stdin:
        g, f, code = line.split()
        assert len(code) == 36
        frequency[int(f)] += 1
        if int(f) % 7 and gcd(int(g), 3736*1048) == 1:
            movable.add(int(g))
    bound = sum(v*lower(f) for f, v in frequency.items())
    print(sum(frequency.values()), bound, len(movable))
    assert len(movable) == 350
    assert sum(frequency.values()) == 26118
    assert bound > 10**9


def prime():
    p = 187*5**167 + 4992*2**1366
    assert len(str(p)) == 415
    script = 'default(parisizemax,1000000000);\nprint(isprime(' + str(p) + '));\n'
    assert check_output(["gp", "-fq"], input=script, text=True).strip() == '1'
    lower = (comb(698,167)+2)//3
    assert lower > 7*10**164
    print("415-digit prime proved, witnesses per lane >=", lower)


if __name__ == "__main__":
    constant_checks()
    alphabet()
    prime()
