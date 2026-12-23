"""Exact probes of the three-tenths theorem, using integer arithmetic throughout."""
import sys
from math import isqrt
sys.dont_write_bytecode = True
from chan_pak_packed_period import compile_cell, params
from chan_pak_consecutive_tripling import paths


def f(n):
    y = v = 0
    for bit in bin(n)[2:]:
        if bit == "0":
            y += v + (v & 1)
        v = 2*v + int(bit)
    return y


def lower(a, b):
    return 111+1280*a*b+287*a+353*b+29*(f(a)+f(b)+(a & 1)+(b & 1))


def graph(a, b, upper):
    left = [int(t) for t in bin(2*a)[2:]]
    right = [1-int(t) for t in bin(2*b)[2:][::-1]]
    core = [16, 5, 9, 19, 38, 15]
    if not upper:
        core[1] ^= 1 << 4
        core[4] ^= 1 << 1
    tags = left + [(35 >> i) & 1 for i in range(6)] + right
    n = len(tags)
    rows = [(1 << n)-(1 << (i+1)) for i in range(n)]
    for i, wins in enumerate(core):
        j = i+len(left)
        rows[j] = (wins << len(left)) | ((1 << n)-(1 << (6+len(left))))
    for i, tag in enumerate(tags):
        if not tag:
            rows[i] |= 1 << n
    return tuple(rows + [sum(tag << i for i, tag in enumerate(tags))])


def proxy2(m, a):
    return 280+2560*a*(m-a)+603*a+735*(m-a)


def root(m, target2):
    # Return the integer on or immediately below the smaller real root.
    b = 2560*m-132
    disc = b*b-10240*(target2-280-735*m)
    if disc < 0:
        return None
    a = (b-isqrt(disc))//5120
    if proxy2(m, a) > target2:
        a -= 1
    return a


def near(N, modulus=1, residue=1):
    D = 1 << ((N.bit_length()-1)//10)
    P = 1 if modulus == 1 else 1 << params(modulus)[-1]
    reach = 4 if modulus == 1 else 60*P
    q = 29 if modulus % 29 == 0 else 1
    m = (isqrt(N//320)//D)*D-1
    while q > 1 and (111+353*m-residue) % 29:
        m += D
    for j in range(1, 501):
        m += q*D
        a = root(m, 2*N)
        if a is None:
            continue
        edge = (a//D)*D
        if not D//8 < a-edge < 7*D//8:
            continue
        y = 2*lower(a, m-a)-proxy2(m, a)
        a0 = root(m, 2*N-y)
        if a0 is None or not edge+reach < a0 < edge+D-reach:
            continue
        answers = []
        for start in (a0-reach, a0+reach//2):
            x, y = (start, m-start) if modulus == 1 else compile_cell(modulus, residue, m, start)
            h = lower(x, y)
            assert (h-residue) % modulus == 0 and x+y == m and x > 0 and y > 0
            answers.append(h)
        below, above = answers
        if below+2 < N < above:
            return j, max(N-below, above+2-N)
    raise ValueError("Short diagnostic range did not find a bracket")


if __name__ == "__main__":
    for a, b in [(1, 2), (2, 1), (3, 2), (2, 5)]:
        pair = [graph(a, b, u) for u in (False, True)]
        assert sum((x ^ y).bit_count() for x, y in zip(*pair)) == 2
        assert [paths(t) for t in pair] == [lower(a, b), lower(a, b)+2]
    print("Four graph pairs passed path DP")
    for d in (61, 63, 127, 257, 1024):
        checks = [near((1 << d)*v+offset) for v in (1, 3, 7) for offset in (-1, 0, 1)]
        print(d, "max line index, error bits", max(j for j, _ in checks),
              max(x.bit_length() for _, x in checks))
    for i in (31, 32):
        N = (1 << 30000)+23
        modulus = 2**i-1
        j, err = near(N, modulus, 23)
        print("K", 2*i-1, "line", j, "distance bits", err.bit_length())
        assert err < 1 << 12000
