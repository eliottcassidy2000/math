"""Exact small replay of Rule 30 two-read gate transport for the single seed."""
from fractions import Fraction
from itertools import combinations
from math import comb


def require(test):
    if not test:
        raise ArithmeticError("Rule 30 gate identity failed")


def rows(limit):
    out = [{0}]
    for n in range(1, limit):
        old = out[-1]
        out.append({x for x in range(-n, n+1)
                    if ((x-1 in old) ^ ((x in old) or (x+1 in old)))})
    return out


def check(k):
    n = 1 << k
    history = rows(n)
    I, J = range(0, k, 2), range(1, k, 2)
    a, b = len(I), len(J)
    roots = n * comb(a, 2)
    total = signed = survivors = 0
    stop_sum = Fraction(0)
    for t in range(n):
        for i, ii in combinations(I, 2):
            times = [(t ^ (1 << i) ^ (1 << j), t ^ (1 << ii) ^ (1 << j)) for j in J]
            d = [1 - 2 * ((0 in history[x]) ^ (0 in history[y])) for x, y in times]
            signed += sum(u*v for u, v in combinations(d, 2))
            total += sum(d)**2
            remaining = Fraction(1)
            path = Fraction(0)
            # The omitted later factors have all signs positive.
            for r in range(1, n//2+1):
                before, gate = [], []
                for x, y in times:
                    p = history[x-r] if x >= r else set()
                    q = history[y-r] if y >= r else set()
                    u = (1-r in p) or (2-r in p)
                    v = (1-r in q) or (2-r in q)
                    impulse = r == 1 and (x == 0 or y == 0)
                    before.append(1 - 2 * ((-r in p) ^ (-r in q)))
                    gate.append(1 - 2 * (u ^ v ^ impulse))
                require(d == [z*w for z, w in zip(before, gate)])
                d = before
                if abs(sum(gate)) < b:
                    survive = Fraction(sum(gate)**2, b*b)
                    avg = []
                    for sign in (1, -1):
                        group = [z for z, w in zip(d, gate) if w == sign]
                        avg.append(Fraction(sum(group), len(group)))
                    path += remaining*(1-survive)*(Fraction(sum(d)**2, b*b) - avg[0]*avg[1])
                    remaining *= survive
            require(sum(d) == b)
            require(path+remaining == Fraction(sum(1 - 2 * ((0 in history[x]) ^ (0 in history[y]))
                                                         for x, y in times)**2, b*b))
            survivors += remaining
            stop_sum += path
    energy = Fraction(total, roots*b*b)
    require(energy == (survivors+stop_sum)/roots)
    require(energy == Fraction(1, b) + Fraction(b-1, b)*Fraction(signed, roots*comb(b, 2)))
    print(k, roots, energy, survivors/roots, stop_sum/roots)


if __name__ == "__main__":
    for width in range(4, 9):
        check(width)
