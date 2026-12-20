"""Finite checks for folded lags on a terminal parity cut."""
from itertools import product


def check(statement, *data):
    if not statement:
        raise AssertionError(data)


def rank(rows):
    pivots = {}
    for w in rows:
        while w:
            j = w.bit_length()-1
            if j not in pivots:
                pivots[j] = w
                break
            w ^= pivots[j]
    return len(pivots)


def fold(row):
    return [abs(x-y) for x, y in zip(row, row[1:])]


def multiply(a, b):
    result = 0
    while a:
        bit = a & -a
        result ^= b << (bit.bit_length()-1)
        a ^= bit
    return result


def power_delta(d):
    return sum(1 << j for j in range(d+1) if j & d == j)


def divide(p, q):
    result = 0
    while p.bit_length() >= q.bit_length():
        shift = p.bit_length()-q.bit_length()
        result ^= 1 << shift
        p ^= q << shift
    return result, p


def operators():
    count = excluded = 0
    for B in (2, 4, 8, 16, 32):
        for h in range(1, B):
            l = h & -h
            k = h//l
            for t in range(B):
                divisor = multiply(power_delta(t+1), 1+(1 << h))
                target = 1+(1 << (k*B))
                Q, remainder = divide(target, divisor)
                check((remainder == 0) == (B >= t+1+l))
                if remainder:
                    excluded += 1
                    continue
                check(multiply(Q, divisor) == target)
                check(Q.bit_length() <= k*B)
                check((Q.bit_count() % 2 == 0) == (B > t+1+l))
                count += 1
    print('exact divisions, nondivisions', count, excluded)


def source_checks():
    # Independent integer folds, wall and polynomial continuation of the parity.
    counts = {0: 0, 1: 0}
    lost = learned = 0
    for n in range(3, 10):
        for values in product((1, 2), repeat=n):
            rows = [list(values)]
            for _ in range(n-1):
                rows.append(fold(rows[-1]))
            active = [i for i, row in enumerate(rows) if row[0] % 2]
            if not active:
                continue
            s = max(active)
            start = n-s-1
            coeff = [row[0] % 2 for row in rows[:s+1]]
            for t in range(s):
                cut = rows[t][start:]
                for h in range(1, len(cut)):
                    l = h & -h
                    d = s-t-l
                    for e in (0, 1):
                        observed = [(a+b+e) % 2 for a, b in zip(cut, cut[h:])]
                        extended = []
                        for x in range(start, start+d+1):
                            parity = e
                            for j in range(t, s+1):
                                m = j-t
                                parity ^= coeff[j] * (((x & m) == m) ^
                                                      (((x+h) & m) == m))
                            extended.append(parity)
                        check(extended[:len(observed)] == observed)
                        check(len(extended)-len(observed) == h-l)
                        if d > 0:
                            top = extended
                            for _ in range(d):
                                top = fold(top)
                            check(top == [1])
                        if not any(observed) and any(extended):
                            lost += 1
                        if any(observed) and h != l:
                            learned += 1
                        counts[e] += 1
    check(lost and learned)
    print('cuts by baseline, lost-tail and visible nondyadic tests', counts, lost, learned)


def grids():
    cases = 0
    # Each finite parity word is continued periodically with dyadic period.
    # Check rank transfer on complete grids, with both possible baselines.
    for n in (4, 8, 16):
        for w in range(1 << min(n, 10)):
            f = [(w >> i) & 1 for i in range(n)]
            if n == 16:
                f[10:] = [f[i] ^ f[i+3] for i in range(6)]
            for B in (2, 4):
                def grid(row):
                    return [sum(row[i+j] << j for j in range(B))
                            for i in range(0, n, B)]
                F = grid(f)
                for h in range(1, B):
                    l = h & -h
                    k = h//l
                    A = [a ^ F[(i+k) % len(F)] for i, a in enumerate(F)]
                    g = f
                    for t in range(B-l-1):
                        g = [a ^ b for a, b in zip(g, g[1:]+g[:1])]
                        for e in (0, 1):
                            E = [a ^ b ^ e for a, b in zip(g, g[h:]+g[:h])]
                            check(rank(A) <= (k+1)*rank(grid(E)))
                            check(rank(F) <= k+rank(A))
                            cases += 1
    print('periodic grids', cases)


def filters():
    count = 0
    # J is a common root order for all degree <= 3 polynomials and
    # lags with odd part 1, 3 or 5.
    J = 3*3*5*7
    for h in (1, 2, 3, 4, 5, 6, 8, 10):
        for mask in range(1, 16, 2):
            op = sum(1 << (h*j) for j in range(4) if mask & (1 << j))
            for t in range(5):
                B = 1 << (op.bit_length()+t).bit_length()
                denom = multiply(op, power_delta(t+1))
                target = 1+(1 << (J*B))
                Q, rem = divide(target, denom)
                check(rem == 0 and Q.bit_count() % 2 == 0)
                check(multiply(Q, denom) == target)
                count += 1
    print('polynomial filters', count)


if __name__ == '__main__':
    operators()
    filters()
    source_checks()
    grids()
