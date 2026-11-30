"""Exact dyadic-slope one-port profiles from two marked sides of a return star."""
from argparse import ArgumentParser
from itertools import combinations
from subprocess import check_output


def tournaments(n):
    if n < 2:
        yield [0] * n
        return
    for line in check_output(["gentourng", "-q", str(n)], text=True).splitlines():
        rows = [0] * n
        for digit, (i, j) in zip(line.strip(), combinations(range(n), 2)):
            a, b = (i, j) if digit == '1' else (j, i)
            rows[a] |= 1 << b
        yield rows


def ending_paths(rows):
    n = len(rows)
    dp = [[0] * n for _ in range(1 << n)]
    for i in range(n):
        dp[1 << i][i] = 1
    for subset, ends in enumerate(dp):
        for i, total in enumerate(ends):
            available = rows[i] & ~subset
            while total and available:
                bit = available & -available
                dp[subset | bit][bit.bit_length()-1] += total
                available ^= bit
    return dp


def profiles(rows):
    n = len(rows)
    if not n:
        yield 0, (1, 0, 0, 0, 1)
        return
    full = (1 << n) - 1
    ends = ending_paths(rows)
    starts = ending_paths([row ^ full ^ (1 << i) for i, row in enumerate(rows)])
    matrix = [[sum(ends[sub][i] * starts[full ^ sub][j] for sub in range(1, full))
               for j in range(n)] for i in range(n)]
    h = sum(ends[full])
    for mask in range(1 << n):
        incoming = [i for i in range(n) if not mask >> i & 1]
        outgoing = [i for i in range(n) if mask >> i & 1]
        p = sum(starts[full][j] + sum(row[j] for row in matrix) for j in outgoing)
        q = sum(ends[full][i] + sum(matrix[i]) for i in incoming)
        s = sum(ends[full][i] for i in outgoing)
        k = sum(starts[full][j] for j in outgoing) + h - s
        k += sum(matrix[i][j] for i in incoming for j in outgoing)
        yield mask, (h, p, q, s, k)


def dyadic(value):
    return value > 0 and (value & (value - 1)) == 0


def best_offset(order):
    left = []
    right = []
    for size in range(order - 1):
        ls, rs = {}, {}
        for rows in tournaments(size):
            for mask, (h, p, q, s, k) in profiles(rows):
                witness = (tuple(rows), mask)
                if dyadic(p):
                    ls.setdefault((p, h, k - p + s), witness)
                if dyadic(h + q):
                    rs.setdefault((h + q, h, k - h), witness)
        left.append(ls)
        right.append(rs)
    best = None
    for size, ls in enumerate(left):
        rs = right[order - 2 - size]
        for (p, h, term), a in ls.items():
            for (factor, h_right, extra), b in rs.items():
                offset = h_right * term + h * extra
                slope = p * factor
                entry = (offset, slope, a, b)
                if best is None or entry < best:
                    best = entry
    return best


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument('order', nargs='?', default=9, type=int)
    print(best_offset(parser.parse_args().order))
