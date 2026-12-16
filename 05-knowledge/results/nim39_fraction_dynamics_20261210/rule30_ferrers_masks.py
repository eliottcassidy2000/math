"""Signed Zeckendorf masks and a physical Rule 30 sample. Python 3.10+."""
from itertools import combinations


def require(ok):
    if not ok:
        raise ArithmeticError("Zeckendorf certificate failed")


def fibonacci(n):
    f = [0, 1]
    for _ in range(n-1):
        f.append(f[-1]+f[-2])
    return f


def signed(w):
    a = b = 1
    for bit in w:
        a, b = (a-b if bit else a+b), a
    return a


def controls():
    f = fibonacci(20)
    cases = 0
    for n in range(19):
        low, high = [None]*(n+1), [0]*(n+1)
        legal = [z for z in range(1 << n) if not z & (z >> 1)]
        require(len(legal) == f[n+2])
        for w in range(1 << n):
            h = w.bit_count()
            s = signed((w >> t) & 1 for t in range(n))
            if n <= 10:
                require(s == sum((-1)**((w & z).bit_count()) for z in legal))
            low[h] = abs(s) if low[h] is None else min(low[h], abs(s))
            high[h] = max(high[h], abs(s))
            cases += 1
        for h in range(n+1):
            require(f[max(n-3*h+2, 0)] <= low[h] <= high[h] <= f[n-h+2])
            if n >= 3*h:
                require(low[h] == f[n-3*h+2])
            if h % 3 == 0:
                require(high[h] == f[n-h+2])
    print("all words", cases)


def physical():
    # 18 starts at Fibonacci addresses. Each mask has 257 positions.
    n = 257
    f = fibonacci(n+2)
    starts = f[2:20]
    rows = []
    row = 1
    for t in range(max(starts)+n+1):
        b = [(row >> (t+i)) & 1 if t+i >= 0 else 0 for i in range(-2, 3)]
        d, l, c, r, e = b
        rows.append((c, (1-c)*r, l*c, c*r, (d*l) ^ (r*e)))
        row = (row << 2) ^ (row | (row << 1))  # bit t+x encodes x
    require(all(z[2] == z[0]*(1-y[0]) for z, y in zip(rows, rows[1:])))
    groups = {"center": (0,), "visible": (1,), "west fall": (2,),
              "pair": (0, 1), "collisions": (2, 3, 4)}
    for tag, cols in groups.items():
        sums = []
        distances = []
        for u, v in combinations(starts, 2):
            z = 1
            h = 0
            for j in cols:
                w = [rows[u+i][j] ^ rows[v+i][j] for i in range(n)]
                z *= signed(w)
                h += sum(w)
            sums.append(z*z)
            distances.append(h)
        den = f[n+2]**(2*len(cols))
        require(sum(sums) > 0)
        digits = 0
        while sum(sums) * 10**(digits+1) <= len(sums)*den:
            digits += 1
        print(tag, "distance", min(distances), max(distances),
              "offdiag <= 10^-", digits, "pairs", len(sums))


if __name__ == "__main__":
    controls()
    physical()
