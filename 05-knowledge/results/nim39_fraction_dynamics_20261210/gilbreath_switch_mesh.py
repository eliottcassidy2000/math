"""Exhaust the projection, then recover switches inside an actual anchored cone."""
from math import isqrt


def require(ok, data):
    if not ok:
        raise ArithmeticError(data)


def newton(samples):
    coeff = 0
    while samples:
        coeff |= (1 << (len(samples)-1)) if samples[0] else 0
        samples = [x ^ y for x, y in zip(samples, samples[1:])]
    return coeff


def evaluate(coeff, degree, x):
    return sum((coeff >> (degree-j)) & 1 for j in range(degree+1)
               if x & j == j) % 2


def projection():
    tests = restrictions = even = 0
    for m in range(11):
        period = 1 << m.bit_length()
        for word in range(1 << (m+1)):
            samples = [(word >> j) & 1 for j in range(m+1)]
            coeff = newton(samples)
            read = [evaluate(coeff, m, j) for j in range(period)]
            require(read[:m+1] == samples, (m, word))
            for H in (1, 2, 4, 8, 16):
                v, w = divmod(m, H)
                G = coeff & ((1 << (w+1))-1)
                for r in range(H):
                    col = samples[r::H]
                    for q in range(-max(1, period//H), max(1, period//H)):
                        y = read[(q*H+r) % period]
                        if not any(col):
                            expected = int((q & v) == v)*evaluate(G, w, r)
                            require(y == expected, (m, word, H, q, r))
                            restrictions += 1
                        if v % 2 and q % 2 == 0:
                            require(y == evaluate(newton(col[::2]), v//2, q//2),
                                    (m, word, H, q, r, 'even'))
                            even += 1
                tests += 1
    require(evaluate(newton([0, 0, 0, 0, 1]), 4, 5) == 1, 'background')
    print('word-width pairs', tests, 'unmarked reads', restrictions,
          'even lifts', even)


def prime_test():
    sieve = bytearray([1])*50000
    for i in range(2, isqrt(len(sieve)-1)+1):
        if sieve[i]:
            for j in range(i*i, len(sieve), i):
                sieve[j] = 0
    primes = [p for p in range(3, len(sieve)) if sieve[p]]
    gaps = [(b-a)//2 for a, b in zip(primes, primes[1:])]
    n = 4096
    t = 31
    rows = [gaps[:n+1]]
    for _ in range(t+1):
        row = rows[-1]
        rows.append([abs(a-b) for a, b in zip(row, row[1:])])
    def wall_parity(d):
        return sum(gaps[i] for i in range(d+1) if d & i == i) % 2
    s = next(j for j in reversed(range(n)) if wall_parity(j))
    u = n-s
    m = s-t-1
    J = [i for i in range(u, n-t) if rows[t+1][i] % 2]
    # Relative grid on the actual switch set. Test prescribed separated boxes.
    H = 2048
    R = 8
    B = H//R
    require(m & H, (m, H))
    occupied = {}
    for j in J:
        box = (j-u) % H // (B//R)
        occupied.setdefault(box, j)
    require(len(occupied) == R*R, 'grid')
    chosen = [occupied[i*(R+1)] for i in range(0, R, 2)]
    for d in reversed(range(t+1)):
        for j in chosen:
            require(rows[d+1][j] % 2 and u <= j <= n-d-1, ('cut', d, j))
            require(all(abs(j-k) >= B and (j-k) % B >= B//8
                        for k in chosen if j != k), ('distance', d, chosen))
        require(len(set(chosen)) == 4, 'merged')
        if d:
            chosen = [j if rows[d][j] % 2 else j+1 for j in chosen]
    print('prime endpoint', primes[n+1], 'n', n, 's', s, 'd', t,
          'switches', len(J), 'boxes', len(occupied), 'B', B,
          'disjoint columns at d=0', chosen)


if __name__ == '__main__':
    projection()
    prime_test()
