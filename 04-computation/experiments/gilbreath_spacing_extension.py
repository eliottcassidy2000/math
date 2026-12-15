"""Integer extension check, Python 3.10+, NumPy."""
from itertools import product
import numpy as np


def advance(w, x):
    v = [x]
    for h in w:
        v.append(abs(v[-1]-h))
    return tuple(v)


def pack(w, t):
    n = len(w)
    p = [0] * (n+1)
    for i in range(n-1, -1, -1):
        p[i] = 1 + p[min(i+t, n)] if w[i] else p[i+1]
    return p


def admissible(w, p):
    return all(x <= 1+p[i+1] for i, x in enumerate(w))


def check(test):
    if not test:
        raise ArithmeticError()


def frontier(w, cap):
    def valid(t):
        p = pack(w, t)
        return 1+p[0] >= cap and admissible(w, p)
    a, b = 0, len(w)+1
    while b-a > 1:
        m = (a+b)//2
        if valid(m):
            a = m
        else:
            b = m
    check(valid(a) and not valid(b))
    return a, 1+pack(w, a)[0]


def edges(limit):
    sieve = np.ones(limit+1, dtype=bool)
    sieve[:3] = False
    sieve[4::2] = False
    for i in range(3, int(limit**0.5)+1, 2):
        if sieve[i]:
            sieve[i*i::2*i] = False
    primes = np.flatnonzero(sieve)
    check(primes[-1] == limit)
    g = np.diff(primes)//2
    w = []
    while max(g) > 1:
        w.append(int(g[-1]))
        check(g[0] <= 1)
        g = np.abs(np.diff(g))
    # On a binary row, the remaining right edge is the reversed Pascal transform.
    tail = np.zeros(1 << (len(g)-1).bit_length(), dtype=np.uint8)
    tail[:len(g)] = g[::-1]
    for b in range(len(tail).bit_length()-1):
        h = 1 << b
        blocks = tail.reshape(-1, 2*h)
        blocks[:, h:] ^= blocks[:, :h]
    return tuple(w + tail[:len(g)].tolist())


def main():
    tests = 0
    for n in range(1, 8):
        for w in product(range(4), repeat=n):
            for j in range(1, 6):
                p = pack(w, j)
                if not admissible(w, p):
                    continue
                for x in range(p[0]+2):
                    v = advance(w, x)
                    tests += 1
                    check(v[-1] <= 1)
                    if j > 1:
                        q = pack(v, j-1)
                        check(admissible(v, q) and q[0] >= p[0])
    print('one-step tests', tests)
    for t in (1, 2, 4, 8, 16, 32):
        for h in range(3, 20):
            w = (1,) * (t*(h-2))
            for i in range(t-1):
                w = advance(w, 0)
            check(advance(w, h)[-1] == 2)
    for p, caps in [(38873, (36,64)), (84047, (36,64)), (1742563, (65,80,100,128,256,512))]:
        w = edges(p)
        print(p, len(w), max(w), [(h, *frontier(w,h)) for h in caps])


if __name__ == '__main__':
    main()
