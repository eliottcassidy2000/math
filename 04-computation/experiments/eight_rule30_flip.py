"""Exhaustive observability test using only adjacent 11s east of Rule 30."""
from functools import lru_cache
from itertools import product


def check(ok):
    if not ok:
        raise ArithmeticError("certificate failed")


def step(x, c, r):
    return ((2*x+c) ^ (x | x//2 | 128*r)) & 255


def collision(x):
    return x & (x >> 1)


T = [[(c, step(x, c, r)) for c, r in product(range(2), repeat=2)]
     for x in range(256)]
DELTA = [collision(p >> 8) ^ collision(p & 255) for p in range(65536)]
MASK = (46, 15, 63, 3, 59, 7, 46, 4, 8)


def successors(p):
    for c, a in T[p >> 8]:
        for d, b in T[p & 255]:
            yield (c ^ d), 256*a+b


def certificate(masks, verbose=False):
    # Backward filter on dates t+2,...,t+7.
    B = {p for p in range(65536) if not DELTA[p] & masks[8]}
    counts = [len(B)]
    for m in reversed(masks[3:8]):
        B = {s for s in range(65536) if not DELTA[s] & m
             and any(t in B for _, t in successors(s))}
        counts.append(len(B))
    # Forward filter on dates t-1 and t.
    start = [p for p in range(65536) if not DELTA[p] & masks[0]]
    A = {q for p in start for _, q in successors(p) if not DELTA[q] & masks[1]}
    if verbose:
        print("forward", len(start), len(A), "backward", *counts)
    for p in A:
        for i, q in successors(p):
            if not DELTA[q] & masks[2]:
                if any(i != j and r in B for j, r in successors(q)):
                    return False
    return True


@lru_cache(None)
def decode(obs):
    paths = {(x, 0) for x in range(256)}
    for k, (m, v) in enumerate(zip(MASK, obs)):
        paths = {(y, d ^ (c if k in (1, 2) else 0))
                 for x, d in paths if (collision(x) & m) == v for c, y in T[x]}
    result = {d for x, d in paths}
    check(len(result) == 1)
    return result.pop()


def seed():
    x = 1
    c, obs = [], []
    for t in range(4096):
        c.append((x >> t) & 1)
        obs.append(collision(x >> (t+1)))
        x = (x << 2) ^ (x | (x << 1))
    reconstructed = [1, 1]
    for t in range(1, len(c)-7):
        v = tuple(a & m for a, m in zip(obs[t-1:t+8], MASK))
        reconstructed.append(reconstructed[-1] ^ decode(v))
    check(reconstructed == c[:len(reconstructed)])
    print("seed bits from eastern products and two initial ones", len(reconstructed))


def deadlines():
    # In both controls the unrepresented eastern tail has zero products.
    a, b = 0, sum(1 << i for i in range(1, 80, 2))
    labels = []
    for u, v in zip("0100000", "1101100"):
        labels.append(collision(a) & 65535)
        check(collision(a) & 65535 == collision(b) & 65535)
        a = (2*a+int(u)) ^ (a | (a >> 1))
        b = (2*b+int(v)) ^ (b | (b >> 1))
    check(labels == [0, 0, 0, 1, 0, 4, 0])
    for j in (0, 1):
        s = [int(i % 3 == j) for i in range(-1, 5)]
        check(all(not (x*y) for x, y in zip(s, s[1:])))
        check(all((x ^ (y | z)) == 1 for x, y, z in zip(s, s[1:], s[2:])))


if __name__ == "__main__":
    check(certificate(MASK, True))
    for i, m in enumerate(MASK):
        for j in range(6):
            if m & (1 << j):
                check(not certificate(MASK[:i]+(m ^ (1 << j),)+MASK[i+1:]))
    print("every single deletion tested", sum(m.bit_count() for m in MASK))
    deadlines()
    seed()
