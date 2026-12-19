"""Finite algebra controls for terminal mixed phases and the three-subgrid bound."""
from math import comb
from random import Random


def check(ok):
    if not ok:
        raise ArithmeticError("failed algebra control")


def diff(row):
    return [a ^ b for a, b in zip(row, row[1:])]


def mixed(row, b):
    return {i % b for i in range(len(row) - b) if row[i] != row[i+b]}


def pascal(j, x):
    return int(x & j == j)


def terminal(v, w, b, word, offset):
    m = v*b+w
    f = [(word >> j) & 1 for j in range(m+1)]
    # Newton coefficients by direct inversion around the terminal start.
    coeff = []
    u = f
    while u:
        coeff.append(u[0])
        u = diff(u)
    row = diff(f)
    mixed_sets = []
    for _ in range(b):
        mixed_sets.append(mixed(row, b))
        row = diff(row)
    bad = mixed_sets[-1]
    for t, earlier in enumerate(mixed_sets):
        shifts = [j for j in range(b-t) if comb(b-1-t, j) % 2]
        propagated = {(r-j) % b for r in earlier for j in shifts}
        check(bad <= propagated)
        check(len(shifts) * 2**t.bit_count() == b)
    labels = {}
    missing = 0
    for r in range(b):
        if r in bad:
            continue
        a, slope = f[r], f[r] ^ f[r+b]
        def sample(q):
            return sum(x for j, x in enumerate(coeff) if pascal(j, q*b+r)) % 2
        c = sample(v) ^ a ^ (slope & (v % 2))
        check(r > w or c == 0)
        missing += c
        for q in range(-9, 11):
            check(sample(q) == a ^ (slope & (q % 2)) ^ (c & pascal(v, q)))
        labels[r] = a, slope, c
    # Larger widths and independently translated rank grids.
    for factor in (2, 4):
        width = b*factor
        words = set()
        for j in range(10):
            bits = []
            for l in range(width):
                q, r = divmod(j*width+l-offset, b)
                if r in labels:
                    a, slope, c = labels[r]
                    bits.append(a ^ (slope & (q % 2)) ^ (c & pascal(v, q)))
            words.add(tuple(bits))
        check(len(words) <= 4)
    return missing


def count_pairs(bits, d):
    width = 1 << d
    center = 2*(width-1)
    length = 2*center+1
    count = 0
    for _ in range(width):
        part = bits & ((1 << length)-1)
        folded = 0
        while part:
            folded |= part & ((1 << width)-1)
            part >>= width
        count += folded.bit_count()
        last = (bits >> center) & 1
        bits ^= bits >> 1
    if last:
        check(count >= 3**d)
        return count
    return 0


def prime_prefix():
    bound = 600000
    prime = bytearray([1]) * bound
    for p in range(2, int(bound**0.5)+1):
        if prime[p]:
            prime[p*p::p] = bytes((bound-1-p*p)//p + 1)
    f = [(p >> 1) & 1 for p in range(3, bound, 2) if prime[p]]
    n = 32768
    row = diff(f[:n+2])
    # In-place Pascal transform of the prefix of gap parities.
    wall = row[:n]
    step = 1
    while step < n:
        for j in range(n):
            if j & step:
                wall[j] ^= wall[j-step]
        step *= 2
    s = max(j for j in range(n) if wall[j])
    row = row[n-s:]
    totals = {}
    for t in range(256):
        b = t+1
        if b >= 8 and b & (b-1) == 0:
            direct = [x ^ y for x, y in zip(f[n-s:], f[n-s+b:])][:s+2-b]
            check(row == direct)
            totals[b] = len(mixed(row, b))
        row = diff(row)
    print("actual N, s, mixed phase counts", n, s, totals)


if __name__ == "__main__":
    rng = Random(917)
    tested = missed = 0
    for b, v in [(2, 3), (2, 4), (4, 3), (8, 7), (16, 15)]:
        for w in range(b):
            length = v*b+w+1
            for j in range((1 << length) if b == 2 else 48):
                word = j if b == 2 else rng.getrandbits(length)
                missed += terminal(v, w, b, word, rng.randrange(96))
                tested += 1
            # Isolate the unobserved high coefficient on every short column.
            check(terminal(v, w, b, ((1 << (w+1))-1) << (v*b), 9) == b-1-w)
    print("terminal words, nonzero missing coefficients", tested, missed)
    for d in range(8):
        width = 1 << d
        size = 5*(width-1)+1
        words = range(1 << size) if d <= 2 else (rng.getrandbits(size) for _ in range(512))
        live = [cnt for x in words if (cnt := count_pairs(x, d))]
        check(count_pairs(1 << (2*(width-1)), d) == 3**d)
        check(count_pairs(0, d) == 0)
        print("width, live controls, sharp impulse", width, len(live), 3**d)
    prime_prefix()
