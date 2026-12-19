"""Binary Newton degrees, possible last changes and a prime-wheel example."""
from fractions import Fraction
from math import isqrt


def free_degrees(n, unlocked):
    # Pad to a binary cube with unrestricted values outside the given word.
    size = 1 << (n-1).bit_length()
    a = [i in unlocked or i >= n for i in range(size)]
    h = size//2
    while h:
        for b in range(0, size, 2*h):
            for i in range(b, b+h):
                a[i], a[i+h] = a[i] and a[i+h], a[i] or a[i+h]
        h //= 2
    return {i for i in range(n) if a[i]}


def degree(n, mask):
    j = -1
    for t in range(n):
        if mask & 1:
            j = t
        mask ^= mask >> 1
    return j


def history(n, word):
    # Top bit of output is the apex, then the odd-parent decisions,
    # finally the first vertex to distinguish a word from its complement.
    rows = [word]
    for _ in range(n-1):
        rows.append(rows[-1] ^ (rows[-1] >> 1))
    if not rows[-1] & 1:
        return None
    x = 0
    bits = 1 << (n-1) | (word & 1)
    for j in range(n-2, 0, -1):
        a, b = (rows[j] >> x) & 1, (rows[j] >> (x+1)) & 1
        assert a != b
        x += b
        bits |= b << j
    return bits


def binary_check():
    masks = pairs = branches = 0
    for n in range(2, 11):
        d = [degree(n, a) for a in range(1 << n)]
        hist = {a: h for a in range(1 << n) if (h := history(n,a)) is not None}
        assert len(hist) == len(set(hist.values())) == 1 << (n-1)
        for a, u in hist.items():
            for b, v in hist.items():
                if b < a:
                    assert (u ^ v).bit_length()-1 == d[a ^ b]
                    pairs += 1
        for j in range(n):
            w = sum((i & j) == j for i in range(n))
            assert w == min(a.bit_count() for a, k in enumerate(d) if k == j)
            assert w * 2**j.bit_count() >= n-j
        base = next(iter(hist))
        for m in range(1 << n):
            unlocked = {i for i in range(n) if (m >> i) & 1}
            deg = free_degrees(n, unlocked)
            assert len(deg) == len(unlocked)
            assert all(j | i in deg for j in deg for i in range(n) if (i | j) < n)
            possible, words = set(), []
            a = m
            while True:
                if a:
                    possible.add(d[a])
                if (base ^ a) in hist:
                    words.append(hist[base ^ a])
                if not a:
                    break
                a = (a-1) & m
            assert deg == possible
            for j in range(n-1):
                old = {v >> (j+1) for v in words}
                new = {v >> j for v in words}
                assert len(new) == len(old) * (1 + (j in deg))
                branches += len(old)
            masks += 1
    print('masks, history pairs, prefix tests', masks, pairs, branches)


def primes(limit):
    sieve = bytearray([1])*(limit+1)
    sieve[:2] = bytes(2)
    for p in range(2, isqrt(limit)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes((limit-p*p)//p+1)
    return [p for p, ok in enumerate(sieve) if ok]


def local_control():
    # X on row 8 of the consecutive-prime example in the companion file.
    from gilbreath_dodge_locations import prime

    q = [a for a in range(12275021753, 12275021834, 2) if prime(a)]
    assert len(q) == 10
    bins = [(p+1)//6 for p in q]
    odd, valid = [], []
    for m in range(1 << len(q)):
        y = [6*b - 1 + 2*((m >> i) & 1) for i,b in enumerate(bins)]
        if any(p % 5 == 0 for p in y) or any(a >= b for a,b in zip(y,y[1:])):
            continue
        rows = [[(b-a)//2 for a,b in zip(y,y[1:])]]
        for _ in range(8):
            r = rows[-1]
            rows.append([abs(b-a) for a,b in zip(r,r[1:])])
        if rows[-1][0] % 2:
            changes = tuple(i for i in range(len(q)) if q[i] != y[i])
            odd.append(changes)
            for k in range(1,9):
                if all(h % 3 == 1 for h in rows[k-1]):
                    valid.append((changes,k))
    assert set(odd) == {(), (3,), (7,), (3,7)}
    assert valid == [((),2)]
    print('odd histories, unique (flipped sites, entrance)', len(odd), valid)


def wheel_check():
    wheel = primes(359)[2:]
    f = Fraction(1)
    for p in wheel:
        assert 4*f >= 1
        f *= Fraction(p-2, p-1)
    assert 4*f < 1
    print('last prime, limiting fraction', wheel[-1], float(f))
    tape = primes(4_000_000)[2:]  # starts at 5
    for width in range(12,18):
        n = 1 << width
        b = 1 << 17
        while sum(q % 4 == 3 for q in tape[b:b+n]) % 2 == 0:
            b += 1
            assert b+n <= len(tape)
        block = tape[b:b+n]
        # Test each bin independently, ignoring even order obstructions.
        u = set()
        for i,q in enumerate(block):
            alt = q+2 if q % 6 == 5 else q-2
            if all(alt % p for p in wheel):
                u.add(i)
        d = free_degrees(n,u)
        assert len(d) == len(u) and n-1 in d and 0 not in d
        print('N, first, last, unlocked, first free, min popcount, <N/2',
              n, block[0], block[-1], len(u), min(d),
              min(j.bit_count() for j in d), sum(j < n//2 for j in d))


if __name__ == '__main__':
    binary_check()
    local_control()
    wheel_check()
