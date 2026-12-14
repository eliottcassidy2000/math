"""Period filters on unpaid Gilbreath paths. Run python3 -B gilbreath_periodic_turns.py."""
from itertools import product
from math import ceil


def divide(a, b):
    q = 0
    while a.bit_length() >= b.bit_length():
        j = a.bit_length() - b.bit_length()
        q ^= 1 << j
        a ^= b << j
    return q, a


def lcm(a, b):
    u, v = a, b
    while v:
        u, v = v, divide(u, v)[1]
    q, rem = divide(a, u)
    assert not rem
    out = 0
    while q:
        if q & 1:
            out ^= b
        q >>= 1
        b <<= 1
    return out


def delta(k):
    return sum(1 << j for j in range(k+1) if j & k == j)


def gate(k, left):
    return delta(k) ^ (1 << left)


def bank(limit):
    q = 1
    for k in range(2, limit+1):
        for a in range(1, k):
            q = lcm(q, gate(k, a))
    return q


def sample(word, mask, offset=0):
    return ((word >> offset) & mask).bit_count() & 1


def extend(steps):
    """Return the unique binary strip with apex 1, all siblings 0.
    A one expands to the left. Bit zero is the left edge.
    """
    word = 1
    for k, left in enumerate(steps, 1):
        word <<= left
        if not sample(word, delta(k)):
            word ^= 1 << (0 if left else k)
    return word


def short_period(w, limit):
    return any(w[k:] == w[:-k] for k in range(1, min(limit,len(w))+1))


def run():
    B = 16384
    print("K degree filtered_min disjoint_min")
    for k in (1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 16, 20, 24, 28, 32):
        q = bank(k)
        assert q.bit_count() & 1 and q & 1
        d = q.bit_length()-1
        minimum = max(0, ceil((B-d)/2)-1)
        print(k, d, minimum, ceil(minimum/(d+2)))
    motifs = pairs = 0
    for k in range(2, 11):
        for motif in product((0, 1), repeat=k):
            a = sum(motif)
            if a in (0, k):
                continue
            top = extend(motif*3)
            assert not any(sample(top, gate(k, a), i) for i in range(2*k+1))
            motifs += 1
        for a in range(1,k):
            lead = (1,)*(a-1)+(0,)*(k-a-1)
            x,y = (extend((lead+end)*2) for end in [(0,1),(1,0)])
            # On the full 2k+1 strip the first period's start is a positions from the left.
            assert (x ^ y) >> a & ((1 << (k+1))-1) == (1 | (1 << k))
            pairs += 1
    print("repeated mixed motifs and swap pairs", motifs, pairs)
    # At each K check the single affected delayed reading on every binary strip
    # with a zero-skip route (unique for odd apex), including straight strips.
    for k in (1,2,3,4):
        q = bank(k)
        d = q.bit_length()-1
        if d > 18:
            continue
        successes = charged = 0
        for path in product((0,1), repeat=d+2):
            signal = sample(extend(path),q,1)
            if short_period(path,k):
                assert signal == 0
                successes += 1
            charged += signal
        print("K, windows, periodic, charged", k,1<<(d+2),successes,charged)


if __name__ == "__main__":
    run()
