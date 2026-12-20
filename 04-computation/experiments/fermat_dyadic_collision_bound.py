"""Exact small actual predecessors, including the complemented seam."""
from itertools import groupby


def check(ok):
    if not ok:
        raise ArithmeticError('dyadic collision check failed')


def centered(x, p):
    r = x % p
    return r-p if 2*r > p else r


def read(x, k):
    p = (1 << k)+1
    h = 1 << (k//2+8)
    bits = format(x-1, '0%db' % k)
    comp = bits.translate(str.maketrans('01', '10'))
    sequence = bits + comp + bits
    longest = max(sum(1 for _ in group) for _, group in groupby(sequence))
    heads = {}
    v = centered(x, p)
    anyhit = False
    for i in range(k):
        check((v < 0) == (bits[i] == '1'))
        if abs(v) <= h:
            anyhit = True
            if v & 1:
                heads[i] = v
        v *= 2
        if 2*v > p:
            v -= p
        if 2*v < -p:
            v += p
    check(bool(heads) == anyhit == (longest >= k//2-8))
    return longest, heads


def verify_window(x, k):
    p = (1 << k)+1
    events = {}
    lengths = []
    # Displacement x from the fixed point 1.
    z = (x+1) % p
    inv4 = pow(4, -1, p)
    for t in range(k//16+1):
        longest, loc = read(x, k)
        lengths.append(longest)
        for i, r in loc.items():
            events.setdefault(i, []).append((t, r))
            check(centered(pow(2, i+2*t, p)*(z-1), p) == r)
        z = (3*z+1)*inv4 % p
        x = (x*3) % p
    if k >= 256:
        check(len(events) <= 2)
        for chain in events.values():
            for (t, r), (u, s) in zip(chain, chain[1:]):
                check(u == t+1 and s == r*3)
        if len(events) == 2:
            i, j = events
            check(3*min((i-j) % k, (j-i) % k) > k)
    return (lengths[0], max(lengths)), events


def main():
    expected = [(7, 11), (6, 7), (6, 11), (7, 11),
                (11, 14), (12, 19), (10, 17), (19, 19)]
    for n, row in enumerate(expected, 5):
        k = 1 << n
        q = 1 << k
        y = pow(3, q//(8*k), q+1)
        check(pow(y, 4*k, q+1) != q)
        lengths, _ = verify_window(y, k)
        print(n, *lengths, k//2-8)
        check(lengths == row)
    for k in (256, 512, 1024):
        _, single = verify_window(1, k)
        check(list(single) == [0] and len(single[0]) == k//16+1)
        _, double = verify_window(1+(1 << (k//2)), k)
        check(set(double) == {0, k//2})
        check(all(len(chain) == 6 for chain in double.values()))
        print("controls", k, len(single[0]), [len(v) for v in double.values()])


if __name__ == '__main__':
    main()
