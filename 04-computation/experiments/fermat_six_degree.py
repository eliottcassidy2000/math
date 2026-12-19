"""Degree-61 certificate at F6. Prime and order data from fermat_two_thirteens.py."""
from itertools import combinations
from math import lcm


def main():
    k, q, omega = 64, 274177, 2009
    P = (1 << k) + 1
    p, rem = divmod(P, q)
    if not (rem == 0 and p == 67280421310721):
        raise AssertionError()
    d = 14
    if not (lcm(2*k, (q-1)//56) == (q-1)//d):
        raise AssertionError()
    powers = {pow(omega, i, q): i for i in range(7)}

    def label(x):
        t = pow(x, (q-1)//d, q)
        return 2*powers[t*t % q] + (1, q-1).index(pow(t, 7, q))

    if not ((label(2), label(3), label(1 + (1 << (k//2)))) == (0, 0, 1)):
        raise AssertionError()
    target = 0
    for j in range(2, k-1):
        target ^= 3 << (label(1 + (1 << j)) & ~1)
    if not (target == 0xc):
        raise AssertionError()

    def masks(n):
        return [bytearray((q + 7)//8) for _ in range(n)]

    def push(buf, index):
        buf[index//8] |= 1 << (index % 8)

    def packed(buffers):
        return [int.from_bytes(buf, "little") for buf in buffers]

    phase, phase_p, zeros = masks(d), masks(d), masks(k)
    for t in range(1, q):
        push(phase[label(t)], t)
        push(phase_p[label(p*t)], t)
        # Only coefficients missing bit zero will be queried.
        if t % 2:
            zero_bits = (P-2) ^ (p*t-1)
            while zero_bits:
                lowest = zero_bits & -zero_bits
                push(zeros[lowest.bit_length()-1], t)
                zero_bits ^= lowest
    phase, phase_p, zeros = map(packed, (phase, phase_p, zeros))
    full = (1 << q) - 1
    shifts = [pow(2, i, q) for i in range(k)]

    def parities(bits, classes):
        return sum(((bits & mask).bit_count() & 1) << i
                   for i, mask in enumerate(classes))

    def row(I):
        if not (0 in I):
            raise AssertionError()
        poly = 2  # z in the binary cyclic ring modulo z^q-1
        for i, h in enumerate(shifts):
            if i not in I:
                poly ^= ((poly << h) & full) | (poly >> (q-h))
        total = parities(poly, phase)
        allowed = full
        for i in I:
            allowed &= zeros[i]
        v = parities(allowed, phase_p)
        w = total.bit_count() & 1
        return (total ^ v) | (v << d) | (w << (2*d))

    # Fit the compression with the first two omitted bits fixed.
    reduced = {}
    null = [0]
    for j in range(1,32):
        t = row((0,1) if j == 1 else (0,1,j))
        mask = 1 << j
        while t and t.bit_length() in reduced:
            a, b = reduced[t.bit_length()]
            t, mask = t ^ a, mask ^ b
        if t:
            reduced[t.bit_length()] = (t,mask)
        else:
            null += [z ^ mask for z in null]
    out = 0
    t = target
    while t:
        a, b = reduced[t.bit_length()]
        t, out = t ^ a, out ^ b
    solutions = [out ^ v for v in null]
    proposed = sum(1 << i for i in (1,6,7,18,19,20,22,27,29,31))
    if not (proposed in solutions and len(solutions) == 16):
        raise AssertionError()
    if not (min((z >> 2).bit_count() for z in solutions) == 9):
        raise AssertionError()
    print("one affine face: fixed 0,1, parity of nine further bits")
    certificate = [(0, 2, 57), (0, 5, 35), (0, 1, 22), (0, 7, 23)]
    code = [row(I) for I in certificate]
    if not (code == [0x7eb902f, 0x1ad85504, 0x19e5fd31, 0x4d63816]):
        raise AssertionError()
    if not (code[0] ^ code[1] ^ code[2] ^ code[3] == target):
        raise AssertionError()
    unit = (1 << d)-1
    if not ((row((0, 1, 8, 17)) & unit).bit_count() % 2 == 1):
        raise AssertionError()
    pair = row((0, 1))
    if not (pair == unit << d):
        raise AssertionError()
    rows = {0, pair}
    for i, j in combinations(range(1, k), 2):
        if i <= min(j-i, k-j):
            v = row((0, i, j))
            rows.update((v, v ^ pair))

    basis = {}
    for x in rows:
        if not ((x & unit).bit_count() % 2 == 0 and x.bit_count() % 2 == 0):
            raise AssertionError()
        while x and x.bit_length() in basis:
            x ^= basis[x.bit_length()]
        if x:
            basis[x.bit_length()] = x
    if not (len(basis) == 27):
        raise AssertionError()
    if not (not any((x ^ y ^ target) in rows for x in rows for y in rows)):
        raise AssertionError()
    print(f"{len(rows)} rows after pair corrections, rank {len(basis)}, "
          f"minimum 4 rows, target {target:#x}")


if __name__ == "__main__":
    main()
