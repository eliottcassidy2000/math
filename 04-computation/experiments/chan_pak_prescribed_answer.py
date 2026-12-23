"""Finite tests for the two-coordinate Chan-Pak construction. Requires gentourng."""
from itertools import combinations
from math import gcd, isqrt
from subprocess import check_output


def bits(s):
    while s:
        yield (s & -s).bit_length()-1
        s &= s-1


def strong(out):
    for i in range(len(out)):
        s = 1 << i
        while True:
            t = s
            for j in bits(s):
                t |= out[j]
            if t == s:
                break
            s = t
        if s != (1 << len(out))-1:
            return False
    return True


def counts(out):
    n = len(out)
    size = 1 << n
    paths = [1]*size
    start = [[0]*n for _ in range(size)]
    for s in range(1, size):
        for i in bits(s):
            r = s ^ (1 << i)
            start[s][i] = sum(start[r][j] for j in bits(r & out[i])) if r else 1
        paths[s] = sum(start[s])
    u = [0]*n
    f = 0
    for s in range(size):
        c = paths[(size-1) ^ s]
        f += paths[s]*c
        for i in bits(s):
            u[i] += start[s][i]*c
    return paths[-1], f, u


def read_code(n, code):
    out = [0]*n
    assert len(code) == n*(n-1)//2
    for (i, j), digit in zip(combinations(range(n), 2), code):
        if digit == "0":
            i, j = j, i
        out[i] |= 1 << j
    return out


def library():
    # Retain the stronger sufficient test gcd(H,P(2)) = 1 for G=1.
    ports = {(1, 1): ([0], 0)}
    for n in range(3, 9):
        for code in check_output(["gentourng", "-q", str(n)], text=True).split():
            out = read_code(n, code)
            if not strong(out):
                continue
            h, f, values = counts(out)
            if gcd(h, f) != 1:
                continue
            for root, u in enumerate(values):
                if gcd(h, u) == 1:
                    ports.setdefault((h, u), (out, root))
    return ports


def join(left, right):
    a, i = left
    b, j = right
    r = len(a)+1
    mask = (1 << len(b))-1
    out = [x | (1 << len(a)) | (mask << r) for x in a] + [mask << r]
    out += [(mask ^ x ^ (1 << k)) << r for k, x in enumerate(b)]
    out[i] ^= 1 << (r+j)
    out[r+j] |= 1 << i
    assert all(((out[i] >> j) ^ (out[j] >> i)) & 1
               for i, j in combinations(range(len(out)), 2))
    return out


def match(n, ports):
    # The straight box where the modulus exceeds the height error.
    def inside(h, u):
        return 46**2*n <= 10000*u*u <= 80**2*n and 2*h >= u
    pairs = []
    for h, u in ports:
        if not inside(h, u):
            continue
        b = n*pow(h, -1, 2*u) % (2*u)
        v = (n-h*b)//(2*u)
        if (b, v) in ports and inside(b, v):
            assert h*b+2*u*v == n
            pairs.append(((h, u), (b, v)))
    return pairs


def suffix_test():
    # Nontransitive exterior, all 8 contact sets, every pair of 5 suffix
    # positions, zero and nonzero values for all frozen coordinates.
    base = [2, 4, 1]
    cap = [x | (31 << 3) for x in base] + [256-(2 << i) for i in range(3, 8)]
    gf = counts(base)[:2]
    for w in range(8):
        def score(mask):
            u = w | (mask << 3)
            return counts([x | (0 if u >> i & 1 else 256)
                           for i, x in enumerate(cap)] + [u])[:2]
        table = [score(a) for a in range(32)]
        for i, j in combinations(range(5), 2):
            a, b = 1 << i, 1 << j
            for m in range(32):
                if m & (a | b):
                    continue
                for z in (1, 2):
                    diff = sum(sign * table[k][z-1] for k, sign in
                               [(m, 1), (m+a, -1), (m+b, -1), (m+a+b, 1)])
                    d = j-i-1
                    assert diff == -gf[z-1]*z**(4-d)*((z+1)**d+(z-1)**d)


if __name__ == "__main__":
    suffix_test()
    ports = library()
    print("distinct ports", len(ports))
    for p in [1009, 10007, 100003, 1000003]:
        assert all(p % i for i in range(2, isqrt(p)+1))
        for n in (p, 7*p):
            pairs = match(n, ports)
            print(n, len(pairs), pairs[:1], flush=True)
            if pairs:
                left, right = pairs[0]
                assert counts(join(ports[left], ports[right]))[0] == n

    # A two-vertex increase in the joined order clears the last finite miss.
    special = []
    for code in ("111000100010000000111110101101110000",
                 "111110110011110111001100010101100111"):
        out = read_code(9, code)
        assert strong(out)
        h, f, values = counts(out)
        assert gcd(h, f) == gcd(h, values[6]) == 1
        special.append((h, values[6]))
        ports[h, values[6]] = (out, 6)
    assert special == [(1319, 2062), (811, 1438)]
    assert tuple(special) in match(7000021, ports)
    assert counts(join(*(ports[key] for key in special)))[0] == 7000021
    print("order 19 direct Hamilton count", 7000021)
