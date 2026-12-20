"""The quadratic test at F3, F4 and on the full F5 orbit word."""
from collections import Counter
import sys


def check(ok):
    if not ok:
        raise AssertionError("mixed carry check failed")


def prime(n):
    k = 1 << n
    P = (1 << k)+1
    L = (P-1)//(4*k)
    y = pow(3, L//2, P)
    h = lambda x: (x-1).bit_count() % 2
    q = lambda x: h(x) ^ h(y*x % P)
    R = lambda x: q(x) ^ q(y*y*x % P)
    reps = [pow(3, i, P) for i in range(2*L)]
    check(len({x*pow(2, j, P) % P for x in reps for j in range(2*k)}) == P-1)
    counts = []
    for sign in (0, 1):
        weights = Counter()
        for x in reps[sign:L//2:2]:
            v = [q(x*pow(y, j, P) % P) for j in range(4)]
            check(sum(v) in (1, 3))
            weights[sum(v)] += 1
        counts.append((weights[1], weights[3]))
        S = reps[sign::2]
        cubic = sum(q(x)*q(y*x%P)*q(y*y*x%P) for x in S)
        check(cubic == weights[3])
        for lag in (1, 2, 3):
            check(sum(q(x)*q(pow(y, lag, P)*x%P) for x in S) % 2 == 0)
    check(counts == {3: [(2,0),(0,2)], 4: [(121,135),(124,132)]}[n])
    # All multipliers modulo doubling, not only the multiplier 27.
    seq = [q(x) for x in reps]
    right = [R(x) for x in reps] * 2
    left = int(''.join(map(str, reversed(seq))), 2)
    right = int(''.join(map(str, reversed(right))), 2)
    for i in range(2*L):
        check((left & (right >> i)).bit_count() % 2 == i % 2)
    check(marked_changes(n, int((left & (right >> (3+L//2))).bit_count()%2)) == [1]*4)
    print("F", n, "weights 1,3 by sign", counts, "mixed shifts", 2*L)


def binary_gcd(a, b):
    while b:
        if a.bit_length() < b.bit_length():
            a, b = b, a
        a ^= b << (a.bit_length()-b.bit_length())
        if not a:
            return b
    return a


def marked_changes(n, initial):
    k = 1 << n
    P = (1 << k)+1
    y = pow(3, (P-1)//(8*k), P)
    a = pow(27, -1, P)
    orbit = lambda t: min(t*pow(2, j, P) % P for j in range(2*k))
    marked = (orbit(1), orbit(27))
    # Only these sites can see a flipped height.
    offsets = [1, y] + [27*pow(y, j, P)%P for j in range(1, 5)]
    sites = {orbit(r*pow(d, -1, P) % P) for r in marked for d in offsets}
    check(len(set(marked)) == 2 and a*27 % P == 1)

    def value(x, bits):
        def h(t):
            u = t % P
            return ((u-1).bit_count() ^ ((bits & 1) and orbit(u)==marked[0])
                    ^ ((bits >> 1) and orbit(u)==marked[1])) & 1
        return (h(x)^h(y*x)) & (h(27*y*x)^h(27*y*y*x)^h(27*y**3*x)^h(27*y**4*x))

    words = []
    for bits in range(4):
        change = sum(value(x, bits) ^ value(x, 0) for x in sites)%2
        words.append(initial ^ change)
    check(sum(words)%2 == (n==5))
    print("F", n, "four settings", words)
    return words


def full_five(file):
    header, products, prefix, stats, bits = open(file).read().splitlines()
    check(header == "orbits 67108864 q ones 33555154 odd four-blocks 33551014 D27 ones 33554821")
    check(len(bits) == 87245 and set(bits) == {'0', '1'})
    check(bits[:32] == prefix == "01100101010000000010101100011011")
    check(list(map(int, prefix)) == [int(v)%2 for v in products.split()])
    check(bits.count('1') == 43652 and bits.count('0') == 43593)
    check(max(map(len, bits.split('0'))) == 15 and bits[0] == '0')
    starts = [i for i in range(len(bits)) if bits.startswith(15*'1', i)]
    check(starts == [11319, 35806, 81579])
    check(binary_gcd((1 << len(bits)) ^ 1, int(bits[::-1], 2)) == 3)
    marked_changes(5, int(bits[(len(bits)+1)//2]))
    print(header)
    print(prefix)
    print(stats)
    print("longest starts", starts, "cyclic rank", len(bits)-1)


if __name__ == "__main__":
    prime(3)
    prime(4)
    if len(sys.argv) == 2:
        full_five(sys.argv[1])

