"""Which actual unit cycles receive the weight-two marks? Python 3.10+."""
from collections import Counter, defaultdict
from math import isqrt, lcm
from fermat_phase_corrections import FACTORS, CERT, certify, check


def prime_list(p):
    if p in CERT:
        # certify(p) checks that the listed primes exhaust p-1.
        return CERT[p]
    t = p-1
    result = []
    for i in range(2, isqrt(t)+1):
        if t % i == 0:
            result.append(i)
            while t % i == 0:
                t //= i
    if t > 1:
        result.append(t)
    return result


def run(n):
    k = 1 << n
    P = (1 << k) + 1
    J = 1 + (1 << (k//2))
    p, q = FACTORS[n]
    if n == 6:
        p, q = q, p
    check(p*q == P and p != q)
    for v in (p, q):
        certify(v)
    a, b, count = {5: (1, 12, 6), 6: (1, 56, 14),
                   7: (1, 16, 2), 8: (1, 6, 12)}[n]
    orders = [(p-1)//a, (q-1)//b]
    for v, t, index in zip((p,q), orders, (a,b)):
        check(t*index == v-1 and pow(3, t, v) == 1)
        check(all(pow(3, t//l, v) != 1 for l in prime_list(v) if t % l == 0))
    period = lcm(*orders)
    check((p-1)*(q-1) == 2*k*period*count)
    check((q-1) % count == 0)

    def color(r):
        if n == 8 and pow(r, (p-1)//2, p) == p-1:
            r *= 3
        return pow(r, (q-1)//count, q)

    if n == 8:
        check(pow(3, (q-1)//count, q) == q-1)
        check(pow(3, (p-1)//2, p) == p-1)
    check(color(2) == color(3) == 1 and color(J) == q-1)
    labels = defaultdict(list)
    for j in range(2,k-1):
        y = color(1+(1 << j))
        check(y and pow(y,count,q) == 1)
        labels[y].append(j)
    check(len(labels) == count)
    pairs = []
    halves = Counter()
    for y, sites in labels.items():
        z = pow(y,count//(count & -count),q)
        halves[min(z,q-z)] += len(sites)
        if 2*y < q:
            sites2 = labels[q-y]
            size = len(sites)+len(sites2)
            pairs.append(size)
            if size == 13:
                print("  13 at", y, "plus", sites, "minus", sites2)
    check(sorted(pairs) == {5:[8,8,13], 6:[4,6,6,8,10,13,14],
                            7:[125], 8:[35,37,37,38,48,58]}[n])
    check(sum(pairs) == k-3)
    print("index, root pair, all pairs, dyadic pairs", n,
          (len(labels[1]), len(labels[q-1])), sorted(pairs), sorted(halves.values()))
    # Exact binary tree conservation, including the two unmarked leaves.
    leaves = [color(1+(1 << j)) for j in range(k)]
    check(leaves[1] == leaves[-1] == 1)
    for j in range(1,k//2):
        check(leaves[j]*leaves[k-j] % q == leaves[k-2*j])
    for depth in range(n):
        z = 1
        for j in range(1 << depth, k, 2 << depth):
            z = z*leaves[j] % q
        check(z == q-1)


if __name__ == "__main__":
    for index in range(5,9):
        run(index)
