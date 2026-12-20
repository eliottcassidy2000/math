"""First-round shift relations. All arithmetic below is exact."""
from math import gcd, isqrt, lcm
from fermat_phase_corrections import FACTORS, certify, check
from fermat_two_thirteens import prime_list


def order_three(p, index):
    certify(p)
    t = (p-1)//index
    check(index*t == p-1 and pow(3, t, p) == 1)
    check(all(pow(3, t//r, p) != 1 for r in prime_list(p) if t % r == 0))
    return t


def check_small_period(n):
    # When P is prime all nonzero frequencies are active. Test the
    # symmetric factor Z+Z^{-1} by powers in the cyclic group algebra.
    P = FACTORS[n][0]
    certify(P)
    check(P == 2**(2**n)+1)
    mask = (1 << P)-1

    def shift(f, s):
        s %= P
        return ((f << s) | (f >> (P-s))) & mask

    def power(t):
        f = 1
        while t:
            s = t & -t
            f = shift(f, s) ^ shift(f, -s)
            t -= s
        return f

    M = P-2
    check(power(M) == mask-1)
    for p in [3, 5, 17, 257]:
        if M%p == 0:
            certify(p)
            check(power(M//p) != mask-1)
    check(M == (3*5*17 if n == 3 else 3*5*17*257))
    print("index, period of symmetric factor", n, M)


def qr_columns(q, d):
    b = (q-1)//d
    root = pow(5, b, q)
    check(b*d==q-1 and b%2==0 and d%2==0)
    check(pow(2, b, q)==1 and pow(5, (q-1)//2, q)==q-1)
    check(len({pow(root, i, q) for i in range(d)})==d)
    squares = bytearray(q)
    for x in range(1, q):
        squares[x*x%q] = 1

    def entry(i, j):
        if i==j:
            return squares[b] ^ (j%2)
        return 1 ^ squares[(1-pow(root, (i-j)%d, q)) % q]

    columns = [sum(entry(i, j) << j for j in range(d)) for i in range(d)]
    # Compare with direct convolution at every output coset representative.
    # The x=0 output vanishes on each coset since b is even.
    index = {pow(root, i, q): i for i in range(d)}
    residues = [index[pow(x, b, q)] for x in range(1, q)]
    for j in range(d):
        y = pow(5, j, q)
        row = [0]*d
        for x, i in enumerate(residues, 1):
            row[i] ^= squares[(y-x)%q]
        check(all(row[i]==entry(i, j) for i in range(d)))
    columns.append(sum(1 << j for j in range(0, d, 2)))
    return columns


def check_controls():
    for n in (5, 6):
        p, q = sorted(FACTORS[n], reverse=(n==6))
        check(p*q == (1 << (1 << n))+1)
        check(order_three(p, 1) == p-1)
        t = order_three(q, 12 if n==5 else 56)
        check(pow(3, (q-1)//2, q)==1)
        print("index, p, q, floor sqrt(q)", n, p, q, isqrt(q))
        if n==5:
            check(p*p < q)
            continue
        check((q-1)==14*lcm(t, 2 << n))
        check(523**2<q<524**2)

        def syndrome(columns, support):
            result = 0
            for i in support:
                result ^= columns[i]
            return result

        cols = qr_columns(q, 14)
        minimum, best = q+1, []
        for mask in range(1, 1<<15):
            indices = [i for i in range(15) if (mask>>i)&1]
            if syndrome(cols, indices):
                continue
            size = (mask>>14)+(mask%16384).bit_count()*19584
            if size < minimum:
                minimum, best = size, []
            if size == minimum:
                best.append(indices)
        check(minimum == 58753 and len(best) == 7 and [0,5,9,14] in best)
        print("invariant minimum, number, first", minimum, len(best), best[0])
        cols = qr_columns(q, 34)
        check(syndrome(cols, [0,5,12,22,29,34])==0)
        check(1+(q-1)//34*5 == 40321)
        print("doubling-invariant witness", 40321)


if __name__ == "__main__":
    for i in (3, 4):
        check_small_period(i)
    check_controls()
