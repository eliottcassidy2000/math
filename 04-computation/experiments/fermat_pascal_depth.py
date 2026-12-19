"""Pascal-mask comparison across widths and actual rank on a single modulus."""
from fermat_trace_pair import check, direct_rank


def parity(x):
    return x.bit_count() & 1


def val(x):
    check(x > 0)
    return (x & -x).bit_length() - 1


def masks(n):
    ans = [1]
    for j in range(n):
        ans += [b * (1 + (1 << (1 << j))) for b in ans]
    return ans


def compare(n):
    k = 1 << n
    A = 1 << k
    P, W = A + 1, A*A
    U = masks(n)
    lifts = [1, W+1, P, P*(W+1)]
    check(sorted(u*v for u in U for v in lifts) == masks(n+2))

    def bit(x, p):
        y = x % p
        check(y != 0)
        return parity(y-1)

    def defect(z):
        return 1 ^ bit(z, P) ^ (sum(bit(v*z, W*W+1) for v in lifts) % 2)

    def delta(x):
        return sum(defect(x*u) for u in U) % 2

    def signed(x, p, family):
        return sum(parity((x*u % p - 1) ^ (3*x*u % p - 1)) for u in family) % 2

    if n <= 4:
        for x in range(1, A, 2):
            check(all(defect(u*x) == 0 for u in U))
        for c in range(3, A//2, 2):
            for d in U:
                expected = val(c+1) ^ val(c-1) if d == 1 else val(c-1)*int(c % d <= 1)
                check(defect(((A-1)//d)*(A+c)) == expected % 2)
        V = masks(n+2)
        first = next(x for x in range(1, A) if signed(x, P, U) != signed(x, W*W+1, V))
        check(first == (A+5)//3)
        print("exhaustive first disagreement", n, first)

    if n >= 3:
        power, j = 1, 0
        while 3*power <= A//16:
            power *= 3
            j += 1
        c = 5 + 8*(((-A-5)*pow(8, -1, power)) % power)
        s = (A+c)//power
        check(c < A//2 and s*power == A+c and s % 2 and s < 72)
        V = masks(n+2)
        for t in range(j):
            x = s*3**t
            check(signed(x, P, U) ^ signed(x, W*W+1, V) == int(t == j-1))
        print("index, short start, first different time", n, s, j-1)
        check(delta(A+5) == 1)


def one_width(n):
    k = 1 << n
    A = 1 << k
    P = A**4+1
    J = (1 << (k//2))+1
    power, j = J, 0
    while 3*power <= A//16:
        power *= 3
        j += 1
    c = 5 + 8*(((-A-5)*pow(8, -1, power)) % power)
    s = (A+c)//power
    check(s*power == A+c and s % 2 and s < 72 and j > 0)
    # One copy of the factor J is already present in every affected mask.
    labels = [a*J if a % J == 0 else a for a in masks(n+2)]
    x = s
    for t in range(j):
        bit = sum(parity((a*x % P-1) ^ (3*a*x % P-1)) for a in labels) % 2
        check(bit == int(t == j-1))
        x *= 3
    print("single index, start, certified rank at least", n+2, s, j)


def index_33():
    # Keep a shared exponent for the two endpoints of a positive interval.
    j = 677455661
    lo = hi = 1
    exponent = 0
    for bit in bin(j)[2:]:
        mult = 3 if bit == "1" else 1
        lo, hi = mult*lo*lo, mult*hi*hi
        shift = max(0, hi.bit_length()-64)
        lo, hi = lo >> shift, (hi+(1 << shift)-1) >> shift
        exponent = 2*exponent+shift
    check((lo, hi, exponent) == (13847543156468841875, 13847543156490335352, 1073741755))
    check(42*hi < 1 << ((1 << 30)-exponent) < 43*lo)
    check(47*pow(3, j, 8) % 8 == 5)
    print("index 33, start 47, block side, dyadic bounds", j, lo, hi, exponent)


def ranks(n):
    k = 1 << n
    P = (1 << k) + 1
    N = (P-1)//(2*k)
    U = masks(n)
    H = {pow(2, j, P) for j in range(2*k)}
    J = 1 + (1 << (k//2))
    T = []
    for i in range(n-1):
        a = 1 << i
        f = 1 + (1 << a)
        order = next(t for t in range(1,N+1) if pow(f, t, P) in H)
        check(order >= max(2*k//a, 4*a))
        check(pow(f, order//2, P) in {J*h % P for h in H})
        T.append(order)
    expected = N - sum(N//t for t in T)
    lower, full = 0, 0
    x = 1
    for t in range(N):
        reads = [parity((u*x % P-1) ^ (3*u*x % P-1)) for u in U]
        lower |= (sum(reads[:k//2]) % 2) << t
        full |= (sum(reads) % 2) << t
        x = 3*x % P
    r, s = direct_rank(lower, N), direct_rank(full, N)
    check((r, s) == (expected, expected-N//2))
    print("index, orders, lower rank, full rank", n, T, r, s)


if __name__ == "__main__":
    index_33()
    for index in range(2, 10):
        compare(index)
    for index in range(4, 10):
        one_width(index)
    for index in (3, 4):
        ranks(index)
