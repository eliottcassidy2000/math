"""Two marked triples of centers on the genuine delta grid, plus a finite averaging test."""
from itertools import accumulate
from math import isqrt

# delta in (30608/10^7,30609/10^7) by angle.out
X = 2**40
L, H = 1024, 2048
assert L**4 == X and H*10**7 < 30608*isqrt(X) < 30609*isqrt(X) < 2*H*10**7
v = [0, 1, 0, 0, 0, 1, 0, -1, 0, 0, 0, -1]
V = list(accumulate(v))
assert V[-1] == 0
for d in range(12):
    R = lambda j: int(j % 12 in (3, 5, 9))
    assert R(d) + R(5*d) - R(7*d) - R(35*d) == v[d]


def middle(y, h):
    """Split into two thin rectangular strips and at most one corner."""
    Y = isqrt(y-h)
    assert 2*h < Y+1
    small = large = 0
    for j in range(1, Y+1):
        a, b, c = (y-h)//j, y//j, (y+h)//j
        term = v[j % 12]*(2*b-a-c) + 2*V[b % 12]-V[a % 12]-V[c % 12]
        if j <= L:
            small += term
        else:
            large += term
    n = (Y+1)**2
    corner = v[(Y+1) % 12]*(int(n <= y) - int(y < n <= y+h))
    assert abs(small+corner) <= 5*L+1
    return large, small, corner


def G(t):
    # One representative of every orbit under multiplication by i lies
    # in x>0, y>=0, including the axis with y=0.
    return sum(1+isqrt(t-x*x) for x in range(1, isqrt(t)+1))


def at_center(y):
    assert X <= y < 2*X and y % H == 0
    def disk(n):
        return G(n)+G(n//3)
    mid = disk(y)
    for h in (L, H):
        direct = 2*mid - disk(y-h) - disk(y+h)
        large, small, corner = middle(y, h)
        assert large+small+corner == direct
        print(y, h, large, small, corner, direct)


print("center h middle small corner disk_imbalance")
for center in (80*2**34, 2000*2**30):
    for offset in (-H, 0, H):
        at_center(center+offset)

# Sum-of-shifts identity (4) at every integer center in [1024,2048].
A = [0]*4097
for d in range(1, len(A)):
    for n in range(d, len(A), d):
        A[n] += v[d % 12]
A = list(accumulate(A))


def diff(y, k):
    return 2*A[y]-A[y-k]-A[y+k]


def numerator(y, k):
    return sum(diff(u, k) for u in range(y-k+1, y+k, 2))


for i in range(8):
    h = 2**i
    for y in range(1024, 2049):
        rhs = 2*numerator(y, h)
        for j in range(i):
            k = 2**j
            rhs += (h//k)*(2*numerator(y, k)-numerator(y-h, k)-numerator(y+h, k))
        assert 2*h*diff(y, h) == rhs
print("Exact dyadic averaging identity verified at 8 widths x 1025 centers.")
