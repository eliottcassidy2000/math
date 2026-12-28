"""Selector arithmetic from torus-port-bridge. No path or tiling counts."""
from itertools import product
from math import gcd

G, F, L, R = 65, 249856, 999424, 30420
P0, P1 = 607199, 829535
DP, DE = P1-P0, 215504
K = 189 * 1597**2
M = K//9
C = (L-G)*DE + (G+R-L)*DP
q = G * pow(L, -1, M) % M
eps = (1, -1, 0, -1, 1, -1, 0, -1, 1, -1, -1, 0, -1, 0, 1, 1, 0, 1, 1)


def signatures(start, n):
    """Each value includes the signed weight and signed moment."""
    weights = [pow(q, i, M) for i in range(start, start+n)]
    for e in product((-1, 0, 1), repeat=n):
        yield e, sum(e), sum(i*j for i, j in zip(e, weights)) % M


def searches():
    # Test every length-19 signed difference, including zeros at both ends.
    # Splitting 9+10 leaves exactly 3^9 + 3^10 entries to generate.
    left = {}
    for e, w, y in signatures(0, 9):
        left.setdefault((w, y), []).append(e)
    hits = set()
    for e, w, y in signatures(9, 10):
        for prefix in left.get((-w, -y % M), []):
            hits.add(prefix+e)
    assert hits == {(0,)*19, eps, tuple(-x for x in eps)}
    assert eps[0] and eps[-1] and sum(eps) == 0
    assert sum(abs(t) for t in eps) == 14
    print("19-slot signed solutions", len(hits), "including the zero vector")
    print("unique nontrivial signs up to negation", *eps)
    print("comparison budget", 12 * sum(abs(t) for t in eps))


def changes(signs, v, g):
    """Check geometric reduction independently by backwards composition."""
    height_delta = 0
    for i in range(len(signs)-1, -1, -1):
        height_delta += signs[i]*G**i*(DP*v-13*DE*g)
        v, g = L*v+13*(G+R-L)*g, G*g
    return height_delta


def switches():
    assert gcd(G*L*(L-G)*13*C, K) == 1
    assert gcd(DP, K) == 9
    print("modulus, reduced modulus, ratio, constant", K, M, q, C)
    for signs in (eps, eps[1:], eps[:-1], eps[:-1]+(0,), (1,)*9):
        n = len(signs)
        t = sum(e*G**i*L**(n-1-i) for i, e in enumerate(signs))
        trial = []
        for v, g in ((111, 1), (124, 1), (1234567, 19)):
            shift = changes(signs, v, g)
            assert (L-G)*shift == DP*((L-G)*v+13*(G+R-L)*g)*t - 13*C*g*G**(n-1)*sum(signs)
            trial.append(shift % K)
        assert all(x == 0 for x in trial[:2]) == (signs == eps)
        if signs == eps:
            assert changes(signs, 111, 1) != 0
            print("two tails and independent profile", trial)
        if signs == eps[1:]:
            print("deleting the first exchange", trial[:2])


def lattice():
    D = L-G-R
    c = 181*(L-G)-193*D
    assert gcd(c, L) == gcd(c, L**2) == 32
    assert gcd(L, G*(L-G)) == 1
    assert gcd(193, 181*G) == 1
    for k in range(31):
        s = D*((L**k-G**k)//(L-G))
        a, b = 193*L**k, 181*G**k+193*s
        assert (L-G)*b == c*G**k+193*D*L**k
        assert gcd(a, b) == (32 if k else 1)
    raw = 26071*(L-G)-27792*D
    assert gcd(raw, L) == gcd(27792, 26071*G) == 1
    assert 104284-14*2 == 104256 == 576*181
    print("uncompensated lattice constant", raw, "grid denominator", 4)
    print("lattice constant", c, "grid denominators", 576, 576*32)
    assert 65**3 < L and 65**3 < 976**2
    assert P1+G < L and G*G*18432 < 111168*L
    # On every dyadic block an odd arithmetic progression permutes high
    # reversal bins. A nonunit step as negative control loses half the bins.
    for j in range(1, 11):
        b = 1 << j
        for d in (1, 2, 13, 189 * 1597**2):
            bins = {int(f'{(27+d*i)%b:0{j}b}'[::-1], 2) for i in range(b)}
            assert len(bins) == b//gcd(d, b)
    print("low-bit reversal controls through width", 10)


if __name__ == "__main__":
    lattice()
    switches()
    searches()
