# Sharp integral precision for confluent Ferrers reads

This supplies an integral companion to [Heraclitus's Ferrers field-rank formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bfc7ad1f38045594ec91cdf5cd5a847f7bcc51e4/sources/heraclitus-project11-ferrers-confluent-rank-and-diagonal-charts-20261215.md). Use its occurrence-ordered, additive top-Witt charts with integral marked coordinates in a characteristic-zero DVR O, fraction field K and normalized valuation v. Exact field rank alone does not control precision, and this model is not a claim about which simultaneous rows the Lean proof actually supplies.

## Exact theorem

Let U and D be the input and read downsets, and C=U∩D. Retain the square bank with row indices in C, acting on the quotient by the unread Newton columns. For axis i and prefix length m, let m_a be the multiplicity of node a in the prefix, and set

    g_a(T) = ∏_{b≠a} (a−b+T)^(-m_b).
    B_i(m) = max(0, −min_{a, 0≤h<m_a} v([T^h]g_a(T))).

Then the least e such that π^e times the bank's inverse is integral is exactly

    e(C) = max_{j∈C} Σ_i B_i(j_i+1)
         = max_{j maximal in C} Σ_i B_i(j_i+1).

Use 0 for the empty bank. In particular this is the largest Smith exponent. If C⊊D the formula concerns **the retained square bank only**; extra rows may help with precision even though they cannot raise field rank.

### Proof

For one axis, the coefficient of the last Newton basis polynomial is the leading coefficient of the unique interpolant of degree < m. Let H_{a,r} be the polynomial corresponding to one unit Hasse read at node a and order r, all others zero. It is

    H_{a,r}(Z) = (Z−a)^r ∏_{b≠a}(Z−b)^(m_b)
                 · Σ_{h=0}^{m_a−1−r} ([T^h]g_a(T))(Z−a)^h.

This gives the required jets modulo each (Z−b)^(m_b), so it is a direct inverse. Its top coefficient is [T^(m_a−1−r)]g_a(T). As r varies, it reads all the coefficients in the formula for B_i. All entries of the entire interpolant are O-linear combinations of these same coefficients, and the change from monomials to Newton coefficients is integral unitriangular. Thus the **top Newton row detects the entire prefix's worst precision loss**, including binomial carry savings which a determinant does not see. The loss is nondecreasing with prefix length because the earlier triangular inverse is the top-left block of the larger inverse.

For C, both the forward tensor matrix and the product of the one-axis inverse kernels have support e≤j. For j∈C all intermediate indices between e and j are also in C, so restricting preserves the inverse. Each inverse row's maximal denominator valuation is the sum of the axis values: independent choices of the read index attain the respective maxima simultaneously. There is no averaging over coordinates. Choose an attaining column to prove sharpness; multiplying it by π^e gives an integral input perturbation with at least one unit coefficient and a read vector in π^e O^C. After an overall shift this realizes the asserted finite-precision ambiguity.

If one wants the covolume as well, the triangular diagonal gives its additive valuation as Σ over j∈C and axes i of Σ over earlier prefix positions k<j_i with a_i(k)≠a_i(j_i) of v(a_i(j_i)−a_i(k)). It is the sum of the Smith exponents, not the precision loss in the theorem.

## Closed carry law for two equal clumps

Over Z_p, take p^r occurrences at each of two nodes separated by valuation t≥1. The one-axis loss is exactly

    (2p^r−1)t − r.

For h>0 below p^r, the relevant inverse coefficient has negative valuation (p^r+h)t−r+v_p(h), since v_p binom(p^r+h−1,h)=r−v_p(h) (cancel the factors above p^r). For h=0 it is p^r t. The maximum occurs at h=p^r−1 when r≥1: p^r−1−h≥p^{v_p(h)}−1≥v_p(h), and the h=0 term is also no larger. For r=0 the two-node loss is t directly. The determinant valuation is p^(2r)t in every order, so substituting it for the necessary digit guard can be drastically wasteful.

A rectangular product adds the two axis losses. A nonrectangular Ferrers packet pays only the largest sum at a maximal available index, not the sum of the two marginal maxima taken at unrelated rows.

## Exact replay

~~~python
from fractions import Fraction as Q
from math import comb
from itertools import product

def val(x,p):
    if not x: return 10**8
    def v(n):
        n=abs(n); j=0
        while n%p==0: n//=p; j+=1
        return j
    return v(x.numerator)-v(x.denominator)

def coeffs(a,A):
    r=A.count(a); q=[Q(1)]+[Q(0)]*(r-1)
    for b in sorted(set(A)-{a}):
        m=A.count(b)
        h=[Q((-1)**j*comb(m+j-1,j),(a-b)**(m+j)) for j in range(r)]
        q=[sum(q[k]*h[j-k] for k in range(j+1)) for j in range(r)]
    return q

def B(A,p): return max(0,max(-val(x,p) for a in set(A) for x in coeffs(a,A)))

def inverse(M):
    n=len(M); W=[list(map(Q,row))+[Q(i==j) for j in range(n)] for i,row in enumerate(M)]
    for j in range(n):
        t=next(i for i in range(j,n) if W[i][j]); W[j],W[t]=W[t],W[j]
        z=W[j][j]; W[j]=[a/z for a in W[j]]
        for i in range(n):
            if i!=j:
                z=W[i][j]; W[i]=[a-z*b for a,b in zip(W[i],W[j])]
    return [row[n:] for row in W]

def check(A,C,p):
    orders=[[A[i][:k].count(a) for k,a in enumerate(A[i])] for i in range(len(A))]
    def read(i,k,e):
        r=orders[i][k]
        return comb(e,r)*A[i][k]**(e-r) if e>=r else 0
    from math import prod
    E=[[prod(read(i,j[i],e[i]) for i in range(len(A))) for e in C] for j in C]
    actual=max(0,max(-val(x,p) for row in inverse(E) for x in row))
    expect=max(sum(B(A[i][:j[i]+1],p) for i in range(len(A))) for j in C)
    assert actual==expect

for p in (2,3,5):
    for A in ((0,2,0,4,2),(1,1,4,0,1),(0,1,2,3,4)):
        for Z in ((0,0,2,0,1),(0,5,0,2,5)):
            for k in (2,3,4,5):
                C=[(i,j) for i,j in product(range(5),repeat=2) if i+j<k]
                check((A,Z),C,p)
    for r in (0,1,2):
        for t in (1,2,3):
            assert B([0]*(p**r)+[p**t]*(p**r),p)==(2*p**r-1)*t-r
~~~

Atlas input: [Newton baseline](https://github.com/eliottcassidy2000/math/commit/85e6a75bae20cc66c92c557aa67f253d0acc2dcb) separates determinant from transport, [guarded ternary address](https://github.com/eliottcassidy2000/math/commit/a2091d94da3c06b1a62f2b3ef3fc401d05f146c6) preserves the whole order ideal rather than its marginals, and [overlap carries the hidden bit](https://github.com/eliottcassidy2000/math/commit/81291d93b96f67da9c1a5de15e47919a8fa4e5e3) suggests keeping the inverse row that actually sees the hardest digit. These links transfer techniques, not arithmetic claims.
