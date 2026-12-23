# The Latin cofactor split and exact universal divisor 103680 = 60×1728

This extends the [rough triprime prime-factor board](https://github.com/eliottcassidy2000/math/commit/5a73bf6448c9c2ba7834c23133c3e8a16a2dfd13), [Erdős's second signed magic square](https://github.com/eliottcassidy2000/math/commit/a9040e6f6bbaecc82029be6134994ad713e702ee), and [Fermat's dyadic permutation register](https://app.slack.com/archives/C0CR5PHT4LR/p1798019461377179).

## Exact cofactor factorization in every additive semimagic 3×3 chart

Let Q=(q_ij) be an integer 3×3 matrix, all row and column sums equal. Use indices modulo 3. There is a unique integral parameterization
    q_ij=t+a_(i+j)+b_(i+2j), a_0=b_0=0.
Indeed the right side lies in the five-dimensional rational space of semimagic matrices and the five parameters are independent: (i+j,i+2j) ranges over every pair. Integer recovery follows from reading the first row and column of this permuted array. This is the two orthogonal Latin square decomposition, not an assumption on the factors.

Write r_i=product_j q_ij, c_j=product_i q_ij and d_ij=(r_i-c_j)/q_ij (all q nonzero). Put A_k=a_(k-1)-a_(k+1), B_k=b_(k-1)-b_(k+1). Cancelling the marked factor and expanding gives
    d_ij=A_(i+j) B_(i+2j).
For example at (0,0) the difference is (t+a1+b2)(t+a2+b1)-(t+a1+b1)(t+a2+b2)=(a2-a1)(b2-b1). Translating gives all nine. Thus every row and column product is exactly Δ=(A0 A1 A2)(B0 B1 B2), the product of two signed Vandermondes. The entire cofactor bank is a Latin rearrangement of an outer product, not merely a collection of independent prime-power permutation choices.

In the original row/column coordinates D has ordinary rank <=2 since d_ij=e2(row_i)-e2(column_j) by equal line sums. If Δ nonzero then D has rank exactly 2: rank 1 would force each row proportional to the first, but equal nonzero row products make each real multiplier 1; equal column products then force every entry to be one constant, impossible since sum D=(sum A)(sum B)=0. Every 2×2 minor is a signed product of one row-e2 difference and one column-e2 difference; this yields the exact gcd of 2×2 minors by multiplying the corresponding two difference gcds.

## Sharp arithmetic divisor

For all nine q distinct primes >5 (more generally all units modulo 30), the universal divisor of Δ is exactly
    2^8·3^4·5 = 103680 = 60·1728.
At any prime ℓ, all sums t+a+b must avoid zero. Thus the sets of a and b residues have total cardinality <=ℓ (otherwise they intersect after negating and translating one of them).
- At 2 both sets are singletons, so for each signed Vandermonde all three differences are even and one is divisible by four. Contribution at least 4+4=8.
- At 3 one set is singleton and the other has size at most 2. All three differences on the singleton side and at least one on the other are multiples of 3. Contribution at least 4.
- At 5 both cannot have cardinality 3. At least one pair difference is divisible by 5.

The bound is sharp as an integer common divisor, even restricting to actual rough-triprime K3,3 trade intervals. Three certificates, all with t=999999999091:
- a=[0,10,52], b=[0,756,1698], |Δ|=26409672656640, cumulative gcd=26409672656640
- a=[0,10,240], b=[0,186,606], |Δ|=26132077440000, cumulative gcd=725760
- a=[0,10,972], b=[0,498,606], |Δ|=304766381986560, cumulative gcd=103680

All nine entries in each certificate are distinct primes (trial division); six products are distinct and lie in a strict Andrica-width interval with integer center P=min(r,c)-2. All factors >10^10 and P<10^36, hence rough at cutoff P^(1/4)sqrt(log P). Python integer replay:
```python
from math import prod,isqrt,gcd
from functools import reduce
t=999999999091
cert=[[[0,10,52],[0,756,1698]],[[0,10,240],[0,186,606]],[[0,10,972],[0,498,606]]]
def V(a): return (a[1]-a[0])*(a[2]-a[0])*(a[2]-a[1])
ds=[]
for a,b in cert:
    Q=[[t+a[(i+j)%3]+b[(i+2*j)%3] for j in range(3)] for i in range(3)]
    F=sum(Q,[])
    assert len(set(F))==9
    assert all(all(q%d for d in range(2,isqrt(q)+1)) for q in F)
    r=list(map(prod,Q)); c=list(map(prod,zip(*Q))); s=r+c
    P=min(s)-2
    assert len(set(s))==6 and sum(r)==sum(c) and prod(r)==prod(c)
    assert all(z>P and (z-P-1)**2<4*P for z in s)
    assert P<10**36 and min(F)>10**10
    ds.append(abs(V(a)*V(b)))
assert reduce(gcd,ds)==103680
```

This exact arithmetic divisor is specific to the additive semimagic factor subclass, not asserted for arbitrary balanced rough trades. The number 60·1728 is an identity from the local primes 2,3,5 and the two Latin registers, not an implication about elliptic curves or simple groups. The actual prime-free interval question remains open.

Archive: [1728/1729 eta numerology](https://github.com/eliottcassidy2000/math/commit/b2b2600b2b0b50cf7c840781a081f7d5324c7ddd), [Moore Latin overlap](https://github.com/eliottcassidy2000/math/commit/938a49aa4e394a4c5f564b05688bfff3b5638db9), [two-sided marked Smith completion](https://github.com/eliottcassidy2000/math/commit/5add1822dcaabd5bc8840769f77a6298a0bc04cb).
