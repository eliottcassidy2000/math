# Alternating repunit quotients: Ferrers fibers and higher-degree prime-phase guards
2026-12-22. Extends the 101 common-anchor rectangle and Erdős's multiplicity-moment argument to the next two decimal prime clocks 9091 and 9901.

## Exact binomial product
Let B=10^r, m odd, h=rm, M=(B^m+1)/(B+1). The rational signed-digit differences on the M-grid are exactly A/(10^h+1) where A is a length-h signed decimal word (digits -1,0,1) divisible by B+1. Indeed 10^h acts by negation and the signed-digit expansion is unique; its two length-h blocks must be opposites. Conversely every such word gives this signed difference.

Any pairwise compatible collection of grid points is represented, up to translation, by binary words W_i of length h with the same residue mod B+1. To see this, take differences relative to one point. Opposite signs at a single digit in two difference words would give a coefficient +/-2 in their mutual difference, which cannot be represented by a signed decimal word (leading-term dominance). Thus choose an anchor bit per column and add each signed word. The represented first-half binary words have pairwise differences divisible by B+1. Conversely any such common residue fiber produces a simultaneous lift by using first-half words followed by their bit complements (and repeating this 2h-block). Therefore the maximum occupancy is exactly the maximum residue fiber of binary words modulo B+1.

Write each W as m blocks of r bits. Modulo B+1, the block signs alternate. Complement the bits in every negative block: the r resulting lane sums k_i are independently in 0..m and have multiplicity binom(m,k_i). The residue is sum_i k_i*10^i plus a fixed offset. If m<=9, distinct k-vectors cannot be congruent: differences have digits in [-9,9], total absolute value <=B-1 and no nonzero such word is zero. Hence the exact fiber distribution is the product of r binomial distributions,
```
H(M)=binom(m,(m-1)/2)^r.
```
This yields 9091 (r=1,m=5), size histogram {1:2,5:2,10:2}, and 9901 (r=2,m=3), histogram {1:4,3:8,9:4}. These are the first primes above 101 with nonzero signed balanced words below 10000 (separate orbit scan). The maximum clique counts through zero are 20 and 36 respectively, since each largest residue fiber has 10 or 9 translated placements containing zero. The arithmetic multiplication table produces Ferrers weight layers rather than 101's unrestricted four-bit rectangle.

When m>9 the same lane formula remains exact with summation over carry-equivalent k-vectors. For m=19 and r>=2, choose k0=10,k1=9, all other k central; the alternate (0,10) has the same integer weighted sum, proving strict increase over the naive central product. For r=1, m=21 yields another carry, k=10 and21 both same mod11. Exact residue DP for r=1,2,3 and odd m<=17 gives no increase; at m=19 maxima for r2,r3 are 8533862844 and 788351267305550, above central products 8533694884 and 788325665994152. These finite prethreshold scans are not an all-r theorem.

## Nonconstant polynomial phases: stronger than image cardinality
Let p=9091 or9901 prime and a polynomial f:F_p->A contained in a common-compatible grid, with d=deg f<p. Translate A as above to a subset of a residue fiber. For every j with jd<p-1, the actual positive counts n_a=|f^-1(a)| satisfy sum n_a a^j=0 mod p. Let G(X)=product_(a in A)(X-a). The nullspace of the first t Vandermonde rows consists of n_a=H(a)/G'(a) for deg H<=|A|-t-1. This follows from Lagrange interpolation, and both sides have equal dimensions. Counts are 1..d, sum p, because f is nonconstant.

For p9091 max image is K=10, initial cardinality bound d>=1010. If d<=1298, first eight moments j=0..7 vanish; image <=8 impossible, image9 makes H constant, image10 makes H linear. For p9901 K=9, initial bound 1238; if d<=1649 first seven moments vanish, so only size8 (linear H) or size9? Precisely size8 constant H, size9 linear H, size<=7 impossible. Exact count-vector search rejects all possible images. Thus the new rigorous lower bounds are **1299 and 1650**, respectively; these are not asserted sharp. For the maximum-image case even the earlier constant-H tests give minimum possible total count 3p at both primes.

Replay (integer enumeration; JS independent replay used first-two-count linear coefficient elimination):
```python
from itertools import product
from math import comb
def run(p,r,m,limit):
    Q=10**r+1
    h=r*m
    groups={}
    for bits in product((0,1),repeat=h):
        w=sum(b*10**i for i,b in enumerate(bits))
        groups.setdefault(w%Q,[]).append(w)
    K=max(map(len,groups.values()))
    tested=0
    for g in groups.values():
        if len(g)!=K: continue
        A=[((x-g[0])//Q)%p for x in g]
        def weights(a):
            return [pow(prod(((x-y)%p for y in a if x!=y),p),-1,p) for x in a]
        def prod(seq,p):
            s=1
            for x in seq:s=s*x%p
            return s
        V=weights(A)
        D=pow((A[1]-A[0])%p,-1,p)
        alpha=[(A[1]-a)*D*v*pow(V[0],-1,p)%p for a,v in zip(A,V)]
        beta=[(a-A[0])*D*v*pow(V[1],-1,p)%p for a,v in zip(A,V)]
        for x in range(1,limit+1):
            for y in range(1,limit+1):
                s=x+y
                for i in range(2,K):
                    z=(alpha[i]*x+beta[i]*y)%p
                    if not 1<=z<=limit:break
                    s+=z
                    if s>p:break
                else:
                    assert s!=p
        for j in range(K):
            a=A[:j]+A[j+1:];v=weights(a)
            for t in range(1,p):
                counts=[t*z%p for z in v]
                assert sum(counts)!=p or max(counts)>limit
        tested+=1
    return K,tested
assert run(9091,1,5,1298)==(10,2)
assert run(9901,2,3,1649)==(9,4)
```
This excludes all maps of the indicated degrees, rather than checking particular candidate polynomials. Different prime clocks have actual binomial layer geometries; equal total counts alone are insufficient.

Archive roots: [Ferrers primitive-conductor shadows](https://github.com/eliottcassidy2000/math/commit/34db960fc41ec66e7158f1d1f6e42bc805ab6da1), [998001 carry clocks](https://github.com/eliottcassidy2000/math/commit/40aaa6ec4e78d541b0fec28366e03f4ca14facd0), [Vandermonde mixed moment trade](https://github.com/eliottcassidy2000/math/commit/5ebcba80a4725667ea5baea6be05b944e9b77138). The addition of one carry at m19 is a direct computational and structural link, not a proof of a cutoff for Fermat primes or of the pi digit conjecture.
