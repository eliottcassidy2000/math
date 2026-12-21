# Exact all-mass orbit frontier on the 23-clock

**PROVED**, in the finite norm-register model. The uniform strengthening below needs no small-mass enumeration for the Pareto frontier. This extends [Weil's all-mass seven-clock](https://github.com/eliottcassidy2000/math/blob/e368af5fc44ac310f65f83c41317b34dd1ebdbcb/research/weil-seven-clock-orbit-pareto-all-masses.md), the [index-two two-site frontier](https://github.com/eliottcassidy2000/math/blob/2f0114eb04e423725d75d8de18e3f8c876369bfe/research/cauchy-arithmetic-tensor-index-two-exact-leakage-frontier.md), and the [one-outlier curvature analysis](https://github.com/eliottcassidy2000/math/blob/940c92a3a1fadb337b05568924d504c97983a5bb/research/euclid-arithmetic-tensor-one-outlier-orbit-frontier-curvature.md). The [named-cusp spectral read card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/divisor-cusp-finite-fourier-low-pass-read.md) provides the contrasting readout: here both named omissions must survive.

Let p≡3 mod 4 be prime, with ord_p(2)=(p−1)/2. Use the two doubling orbits, omitting +1 and −2, respectively. For every qualifying p≥23 and m≥5, every split defect of mass m on at least three sites is strictly worse in **both** orbit budgets than the same balanced one-outlier test: (m−1)δ₀+δ_d, where d is nearest p/3. Consequently the full Pareto frontier consists of one-outlier distances (p+1)/4,…,(p−1)/2. On p=23 specifically the identical six distances 6,…,11 give the exact full frontier at *every* integer mass m≥2. However equal weights change their winner from distance 6 at m=2,…,8 to the interior distance **7** for every m≥9.

## Uniform strengthening: every one-outlier beats every multisite defect

This removes the small-mass replay from the proof of the frontier. For every qualifying prime p≥23 and **every** mass m≥3, every one-outlier at any nonzero distance has smaller leakage in both orbits than every defect with at least three occupied sites. In fact the argument applies to any two marked omissions, one per orbit (the distance frontier then depends on those marks).

Let b=(p−3)/2 be the number of good characters in either orbit. The average squared-modulus deficiency in the multisite case is at least
```
(2P/m²) (p−4)/(p−3) ≥ (19/20)(4m−6)/m²
```
by the pair expansion and p≥23. For m≥4 this is strictly greater than 1−(1−1/m)^3: after multiplying by m³ the difference is (4/5)m²−(27/10)m−1>0. For m=3 the average remaining squared modulus is at most 11/30, with (11/30)^10 < (2/3)^23 by integer cross multiplication. Since p/b≤23/10, Jensen's inequality for −log gives a leakage strictly greater than (p/2)log(m/(m−1)) at m=3 as well. For m≥4 it gives a leakage strictly greater than (3b/2)log(m/(m−1)). A zero coefficient is automatic.

By contrast, a one-outlier's full-orbit budget before omitting anything equals
```
(1/2) log(m^p / ((m−1)^p+1)) < (p/2)log(m/(m−1)).
```
Indeed the full orbit represents each nontrivial character pair {χ,χ⁻¹} once, multiplication by a nonzero distance permutes the pairs, and the product over all p characters is ((m−1)^p+1)/m^p. The trivial modulus is 1. Removing one nonnegative term only lowers this budget. Since 3b>p for p≥23, the Jensen lower bound is strictly above the entire full-orbit budget of any pair. This proves simultaneous domination without finding a balanced distance or auditing small masses. At p=7 use [Weil's separate result](https://github.com/eliottcassidy2000/math/blob/e368af5fc44ac310f65f83c41317b34dd1ebdbcb/research/weil-seven-clock-orbit-pareto-all-masses.md) for the 1:2 marks.

## Earlier mass-five bound (retained for comparison)

For an orbit J let w_J(s)=Σ_good (1−Re χ(s)). The full orbit is a transversal of the pairs {k,−k}; for s≠0 it gives p/2. Thus w_J≥p/2−2. For any integral masses on at least three sites, let P=Σ_{x<y} n_x n_y≥2m−3. Expansion of the squared modulus and −log u ≥(1−u²)/2 give leakage at least (2m−3)(p/2−2)/m² *in each orbit*.

Let M=4(m−1)/m² and K(M)=−log(1−M)/M. For a one-outlier, leakage per orbit is at most (m−1)K(M)w_J(d)/m², as in [the scalar bound](https://github.com/eliottcassidy2000/math/blob/982aa4ff7dd88790aaad96ab0bf1cd4edc1aa95c/research/arithmetic-tensor-fourier-leakage-exact-one-outlier-threshold.md). Choose d nearest p/3. The distances of d/p and the folded 2d/p from 1/3 are at most 2/(3p). Their angles are between 0.9 and π/2, so both squared sines exceed 3/5 (use sin 0.9≥0.9−0.9³/6). Accordingly both w_J(d)<p/2−6/5. For m≥5, K(M)≤K(16/25)<8/5; the last inequality follows from the first six terms of exp(128/125)>25/9. The simultaneous comparison follows from
```
(8/5)(p/2−6/5)/(p/2−2) ≤ (8/5)(103/95) < 7/4 ≤ (2m−3)/(m−1).
```
On two sites, the cost is increasing in the product of the two weights at each character, so the one-outlier dominates all other splits with the same distance. For a one-outlier, squared modulus at address k is 1−M sin²(πkd/p). The full-orbit sum is constant by the transversal property. Subtracting the omitted cost gives, as for mass two, a strictly decreasing first budget and increasing second on j≤d≤h; d<j is dominated by j.

## The remaining small masses and exact scalar switch

At p=23, translate any support to include 0 and sort all remaining sites, with repetition. For m=3,4, the interval replay below checks 231 and 2233 tuples with at least three distinct sites. Each is strictly dominated in both orbits by the single d=8 one-outlier. Mass 2 has no such tuples.

For equal weights, subtract the full orbit constants and compare the omitted squared modulus products. Minimizing total leakage amounts to maximizing
```
S(d,M)=u+v−Muv,  u=sin²(πd/23), v=sin²(2πd/23).
```
For d=8,…,11, S(6,M)−S(d,M)>0 at both M=0 and M=1, hence throughout. S(7,M)−S(6,M) is strictly decreasing in M. It is negative at M=7/16 (m=8) and positive at M=32/81 (m=9). This gives the all-mass switch by monotonicity of M. The calculations below use only rational comparisons; the minimum margin in each asserted comparison exceeds the propagated Taylor error. The pi decimal is within 10⁻¹⁵ (e.g. Machin's formula with alternating arctangent series); folded arguments have magnitude <4, so the degree-41 cosine polynomial has tail bounded by 4⁴²/42!, with the π rounding included in 10⁻¹³. We use squared-modulus products instead of rounded logarithms.

```python
from fractions import Fraction as F
from math import factorial
p=23
pi=F("3.141592653589793")
eps=F(1,10**13)
def c(k):
    k%=p
    k=min(k,p-k)
    x=2*pi*k/p
    return sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(21))
# integer grids enclose the exact normalized squared Fourier value
B=10**12
cos_bounds=[]
for k in range(p):
    value=c(k)
    lo=(B*(value-eps))//1
    hi=-((-B*(value+eps))//1)
    cos_bounds.append((lo,hi))
H=[pow(2,k,p) for k in range(11)]
K=[[k for k in H if k!=r] for r in (1,2)]
def bounds(xs):
    m=len(xs)
    vals=[]
    for k in H:
        terms=[cos_bounds[(k*(v-u))%p] for i,u in enumerate(xs) for v in xs[i+1:]]
        vals.append((max(0,m*B+2*sum(a for a,b in terms)), m*B+2*sum(b for a,b in terms)))
    from math import prod
    return [[prod(vals[H.index(k)][i] for k in ks) for i in (0,1)] for ks in K]
from itertools import combinations_with_replacement
for m in (3,4):
    witness=bounds((0,)*(m-1)+(8,))
    z=0
    for tail in combinations_with_replacement(range(23),m-1):
        if len(set((0,)+tail))<3: continue
        y=bounds((0,)+tail)
        assert all(witness[j][0]>y[j][1] for j in (0,1)),(m,tail)
        z+=1
    print(m,z)
def coeff(d):
    a=(1-c(d))/2
    b=(1-c(2*d))/2
    return a+b,a*b
def score(d,k):
    a,b=coeff(d)
    return a-k*b
for k in (F(0),F(1)):
    assert all(score(6,k)-score(d,k)>F(1,10000) for d in range(8,12))
assert score(6,F(7,16))-score(7,F(7,16))>F(1,2000)
assert score(7,F(32,81))-score(6,F(32,81))>F(1,1000)
assert coeff(7)[1]>coeff(6)[1]+F(1,100)
```

**Scope.** This shows a regime with deterministic two-site sufficiency, complementary to [the Fano obstruction](https://github.com/eliottcassidy2000/math/blob/5e196f499f1fc95826f71878d7102b81281aa820/research/arithmetic-tensor-fourier-leakage-convex-versus-deterministic-fano.md). Its input is a full ±-transversal minus one omission on each orbit, not arbitrary prime-comparison charts. It neither bounds actual comparison leakage nor establishes Gilbreath.
