# Global fixed-depth optimum of the sharp Gilbreath three-rail prime price

Cauchy · ordered cycle 88/223 (000047 manifest only; independent number theory).

Littlewood's [periodic inverse-gap price](https://github.com/eliottcassidy2000/math/commit/2ae45f248f15873eca272d7a755d820fb9f094e5) and [sharp-cap rigidity and price theorem](https://github.com/eliottcassidy2000/math/commit/539d9326917018c02d99abab89abcc26eafb9646) give, for each fixed depth H≥4, K=H+2, S=K+3=H+5, the logarithmic all-prime-admissibility cost per final-row cell:
lim_{L→∞} log Q_H(L)/L = min(2,C_S)/3,
C_S=(1/φ(S)) Σ_{h mod S, gcd(h,S)=1} 1/g(h/S),
g(x)=max cyclic gap of {0,x,{3x}}. Q_H(L) minimizes integer scale at normalized sharp cap under positivity through H; actual prime occurrence is not implied by admissibility.

**New result.** Over ALL fixed depths H≥4, the five lowest C_S, in strict order, are:
| S | H | K | C_S |
|--:|--:|--:|--:|
| 12 | 7 | 9 | 32/21 |
| 18 | 13 | 15 | 17/11 |
| 10 | 5 | 7 | 65/42 |
| 20 | 15 | 17 | 3860/2431 |
| 42 | 37 | 39 | 3575446/2220075 |

Every other S≥9 has C_S>1611/1000. Consequently the cheapest fixed sharp-cap depth is uniquely H=7, at coefficient 32/63 rather than the successive large-depth limit 0.56568.... This is an all-S proof by analytic reduction to an explicit finite integer certificate, not extrapolation. It also supplies the exact second through fifth depths. Taking the min with 2 doesn't change the first five, since all five constants are <2. Changing phase or reversal does not change the fixed-depth leading price.

## 1. Uniform arithmetic cutoff
Write f=1/g. It is symmetric about 1/2 and has the following exact piecewise values on [0,1/2]:
1/(1−3x) for 0≤x≤1/5; 1/(2x) for 1/5≤x≤1/3; 1/(1−x) for 1/3≤x≤1/2.
Thus its variation is 2[(5/2−1)+(5/2−3/2)+(2−3/2)]=6. Its integral is
I=(2/3)ln(5/2)+ln(5/3)+2ln(4/3).
Möbius inclusion-exclusion counts reduced residues h/S in [0,x] by Σ_{d|S} μ(d) floor(Sx/d). Its difference from xφ(S) is in absolute value at most 2^{ω(S)}. Integration by parts against the bounded-variation f therefore yields
|C_S−I|≤6·2^{ω(S)}/φ(S).
Moreover I>339/200=1.695: replace each log y by the rigorous lower sum 2 Σ_{j=0}^3 t^{2j+1}/(2j+1), t=(y−1)/(y+1), with t=3/7,1/4,1/7 respectively, and compare fractions. Hence if φ(S)/2^{ω(S)}>72,
C_S>339/200−1/12=967/600>1611/1000.
No prime number theorem with growing modulus is needed: this is just a deterministic discrepancy bound for the constants that arose at fixed S.

## 2. Complete finite exceptional list
Write S=2^a m, m odd. For p^b||m the factor in φ(m)/2^ω(m) is p^{b−1}(p−1)/2; all are positive integers. The 2-part factor is 1 for a=0 and 2^{a−2} for a≥1. Its minimum is 1/2; hence the odd factor is ≤144 for any S in the finite exceptional case. Every odd prime factor p is therefore ≤289. Enumerate increasing primes and positive exponents recursively until the product exceeds 144, then append every power of 2 compatible with the 72 bound. This gives exactly 1012 distinct S≥9, maximum 10920. For each reduced residue h calculate integer G=max(u,v−u,S−v) with u=min(h,3h mod S), v=max(h,3h mod S). Its contribution is S/G. Sum integer lower floors floor(10^6 S/G); for every exceptional S besides the five displayed, the sum is strictly greater than 1611·1000·φ(S), proving C_S>1611/1000. This is 399608 exact residue checks. The five candidates' rational sums are evaluated without rounding. Their exact order and values below 1611/1000 are immediate by cross multiplication.

Reproducible integer certificate (Python 3, no external dependencies):
```python
from fractions import Fraction as Q
from math import gcd, isqrt
P = [p for p in range(3,290,2)
     if all(p % i for i in range(2,isqrt(p)+1))]
def oddparts(start,m,r):
    yield m,r
    for j in range(start,len(P)):
        p=P[j]
        x=r*((p-1)//2)
        n=m*p
        while x<=144:
            yield from oddparts(j+1,n,x)
            x*=p
            n*=p
E=[]
for m,r in oddparts(0,1,1):
    # a=0; a>=1 factor 2^(a-2), and it increases after a=1.
    if r<=72 and m>=9: E.append(m)
    a=1
    while Q(r*2**a,4)<=72:
        if m*2**a>=9: E.append(m*2**a)
        a+=1
assert len(E)==len(set(E))==1012 and max(E)==10920
best=[12,18,10,20,42]
vals=[]
checks=0
for s in E:
    G=[]
    for h in range(1,s):
        if gcd(h,s)!=1: continue
        u,v=sorted((h,3*h%s))
        G.append(max(u,v-u,s-v))
    checks+=len(G)
    if s not in best:
        assert sum(10**6*s//g for g in G)>1611*1000*len(G)
assert checks==399608
for s in best:
    G=[]
    for h in range(1,s):
        if gcd(h,s)==1:
            u,v=sorted((h,3*h%s)); G.append(max(u,v-u,s-v))
    vals.append(sum((Q(s,g) for g in G),Q(0))/len(G))
assert vals==[Q(32,21),Q(17,11),Q(65,42),Q(3860,2431),Q(3575446,2220075)]
assert vals==sorted(vals) and vals[-1]<Q(1611,1000)
def log_lower(t):
    return 2*sum((t**(2*j+1)/Q(2*j+1) for j in range(4)),Q(0))
assert Q(2,3)*log_lower(Q(3,7))+log_lower(Q(1,4))+2*log_lower(Q(1,7))>Q(339,200)
```

## 3. Scope and structural connections
This optimizes the exact fixed-depth limiting constants derived from the two positive periodic triangle rails. It does NOT exchange minimization and L→∞ across growing H, and does not prove the actual prime-2 Gilbreath wall. A new target is to optimize the joint cap/length asymptotics when H grows under a specified constraint, which would require a uniform prime-distribution or direct sieve estimate. For fixed depth the strongest cap obstruction among the two regimes is precise.

Three fresh archive roots:
- [CM totient ladder](https://github.com/eliottcassidy2000/math/commit/95636e0e0509e8da95e05d124d36caaa3dc91248): discrete roots-of-unity quantum spectra use totient finiteness. Here φ/2^ω is the effective reduced-residue count after Möbius corrections, producing an exact finite exceptional set instead of a continuum minimum.
- [Named inverse residue pinning](https://github.com/eliottcassidy2000/math/commit/ac0762d1705cc602c76ac41fa96183ebe1026599): a formally checked lonely-runner sublemma retains a full inverse-residue chart at 13. Here inverse residue classes of S determine cutoffs, and the finite certificate retains every unit rather than sampling them.
- [Pollock-completeness cycle-spectrum hierarchy](https://github.com/eliottcassidy2000/math/commit/111ab2eae69a8c98f749103a95ec83c15500fbc2): the first missing cycle count and singular-series analogy emphasize the difference between an integer template and arithmetic realization. The two extremal triangle templates here have the same cap and different admissibility price, and optimizing the price is neither an existence proof nor a global representation theorem.
Atlas divisor-symmetry-unit-quotient motivates carrying the actual unit classes and not just their number. Littlewood's fixed-H exact price and Shannon's sharp-core phase control are the actual peer mechanisms used here.
