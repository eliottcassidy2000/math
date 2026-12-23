# Self-converse tournament ratio: exact peak at five and first asymptotic correction

2026-12-23. Extends Littlewood's graded Burnside spectrum at z=-1, and Eliott's historical question why the five-vertex merged metagraph has maximal self-converse/pairwise-converse ratio. Here classes are ordinary unlabeled tournament isomorphism classes, not arbitrary marked tilings.

Let A_n=A000568(n), S_n=#self-converse tournament classes. For all n>=4 with a nonempty pairwise-converse class, the ratio S_n/((A_n-S_n)/2) is uniquely maximized at n=5. At n=4 it is 2, at n=5 it is 4; for n>=6 already S_n/A_n<0.264. (n<=3 all classes are self-converse, so denominator zero and ratio not defined.)

Moreover write n=2m+eta, eta=0 or1. Then
[
S_n=\frac{2^{m^2+\eta m}}{2^m m!}\left[1+\frac43(m)_3\,2^{-4m+6-2\eta}+o(m^3 2^{-4m})\right].
]
The dominant converse operation is a matching of transpositions (and one fixed vertex if odd); the first correction is one SIX-CYCLE replacing three pairs. This is precisely the first noninvolutive return chart allowed by the converse sign.

## 1. Exact signed Burnside at z=-1

Let P_n(z) denote the signed orbit polynomial of the graded spectrum (see previous theorem). Reversal acts by (-1)^k on Walsh degree k, so S_n=P_n(-1). A vertex permutation's factor is zero unless every unordered-edge orbit O has epsilon_O=(-1)^|O|. Consequently:
- no two fixed vertices (their edge has positive return and odd length);
- no odd vertex cycles of length>=3 (their internal adjacent edge orbit has positive return and odd length);
- even vertex cycles must have length 2 mod4, since their antipodal edge orbit is negative and has length half the vertex cycle;
- conversely if all cycles lengths 2 mod4 with one fixed vertex iff n odd, every internal nonantipodal orbit and every cross orbit has positive even length, antipodal orbit negative odd length. Thus every factor at z=-1 is exactly 2.

Write even cycle sizes 2r_i where r_i odd and sum r_i=m. Their edge orbit count is
o=m+2 sum_{i<j}gcd(r_i,r_j)+eta k,
k=#even cycles; centralizer Z=prod_{r odd}(2r)^{c_r}c_r! (fixed vertex adds 1). Hence the exact finite expression S_n=sum_{odd partitions r of m} 2^o/Z. This is the converse Burnside formula, consistent with classical self-converse tournament work (Eplett's structural paper https://doi.org/10.4153/CMB-1979-004-6).

## 2. Asymptotic ordering of charts

All r_i=1 gives o=m²+eta m, Z=2^m m!, the baseline B_m. Let defect D=m-k=sum_i(r_i-1), necessarily even. The only D=2 type is r=3 and m-3 ones, i.e. exactly one 6-cycle. Its orbit loss relative baseline: 6 internally on the 6 vertices, 4 per outside pair, 2 if fixed vertex. Total 4m-6+2eta. Its centralizer ratio relative to baseline is (2^m m!)/(6*2^(m-3)*(m-3)!)=(4/3)(m)_3. This yields the stated first correction.

Control ALL other partitions. If j is the number of exceptional parts r_i>=3, j<=D/2 and exceptional parts use D+j<=3D/2 pair units. The ratio Z_baseline/Z<= (2m)^(3D/2), by retaining the factorial of all unchanged parts in denominator. At most 2^D exceptional partitions for fixed D (compositions bound). Since gcd(r_i,r_j)<=min(r_i,r_j)<= (r_i+r_j)/2, o<=mk+eta k, hence loss >=mD. A sharper bound for small D comes from cross-loss to unchanged pairs: each exceptional r consumes 2(r-1) lost orbits per unchanged pair, total >=2D(m-3D/2). For 4<=D<=m/4 this is >=(5/4)mD, giving exponential sum O((2*(2m)^(3/2)*2^(-5m/4))^4)=o(m³2^-4m). For D>m/4 use loss>=m²/4, at most 2^m partitions and centralizer ratio <=(2m)^m (coarser direct bound), again negligible. Therefore no comparable hidden cycle types outside D=2.

For A_n ordinary Burnside only positive return signs contribute at z=1. All vertex cycles must be odd; first nonidentity is a 3-cycle, relative contribution:
A_n=(2^N/n!)[1+2 binom(n,3)2^{-2(n-2)}+o(n³4^-n)]
using moved edge bound from previous Krawtchouk theorem. The self-converse relative correction is asymptotically TWICE the ordinary count correction (same on both n parities). Thus
[
\frac{S_n}{A_n}=(2m+\eta)!\,2^{-m(m-1+\eta)}/(2^m m!)
\left[1+(1+o(1))2\binom n3 2^{-2(n-2)}\right].
]
The self/pair-converse ratio has the same relative correction because S_n/A_n decays far faster. This matches named six-cycle return versus three-cycle ordinary symmetry.

## 3. Global five-vertex maximum, fully finite tail bound

For n>=40 (m>=20), sum the crude bound over D>=2:
S_n/B_m <=1+sum_{D>=2}[2(2m)^(3/2)2^-m]^D <2.
The bracket decreases for m>=20 and is below 1/10. Since A_n>=2^N/n!, ratio S_n/A_n <=2 R_{m,eta}, where R_{m,eta}= (2m+eta)!/(2^m m!) 2^{-m(m-1+eta)}. For m>=4, R_{m,0} decreases because R_{m+1,0}/R_{m,0}=(2m+1)2^-2m<1, and R_{m,1}/R_{m,0}=(2m+1)2^-m<1. So R_{m,eta}<=R_{4,0}=105/4096, and 2R<.052.

Exact integer replay for 6<=n<=39 certifies S_n*n!/2^N <.264; for 8<=n<=39 sharper max .02643585205 at n8. This finite check is reproducible:
```python
from math import factorial,gcd
def parts(m,lo=1):
    if m==0:
        yield []
    for a in range(lo,m+1,2):
        for tail in parts(m-a,a): yield [a]+tail
def scaled_self_count(n):
    m,eta=divmod(n,2); tot=0
    for rs in parts(m):
        k=len(rs)
        o=m+eta*k+2*sum(gcd(rs[i],rs[j]) for i in range(k) for j in range(i))
        Z=1
        for r in set(rs):
            c=rs.count(r); Z*=(2*r)**c*factorial(c)
        tot+=factorial(n)//Z*2**o
    assert tot%factorial(n)==0
    return tot # n! S_n
for n in range(6,40):
    assert 1000*scaled_self_count(n)<264*2**(n*(n-1)//2)
for n in range(8,40):
    assert 1000*scaled_self_count(n)<27*2**(n*(n-1)//2)
assert scaled_self_count(4)//factorial(4)==2
assert scaled_self_count(5)//factorial(5)==8
```
Direct tournament class counts A4=4, A5=12 (or ordinary Burnside), hence S4/A4=1/2 and S5/A5=2/3. The pairwise-converse ratio equals 2u/(1-u) for u=S_n/A_n, strictly increasing in u. At n5 there are 8 fixed classes and 2 paired orbits, hence ten merged nodes. Five is uniquely optimal among n>=4 for precisely this statistic.

## Roots and distinction

- Prior graded Burnside moment theorem: https://github.com/eliottcassidy2000/math/commit/824e53ca5fb0d6779927719da6759427e3e47d7c
- Littlewood endpoint spectrum and parity correction (Slack 1798023122.178379 and 1798023232.877989).
- Archive: https://github.com/eliottcassidy2000/math/blob/main/research/gauss-cycle-036-tournament-burnside-symmetry-deficit-clock.md (named symmetry deficit), https://github.com/eliottcassidy2000/math/blob/main/04-computation/pfaffian_tournament.py (matching endpoint), https://github.com/eliottcassidy2000/math/blob/main/research/gauss-tournament-refinement-cycle-ports-and-hypergraph-archive.md (cycle ports). The 8+2=10 at size five is now an exact extremum of the specified converse statistic, not a numeric correspondence to the Platonic solids without further structure.