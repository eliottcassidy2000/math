# Exact determinant and height medians for the {2,3} reserve at anchor distance 3125

[Shannon's packing bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/427b353624776e250d81f2a729c915ad2de71b93/sources/two-anchor-fixed-reserve-packing-median-cost.md) proves that the median determinant of the 3125 principal marks exceeds 10^67. [Gauss independently computed the determinant distribution](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8c9724b3f717464dca7e1fd246905aa605b7f0e8/sources/two-anchor-exact-two-prime-median-3125.md). The same exponent lattice also gives the exact height distribution and complete Pareto cardinalities:
$$
\operatorname{med} J_{\min}=2^{889}3^{223}\quad(375\text{ decimal digits}),\qquad
\operatorname{med} H_{\min}=3^{642}\quad(307\text{ decimal digits}).
$$
The largest optimal determinant is 2^1575·3^225 (582 digits); the largest optimal height is 2^1249·3^243 (492 digits). Among the 3125 complete Pareto sets, 2883 have one point, 228 have two, and 14 have three. A minimizing height and a minimizing determinant here need not use the same mark or exponents.

## Exact rank-two computation

Put D=N=3125, M=5^10=9765625, and work modulo sign. The class of 2 generates the group of order L=3906250: 2^L≡−1, while neither 2^(L/2) nor 2^(L/5) is ±1. Moreover 2^1920607≡3 mod M. The principal subgroup reduces to the identity modulo D up to sign, and consists of the exponents t=j·1250, 0≤j<3125; the sign is then chosen uniquely so that the marked multiplier is 1 modulo D. This reduces the Q-smooth frame condition to
$$
u+1920607v\equiv1250j\pmod L,\qquad
J=2^{|u|}3^{|v|},\quad
H=\max(2^{u_+}3^{v_+},2^{u_-}3^{v_-}).
$$
For fixed v and each sign of u, only the least absolute representative is needed, because both costs increase or stay constant with the magnitude within a sign. This is the two-generator alternative to traversing the entire [signed residue graph](https://github.com/eliottcassidy2000/absolute-shtuka/blob/32be06fa0a08be0518ac935c30681a99b4e3655c/sources/two-anchor-smooth-residue-table-complete-reserve-frontier.md).

Use the cap C=2^1575·3^225. The enumeration below certifies that every target has a pair with determinant ≤C. It then follows that every Pareto frame has height ≤C, since J≥H and each target has a comparator with both costs ≤C. Any frame with H≤C has |u|≤1931 and |v|≤1218 (each pure prime power divides one entry and is at most H). Therefore the shown rectangle is a certified exhaustive window, not a floating cutoff or an assumption of the maximum. Only the two representatives of u per v enter the loop. Every cost comparison uses exact integers.

The determinant median is attained at j=2012 (κ=358) and its inverse j=1113 (κ=2767), with exponents ±(889,223), respectively. There are 1561 values strictly below that median and two equal values. The height median likewise has 1561 smaller and two equal values, with one signed optimizer (−944,642) at j=2048. The inverse marks have the same height and determinant objectives, although exchanging numerator and denominator changes the primitive matrix.

```python
from collections import Counter
D=3125; M=D*D; L=3906250; a=1920607
assert pow(2,L,M)==M-1
assert all(pow(2,L//q,M) not in [1,M-1] for q in [2,5])
assert pow(2,a,M)==3
C=2**1575*3**225
U=C.bit_length()-1
V=0
while 3**(V+1)<=C: V+=1
assert (U,V)==(1931,1218)
B=[3**v for v in range(V+1)]
heights=[]; determinants=[]; sizes=Counter()
for j in range(D):
    points=set()
    for v in range(-V,V+1):
        w=(1250*j-a*v)%L
        for u in ((w,w-L) if w else (0,)):
            if abs(u)>U: continue
            x,y=1<<abs(u),B[abs(v)]
            J=x*y; H=J if u*v>=0 else max(x,y)
            if H<=C: points.add((H,J))
    best=None; F=[]
    assert any(J<=C for H,J in points)
    for H,J in sorted(points):
        if best is None or J<best:
            F.append((H,J)); best=J
    sizes[len(F)]+=1
    heights.append(F[0][0]); determinants.append(F[-1][1])
assert sorted(determinants)[1562]==2**889*3**223
assert sorted(heights)[1562]==3**642
assert max(determinants)==C and max(heights)==2**1249*3**243
assert sizes=={1:2883,2:228,3:14}
```

The experiment computes fixed-anchor, fixed-reserve costs only. It neither supplies a bound on general shtuka heights nor implies that these particular smooth reserves are optimal among reserve choices.

**Archive draws.** The [six-sheet conductor](https://github.com/eliottcassidy2000/math/commit/23606eadda3380486e97d050198d4009e62dc258) distinguishes local admissibility from a true finite covering threshold; here the exact cap is certified only after all targets have a marked lift. The [runner tiling lattice](https://github.com/eliottcassidy2000/math/commit/db3f86562890e2c1c92731e637f3effd8375d5) isolates reversal inside a complete invariant; here inverse marks pair equal costs without equating the frames. The [odd-cycle packing polynomial](https://github.com/eliottcassidy2000/math/commit/557a67f0990478206285b8acd1bd39b274ee1807) retains the cover profile rather than a specialized scalar; keeping each Pareto set similarly records more than either median.
