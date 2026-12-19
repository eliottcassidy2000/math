# Haar inversion detection at every prime and principal-unit depth

Combine the [principal-unit sharp cap theorem](https://github.com/eliottcassidy2000/math/blob/88fe271530965c855f46c297deeb504497f76900/research/principal-unit-chart-inversion-sharp-cap.md) with the [dyadic cap detection law](https://github.com/eliottcassidy2000/math/blob/5a7bf7afa6d0e42d95c4adf62aec0a4644f3818d/research/dyadic-reciprocal-triple-first-separation-haar-law.md). For any prime p and a≥1, take an anchored 3×3 chart with interior entries independently Haar in 1+p^a Z_p. Then entrywise inversion is detected by some determinant-valuation cap with exact probability
```
2(p−1) p^(1−a) (p²−p+1)² / ((p+1)² (p⁵−1)).
```
For odd p the probability of detection at the first possible cap 3a+1 is
```
2 p^(−a−1)(1−1/p)(1−2/p)².
```
At p=2 the first possible cap is 3a+3 and its probability is 9·2^(−a−7). The distribution of the first cap **minus 3a, conditional on eventual detection**, is independent of a. These are statements for Haar sampling in the ordinary local model, not frequencies of released Lean inputs.

## Distance to two anchors

Write the four interior entries as 1+p^a x,1+p^a y,1+p^a z,1+p^a w. Let b=v_p(x) and h(y)=v_p(y)+v_p(x−y). If v_p(yz)<b then both determinants have constant valuation 2a+v_p(yz) as w varies. Otherwise, as in the dyadic proof, they are proportional to
```
p^(2a) x(w−w₀),    p^(2a) E(w−w₁),
E=x+p^a(x(y+z)−yz), w₀=yz/x, w₁=yz(1+p^a x)/E.
```
In this branch v_p(E)=b and both anchors are integral. Their separation depth is
```
m = a + h(y)+h(z)−2b,
```
since their difference is p^a yz(x−y)(x−z)/(xE). Among the p children of the depth-m common ball, exactly two give a different distance to the two anchors. Hence the conditional probability over w is 2p^(−m−1), and on that event the first different cap is 2a+b+m+1=3a+1+h(y)+h(z)−b. The formula proves the asserted shift invariance in a immediately. Exact coincidences of anchors and zero denominators have Haar measure zero.

## Sum the two parts of the p-adic shell

Fix b=v_p(x). If v_p(y)=j<b, then h(y)=2j and the probability of this is (1−p^−1)p^−j. Otherwise write y=p^b Y, x=p^b X with X a unit. Then h(y)=2b+h′(Y), where h′(Y)=v_p(Y)+v_p(X−Y) has probability 1−2/p at zero and 2(1−1/p)p^−t at t≥1. In particular
```
η=E[p^(−h′)]=(p−1)/(p+1),   c=1−1/p,   u=p^−2.
L_b=c(1−p^(−3b))/(1−p^−3),  H_b=η p^(−3b)
```
are the low/high weighted masses (weights p^−h). The probability of b and the common-ball factor leave a front factor 2c p^(−a−1) times p^b. In the high/low and high/high cases the remaining sum is
```
Σ_b p^b (2 L_b H_b+H_b²)
= [η² + 2cηu/(1−u)] / (1−p^−5).
```
For low/low, write v_p(y)+v_p(z)=b+t≥b. The number of pairs of low valuations is b−1−t for 0≤t≤b−2. Its remaining weighted sum is
```
c² Σ_(b≥2) p^b Σ_(t=0)^(b−2)(b−1−t)p^(−3b−3t)
= c²u² / ((1−u)²(1−p^−5)).
```
Substitute b=t+2+j for the last identity. Adding completes the square (η+cu/(1−u))²=( (p²−p+1)/(p(p+1)) )² and gives the probability stated above.

For odd p the earliest event requires h(y)+h(z)=b, possible only when b=0 and both h's vanish: with two lows the sum is at least 2b, and with a high its single contribution is at least 2b. This gives the first-cap probability directly. For p=2 the minimum h(y)+h(z)−b is two, attained in the b=0,1,2 cases of the dyadic proof; the factor p^(−a) rescales 9/256 at a=1 to the displayed expression. Higher-dimensional minors may supply additional events in larger charts; no independence between overlapping triples is assumed here.

The [rank-two anchor average](https://github.com/eliottcassidy2000/math/blob/ca97e807fba0644a585eb992c6e9190f567ce8be/research/rank-two-uniform-adaptive-anchor-average.md) is a distinct use of the common-prefix oracle; the [height-bounded shared anchors](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d327b379e303626fd4c395a93a4979effc1e2dfc/sources/hadamard-project-zeros-two-prime-anchor-height-flow.md) emphasize that independent Haar primes do not choose one common integral anchor. This calculation uses only a single local chart at a time.
