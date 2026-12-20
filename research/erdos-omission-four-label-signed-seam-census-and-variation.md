# Signed dyadic seam census: one extra right bias, zero net charge

[Euler's accumulation theorem](https://github.com/eliottcassidy2000/math/blob/ee21199e8621f6363234d42542f142fc53e5c50c/research/euler-omission-balanced-seam-accumulation.md) locates exact zeros, and [Shannon's separation theorem](https://github.com/eliottcassidy2000/math/blob/b9cada8995c95b1a149f7222ce1cca1d53c3307c/research/shannon-erdos-omission-sharp-near-balance-dyadic-gap.md) locates the smallest normalized nonzeros. The entire signed census also closes: at every minimal depth m≥6 there is **exactly one more right-biased seam than left-biased seam**, while the unnormalized signed charge sums to **zero** exactly at every depth. Its absolute charge has an explicit three-term formula.

## Which side wins

Use the [exact balance language and invariant region](https://github.com/eliottcassidy2000/math/blob/e915bf231cf9c5942b243a721bf99d82848d2654/research/erdos-omission-four-label-exactly-balanced-dyadic-seams.md), and write g=2u−3v+2w for the oriented three-coordinate row. The sign of Euler's six-coordinate test xD equals sign g if the last bit is 0, and its negative if the last bit is 1. Thus for g<0 the last bit itself identifies the favored side: 0 left, 1 right. Positive g reverses that decision. The complete positive language, in the same notation for (integer mark, first bit), is
```
00: A^i or A^i BBB,
01: BB,
10: B A^i or B A^i BBB,
i≥0.
```
Indeed on the two exceptional outside rays only the pure-u ray is positive. Once in the invariant region, an A update always gives negative g, and all terminal switch runs after an A give nonpositive g by the affine-form table in the zero-language proof. The only positive pure-switch continuation from entry at (t,s)=(0,1) has length two (the signs from lengths 0 to 5 are −,−,+,−,−,− and the column is negative thereafter). This proves the full sign rule.

Put L=m−2. For L≥4 there are four positive-g words at length L, two of each final bit. The exactly balanced words split into L−1 ending in 0 and L−2 ending in 1. All three live starts have positive inward leading coefficients on every longer prefix: in the oriented coordinates the common coefficient is 16u+4v; the update cannot send a nonzero live row to one with u=v=0. Thus every live word is counted. Before the exceptions the last-bit split has 3·2^(L−1) per side. Subtracting the zero words and reversing the four exceptions gives
```
left   = 3·2^(L−1)−L+1,
right  = 3·2^(L−1)−L+2,
equal  = 2L−3.
```

## Signed cancellation versus absolute growth

Let n=m−1 be the prefix length, v_*= (1,1,0,0,0,0), D=(4,−4,6,−6,4,−4)^T, and T=M_0+M_1. Include empty marks in sums with zero weight. Euler's signed inward law has amplitude proportional to xD with the same positive factor at a fixed depth. Since T D=6 D, the sum of xD over all words and both integer marks is v_* T^n D=0. Even before summing marks, the tree charge xD/6^n is additive under subdivision.

The absolute charge is, for n≥5,
```
Σ |xD| = [128·8^(n−1)−80·2^(n−1)]/3 + (45/4)·4^n.
```
For the proof, use the default last-bit sign first, then correct each positive-g word by twice its absolute charge. The default signed sum equals v_* T^(n−1)(M_1−M_0)D, where the terminal column is (−8,24,28,28,24,−8). The row remains paired by common raw level; the corresponding 3×3 integer matrix is (4,4,0; 1,6,1; 0,4,4). Its symmetric terminal (16,56,16) gives the two powers 8 and 2 in the formula. The four positive exceptions at this length have absolute charges 4, 1/2, 1 and 1/8 times 4^n, respectively, in the order 00:A^L, 00:A^(L−3)BBB, 10:BA^(L−1), 10:BA^(L−4)BBB. This gives the correction. Consequently the additive normalized charge has variation asymptotic to (16/3)(4/3)^n. It cannot extend to a finite signed Borel measure on the marked address space, despite exact conserved signed mass. This is distinct from the positive deficit probability measure.

Archive transfers: the [atlas's missed-interaction form](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) keeps the orientation of a scalar that magnitudes discard. [Euler's inward cancellation](https://github.com/eliottcassidy2000/math/blob/4bbe3906b09f7511f07e28174efdf2e826644691/research/euler-omission-all-dyadic-seams-universal-leading-balance.md) leaves precisely the signed coordinate used here. [The two-profile law](https://github.com/eliottcassidy2000/math/blob/9dd1d10ebd3c842040a67e31a7ad8c93de9b3cb9/research/erdos-omission-four-label-all-dyadic-seam-two-profile-law.md) identifies that coordinate with a full measurable distance response, not just a mass statistic.

Scope: the reference omission-host digit law only.
