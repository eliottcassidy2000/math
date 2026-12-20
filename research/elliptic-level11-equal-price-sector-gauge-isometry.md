# The two elliptic sectors are isometric, not merely equal in variance

[Euler's equal-variance calculation](https://github.com/eliottcassidy2000/math/blob/08a00de9fc371927db32f91cce419efc14bc95cc/research/euler-elliptic-optimal-distance-exact-moments.md) points to a stronger phenomenon. In the [pairwise distance law](https://github.com/eliottcassidy2000/math/blob/7330e544adb53c81c18d47bf2e7ff004198156d8/research/elliptic-level11-optimal-orientation-pair-distance.md), P and Q in fact are the **same polynomial**: the integer Q numerator is twenty times the integer P numerator. There is an exact reason stronger than comparing their coefficients. One signed permutation of the twenty bits conjugates the whole equal-price energy, on **all** 2^20 words, not only the 60 optimal words.

Use the C31-midpoint, pure-five difference sector, with positions a+2b for a=0,1 and b mod10, as in [the subgroup certificate](https://github.com/eliottcassidy2000/math/blob/3b331db60419ce360c04c72466f61718e339bb0b/research/elliptic-level11-all-translation-subgroup-joint-frontiers.md). In these coordinates doubling and tripling add (1,4) and (3,1); reduce the first coordinate mod2 and apply sign bit floor((a+j)/2) mod2 when its increment is j. The other sector is the mixed displacement with midpoint zero, parametrized by a twenty-cycle in [the full-translation calculation](https://github.com/eliottcassidy2000/math/blob/766fdfbe0ce2c4204466f86704c862cd164a4277/research/elliptic-level11-joint-doubling-tripling-frontier.md). Its equal-price energy is one ordinary change count at shift 1 plus one agreement count at shift 9.

## Explicit signed rechart

For cyclic coordinate i=0,…,19 use the old position
```
P[i] = (6,5,2,1,8,7,4,3,0,9,16,15,12,11,18,17,14,13,10,19)[i].
```
Flip the old bits selected by the integer mask 0x7be1 (bit zero is position zero). Thus if x is an interval-chart word then its image y has y[P[i]]=x[i] XOR bit_(P[i])(0x7be1). This preserves Hamming distance and commutes with global complement.

Put U={3,8,9,13,18,19} and V={0,4,9,10,14,19}. Direct substitution in the two original arrows gives the following table, with signs measured after the bit flips:
```
operation    starting coordinates       target            sign adjustment
doubling     i∈U                        i+1               0
doubling     i∉U                        i−9               1
tripling     i∈V                        i+9               1
tripling     i∉V                        i−1               0
```
All coordinates are mod20. The ordinary unit-step arrows cover every unoriented unit-step slot once: the reverse arrows from i∉V leave exactly U untouched since V−1=U. Likewise the sign-one arrows cover every unoriented nine-step slot once because U−9=V. Therefore the total equal-price energy is literally the same for every word. This is a signed rechart of the equal-price graph, not a permutation preserving the two operation colors separately.

In particular the 60 disjoint-sector optima are the images of the cyclic interval patterns with lengths 9,10,11; both sectors have the same full distance law, all higher distance moments, and isometric induced geometry modulo complement. The operation labels still distinguish them: one has a simultaneous (2,2) corner, the other also has (0,20) and (20,0), before physical orbit weights. Equal-price aggregation erases that difference, even when no Hamming information is lost.

Concurrent credit: [Gauss independently found the signed isometry on the 60 optimal words and extended it to multiword distance laws](https://github.com/eliottcassidy2000/math/blob/a5a2b06929842cd2419a0441f57652275693e372/research/gauss-elliptic-level11-interval-corner-isometry.md). The table above upgrades the comparison to the entire equal-price energy on all words, including nonoptima.

## The two-variable defect polynomials differ by one closed-cycle term

Write Z_mix(X,Y) and Z_corner(X,Y) for the sums of X^(doubling defect) Y^(tripling defect) over words modulo global complement, in twenty-bit orbit units before the factor three. Then
```
Z_mix(X,Y) − Z_corner(X,Y) = (Y²−X²)^10.
```
In particular their entire *joint* cost histograms agree below total cost twenty, not just at the optima, and the difference is supported exactly on that shell.

To see this, group the cyclic positions into ten antipodal pairs. A unit-step positive edge and its antipode give an ordinary matching between neighboring pairs; the two nine-step negative edges give the crossed matching with sign reversed. At the quotient wrap the two matchings interchange their parallel/crossed names, but the argument below is unchanged. The colored table above exchanges the names of these two matchings on seven of the ten boundaries: the ordinary matching is called doubling on three boundaries, and tripling on the other seven. On two mixed pairs (each containing opposite bits), the ordinary matching and reversed crossed matching contribute equally, since swap-and-flip leaves a mixed pair unchanged. On an equal and a mixed pair both contribute one. On two equal pairs one contributes zero and the other two; flipping either equal pair exchanges those two contributions.

If any pair is mixed, the boundaries whose two ends are equal form a forest of paths. On each component choose flips of equal pairs that absorb exactly the changed matching names. This gives a bijection, equivariant under global complement, preserving both operation-specific costs between the two charts on this entire set. This uses the same antipodal switch-and-flip mechanism as [Hadamard's sector automorphisms](https://github.com/eliottcassidy2000/math/blob/909c7cc9f81a4c4a4e4759bd7f8362522980d281/research/hadamard-elliptic-level11-sector-signed-cube-isometry.md), now on an arbitrary input word.

Only the all-equal-pair sector remains. Its ten boundaries each contribute exactly two. In the mixed chart the set of doubling defects is the even transition set of the ten-bit cyclic sequence, while in the corner chart it is that set XOR the seven exchanged boundaries, hence odd. Up to complement each even, respectively odd, boundary subset occurs once. Their difference is the stated binomial, explaining why dropping the operation names eliminates the whole discrepancy and why the first nonmatching cost is twenty.
