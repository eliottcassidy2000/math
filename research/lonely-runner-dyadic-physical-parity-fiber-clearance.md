# Splitting the actual dyadic shift grid lets all even guards disappear from one fiber

Let N=2^h, h≥2, and work at distance 1/N. Every moving speed divisible by N is assumed not divisible by N²; those anchors are safe at every odd-numerator time q/N². Let m be the number of odd moving speeds, counted with multiplicity, and let J be the multiset of valuations of the even nonanchor speeds (1≤j<h).

For each 1≤b≤h, the odd-numerator grid splits into 2^{b−1}N fibers labeled by odd r mod 2^b N, each with N/2^b actual times. A sufficient condition for a lonely time is
```
m < N/2^b    and    Σ_(j∈J) 2^(1−min(h,b+j)) < 1.
```
More precisely, writing M=2^{b−1}N and S for the displayed sum, there are at least M max(0,1−S) fibers completely clear of even bad shifts. Each then contains at least N/2^b−m lonely times. In particular b=1 allows m<N/2 and Σ 2^(−j)<1, so any three guards of valuations at least two can all be cleared on a **parity fiber**, even when no full shift row clears all three.

## Exact hit count

The times in a fiber are (r+k·2^b N)/N². An anchor v=Nu has distance ||ur/N||, independent of k and ≥1/N. For speed v=2^j u with u odd and b+j≤h, set D=2^(h−b−j). The set of locations in the fiber is the full D-point coset with offset, and the least distance is
```
||ur/(2^b N)|| / D.
```
Thus the fiber contains a bad time exactly when its odd residue ur mod 2^b N has centered absolute value <N/2^j. Multiplication by u is a permutation, and this even integer cutoff has exactly N/2^j odd residues in its open centered interval. The hit fraction is 2^(1−b−j).

If b+j>h, the runner is stationary on the fiber. Its location depends only on r mod N²/2^j, and the latter modulus divides 2^b N, so the same direct count now gives hit fraction 2/N. This proves the exact individual hit fraction in both regimes. Union bound leaves the claimed number of clean fibers. An odd speed runs through an equally spaced full orbit of size N/2^b within each fiber. An open interval of length 2/N can contain at most one such point because b≥1. Subtracting the m odd-runner hits proves the last bound.

The count replayed all 350 (h,b,j,u) combinations for h=2,…,6 and u=1,3,5,7,9. The strict union bound cannot always be replaced by a weak one for even clearance: take valuations h−1 and one odd representative from each pair ±u of units mod 2N. The corresponding speed is bad exactly at r=±u^(-1) mod 2N, tiling the b=1 fibers. One may choose fewer odd speeds (or different times) and still find loneliness; this only shows the clearance bound is sharp as a condition on valuations alone at equality.

## Sixteen-runner fixture where full-row clearance fails

At N=16 choose moving speeds
```
1,3,5,7,9,11,13;  4,12,20;  16,32,48,64,80.
```
Their nominal full-row capacity is 26. The three guards have no simultaneously safe *full* row at any odd r mod 16. On b=1, the even-free residues mod 32 are exactly 5,9,15,17,23,27. A direct integer witness is 41/256 (fiber 9); all distances are computed by centered residues mod 256. The valuation criterion alone guarantees at least four clean parity fibers of eight shifts each, with at least one lonely shift per clean fiber. This is not the general sixteen-runner case.

## Comparison and archive lenses

- [Nemenyi's physical full-row pair test](https://github.com/eliottcassidy2000/math/blob/8c9ec13e210c02907e91684affc4d897dd8b6f41/research/lonely-runner-dyadic-actual-phase-two-guard-simultaneous-drop.md) clears two guards on an entire row and classifies the exceptional ratio. The present count changes what gets cleared; it does not assert all-shifts clearance for triples.
- The [fixed-fiber ledger atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) suggests keeping actual fibers, not compensating one lost phase with a different one.
- [March tournament coset tower](https://github.com/eliottcassidy2000/math/commit/bbf953fb21378a22384bcf2c3a706c4ddb482e36) suggested re-quotienting a fixed object rather than adding arbitrary free phase parameters. [June LRC dyadic sectors](https://github.com/eliottcassidy2000/math/commit/858ac9a50d62af563120695e5d2cfb304d3cbce3) separates exact orbit lengths from coverage; both are needed in the transition at b+j=h. [October Collatz Farey addresses](https://github.com/eliottcassidy2000/math/commit/836cb689df8f365bf6e0b9aca036501331c50cba) keeps a discarded prefix mark when refining a dyadic class. Here that mark is the original residue r, not a newly chosen runner-by-runner phase.
