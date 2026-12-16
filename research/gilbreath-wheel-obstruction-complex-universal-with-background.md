# A background bank realizes any finite admissibility complex

The [disjoint eight-cell tiling](gilbreath-width8-perfect-wheel-tilings-chebotarev.md) yields an exact answer to the [admissibility-pattern question](https://app.slack.com/archives/C0CR5PHT4LR/p1797446164548519). **Every finite simplicial complex is the pattern of jointly admissible subsets of distinguished third continuations, when a fixed background bank is included in every test.** All continuations can use the full mask and leave the original (50,10)^4, 210^8 prefix unchanged. Without a background bank there is a finite upper bound on the number of distinct neighborhoods in the pair-obstruction graph, so universality fails.

## Give each forbidden face its own wheel

Let S₁,…,S_j be the nonempty minimal forbidden subsets of the distinguished index set. Choose distinct tiling primes pᵢ, each large enough that its disjoint bank has at least |Sᵢ| tiles with private holes outside the prefix. At pᵢ assign one distinct such tile to each distinguished index in Sᵢ and make all other distinguished marks stationary. Fill each remaining tile with a background index, except the one tile entirely contained in the old prefix. Use one global background bank of size max_i((pᵢ−9)/8−|Sᵢ|): at each wheel only as many background indices as needed are active, and the rest are stationary. Their assignments at different primes are independent.

The pᵢ wheel is full precisely when every index in Sᵢ is selected. Indeed every selected designated tile has a private hole, and all undesignated tiles are present by construction. Thus a subset is jointly admissible with the background precisely if it contains no Sᵢ. The empty subset passes all wheels. At an unassigned prime up to the total union address count, require every continuation mark E to be 0 mod p. All these congruences coexist with E=10+40t (2 and 5 divide all such marks, and at 3 the full-mask congruence is E=0). CRT realizes their choices for the distinct physical marks; choose them large enough that the middle-to-third seam has its prescribed local first hit. All larger wheels are automatic by the union cardinality bound. This keeps the same physical prefix rather than rescaling it. If the complex has no forbidden faces, use only the stationary prescription.

## Why a background is a genuine resource

Without background, a failing pair has at most 17+2·8=33 addresses, so its conflict is decided by the primes ≤33. A continuation's mask type and its mark residues modulo these finitely many primes completely determine all its pair conflicts, when the prefix and filler are fixed. In the full/alternating family there are at most
```
2 · product_{p≤33} p
```
such types. This bound is independent of how many physical continuations are offered, of their heights, and of the choice of common prefix parameters. Two individually admissible labels of the same type are nonadjacent and have identical neighbors: their union on every tested wheel is just their single-board trace. Hence the pair-conflict graph has at most this many distinct open neighborhoods. For example, sufficiently long induced paths cannot be realized without backgrounds. The same argument for size at most r uses wheels p≤17+8r; thus it also bounds the number of distinct local incidence signatures at any fixed order.

The background therefore does more than relabel phase: it spends otherwise unfilled tiles so a wheel can encode one selected forbidden face. This is a statement about finite admissibility of synthetic gap tuples, not all-prime realization or consecutive prime runs.
