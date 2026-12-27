# Centered exchange charts lower the DRT integral cutoff to order 63

**Proved:** every doubly regular tournament of order n=4m−1≥63 has connected transitive-face exchange. Its directed-triangle simplicial complex therefore has integral H₁=Z/3. This sharpens the [order-583 exchange proof](https://github.com/eliottcassidy2000/math/commit/885e5593fd77c6c9df6898d67bb9f3f501b9e9a4). Credit Fermat for the intervening observation that a component with a short shore forces its other shore to be short by centered mixing, and for subtracting the two endpoint coordinates from the variance. Here we iterate the short-shore bound, center the exact chart variance, and charge the two types of missing transition to one exceptional set.

Let l=m−1, S the skew sign matrix, SSᵀ=nI−J. For a→b split the other sites into I (common in), O (common out), M (a→d→b), C (b→d→a), with sizes l,l,l,m. The local exchange graph has sides I,O and edges c→d for c in O,d in I.

## The variance on a chart side is at most lm, centered at m/2

Set z=S1_I. It has total zero, sum on I zero, and equals −l at a and b. Write O', M', C' for its sums over those sets. From orthogonality, z·Se_a=z·Se_b=−l; reading signs in the four parts gives
```
−O'−M'+C'=−2l,   −O'+M'−C'=0,   O'+M'+C'=2l.
```
Thus O'=M'=l,C'=0. The norm squared on the whole graph is l(n−l). Subtract the two endpoint squares 2l², at least l for the M part, and another l when subtracting the mean 1 on O. This leaves at most lm. At c in O its degree in the local exchange graph has 2deg(c)−m=z(c)−1. Converse gives the same conclusion for I. In particular for any a₀<m/2 each side has at most K=floor(lm/(m−2a₀)²) vertices of degree ≤a₀ or ≥m−a₀, **combined**.

## Shrink the exceptional components on both sides

Centered mixing for disjoint anticomplete sets of sizes x,b gives n x b≤(n−x)(n−b), from the zero-sum projections of their indicators. Hence x≤F(b):=floor(n(n−b)/(nb+n−b)). If a local component has one shore ≤floor(l/2), apply this to the opposite shore of size x and the complement of the small shore. Once both sizes are ≤a₀, applying it twice replaces a₀ by F(l−a₀). For m≥21, one shore ≤l/2 first bounds the other by 6 (use b≥(n−3)/8); since 6≤l/2 it bounds both by 6. Then use b≥m−7 to get both ≤4, and b≥m−5 to get both ≤3. These inequalities are respectively F(b)<7, <5, <4 by substitution, with the latter two holding from n=83. There is at most one component with both shores larger than l/2. There must be one, since otherwise all degrees are at most a₀, while K<l. Every local vertex outside that giant has degree ≤a₀.

For m≥21 we can take a₀=3 and K≤1. At smaller m the five exact repetitions are recorded below.

## Gluing at a middle site

Let C(ab) denote the global exchange component containing the local giant of ab. A transitive triple (a,b,c) has two local degrees summing to m, as in the original proof. Since m>2a₀, it belongs to at least one of C(ab),C(bc). If they disagree, the triple in either fixed chart is outside that giant with degree ≤a₀, or inside and has degree ≥m−a₀. Thus at each marked arc in the middle-site transition graph, at most **K**, not 2K, transitions can disagree.

The transition graph at site b is a regular bipartite graph of degree l on shores of size N=2m−1. Its adjacencies are a→c between in-neighbors a and out-neighbors c of b. The centered singular norm is at most √n/2<√m: restrict the skew sign matrix to the two zero-sum shore spaces and divide by two, since the constant matrix vanishes there. Remove the transitions between unequal global components. The surviving minimum degree is s=l−K. If two components remain, take opposite shores X,Y from different components; both sizes are at least s. Their original edge density is at most K/s, whereas centered mixing gives density at least l/N−√m(N−s)/(Ns). So it suffices that B=l s−KN>√m(N−s).

| m | successive maximum bounds from floor(l/2) | K | B²−m(N−s)² |
| ---: | --- | ---: | ---: |
| 16 | 7,6,5,4 | 3 | 1793 |
| 17 | 8,6,5,4 | 3 | 5081 |
| 18 | 8,6,5,4 | 3 | 9751 |
| 19 | 9,6,4 | 2 | 37417 |
| 20 | 9,6,4 | 2 | 50345 |

All B are positive. For m≥21, K≤1, and the uncentered estimate already suffices since l−3K≥m−4>√n. The middle transition graph therefore connects its arc components at every site. All global exchange components C(ab) coincide, and every transitive triple belongs to one of them. The original integral boundary argument now applies. The interval below 63 is not settled here, and none of these are statements about path homology.

Archive connections: [relative acyclicity by deletion](https://github.com/eliottcassidy2000/math/commit/de30198be2b3ac17ceece4bfbeb184b717db6753) illustrates tracking local and global maps separately; [the literal boundary subspace](https://github.com/eliottcassidy2000/math/commit/731b1f75b71ae0d398f06a2d234db88d76788871) distinguishes integral generators from spans; [the essential H₁ hypothesis](https://github.com/eliottcassidy2000/math/commit/5c0950213cc47eb2920c9ce0219c975d557667ea) illustrates why a rank observation in a related theory cannot replace the actual quotient calculation.
