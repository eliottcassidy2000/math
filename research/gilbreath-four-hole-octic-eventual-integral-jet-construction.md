# Four-hole octics: the exact eventual Newton test, and a construction

This is an eventual-width theorem for the frozen minimum-sign probes, not a statement about prime gaps. It complements the [finite width 16,384 exclusion](https://github.com/eliottcassidy2000/math/blob/290f270de911c33481d149f2adbdd92dd5352ae4/research/gilbreath-four-missing-octic-exclusion-16384.md) and the [gap-three divisibility barrier](https://github.com/eliottcassidy2000/math/blob/cdcc409d924ed2042443d988892ffef0ced4ce71/research/gilbreath-octic-gap-three-8192-divisibility.md). It answers the wider question in a different direction: the correct full set of moment congruences is sufficient at some dyadic width. In particular, all four-hole shapes cannot be excluded.

## Exact criterion

Fix the hole positions a,a+x,a+z,a+x+z, the signs (+,−,−,+), and the signs on their surviving lone partners. Take a prefix of b₀ full-pair slots, b₀ a power of two at least 32, containing the holes and partners. Orient each available full pair (−,+) there. Let F₀(X) be the probe for that prefix: stencils (1,−1,−1,1) at the holes and (1,−3,3,−1) at the other blocks.

Put W=X⁸, u=W−1, and D(X)=(1−X)³(X⁴−1). A full pair at slot j contributes ±D(X)Wʲ. If the lone signs do not sum to zero, no octic is possible: modulo (1−X)⁴ the holes cancel and the complete pairs begin at order four. Otherwise F₀ vanishes to order at least four and we may form the length-five rational Taylor jet
```
J(u) = F₀((1+u)^(1/8))/(2 D((1+u)^(1/8))) mod u^5 .
```
The hole positions and lone signs extend to an octic at some dyadic width **if and only if J belongs to Z[u]/(u⁵)**. Once one width works, all larger dyadic widths work with the same hole data. For arbitrary finite hole lists the same criterion works whenever F₀ has order at least four.

Necessity: tile a suffix of pair slots in 32-slot blocks with the signed Thue–Morse word. A block contributes ±D(X) Wᵇ ∏(1−W^(2^i)), i=0,…,4, and hence has no effect through degree eight. Pad any proposed board and the reference to a common dyadic width. Their difference divided by 2D is a signed sum of Wʲ over actual flipped pairs. In the coordinate u each Wʲ=(1+u)ʲ has integral coefficients. Thus a fractional entry in J cannot be repaired.

Sufficiency: use those same neutral blocks, but allow the overall sign of each suffix block to vary. Reading only one slot of any block makes its baseline sign freely selectable. Thus any finite set of separated slots (at most one in each block) can implement a correction −2D∑ εⱼWʲ with independently prescribed εⱼ=±1. At grade k≤4 use gadgets
```
W^b ∏_{i=0}^{k−1}(1−W^d_i).
```
Place one gadget with all d_i distinct successive powers of two, starting at 32, and the other with successive powers of three, starting at 81. Their subset sums are separated by at least 32, so each monomial occupies its own block. Each gadget has all lower grades zero, and the magnitude of its grade-k coefficient is respectively a power of two or a power of three. They are coprime. Bézout gives any desired integer in that grade using signed copies, placed in disjoint fresh blocks. At k=0 a single monomial gives coefficient one. Repair grades 0,1,2,3,4 in that order; the shift W^b never changes the leading coefficient. Only finitely many fresh blocks are used, so round up to a dyadic width and fill the rest neutrally. No previously set grade changes. This is a constructive existence argument, not a practical minimum-width search.

## Explicit admissible four-hole data

Take a=0,x=32,z=192 and b₀=128. The holes are {0,32,192,224}; their lone partners {1,33,193,225} have signs (+,−,+,−), respectively. For the would-be reversal indices j in the all-plus prefix, the forced sums of powers of degrees zero through four, computed via the centered ledger, are:
```
−24546, −1367960, −95623180, −7489110704, −626340637492.
```
The corresponding coefficients in J are
```
−24546, −1367960, −47127610, −1200829514, −24268734187.
```
These are not reversal counts in that prefix; negative values are expected. They are signed correction targets for the freely oriented fresh blocks. To replay, use c(i)=2i−224, evaluate F₀ with the two listed stencils, and solve F₀=2D∑J_k(X⁸−1)^k modulo (X−1)^9. Equivalently use the [centered moment formulas](https://github.com/eliottcassidy2000/math/blob/cdcc409d924ed2042443d988892ffef0ced4ce71/research/gilbreath-octic-gap-three-8192-divisibility.md), then change from j^k to binom(j,k). Thus the missing-block sector can in fact kill degree eight on a sufficiently wide finite board. The least such width, a reasonably short repair for this example, and prime-tape realizability remain separate questions.

## Reusable mechanism

The [projected Newton lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/projected-newton-lattice-for-unequal-moment-precision.md) first suggests testing the joint jet. The extra ingredient is the independent overall sign on each neutral packet. A formal integral combination of Newton columns normally permits repeated columns or coefficients outside {−1,0,1}. Two coprime sparse stencils per grade and disjoint translations remove *both* restrictions together. This is why passing the full Newton test, not passing each integral power-sum test separately, becomes sufficient here.
