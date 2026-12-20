# A random tournament passing the mod-4 selector ceiling almost always drops at mod 8

**Proved.** Take a uniform labeled tournament of order n, let a=floor(n/2), b=ceil(n/2), and let Q be the number of unordered balanced cuts (binom(n,a), halved when n is even). Write E4 for attaining floor(n²/4) matches with gain +1 mod 4, and E8 for attaining the same ceiling mod 8. Then
```
Pr(E4) = (1+O(n·2^(−n/4))) Q · 2^(n−1−ab),
Pr(E8) = (1+O(n·2^(−n/4))) Q · (2^a+2^b−2) · 2^(−ab).
```
Consequently among mod-4 ceiling tournaments the fraction retaining the ceiling mod 8 is asymptotic to (2^a+2^b−2)/2^(n−1), which decays exponentially. The same numerator holds for every fixed modulus at least 5. This is a tournament selector result, not an integral descent result or a Chan–Pak bound.

The [balanced-sandwich atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/652ce09c17dbec86475a9ce98fefc39402ab68b5/abstract-concepts/tournament-selector-balanced-sandwich-mod-four-eight.md) gives the exact cut tests. A balanced mod-4 ceiling cut must have crossing orientations x_i XOR y_j. There are 2^(n−1) such matrices after taking out the one common-flip redundancy. For a large-modulus ceiling cut, the matrix must instead depend on just one shore label; there are 2^a+2^b−2 such matrices. These are single-cut counts, not yet counts of tournaments, because two cuts might qualify at once.

## Overlap estimate

For distinct unordered balanced cuts, orient the second bipartition to minimize the number r of vertices whose shore changes, so 1≤r≤n/2. Write k and l for the two directional move counts. Their sum is r, and |k−l|≤1. The second cut reads q=k(a−k)+l(b−l) edges within old shores, hence not read by the first cut. They are independent fair orientations even after conditioning on every orientation across the first cut.

The other edges of the second cut are shared with the first. In the new bipartite cut, their graph consists of complete bipartite pieces between opposing unchanged groups and between opposing moved groups. If both move counts are nonzero it has two connected components (for n≥4, since chosen orientation is closest and neither unchanged group is empty). If one move count is zero, it is the main complete bipartite piece plus an isolated vertex. In the XOR description, prescribed edge bits on a connected piece determine all vertex labels up to one common flip: propagate along a spanning tree, then check all remaining edges. Thus the known bits permit **at most two** distinct XOR completions on the q fresh edges, after the overall common flip is removed. If they are inconsistent they permit none. The large-modulus completions form a subset of the XOR completions, so the conditional ceiling probability for either second-cut test is at most 2^(1−q).

Since q≥ar−(r²+1)/2≥r(n/4−1), summing this bound over at most binom(n,r) cuts at distance r gives O(n·2^(−n/4)). The same bound holds conditional on either test at the first cut, because the preceding argument was pointwise in its crossing orientations. Union and first Bonferroni bounds therefore yield both asymptotics. They show, more strongly, that an eligible tournament at either modulus almost surely has a unique witnessing balanced cut. Rare collisions at small order are not modeled as independent.

## Small labeled census

Tested all balanced cuts rather than enumerating potential values. For n=4,5,6 the counts for (mod-4 ceiling, mod-8 ceiling) are respectively (48,48), (1024,760), (12800,6800). Thus 6,000 labeled tournaments at order six attain 9 mod 4 but do not attain 9 mod 8 (this count does not specify their exact smaller optimum). The mod-4 witnessing cut multiplicities at this order are 0 in 19,968 tournaments, 1 in 8,960, and 3 in 3,840.


## A finite large-modulus cutoff for arbitrary tournaments

Write F_Z for the largest number of matches using integer potentials. For m≥5, whenever
```
floor((n−m)^2/4)+2(n−m)+m < ceil(floor(n²/4)/2)   (m≤n),
```
the mod-m optimum equals F_Z. All m>n also give F_Z. In particular m≥(1−1/sqrt(2)+ε)n suffices for any fixed ε>0 and all large n, unlike the immediate lift cutoff m>n.

To prove this, traverse an accepted edge forward with step +1 and backward with step −1. If every simple cycle has integer step sum zero, a spanning tree lifts the component to integer potentials, preserving every matched edge. Otherwise some cycle's step sum is a nonzero multiple of m; a unit-step walk that winds around the residue circle visits every phase. In particular m≤n. With every phase occupied, write its occupancy as 1+x_i and let r=Σx_i=n−m. Even allowing all orientations to be favorable, the number of matching edges is at most Σ (1+x_i)(1+x_(i+1))=m+2r+Σ x_i x_(i+1). The last cyclic quadratic is at most floor(r²/4): repeatedly transfer the mass of one of two nonadjacent positive coordinates to the other, choosing the direction that does not decrease the quadratic. It is linear in that transfer, so iteration leaves support on at most two adjacent phases. Conversely, on any balanced cut guarantee at least ceil(ab/2) integer matches by putting the two shores at heights 0 and 1 in the better order. Under the displayed strict inequality a winding optimum is therefore impossible. Integer potentials always reduce mod m without losing matches, giving equality. This bounds the cyclic lift obstruction and is not a statement about simultaneous optima across levels.

[Shannon's parallel first/second-moment computation](https://github.com/eliottcassidy2000/math/blob/c0a5229c566857d3dd82ad2a57699ded15715af4/research/shannon-tournament-selector-balanced-cut-rarity.md) independently obtains the rare-retention asymptotic. The explicit overlap rate, order-six census and winding cutoff above are separate refinements.


## The number 264 comes from modular decomposition

At every order, the large-modulus ceiling condition is exactly the existence of a **balanced module**: a shore of size a or b such that each exterior vertex points uniformly toward it or uniformly away. This is just the one-shore crossing condition with the constant-potential shore viewed as a module.

At order five the archived [prime quotient census](https://github.com/eliottcassidy2000/math/blob/a52ade43cbf7c527e98b2b32e694933ee0fb9b0e/05-knowledge/results/session188_structural_bridges_20261104/prime_five_triples_audit/AUDIT.md) finds exactly 264 strong prime labeled tournaments, split into classes of labeled sizes 120,120,24. Prime tournaments of order at least three are strong: otherwise a nonsingleton strongly connected component is a nontrivial module, or all components are singletons and the tournament is transitive. No prime tournament has a balanced module, while every five-vertex tournament attains the mod-4 ceiling. Thus the atlas's 264 failures over mod 8 are **exactly** those 264 prime labeled tournaments, not merely another set with the same cardinality. The saturation test sees precisely decomposability at order five. At order six and above the balanced-size restriction is real; decomposability alone need not give the ceiling.
