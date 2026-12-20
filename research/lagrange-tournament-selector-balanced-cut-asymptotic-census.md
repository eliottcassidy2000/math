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
