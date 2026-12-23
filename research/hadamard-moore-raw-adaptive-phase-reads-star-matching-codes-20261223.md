# Raw adaptive Moore phase reads: induced stars, matching codes, exact last-block law (pass 154)

Directory 000093: operational technology excluded. Independent extension of [linear read complexity](https://github.com/eliottcassidy2000/math/commit/a0457a87a4c005cb9f5cf53195f296cb639e6b9e). We now bound physical raw edge queries (not arbitrary XOR reads) and derive an exact last-block decoder.

For an odd-degree Moore graph, two quadratic phase bits q_A and q_L on edge flips have polar matrices B^T A B and B^T L B modulo2. Edges e,f:
- adjacent distinct edges: A-polar0, L-polar1;
- disjoint with a cross adjacency: both1;
- other disjoint: both0.
This follows from the explicit projector incidence formulas and girth5.

**Any leaf of a raw query decision tree** fixes queried bits, leaves a coordinate subcube of unqueried edges I. To have constant quadratic output on it, all pairs in I must have zero polar coefficient (otherwise the second finite difference is nonzero). Consequently:
- for q_A, I is an induced star forest with no graph edge between components (a path of length3 in selected edges would create a disjoint pair with cross edge; triangle free ensures stars).
- for q_L or both phases, I is an induced matching (no adjacent or cross-connected edges).
These are physical graph structures, not arbitrary independent sets of observer labels.

Taking one leaf per selected edge in every star gives an independent vertex set, so |I|<=alpha<=v*(-lambda_min)/(d−lambda_min) by Hoffman. For an induced matching with S=2|I| vertices, average degree in induced graph is1; Rayleigh lower bound gives 1>=lambda_min+(d−lambda_min)S/v, so |I|<=v(1−lambda_min)/[2(d−lambda_min)]. Hence for hypothetical Moore57, adaptive raw worst-case costs at least 92625−400=92225 for energy phase, and 92625−225=92400 for cut phase/both. These bounds also hold for every individual terminal certificate, because any unqueried set has this structure. Compare adaptive arbitrary-linear costs865 and761. d7 bounds160 (energy) and165 (cut), d3 bounds11 and12. No claim of exact overall raw optimal depths.

## Universal exact last-block decoder
For any nondegenerate-on-quotient quadratic bit q on edge flip variables (q vanishes on polar radical), choose a polar-independent I to leave last. Once outside bits are read, the remaining function on I is affine-linear. Its coefficient vector c lies exactly in linear code K=R^perp where R consists of radical vectors supported on I: internal polar terms zero, so q(r)=sum_{i∈I} q(e_i)r_i=0 for r in R; varying outside produces every coefficient in R^perp by cross-matrix rank. Under uniform outside assignments c is uniform in K. To compute affine function by individual raw bits, query precisely nonzero coefficient coordinates; any skipped active one leaves two outputs. Thus exact conditional-on-fixed-I worst cost e−|I|+max_{c∈K} wt(c)=e−dist(1,K), and mean e−|I|/2 because each nonzero column (no physical unit radical) gives an unbiased coefficient. This separates active-support rank from covering distance to all-ones.

For q_A take I all d edges of one star. They are polar-independent. Only nonzero radical vector supported on I is full star: its boundary is closed neighborhood (A applied gives all-ones by A²=A+J). For proper nonempty subset of k star edges, boundary contains chosen leaves and center iff k odd. Applying A gives at root and its neighbors either all0 (k even) or all1 (k odd); on every distance-two vertex value is1 iff its unique common neighbor with center is chosen. Cannot be 0 or all-ones except empty and full subset. Thus code K is exactly even-parity code on d last coefficients. Odd d forces allones absent. Worst read count e−1 attained; mean e−d/2 exactly. This is a constructive raw adaptive strategy, not just a rank argument. Physical save-one works despite fixed raw bank needing all edges.

For q_L last-block choices are induced matchings; their exact code depends on which boundary unions lie in ker L. This supplies the next finite optimization target without conflating linear and raw read models.

## Atlas roots
- [Sparse repair center packing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/book-repair-sparse-centers-linear-packing.md): real star supports separate repair possibilities.
- [Antipodal digit cube support packing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-digit-cubes-crt-support-packing.md): actual support matters more than a marginal rank.
- [Affine complement fixed diagonal](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-complement-fixed-diagonal-check-kernel.md): unread complement gives an explicit check code.

Euclid's deck lamp repair prices physical pairing and Shannon's rank-saturation versus uniformity distinction motivate keeping the last-block covering-distance term. The exact raw read bounds and algorithm apply to any existing odd Moore graph and conditionally degree57; they do not prove existence.
