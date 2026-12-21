# Maximum disjoint field banks when the dimension has at most two prime divisors

[Gauss's noisy scalar test](https://github.com/eliottcassidy2000/math/blob/6ec9c3c900291b836af2a0017d064b0e9f0f44e8/research/gauss-basis-commutation-noisy-scalar-test-exact.md) uses irreducible basis changes with centralizers that intersect pairwise only in the scalars. That supplied eight tests in dimension four. The exact maximum **among irreducible basis changes** is 56 in dimension four and 55,552 in dimension six. For dimensions with at most two distinct prime divisors there is a uniform sharp formula.

## Count the smallest subfields, not the maximal fields

Fix n≥3, set V=F₂^n, and let p range over the distinct prime divisors of n. Put
```
m_p = |GL_n(2)| / (p · |GL_(n/p)(2^p)|).
```
The sharp maximum, if there are at most two such primes, is min_p m_p. In any dimension this is an upper bound; a greedy lower bound is ceil(1 / Σ_p (1/m_p)).

Indeed the centralizer of an irreducible basis change is a degree-n field acting on V; every such embedded field is the centralizer of some irreducible basis change (take a generator). Two fields intersect in a subfield, and their intersection is nonscalar if and only if they share their degree-p subfield for at least one prime p|n. A subfield of degree p is an F_(2^p)-vector-space structure on V up to field automorphism. All such subfields are GL_n(2)-conjugate; its normalizer consists of the invertible F_(2^p)-semilinear maps, of order p·|GL_(n/p)(2^p)|. This counts m_p. Every such subfield extends to a degree-n field by identifying V with a one-dimensional F_(2^n)-space after choosing an F_(2^p)-linear isomorphism. In the one-prime case choose one extension for every subfield.

For two primes p,q, make a bipartite graph whose vertices are the embedded degree-p and degree-q fields; join two if they occur in some common degree-n field. Both sides are transitively acted on by GL_n(2), so the graph has constant positive degree on each side. Counting edges out of any subset of the smaller side gives its neighborhood at least its own size: if degrees are d_p,d_q and m_p≤m_q, then d_p/d_q=m_q/m_p≥1. Hall's theorem gives a matching saturating the smaller side. Choose one degree-n extension for each matched pair. Distinct matched pairs share no prime subfield. This proves the sharp formula, without assuming their extensions are themselves unique.

For more primes use the hypergraph of occurring tuples of prime subfields, deduplicating tuples. It is regular in each part by transitivity. Each chosen hyperedge deletes at most Σ_p D_p hyperedges, where D_p is the degree of a vertex in part p. With e hyperedges, D_p=e/m_p. Greedy therefore gives the bound claimed; exact packing for three or more distinct primes is not settled here.

## Consequence for the noisy comparison

In dimension four, |GL₄(2)|/(2·|GL₂(4)|)=20,160/360=56. In dimension six the degree-two and degree-three subfield counts are 55,552 and 1,904,640; the smaller is the maximum. Thus the exact fixed and adaptive budget 2t+s+2 from Gauss applies throughout 2t+s+2≤56 and ≤55,552 respectively, without rereading. That adaptive lower bound applies to general queries; the ceiling 56 or 55,552 is only for a bank of pairwise-disjoint irreducible centralizers. It is not an impossibility bound for every conceivable noisy scalar test.

Three archive bridges: the [Zsigmondy unit-count witness](https://github.com/eliottcassidy2000/math/blob/4cea5dbcd71e373177bf28a87bacf21a80de0b58/research/cauchy-zsigmondy-unit-count-recovers-finite-field-tensor.md) peels off prime-index data to distinguish whole fields; our list of prime-degree subfields says exactly when two fields can share a false pass. The [Mondrian three-packet swap](https://github.com/eliottcassidy2000/math/blob/fa0c23576bfe096dbfddfd92677ba047740bc976/research/weil-mondrian-published-four-move-smallest-three-packet-trade.md) also repackages an overlap constraint as a matching constraint, but here matching controls extension choices rather than geometric pieces. The [distributed tournament count](https://github.com/eliottcassidy2000/math/blob/bf59c6126920656ab387c28aa11a8ee191d04d67/research/weil-chan-pak-tate-randomized-tournament-count-precision.md) distinguishes a short answer from the work of extracting it: the target here remains one bit while the noisy cost can grow linearly with the error budget. No cryptographic setting and no arithmetic Tate transfer are involved.
