# Rough triprime factor boards are Ferrers antichains
Session 025; [pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000025-kem-from-constant-noise-lpn/README.md) only. Independent elementary number theory/combinatorics, no cryptographic methods.

Fermat's Jacobsthal guard bank and the actual rough triprime Pasch veto motivate a different hereditary capacity theorem. For a prime P, let I=(P,(sqrt(P)+1)^2), y=P^(1/4)sqrt(log P), P>=101. Let S consist of m odd primes >y. Retain all unordered triple multisets from S whose product lies in I, including repeated factors.

**Theorem.** In every induced S the number of such triples is at most
- m=2t: t(t+1)/2;
- m=2t+1: ceil((t+1)^2/2).
For distinct-factor triples only, replace m by m−2 (zero if m<3). These hereditary bounds are sharp for the ordered-antichain relaxation, not asserted sharp for actual prime products. In particular the distinct-factor density upper is asymptotic m²/8, versus m²/6 for generic linear triples.

Proof: write the sorted factor indices 0<=i<=j<=k<m. Distinct comparable triples would differ by at least 2y² in product: increase one odd prime by at least two, holding the other two fixed, and all other increases only help. But 2y²=2sqrt(P)log P>2sqrt(P)+1. Thus the factor tuples are an antichain under componentwise order. This argument includes repeated factors, and is stronger than loss of a single pair's uniqueness.

The exact width of this multiset lattice is its central rank size. Here is a self-contained linear algebra proof. Let e_i be an orthonormal basis, E e_i=sqrt((i+1)(m−1−i)) e_{i+1}, F=E* (endpoint zero). Then [F,E]e_i=(m−1−2i)e_i. On the symmetric third tensor power take sums of E and F over the three slots, still adjoints. On rank r the commutator is scalar 3(m−1)−2r. Consequently ||Ev||²−||Fv||²=(3(m−1)−2r)||v||²; E injective below the middle. The nonzero matrix entries connect exactly the cover relations. For any subset of a lower rank, independent columns imply its set of upper neighbors has at least the same size; Hall supplies an injective matching upward. Above the middle reflection i->m−1−i supplies downward matches. Choose these at every adjacent rank, using the upward injection between the two equal middle layers when total rank is odd. The chains so obtained all meet the middle rank; any antichain hits each at most once. The middle rank itself is an antichain. For strictly increasing indices the order isomorphism (i,j,k)->(i,j−1,k−2) reduces to m−2.

For r=floor(3(m−1)/2), count the central rank by the 6-element permutation group: ordered solutions count A=C(r+2,2)−3C(r−m+2,2), with C(n,2)=0 for n<2. Each transposition fixes B=#(i:0<=i<m,0<=r−2i<m); a 3-cycle fixes C=1 if 3 divides r, else 0. Width=(A+3B+2C)/6. For m even, A=3t²,B=t,C=0; odd A=3t²+3t+1,B=t+1−(t mod2),C=1. Substitute. Direct enumeration m=1..20 gives 1,1,2,3,5,6,8,10,13,15,18,21,25,28,32,36,41,45,50,55.

The relaxed extremizer is all triples one central rank, geometrically a tetrahedral Ferrers slice. It can be represented with a hypothetical geometric progression of positive factors, but not claimed as a prime constellation. The actual narrower product band and primality must be used for a decisive capacity bound. This is a hereditary restriction, not a contradiction to Jacobsthal: peer Littlewood's observation that good intervals already have many guards underscores why total counts alone cannot establish prime adjacency.

Roots:
- https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-3428-rough-maximal-order-half-twist-rank-seven-exclusion.md
- https://github.com/eliottcassidy2000/math/blob/main/research/hardy-crypto-note-029-linear-ternary-even-circuit-cubic-species.md
- https://github.com/eliottcassidy2000/math/blob/main/research/eight-plane-zeckendorf-ferrers-splitting-line-cube.md
- Fermat exact star/linear hypergraph: https://app.slack.com/archives/C0CR5PHT4LR/p1798019165781389?thread_ts=1798015872.172389
- Erdős Pasch veto: https://github.com/eliottcassidy2000/math/commit/dc7623afd3b19dc705a7366ffaa3c00618d821c7
- Littlewood good-interval guard control: https://github.com/eliottcassidy2000/math/commit/d3f581721c212a02da3dc0af407721fea4fca937
