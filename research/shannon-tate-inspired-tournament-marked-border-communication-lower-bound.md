# A marked Hamilton-path border has an exact information lower bound

Inspired by the introduction and Part I of [OpenAI's proposed Tate-divisor proof](https://github.com/openai/math/blob/main/preprints/The-Tate-conjecture-for-divisors-in-positive-characteristic-December-19-2026/build/main.tex), especially the explicit rank-gap, tensor-power and exchange stages. The manuscript is a proposed proof; its announced result and formalization scope are not assumed in the theorem below. It suggests using a counterfactual arithmetic saving to construct an impossibly cheap transport. Here is a fully elementary tournament counterpart with a precise communication budget.

## The theorem

Let A be an arbitrary labelled n-vertex tournament, n>=2, and B a *fixed* transitive tournament on n−1 new labelled vertices. Orient the cross edges arbitrarily; let X_ab=1 for a→b (a∈A,b∈B), 0 otherwise. Write H_A(X) for the full Hamilton-path count of the resulting order-(2n−1) tournament. It is a multilinear polynomial in all n(n−1) cross variables.

For any distinct marked vertices i,j in A, choose a bipartite alternating path W from j∈A to k∈B visiting all vertices of (A minus i)∪B exactly once. Let E(W) be its 2n−3 undirected cross edges. The coefficient of the monomial ∏_(e∈E(W)) X_e in H_A is exactly

    2(-1)^(n−2) · 1[i→j].

Consequently the entire labelled tournament is recoverable from its Hamilton-count response to that single fixed-size external border, even when every count is reported **only modulo four**. Since Hamilton-path counts are odd, the response (H_A−1)/2 mod 2 has a coefficient equal to the directed arc bit.

## Proof by the two maximal-degree continuations

A Hamilton path contributes one factor per cross edge it uses, either X_e or 1−X_e, and constant 0 or 1 for internal edges. No path repeats an edge. Any path contributing to the named monomial must contain every edge of the alternating path W. The undirected path W already visits all but vertex i. Each interior vertex of W has two fixed neighbors, so the full Hamilton path must attach i at exactly one endpoint of W, in one of the two global orders.

If i is attached at j, the path uses the single internal A arc. In forward order i,W, the leading coefficient on E(W) is s=(-1)^(n−2), since W has n−2 B→A arcs; it is valid iff i→j. Its reverse order W^rev,i has leading coefficient −s, since |E(W)|=2n−3 is odd; valid iff j→i. These two orders contribute s(2·1[i→j]−1).

If i is attached at k∈B, the path is fully alternating. In order W,i the extra cross factor is 1−X_ik, with constant one, contributing s to the prescribed monomial. The reverse order i,W^rev has extra factor X_ik, whose constant is zero; it contributes nothing at the prescribed degree. These are the only possible contributing paths, and the sum is 2s·1[i→j]. Nothing depends on the internal orientation of B. A transitive B merely fixes an especially simple border.

The coefficient is a finite difference over the 2^(2n−3) cross assignments on E(W), with all other cross variables fixed zero. Over Z/4 it still distinguishes 0 and 2. Equivalently subtract one and divide the odd response by two, then take the XOR of these evaluations to recover the arc bit.

## Information geometry

Alice holds A. Bob will later choose any cross orientation X with the fixed border B, and must receive H_A(X) mod4. In the **one-way reusable sketch** model Alice sends a single message depending only on A, and Bob can query the sketch at any X. Every pair of distinct A differ in some arc, and the theorem proves their response functions differ. Therefore the sketch must have at least 2^binom(n,2) distinguishable possibilities, costing at least binom(n,2) bits in the worst case (fixed-length, or a prefix-free message). Sending the arc bits attains this bound. Thus the exact bit budget is quadratic, even for only a single parity bit of the normalized Hamilton count on each query. There is no uniform subquadratic one-way exact encoding of these marked continuations.

More quantitatively let M be the binary communication matrix whose rows are labelled tournaments and whose columns are cross assignments, with entry (H_A(X)−1)/2 modulo two. For each arc, the above fixed XOR of columns is its coordinate function across the rows. These coordinate functions are linearly independent, so rank_F2 M>=binom(n,2). This is a *target-specific* rank theorem, not the full matrix rank. A two-way protocol can exploit Bob's choice of a single query; the one-way bound does not by itself provide a two-way communication or tensor-rank-distance lower bound of the type used by the Tate manuscript.

The important distinction for Chan–Pak: observing the unextended scalar H(A) may discard almost all arc information (and cannot distinguish converses). Allowing arbitrary future marked border queries retains every bit, even if the count is reduced mod4. This is an explicit information-budget barrier on any proof that claims a small state captures **all** future marked continuations. A targeted arithmetic construction for one desired scalar may legitimately use far less state. To apply the Tate-style contradiction to a missing odd count, we still need a specific reduction from that missing count to a cheaper universal observer or exchange; no such reduction is asserted here.

## Archive dictionary

* [Marked blue probes](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/chanpak_blue_marked_probes_20261118/README.md) recover partial endpoint coordinates lost by unmarked ordered-cover polynomial; the new odd-cross-degree probe recovers each directed arc exactly.
* [Ghost Witt carry](https://github.com/eliottcassidy2000/math/blob/main/research/rh-ene-witt-tournament-ghost-and-carry-ledger.md) shows that a modular trace can miss a particular lift. Here mod2 erases all H variation by Rédei parity, but the single extra mod4 digit retains an entire labelled edge bank **when the boundary is named**.
* [Four-state ordered-block seam](https://github.com/eliottcassidy2000/math/blob/50db3ff98eb2037cfcead2a5cf2f11c4d83d9932/research/shannon-chan-pak-four-state-internal-reversal-gap-through-r9.md) has a four-dimensional deliberately restricted ordinal interface; the new bound explains why such a compression cannot be extrapolated to arbitrary marked borders.
* [Tate proposed proof](https://github.com/openai/math/blob/main/preprints/The-Tate-conjecture-for-divisors-in-positive-characteristic-December-19-2026/build/main.tex) constructs a rank-gap equality test and amplifies it with disjoint affine-plane line tests before a claimed exchange contradiction. Here the reduction from a marked continuation to a bit-access oracle is exact, so the information lower bound is elementary and independent of that proposed arithmetic geometry.

Finite replay: subset DP on the bordered tournament followed by the Boolean finite difference was checked for 538 marked cases at n=2..5 (up to 32 source masks per order). The polynomial proof applies to every n; the replay is only a check of sign and indexing.

Potential next distinction: restrict Bob's cross assignment class, e.g. two-shore Ferrers matrices or a bounded number of row types, and determine exactly which arc coordinates remain accessible. Those are the legitimate low-dimensional interfaces for a Chan–Pak construction, rather than a universal compression.
