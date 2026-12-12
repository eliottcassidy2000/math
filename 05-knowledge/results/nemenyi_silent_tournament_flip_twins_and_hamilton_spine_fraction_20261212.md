# A silent tournament flip is typically a twin edge, visible on almost every spine

The [March symmetry audit](https://github.com/eliottcassidy2000/math/blob/4309986ad80b5899ad16e5d6516eeb70f3f075ec/03-artifacts/drafts/tiling-isomorphism-kernel.md) keeps track of whether an entire seam complement can preserve a class. This is a different, local statistic: one flip is silent if reversing that single edge produces an isomorphic tournament. It is visible to a Hamilton spine exactly when the edge is not one of that spine's consecutive arcs. We count actual edge flips, not entire seam complements.

For a uniformly random labeled tournament, writing S for the event that any silent edge exists,
\[
\Pr(S)=\binom n2\,2^{-(n-2)}+O(n^4 2^{-2n}).
\]
Conditional on S there is, with probability tending to one, exactly one silent edge, and its two endpoints have identical orientations toward all other vertices. If V is the fraction of Hamilton paths that expose at least one silent edge as a free coordinate, then, conditional on S,
\[
n(1-V)\ \longrightarrow\ 2
\]
in probability. Both conclusions also hold for uniform unlabeled classes (the probability formula has the same error order). This is not the distribution induced by sampling a fixed-spine tiling uniformly and forgetting the spine.

## Which permutations can do it?

The permutation of unordered pairs induced by a vertex permutation is signed: a pair orbit is negative if returning to its unordered start reverses its endpoints. On an orbit, the number of arc changes between the tournament and its relabeled image has parity equal to the sign of that orbit (odd for negative). There is exactly one negative pair orbit for each even vertex cycle, its antipodal pairs; no other orbit can return with opposite endpoints. Thus a permutation makes exactly one changed arc only if it has exactly one even vertex cycle, of length 2r. If it has c pair orbits, the count of such tournaments is r·2^c: pick the changed arc in the length-r negative orbit, then choose the first bit of each orbit, after which all bits are forced.

For a single transposition these are exactly the twins in the theorem. For all other contributing permutations the total probability, even summed over permutations, is O(n^6 2^(−3n)). Here are the bounds in detail. Let s be the moved support. The cases s=4,5 have three units of orbit deficit per fixed vertex (a four-cycle, or a two-cycle and a three-cycle). For general s, the deficit between moved and fixed vertices is at least s(n−s)/2. Within moved vertices, at most s/2 unordered pairs are fixed and all other orbits have length at least two, so the total deficit is at least s(2n−s−2)/4. For 6≤s≤n/2, this bound starts at 3n−12 and increases by at least n/4−1 per extra support point. There are at most n^s permutations of support s and r≤s/2, so a geometric tail gives the stated bound. If s>n/2 the deficit is quadratic in n and the n! permutations do not affect the order of the bound.

A fixed twin pair has probability 2^(−(n−2)). Two disjoint pairs impose two equalities per outside vertex and three on their four mutual arcs, for probability 2^(−(2n−5)); overlapping pairs impose two equalities per outside vertex and two on the internal triple, for probability 2^(−(2n−4)). Inclusion-exclusion gives the displayed first-order formula and shows that two or more silent edges are negligible conditional on S. For uniform classes, normalized orbit weighting multiplies labeled probability by |Aut| and normalizes by E|Aut|. The global sum ∑_(π≠1)Pr(πT=T)=O(n³2^(−2n)): an automorphism can have only odd cycles, support three costs 2(n−3) even ignoring the internal deficit, support five costs 4(n−5), and all supports ≥6 use the preceding quadratic bound. These extra weights are negligible even relative to S; this justifies the unlabeled claims.

## How many spines hide that edge?

Fix the twin endpoints u→v. Their contracted tournament U is a fresh uniform tournament on n−1 vertices. The number C of Hamilton paths using u→v equals H(U) exactly, by contraction and expansion. A Hamilton path not using it cannot have either twin separated from the other by just one intermediate vertex, since that would demand opposite orientations from twins to the same vertex. Let W count the remaining paths where their positions differ by at least three. Put M=n!−2(n−1)!−2(n−2)(n−2)!, the number of candidate permutations for W. For each such permutation, contracting the twins makes its n−1 orientation constraints distinct, with independent random signs; hence E W=M·2^(−(n−1)). This gives
\[
\mathbb E C=(n-1)!2^{-(n-2)},\qquad \mathbb E H(T)=(n!-2(n-2)(n-2)!)2^{-(n-1)}.
\]
The ratio of expectations alone does not prove a typical spine fraction. We give a direct second-moment argument.

Normalize W by its expectation, and draw two independent uniform candidate permutations. Expanding the second moment, a common set F of k orientation constraints contributes the product of their demanded signs relative to each other; the empty set contributes one. This follows because each shared edge gives a factor 2 when demands agree and zero otherwise, i.e. 1 plus their sign product. Fix the first permutation. For a fixed subset F of its edges, if F has an isolated ordinary edge component (neither endpoint the contracted twin vertex), swap the two endpoints of that edge in the second permutation whenever F is present. They are consecutive, their swap preserves the twin positions and all other F demands, and the contribution from this F cancels exactly.

For each fixed k≥1, the number of subsets of the first constraint graph without such an isolated component is O_k(n^floor(k/2)): components not containing the special vertex have at least two edges and are determined up to O_k(1) by a root vertex since the graph has maximum degree four. A possible component containing the special vertex has O_k(1) choices. The probability the second candidate contains a given k-edge subset is at most 32·2^k/(n)_k for all large n. Indeed there are at most 2^4 lifts of edges incident with the special vertex; each consistent lift must form vertex-disjoint paths in the uncontracted permutation, and contracting those chains gives at most 2^k(n−k)! orders. Candidate permutations are at least half of all permutations for all large n. Thus each fixed-k nonempty contribution tends to zero. The absolute tail past k=K is uniformly at most 32∑_(k>K)2^k/k!, by the bound binom(n−1,k) on all possible first subsets. Letting K grow proves the second moment tends to one. The same argument without the special vertex proves concentration for H(U).

It follows that nC/(C+W) tends to 2 in probability in the fixed-twin model. To transfer to conditioning on S, sum over the \(\binom n2\) choices of fixed twin pair: each pair has the same exceptional conditional probability by symmetry, and simultaneous twins and all non-twin witnesses are negligible by the previous bounds. On the remaining event the one silent free coordinate is absent on exactly the C paths that traverse it, so 1−V=C/(C+W), proving the result.

## Literal checks and a sharper finite statistic

All labeled tournaments through n=5 were checked against every vertex permutation for exactly-one-edge relabelings: 6, 48, 680 have a silent edge at n=3,4,5, and 0,24,240 respectively have at least one non-twin silent edge. This finite behavior need not resemble the asymptotic yet. Exhaustive twin-conditioned enumeration through n=6 checked both expectation formulas, by testing 1,098 tournaments with a fixed ordered twin pair and listing all Hamilton spines.

For a directly pinned Hamilton spine, a free edge whose endpoints occur exactly two positions apart cannot be a twin edge (the intermediate vertex witnesses opposite orientations). For endpoints separated by at least three, the twin probability is exactly 2^(−(n−2)) even conditional on the spine, since at most one of the two comparisons to each outside vertex is prescribed. Thus separation two is a literal local exclusion, not an assumption of independence across all free coordinates.


In fact there are exactly binom(n−2,2) eligible free pairs for twin silence in a fixed path, after excluding distance one (path edges) and distance two. The expected fraction of silent **free coordinates** for uniform labeled tilings on that spine is consequently
\[
\frac{n-3}{n-1}\,2^{-(n-2)}+O(n^6 2^{-2n}).
\]
The probability of at least one silent free coordinate is
\[
\binom{n-2}{2}\,2^{-(n-2)}+O(n^6 2^{-2n}).
\]
For the errors, conditioning on the pinned spine costs only a factor 2^(n−1) for the global non-twin bound. For an intersection of two twin events, at most eight of the pinned arcs touch the union of their endpoints; all others are independent of the twin comparisons. Conditioning costs at most 2^8 on each intersection bound, so the sum of these overlap probabilities is still O(n^4 2^(−2n)). Linearity of expectation for the fraction does not even need the overlap bound. This separates the fixed-spine law from the conditional fraction of spines in a given class proved above.
