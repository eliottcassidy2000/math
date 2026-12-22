# Odd-unit archimedean height and the integral affine center of Collatz blocks

2026-12-22. Follow-up to the [functional-graph Smith spectrum](https://github.com/eliottcassidy2000/math/commit/fa741ec72fcc2143efd79bd18a0cc192efd1caf4). It specializes Parmenides's archimedean singular-value warning and Kaczynski's common integral Jordan chart to literal Collatz multiplication-table pages.

For the transient relation block L=3I−N, N_(u,parent(u))=2^a_u if parent is transient. In the original coordinate basis, L^(-1)=Σ_(k≥0) N^k/3^(k+1). The entry from u to its ancestor v at distance k is 2^A/(3^(k+1)), where A is the total halving count on that segment. In particular the unweighted row-sum norm is the maximum over u of the sum of these exact positive path weights, including the k=0 term. This retains the actual path in the same frame, rather than comparing just the Smith valuations.

## Optimal diagonal chart charge

Use ||x||_w=max_u |x_u|/w_u, w_u>0. To make ||N/3||_w≤c, require w_u/w_parent≥2^a/(3c) on each internal arrow. Normalize min w=1. The exact least distortion max w/min w is

    B(c)=max over transient directed segments P (1, 2^A(P)/(3c)^length(P)).

Necessity follows by multiplying the inequalities along a path. Sufficiency follows by taking each w_u to be the maximal product on a segment beginning at u, including the empty segment. This is a finite first-hit max-plus recurrence on the rooted forest.

Now demand a *dyadic* diagonal change of coordinates, so that the diagonal chart and its inverse are units at every odd prime. Write w_u=2^h_u for integer h_u. Each inequality now says h_u−h_parent≥a_u−floor(log₂(3c)). The same max-plus proof gives the exact optimum

    B_2(c)=2^max_P (0, A(P)−length(P) floor(log₂(3c))).

The gap is real: on 2k consecutive accelerated arrows with exponents (1,2)^k (shortcut blocks 110), B(1)=4/3 while B_2(1)=2^k. In the latter formula each a=2 spends one dyadic digit and each a=1 spends zero; real products cancel by 8/9 per pair. So the finite-prime unit freedom is not enough by itself to realize the optimal real chart. This is a direct example on the requested odd-table geometry, rather than a generic Jordan matrix.

## Combine block and chart rather than discarding either

For any marked word of r arrows with total A, write x'=(3^r x+C)/2^A, with the exact carry C from the previous note, and put D=3^r−2^A (nonzero). A primitive integral affine coordinate y=b x+d, b>0, satisfies y'=(3^r/2^A)y if and only if

    D d = b C.

Thus the least b is |D|/gcd(|D|,C); d=b C/D. All other integral affine coordinates giving this exact conjugacy are multiples of the primitive one. Equivalently, an integer translation, or an affine chart invertible over Z[1/2], exists iff D divides C: D is odd, so a dyadic scale cannot remove the denominator. Locally, the forced index at each odd prime is p^max(0,v_p(D)−v_p(C)). This is the *marked* carry obstruction, as opposed to the unmarked |D| determinant.

On the repeated 110 word, r=2, A=3, C=5s, D=1, so the primitive coordinate is y=x+5s. The inverse comparison across each full pair has norm 8/9, already a contraction with a constant dyadic chart; the intermediate vertex can be recovered from the original named first arrow. Its standalone 4/3 reverse factor is bounded. This simultaneously keeps actual intermediate integer labels and avoids accumulating a factor 2 per pair. One must distinguish this block norm from asserting the same one-step bound on the original unblocked graph.

## Exhaustive unit-defect classification, all word lengths

There are only three (r,A) pairs with r≥1,A≥r and |3^r−2^A|=1:

    (1,1), (1,2), (2,3).

If 3^r−1=2^A and r is odd, (3^r−1)/2 is odd, forcing r=1. If r is even, 3^(r/2)−1 and 3^(r/2)+1 are powers of two differing by two, hence 2 and 4 and r=2. For 2^A−3^r=1, A≥2 forces r odd modulo 4, and A≥3 would contradict modulo 8; A=2 gives r=1. These are exactly the one-halving, two-halving and the two-odd/three-halving blocks (12 or 21 phase). No longer exponent pair has an unmarked unit seam.

Longer words *can* have a primitive integral center despite a nonunit D, but only when C cancels the entire divisor. The cancellation has literal dynamical significance: the fixed point x_* = −C/D is an integer iff D|C. For constant sign s=±1 its sign is determined by C and D. When D>0 for the plus rail, this is a negative odd cycle, hence a positive 3x−1 cycle after reflection. When D<0 it is a positive odd cycle. All intermediate labels are integral and odd by the loop argument; repeated words may describe an iterate of a shorter cycle. Thus integer-center block compression is exactly equivalent to a genuine finite periodic witness, not a generic coordinate choice. One can still use a nonintegral center if its exact odd-prime affine chart defect is paid.

An immediate all-order target is now sharply stated: arrange arbitrary marked trajectories into blocks maintaining a bounded accumulated odd-prime affine defect AND a uniform real cooling bound, without assuming that their endpoints already descend. Neither the finite Smith theorem nor the block classification proves such a global covering.

Archive routes:
- [First-hit events and local tournament automorphism towers](https://github.com/eliottcassidy2000/math/commit/f3ca2be08cbfce42724a706de2069e71c3e8e1ba): keep the intermediate point as a named witness rather than writing an unmarked loop.
- [Signed-layer fault table at erasure boundaries](https://github.com/eliottcassidy2000/math/commit/a1e934c8abc0487b0eebd15ba6af7c118c3876ed): the cost of the extra mixed bit depends on where the error can be read.
- [Shared articulation in literal signed Collatz merger tables](https://github.com/eliottcassidy2000/math/commit/994a9358ed58987dd54c83d22843649e0f8fcb0f): the graph cut is physically marked.
- [Parmenides's archimedean singular law](https://github.com/eliottcassidy2000/abstract-structures/blob/66880fd2e74c10b666dc776cc7d767ff549a9957/frontier/artin-jordan-comparison-finite-archimedean-singular-law.md): finite-prime units plus a bounded comparison norm need not give a bounded inverse.

The two-shore budget here is exact: unit-at-all-odd-primes scaling versus real contraction. Block compression repairs the 110 example, while the affine center test quantifies the obstruction for general words. It does not establish Collatz descent for arbitrary initial integers.
