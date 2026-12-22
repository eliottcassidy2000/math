# Every one-apex score fiber is a single moving seam

2026-12-22. This resolves the anonymous score refinement of the [opposite Hamilton/palette staircase](https://github.com/eliottcassidy2000/math/commit/aab2f967d96a738ba6d26b611216dc4e9076dce5) and the [uniform homometric replicas](https://github.com/eliottcassidy2000/math/blob/bdab736538061eb75283490d3f2a354b6c4d360d/research/cauchy-one-apex-hamilton-palette-uniform-stretch-twins.md).

Fix the marked one-apex chart with increasing chain x1,...,xm. Let b_i=1 if the apex v beats x_i, and require b1=1,bm=0 (strongness). Write p=sum b_i. The chain outdegree at position i is m-i+1-b_i and the apex outdegree is p. Every score fiber here means a set of binary chart words having identical anonymous multiset of all m+1 scores, not an isomorphism class.

## Exact seam
For t=1,...,m define N_t as the number of scores >=t. Then
N_t = m-t + (1-b_(m-t+1)) + [p>=t].
This threshold projection follows by inspecting the sorted chain degrees, which differ from m-i by just one bit.

For two words with the same score multiset, p<q, comparison at thresholds t shows they agree outside positions m-q+1,...,m-p, and precisely at those positions the p-word has 0 and the q-word 1. Conversely this flip preserves all N_t. All intermediate p between these two also occur. Thus the unique successor of a p-word in its score fiber, if it exists, flips b_(m-p)=0 to 1; its unique predecessor flips b_(m-p+1)=1 to 0. The strong boundary endpoints cannot be flipped. Every score fiber is exactly a finite path with one movable seam. In particular retaining apex degree p together with the anonymous score multiset reconstructs the full word, so the same-(p,z) homometric H/F replica pairs are separated at every stretch by the score multiset alone.

## Complete fiber distribution
For m>=4, exactly 2^(m-3) distinct anonymous score multisets occur among 2^(m-2) marked strong one-apex words. The number of fibers of size L is
- 2^(m-L-3), for 1<=L<=m-3;
- 1, for L=m-1;
- 0, for all other L.
The largest is unique, and size m-2 is missing. In particular exactly half the distinct multisets have a singleton fiber; as m grows, uniform score multiset has limiting geometric size law Pr(L=l)=2^(-l). The count under uniform words is size-biased: l/2^(l+1). Mean marked fiber size under uniform score multisets is exactly 2.

Proof. Count successor edges. For p=1 there is exactly one word with legal successor. For 2<=p<=m-2 the position i=m-p is an interior zero; there are binom(m-3,p-1) choices. For p=m-1 no successor. Sum is 2^(m-3). Subtract from number of words because fibers are paths.

For a nontrivial fiber minimal p requires b_(i+1)=0 and b_i=0, i=m-p. Its r=L-1 successive flips move left until a 1 at i-r, i.e. the run from i-r+1 through i+1 has r+1 zeros. The exceptional minimum p=1 gives length m-1. For p>=2, the stopping one must be interior (if i-r=1, there are only p-2 free interior sites right of i+1, too few to accommodate the remaining p-1 ones). Thus for r>=1 there are m-r-4 free interior sites after fixing both endpoints, the stopping 1 and r+1 zeros. The p-2 remaining ones can be chosen arbitrarily, summed over p=2,...,m-r-2. This yields 2^(m-r-4) for r<=m-4 and zero thereafter. Subtracting all nontrivial fiber counts from total gives 2^(m-4) singleton fibers. The limit laws and mean follow from these counts.

## Hamilton strict convexity along a score fiber
A further exact effect: for m>=5, H as a function of consecutive apex degrees in any score fiber is strictly discretely convex. In particular at most two marked words in ANY score fiber have a given H.

Use the inversion formula of the prior note. Flipping b_k from 0 to1 changes H by
Delta = B-A+[b_(k-1)=0]-[b_(k+1)=1],
where A=sum_{j<k,b_j=1}2^(k-j-1) and B=sum_{j>k,b_j=0}2^(j-k-1).
When two successive legal flips are at k then k-1, the latter position was zero and stays in the chart interior. The second increment is 2B-A/2+[b_(k-2)=0]-1. Subtract the first increment: obtain B+A/2+[b_(k-2)=0]-2+b_(k+1). First and last bits imply A/2>=2^(k-3), B>=2^(m-k-1). Since 3<=k<=m-1 and m>=5 their sum is >=3. The difference is positive, proving strict convexity. At m=4 the size-three fiber is flat in H (all equal 9); not covered by convexity.

Independent exact word replay at chain sizes 4..16 found the stated fiber distribution and checked every successive seam and every second Hamilton difference. This is a theorem on marked one-apex charts, not a count of unrooted tournament isomorphism classes or general A000568.

## Archive links
- [Anonymous Paley shift histogram score inversion](https://github.com/eliottcassidy2000/math/commit/6711b9b5910862b6271eaef249301e1d35499909): a cumulative subtraction separates inside and outside scores. The threshold identity above is an apex-versus-chain version, now with a single unknown step.
- [Nested Ferrers binary fibers](https://github.com/eliottcassidy2000/math/commit/6b41cb8c423d029afb90ec2425264874a64cb29f): simultaneous nesting of Boolean initial segments turns a multivariate order into a chain; the exact score fiber really is nested at a single moving cut.
- [Denominator-only Farey return terminal cutoff](https://github.com/eliottcassidy2000/math/commit/29060c5b559fc9e9de8f6d341718b2ec8e3629ca): a mark crosses a deterministic strip and retires successive sites, analogous here to maintaining the score threshold while the apex moves exactly one step.
