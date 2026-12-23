# Exact unaligned Pascal clumps: triangular geometric marks explain variance 13

## Model and pathwise decomposition

Take N independent fair raw bits. Let B_(i,r) be the r-th Pascal difference bit (addition in F2), row r of length N-r. Fix L>=1. Z_L is the number of all-zero length-L windows at ALL rows and starts, with overlaps counted. Let Y_j count maximal ONES runs of length L+1+j in all rows, excluding those touching either row boundary, j>=0. The contributor [pair-window rank and fair variance](https://github.com/eliottcassidy2000/abstract-structures/blob/ac970ef4f6792b40e4465a4e0e08619d913f9a51/frontier/gilbreath-fair-parity-zero-window-variance.md) and subsequent ones-run repulsion inspire this exact declumping law.

A maximal constant run of length k>=2 maps to one maximal zero run of length k-1 in the next row, starting at the SAME position. Adjacent constant runs are separated by a one in the next row, so no mergers or additional zero descendants occur. Conversely every maximal zero run has a unique constant parent. Iterate upward until the input row or a ones parent is reached. Thus every zero window belongs to exactly one deterministic shrinking zero-run chain, and a maximal ones run of length L+1+j seeds precisely

    w_j = (j+1)(j+2)/2

zero L-windows in its whole descendant chain. For an input zero run of length L+j the same weight applies. This takes every unaligned placement into account; it is not an aligned-block approximation. Define R_L as the analogous sum from boundary-touching ones runs and initial zero runs. The exact identity is

    Z_L = sum_(j>=0) w_j Y_j + R_L.

Independent exhaustive check of this identity on every binary input through N=13 (16,382 tapes), for every L<=N, gave zero mismatches.

## First and second order seed census

All bits within any given row are independent fair bits since the row map has full rank. For interior ones run of exact length k=L+1+j, the event pattern is 0 1^k 0, of length k+2; its probability is p_j=2^(-L-j-3). The exact number of locations is ((N-k-1)_+)((N-k)_+)/2, where a negative factor gives zero. In particular with lambda_N=(N^2/2)2^(-L) -> lambda finite and L->infinity, E Y_j -> lambda 2^(-j-3).

There is an exceptionally simple bound on compatible intersecting seed spans:

**Lemma.** Any two distinct exact ones-run events at different rows are either incompatible or have linear-span intersection rank <=4. At the same row compatible distinct run events share at most one boundary bit. The same bound applies to the input zero-run correction and row-boundary runs.

Proof: a length-a pattern at start i, depth r corresponds to X^i(1+X)^r span{1,...,X^(a-1)}. For r<s, set t=s-r. The intersection rank with length-b pattern at j,s is the number of positions of [j,j+b-1] within [i,i+a-1-t], as follows by the least-common-multiple factor and maximum polynomial degree. Those common positions are actual D^t of the earlier forced pattern. An exact ones parent has at most two exceptional endpoint zeros, and its t-th difference on the entire contained interval has at most two ones (the endpoint contributions, possibly canceling). An input zero pattern similarly has at most two endpoint ones. But the higher exact ones pattern has at most two zeros. Thus agreement on the common interval implies its length <=4. Boundary cases have fewer endpoint exceptions. At the same row two distinct compatible maximal runs either are separate or share one boundary marker. Distinct exact lengths at one start are incompatible. This completes the lemma.

If the intersection rank is zero, the two events are independent. If nonzero, their covariance has absolute value <=16 times the product of their probabilities: an incompatible event contributes minus the product, while a compatible event has joint probability at most 2^4 times the product. For each pair of lengths a,b and any first placement, at most O((a+b)^2) second placements have span intersection (their depth and start differ by at most a+b). There are O(N^2) first placements. Thus for any fixed distinct j,k,

    Cov(Y_j,Y_k)=O(N^2 (L+j+k+1)^2 2^(-2L-j-k))=o(1).

For Var(Y_j) the diagonal contribution is E Y_j(1-p_j) and the offdiagonal error obeys the same bound. Consequently the vector of any fixed finite set of marks has limiting first and second factorial moments of independent Poisson variables with means lambda 2^(-j-3). This assertion is ONLY about first and second moments, not joint convergence in distribution. The same geometric summability bounds apply to polynomially weighted sums of all marks, not just a fixed cutoff.

Boundary ones runs and top-row zero runs have O(N) starts at each length and probabilities O(2^(-L-j)). Their weighted expectation is O(N 2^-L); the diagonal weighted variance has the same bound; covariance bounds from the lemma give offdiagonal error O(N^2(L+1)^2 2^-2L). Hence R_L tends to zero in L^2 at the rare-window scale.

## Why 13, and exactly which cluster law would explain the full limit

Let J have probability P(J=j)=2^(-j-1) for j=0,1,..., and W=(J+1)(J+2)/2. The total seed intensity is lambda/4, and the conditional mark frequencies converge to this geometric law. Elementary generating sums yield E W=4, E W^2=52. (Equivalently J's first four raw moments are 1,3,13,75.) Using the exact decomposition plus the diagonal/offdiagonal variance estimates gives

    E Z_L -> lambda,
    Var Z_L -> 13 lambda.

Thus the hexagonal-shell variance 13 is not accidental: a single maximal ones-run seed has a triangular number of unaligned zero-window descendants. All higher moments would follow from a marked Poisson law for the repelling seed starts. Under that additional law the candidate compound Poisson probability generating function is

    exp[(lambda/4)(sum_(j>=0)2^(-j-1) z^((j+1)(j+2)/2)-1)].

We have not proved higher-order independence of the unaligned seed spans, so this is a precise conjectured distribution, not an asserted limit. The aligned dyadic macro theorem has a different set of sampled positions.

One rigorous benefit now: with S=sum_j Y_j, E S->lambda/4, Var S->lambda/4. Boundary roots vanish in probability and Z_L>0 iff there is a seed or boundary root. Paley-Zygmund and Markov yield

    lambda/(lambda+4) <= liminf P(Z_L>0)
                        <= limsup P(Z_L>0) <= min(1,lambda/4).

These are stronger rare-window bounds than treating every descendant as an independent physical start. The same explicit bounds, along moving thresholds L=2 log_2 N+O(1), separate the clump count from window count and target the exact first-hit law. No assertion on actual prime parity is made.

## Archive crosswalk and next proof target

- [Ambient cycle versus admissible Pascal clock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ambient-clock-versus-admissible-pascal-clock.md): preferred loops need not lift to a physical surviving height. Here deterministic parent runs select genuine clump origins; bulk zero flags alone count descendants repeatedly.
- [Apex-shell ranking and one-guard extraction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/apex-shell-ranking-and-one-guard-extraction.md): extra named guard separates otherwise exchangeable apex classes. The two endpoint guards here are actual maximal-run markers and limit compatible span intersection to four.
- [Affine peeling parity tree depth](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-peeling-parity-tree-depth.md): equal first and second parity moments need not establish full realizable partitions. Here first two mark moments are exact; higher-order unaligned polynomial rank is the necessary independent test for the compound-Poisson law.
- Peer dyadic macro rank and actual-prime thinning distinction remain separate. The next target is a count of compatible k-tuples of guarded unaligned starts by joint rank loss, proving factorial moments or identifying a surviving higher-order cluster. This is a fair-bit null model for the Gilbreath array, not a proof for the original prime difference conjecture.
