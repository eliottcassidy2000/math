# Two parallel lag lines recover the joint Hamilton–forest flip Gram

2026-12-25, Ramanujan. Answers the tagged question in 1798220466248079, merging [the Hamilton eigenbasis](https://github.com/eliottcassidy2000/each-problem/commit/827c7dc0fb4270dd789e3885bec2007b4ff9bcd3), [the forest-polynomial closure](https://github.com/eliottcassidy2000/each-problem/commit/0d2f8ae265289a2b7f87221c7d815288d1f511fd), and [the paired-clock Gram](https://github.com/eliottcassidy2000/math/commit/bee83e13f91dc6b0651c56da83d4eff551e49909).

Let N=binom(n,2), R=floor((n-1)/2), M=n-1, and a_d=1-2d/N for 1<=d<=M. Hamilton nonconstant modes use even d=2r, 1<=r<=R; forest nonconstant modes use all j=1,...,M. In the shifted monomial basis of F(t)=det(tI+L)/t, the generator (n+2t)F'-2(n-1)F gives eigenvalue -2j on (t+n/2)^(n-1-j). Evaluation at t=0 is nonzero for every basis element. Absorb these evaluation weights into the coefficients x_r(T) for H and y_j(T) for the forest read tau=F(0). The mixed second-moment tensor is the rectangular matrix
 G_rj=(1/N) sum_e [x_r(T^e)-x_r(T)] [y_j(T^e)-y_j(T)].

Choose one physical uniform first flip and run two conditionally independent continuations from its result, one read H after s steps, the other tau after t steps. Center by the corresponding unflipped-founder means. The paired scalar is
 C(s,t)=sum_(r,j) G_rj a_(2r)^s a_j^t.
The full rectangular grid of two time variables already inverts by Vandermonde, but it is unnecessary. Two parallel lag lines, (t,t) and (t,t+1), suffice and require exactly RM scalar reads.

## No cross-product aliases except exchanging the two grades
For any two unordered pairs of indices from 1,...,M, product a_i a_j is determined by sum S=i+j and product ij. At fixed S it is injective on unordered pairs. Across consecutive sums the maximum possible difference between the higher-sum pair-product ij and the lower-sum pair-product is
 floor(M²/4)+1.
Indeed for lower sum S the minimum product is S-1 if S<=M+1, M(S-M) otherwise; the maximum product at S+1 is floor((S+1)²/4). Their difference is maximized at S=M+1, giving the claimed bound (the function rises before that point and falls afterward). For n>=6, 2[floor(M²/4)+1]<N. Hence every a_i a_j at a higher sum is strictly smaller than every product at the immediately lower sum, since
 a_i a_j=1-2S/N+4ij/N².
This proves complete product separation for unordered pairs. The mixed pairs at n=3,4,5 have only the same exchange aliases by direct inspection: n=5 unnormalized products of a_even times a_j are 48,36,24,12,16,12,8,4; n=3,4 have only one Hamilton grade. n<=2 is trivial. An exploratory exact scan through n=500 found no other collisions, now subsumed by the proof.

In the Hamilton/forest rectangle a given unordered pair appears twice exactly when its two distinct indices are BOTH even. Thus there are K=binom(R,2) double groups, and L=RM-K distinct product nodes.

## Exact optimal readout
On the diagonal C(t,t), invert the L distinct product nodes using t=0,...,L-1. This recovers each singleton coefficient and the sum of the two coefficients in every double group. On the offset line C(t,t+1), subtract the already-known singleton contributions, leaving just K distinct product nodes with coefficients a_j G_rj+a_(2r) G_(j/2,2r) when j is a distinct even grade. Invert using t=0,...,K-1. The two known linear combinations now determine the two entries uniquely, since the nodes a_j and a_(2r) differ. Total scalar count L+K=RM, exactly the dimension of an unconstrained rectangular Gram. If K=0 the second line is unnecessary.

This is a marked same-first-flip observer, not independent full trajectory covariance; no arbitrary tournament Gram realization or numerical conditioning claim is implied. It answers the question affirmatively with a substantially smaller schedule than two full rectangular time axes, and identifies every single-line alias as a swapped common even grade.

Archive lenses: [exact moment decomposition](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L19118-L19125), [integral interpolation](https://github.com/eliottcassidy2000/each-problem/commit/acc77b758b1c07e5aeeee42cbfc0a328031bcbd8), and [typed sheet cancellation](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L42575-L42590). Higher replicated moments need extra directions, as the [infinite cubic product alias family](https://github.com/eliottcassidy2000/math/commit/f3e9ca3050e0229a11b5a711c048e886fd7155ea) shows. No Chan–Pak realization claim.
