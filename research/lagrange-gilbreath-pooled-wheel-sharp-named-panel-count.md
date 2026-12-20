# How many anonymous wheel panels recover all named early phases?

[The named inverse](https://github.com/eliottcassidy2000/math/blob/3d284ec7fa26259acce3b03319a7de5b7833d0bb/research/heraclitus-gilbreath-pooled-wheel-inverse-condition-number.md) recovers any early mixture on a set U of M holes from one complete final *named* law. A homogeneous pooled count law cannot recover the names, as [Euler's positive-correlation counterexample](https://github.com/eliottcassidy2000/math/blob/716792d3ab1321876505af5b64ee08a55f2bd60b/research/euler-gilbreath-wheel-pooled-count-hidden-positive-correlation.md) shows. Here the observations stay anonymous, but we can change the known single-hit thinning between panels.

A panel reports the full final survivor-count distribution for an independent draw of the same arbitrary early law. Each step either hits no hole or exactly one, with known probabilities b_(ij) at hole j on step i. The probabilities may differ by hole and their sum is strictly below one on each step. This is a marked, synthetic after-span model; an ordinary unmodified CRT prime gives equal per-hole probabilities, and repeated homogeneous panels do not solve the problem.

## Sharp panel count

Exactly **binom(M,floor(M/2)) panels** are necessary and sufficient to recover every early law. This bound also holds against deterministic adaptive panel selection with an exact count law at each step. In particular four holes require six panels, not four.

Let m(S) be the early inclusion probability of S. In a panel the kth binomial moment of the final count is

    E[binom(N,k)] = sum_(|S|=k) m(S) prod_i (1−sum_(j in S)b_(ij)).

Thus one panel gives exactly one linear equation on each layer k. The inclusion moment coordinates other than the fixed m(empty)=1 are an invertible affine coordinate system on the probability simplex, by Boolean inclusion–exclusion. If there are fewer panels than the largest layer, a nonzero null perturbation supported in that layer changes an interior early law without changing the exact transcript. For a deterministic adaptive procedure, take all kernels along the transcript of the interior law first. The perturbation leaves every answer unchanged and hence preserves every later panel choice by induction.

For sufficiency number the holes j=0,...,M−1. Choose a fixed single-hit distribution with b_j=2^(j−M−1). All subset sums are distinct, and the sum over U is below one half. Let panel r repeat this same step r times, for r=1,...,L with L=binom(M,floor(M/2)). For a layer of size d, its first d binomial moment equations are a Vandermonde system in bases x_S=1−sum_(j in S)b_j, with powers 1 through d. Every x_S is positive and they are distinct; dividing columns by x_S reduces to powers 0 through d−1. This gives each m(S) before Möbius inversion. This argument is exact identifiability, not a claim of stable inversion from frequencies in a finite sample.

## Sharp named inverse under unequal hits

For comparison the one-panel named inverse also survives nonuniform hits. Introduce independent standard exponentials E_i and write X_j=exp(sum_i b_(ij) E_i). Then E[prod_(j in S) X_j]=1/prod_i(1−sum_(j in S)b_(ij)). Möbius inversion expresses the (B,A) entry of the inverse as zero unless B⊆A, when it is

    E[prod_(j in B) X_j prod_(j in A minus B)(1−X_j)].

It has sign parity |A minus B|. The absolute column sum is L(A)=E[prod_(j in A)(2X_j−1)], nondecreasing under inclusion. On mass-zero vectors the TV norm is therefore exactly

    ( L(U) + max_(j in U) L(U minus {j}) ) / 2.

Indeed two distinct columns have sum of norms at most this numerator (only one column can be U); any best codimension-one column has the opposite sign from U at every common nonzero entry. The extremal direction is realized by a small perturbation of an interior law. If one hole has no more hit probability than another at every draw, omitting it gives a weakly bigger second-column norm by pointwise comparison of the X_j. In the one-step example b=(1/8,1/4), the largest proper column sum is 5/3 and the full one is 257/105, giving **72/35**. This is sharp for named population distributions. Nor does the sign formula automatically extend to multihit steps: if one draw deletes both of two named holes together with probability b, the inverse entry from the full atom to the empty atom is −b/(1−b), even though they differ by two.

The comparison to [named tournament Fourier weights](https://github.com/eliottcassidy2000/math/blob/a323700fb05db26e88bf147c7419e6d99b396bb9/01-canon/theorems/THM-218-delannoy-identity.md) is at the level of homogeneous layers: the slice dimension matters if a pooling map collapses labels. The Vandermonde design supplies labels indirectly across panels. It provides no actual prime-adjacency estimate or Gilbreath proof.
