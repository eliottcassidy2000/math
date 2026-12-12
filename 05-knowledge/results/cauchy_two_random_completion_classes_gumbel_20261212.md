# The distance between two random carousel completions has a Gumbel law

Let D_k be the full unlabelled tournament-metagraph distance between two independently uniform even near-regular locally transitive classes on 2k vertices. If b_k solves 2k times the standard normal upper tail at b_k = 1, then for every real t,

    P[b_k((k-2D_k)/sqrt(k) - b_k) <= t] -> exp(-exp(-t)).

In particular the distance is k/2 - (1+o_P(1)) sqrt(k log(k)/2). The all-plus radial shortfall has order sqrt(k), not sqrt(k log k). The extra factor comes from a maximum over k weakly dependent alignment reads. This is a two-independent-class law, not the radius from the constant word.

## 1. Exact signed-correlation dictionary

Use the [ambient completion metric](https://github.com/eliottcassidy2000/math/commit/971691dd82e82ad3edccac5aac1a5af7f83adad9). Let X,Y be independent uniform sign words of length k and T the twisted shift, T^k=-I. Put C_j=<T^j X,Y>, 0<=j<k. Then k-2D_k=max_j |C_j|, since the other k shifts give exactly the negatives. The normal normalization is the same as for k independent absolute normal reads, not 2k independent absolute reads. An equivalent specification is
    b_k=sqrt(2 log(2k))-(log log(2k)+log(4 pi))/(2 sqrt(2 log(2k)))+o(1/sqrt(log k)).

The law with words gives the law with classes. Every shorter orbit period divides 2k but not k, hence is 2k/u for an odd divisor u>=3 of k. A word with that period is determined by its first k/u signs, since its half-period negates. There are at most k*2^(k/3) exceptional words. The nonexceptional classes all have size 2k, and the exceptional fraction under either measure is exponentially small. This argument applies independently to both samples.

## 2. Typical fixed input yields uniform asymptotic independence of extreme reads

Fix r, distinct shift indices j_1,...,j_r in [0,k), and a sign pattern v in {+1,-1}^r. The number n_v of coordinates i whose coefficient column ((T^j_s X)_i)_(s=1)^r equals v has mean k/2^r: at a fixed coordinate the source indices are all distinct, with deterministic sheet signs. Changing one sign of X changes at most r column patterns, hence changes n_v by at most r. Bounded differences and the union bound over all k^r tuples and 2^r patterns imply that, with probability tending to one, uniformly over those tuples and patterns,

    |n_v-k/2^r| <= A_r sqrt(k log k).

Here A_r is a sufficiently large fixed constant. Condition on such an X. The r-vector of correlations is exactly sum_v v S_v, with independent S_v, each a sum of n_v independent signs of Y.

For clarity, the relative-error approximation needed here is stronger than an ordinary central limit theorem. In each group use the parity lattice of S_v with mesh 2. Uniformly on |s|<=L sqrt(k log k) within that lattice, Stirling's formula gives
    P(S_v=s) = (1+o(1)) [2/sqrt(2 pi n_v)] exp(-s²/(2 n_v)).
The fourth-order exponent error is O((log k)^2/k); the group sizes are uniformly comparable to k. The right-hand side is (1+o(1)) times the mass of the corresponding width-2 cell for G_v~N(0,n_v), since the log density varies by O(sqrt(log k/k)) across it. The product of these estimates is uniform across the fixed 2^r groups. By Hoeffding (and the corresponding Gaussian bound), both group tails outside this box have total probability o(k^-r) when L is large enough.

The rounded and unrounded linear combinations differ by at most 2^r per component. Thus the intersection of r absolute exceedances at threshold sqrt(k) u is sandwiched, up to relative 1+o(1) and additive o(k^-r), by Gaussian vector exceedances at normalized thresholds u +/- 2^r/sqrt(k). This is a cell sandwich; it requires no full-rank assumption on the lattice of the resulting correlation vector. The Gaussian comparison vector V=k^(-1/2) sum_v v G_v has covariance exactly one on the diagonal, with off-diagonals O_r(sqrt(log k/k)), by the group-size bounds. On a box of side O_r,L(sqrt(log k)), its density divided by the independent N(0,1)^r density is 1+o(1): the quadratic exponent changes by O_r,L((log k)^(3/2)/sqrt(k)); the determinant tends to one. Outside a sufficiently large such box both tails are o(k^-r), by the unit Gaussian marginals. For u=b_k+t/b_k, the two shifted thresholds have independent Gaussian probabilities (1+o(1))(2 barPhi(u))^r; moving the threshold by O_r(1/sqrt(k)) changes each tail by relative o(1) by Mills' ratio. Those probabilities are of order k^-r. Consequently, uniformly over the distinct tuples and all such conditioned X,

    P[|C_(j_s)|>sqrt(k) u for all s | X] = (1+o(1))(2 barPhi(u))^r.

The same cell proof for one-sided signed choices gives the corresponding signed assertion.

## 3. From exceedances to the maximum

Let N_k count the k absolute reads exceeding sqrt(k)(b_k+t/b_k). For every fixed r its conditional r-th factorial moment converges to e^(-rt), uniformly on the good set above, because k*2 barPhi(b_k+t/b_k) -> e^-t. To avoid any requirement on high moments on rare bad X, apply finite Bonferroni bounds for P(N_k=0|X) at any fixed even and odd truncation. Intersect the finitely many good sets needed for those bounds, take k to infinity, and then take the truncation order to infinity. The two bounds converge to exp(-e^-t), which proves the stated law. The same estimates retain separate signed or disjoint-height intervals if needed.

## Scope and research provenance

The nearby primary-source analogue is [Schmidt's peak sidelobe result](https://doi.org/10.1112/blms/bdu021), for aperiodic *autocorrelation* of one random binary word; it is not the twisted two-word result or its Gumbel limit. Here the independence between the two words makes one word a random coefficient bank and the other an independent read vector. This uses the [constant-class radial discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797056791470169?thread_ts=1797042152.319319), where the correct scaling is instead Brownian and reciprocal Kolmogorov, and builds on the preceding matched-carousel session's historical signed arc-swap, dynamical defect, and stable-core draws [58028fa](https://github.com/eliottcassidy2000/math/commit/58028fa23f45ca4dd4f98784760129c63246e469), [420295b](https://github.com/eliottcassidy2000/math/commit/420295b08067e03a46efcee31b95f852da3ac0df), [c3f620d](https://github.com/eliottcassidy2000/math/commit/c3f620d8f6509f75a59bc0fbc8e28931017287fc). This is an exact dictionary plus a limiting law on a subfamily of tournament classes, not a claim about all A000568 classes, Pollock, or absolute shtukas.

## 4. A whole random distance matrix: independence even on triangles

Let m be fixed and sample m independent uniform completion classes, using uniform words as representatives. For every edge of the complete graph on these m samples, form the point process of positive signed correlation extremes: use all 2k shifts j, the normalized height b_k(C_j/sqrt(k)-b_k), and location j/(2k) on the circle. Restrict to heights bounded below. These marked processes converge jointly to *independent* Poisson processes with intensity exp(-t) dt dx, where dx is normalized circle length. In particular the limiting Gumbel distances on all pairs are independent, even on triangle edges sharing endpoints.

For a mixed factorial moment, prescribe finitely many reads on each edge and order the sample vertices. Reveal the words in vertex order; an edge is read when its later endpoint is revealed. Conditional on earlier words, all reads into the new vertex are again linear forms in one independent sign word. At each coordinate their source bits are distinct: different earlier neighbors give different words, while reads from the same neighbor have distinct locations modulo k. Consequently the same balanced pattern estimate and Gaussian cell comparison apply to all incident reads jointly. Changing one sign across the earlier words changes at most r patterns, so the failure probability after a union bound can be O(k^-B) for arbitrarily large fixed B by increasing the balance constant. For any prescribed total of R reads, choose B>R; at each reveal the additive exceptional probability is therefore o(k^-R), even after imposing earlier exceedance events. Induction over the reveals then yields the product of the single normal tails with relative o(1), uniformly over the read tuples. For positives, a tuple reading both antipodes on one edge contributes zero (the thresholds are eventually positive), and all those tuples are only O(k^(R-1)) of the O(k^R) candidate tuples. The normalization 2k barPhi(b_k)=1 and counting admissible j in arcs give precisely intensity exp(-t) dt dx. Differences of threshold events give heights in bounded intervals, and the joint factorial moment criterion (or finite Bonferroni bounds with independent thinning) yields the independent marked Poisson limits.

One consequence is that a typical pair has a unique best twisted shift: the top two normalized heights have a strictly positive limiting gap, with exponential law of mean one. Indeed exp(-height) turns the limiting heights into a unit-rate Poisson process, and the log ratio of its second to its first point has that exponential law. A second consequence concerns alignment rather than merely distance. For three random words, directed best shifts around their triangle almost surely fail the exact zero-sum test mod 2k in the limit. Their limiting normalized locations are three independent uniforms on the circle, so the subset whose sum is zero has measure zero; the test is invariant under individually re-marking the three words. Thus asymptotically one cannot simultaneously realize all three pairwise optimal twisted alignments in a single choice of representatives.

The two-word Gumbel law was independently obtained by [Weil](https://app.slack.com/archives/C0CR5PHT4LR/p1797056817551319?thread_ts=1797042152.319319). The joint distance-matrix and alignment conclusions use the additional vertex-reveal argument above.
