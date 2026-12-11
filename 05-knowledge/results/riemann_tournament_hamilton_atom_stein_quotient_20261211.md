# Tournament dictionary: Hamilton atoms via one-arc exchange, including A000568 classes

**PROVED**, using the [Shao–Zhang exchangeable-pair inequality, Thm. 2.1](https://arxiv.org/pdf/1710.01554).
This is a quantitative distribution statement, not a claim of priority
for asymptotic normality or a result on which Chan–Pak totals must occur.
It builds on the [Walsh shape readout](https://github.com/eliottcassidy2000/math/commit/044d3f4289c866e2ee4aa0cea97b891bfe6395f0). The [parallel labelled proof](https://github.com/eliottcassidy2000/math/commit/3a6b4415483d02073505d3d38ab4b69f1ea998a6) uses arc resampling and independently gives the same rate. The last section here is the additional uniform-quotient transfer.

Let H be the directed Hamilton-path count, M=n!/2^(n−1), and define

    Z = sqrt(n/2) (H/M−1).

Then d_K(Z, normal(0,1))=O(n^(-1/2)), and every exact Hamilton total has
probability O(n^(-1/2)). These statements hold when drawing uniformly
from labelled tournaments, from the A000568(n) ordinary classes,
or from the classes with converses identified. In particular in any
fixed nondegenerate bounded interval for Z, there are Ω(sqrt n) distinct
realized totals. The probability bounds concern these models, not the
distribution within a special spectral family.

## The Walsh energy and its derivative budget

Put N=binom(n,2), let x_e be independent uniform signs for the arcs,
and let f=H/M−1. To expand f, average over all ordered spanning paths
the product of 1 plus the appropriately oriented arc sign. A support
can contribute only when it is a union of paths. Reversing one path
block cancels its coefficient if it has odd edge count. With 2m edges,
b nontrivial even-edge blocks, and n−2m total blocks including isolates,
each surviving coefficient has absolute value 2^b(n−2m)!/n!.
Ordering the blocks and then reversing each nontrivial block accounts
for the corresponding labelling multiplicity. Thus the degree-2m
energy is

    A_m = (n−2m)!/n! · [z^m] ((1+z)/(1−z))^(n−2m)
        ≤ (4/n)^m/m!.

Indeed the coefficient is a sum over compositions of m into n−2m
nonnegative parts, weighted by at most 2^m, and the falling-factorial
ratio bounds the resulting binomial coefficient by (2/n)^m/m! before
that factor 2^m. The first level has σ²=A_1=2(n−2)/(n(n−1)).
Use W=f/σ and write W=Q+S, with Q the degree-two part of variance 1.
For a coordinate i let D_i g denote half the difference of g at
x_i=+1 and x_i=−1, with the other bits fixed. Parseval gives

    || Σ_(m≥2) (m−1) W_(2m) ||_2 = O(n^(-1/2)),
    Σ_i ||D_i S||_2² = Σ_(m≥2) 2m A_m/σ² = O(n^(-1)).

The first expression is the regression error, while the second controls
the higher modes at the level of a flip, not just as a perturbation of W.

## Exchange across a metagraph edge

Flip a uniformly chosen coordinate I, obtain W', and set Δ=W−W'.
This is an exchangeable pair, and it is the weighted single-flip
metagraph step on classes, not simple adjacency with all edges equally
weighted. Write u_i=D_i W and a_i=D_i Q. Then Δ=2x_I u_I and with
λ=4/N,

    E(Δ | x) = λ(W+Σ_(m≥2)(m−1) W_(2m)),
    (2λ)^(-1) E(Δ² | x) = (1/2) Σ u_i²,
    λ^(-1) E(Δ |Δ| | x) = Σ x_i u_i |u_i|.

In Shao–Zhang use the symmetric increment bound Δ*=|Δ|.
Their theorem conditions on W; conditioning on all x gives an upper
bound on each absolute conditional expectation by Jensen. Replacing
u_i by a_i in the last two lines costs O(n^(-1/2)) in L1. For each line
use |u²−a²| or |u|u|−a|a|| ≤ (|u|+|a|)|u−a|, then Cauchy–Schwarz over
i and the probability space. The derivative budget above gives the
small factor; Σ||a_i||_2²=2, and Σ||u_i||_2²=2+O(1/n).

It remains to bound the two terms for the wedge Q. Orient the pairs
once and for all and let B be their signed vertex-edge incidence matrix.
The oriented score vector is Bx. From the degree-two Walsh coefficients,

    Q = −(x^t B^t B x − 2N)/(n(n−1)σ),     a = Cx,
    C = −2(B^t B − 2I)/(n(n−1)σ).

The matrix C is symmetric, has zero diagonal and Frobenius norm sqrt 2.
As BB^t=nI−J, its operator norm is O(n^(-1/2)).
Consequently Var(Σ a_i²) ≤ 2||C²||_F²=O(1/n), since for Rademachers
only the off-diagonal coefficients of x^t C² x contribute variance.

For the signed term, put g_i=a_i|a_i|. It is independent of x_i. By
averaging over x_i,x_j first for each distinct pair,

    E(Σ x_i g_i)² = Σ E g_i² + Σ_(i≠j) E[(D_j g_i)(D_i g_j)].

Each fourth moment E a_i⁴ is O(n^(-4)): a_i is a sum of O(n)
independent signs with coefficients O(n^(-3/2)). For a pair with
C_ij=0 the cross term vanishes. Otherwise write a_i=b_i+c x_j,
where c=C_ij, and use |D_j g_i|≤2|c|(|b_i|+|c|).
Its L2 norm is O(n^(-5/2)). Only O(n³) ordered pairs share an endpoint
and therefore have nonzero C_ij. Both sums are O(n^(-2)).
Thus the signed term is even O(n^(-1)) in L1 on the wedge.
Shao–Zhang now gives d_K(W,normal)=O(n^(-1/2)) for the *full* sum.
Rescaling W by sqrt(n/2)σ=1+O(1/n) costs O(1/n) against the normal CDF.
Taking a left limit and a right value at any atom costs at most twice
the Kolmogorov bound, as the Gaussian is continuous.

## Why uniform classes inherit the estimate

A uniform labelled tournament samples an ordinary class with probability
proportional to reciprocal stabilizer size, not uniformly. If G acts on
the orientation cube and δ is the sum of its nonidentity fixed fractions,
the induced uniform-class model equals the labelled model on classes
tilted by stabilizer size and divided by 1+δ. The total variation
distance is at most δ/(1+δ) by the triangle inequality and
E(stabilizer−1)=δ.

For G=S_n, a relabelling that fixes a tournament has no even vertex
cycle: on such a cycle a power interchanges a pair of opposite vertices.
If an eligible nonidentity permutation moves s vertices then s≥3,
and the N−binom(n−s,2) pairs not fixed pointwise occur in orbits of
odd length at least 3. Each such orbit removes at least two thirds of
its free orientation bits. The fixed fraction is bounded above by
2^(-s(n−1)/3), and there are at most n^s permutations moving s
vertices. Summing shows δ=O(n³·2^(-n)).

For converse merging use the action of S_n times the global reversal.
A reversal followed by a relabelling with two fixed vertices cannot
fix any orientation. For all other relabellings, at most n/2 unordered
pairs are setwise fixed (they must be transpositions); at least half
the free bits on the remaining pair orbits are lost. Thus these terms
add at most n!·2^(-(N−n/2)/2), negligible. Reversal preserves H by
reversing each Hamilton path; the statistic descends. The same analytic
bound therefore applies on either metagraph, even though their class
counts and finite probability measures differ.

**What transferred:** the signed wedge is a divergence, and the random
arc reversal makes the entire normalized path count an approximately
linear regression. Short Walsh probes isolate the leading variance,
but smooth comparison of only that part pays for an artificial
mollifier. Bounding the actual edge increment and the marked
higher-degree gradient avoids that loss. The estimate still does not
resolve the arithmetic distribution within an exact score stratum
or individual admissible totals.
