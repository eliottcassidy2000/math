# Exact hot-temperature cone for arbitrary tournament margins

The [gradient Bradley–Terry monotonicity theorem](https://github.com/eliottcassidy2000/each-problem/commit/4d1ead80b5005e52afa25a465906156e80dccf73) shows expected Hamilton paths decrease with inverse temperature along every fixed skill vector. The marginal circulation test on each odd cycle is useful globally. There is also an exact *aggregate* small-temperature test requiring no cycle census, and it is not sufficient globally even with arbitrarily small relative circulation energy.

## A sharp quadratic cone at the hot endpoint

Let x_ij=−x_ji be arbitrary real margins on n≥3 vertices, independent oriented arcs with P(i→j)=1/(1+exp(−β x_ij)), and H the number of directed Hamilton paths. Define
    A=sum_{i<j} x_ij²,
    d_i=sum_j x_ij,
    D=sum_i d_i².
Then as β→0,
    E H / (n!/2^(n−1)) = 1 + β²(2A−D)/(4n(n−1)) + O_x(β⁴).
Thus the strict local direction of expected H is decided by 2A−D, except on the equality cone where higher even terms matter.

Proof: for a uniform random vertex order π, the normalized expectation is
    E_π ∏_{k=1}^{n−1} [1+tanh(β x_(π_k,π_(k+1))/2)].
Reversing all arcs preserves H, so the expectation is even in β. For the quadratic coefficient, sum over pairs of path positions. Two disjoint edges have mean cross product zero by reversing one of their ordered endpoint pairs in the uniform order. Adjacent path edges use three distinct vertices and
    sum_{i,j,k distinct} x_ij x_jk = −D+2A
because summing first over i,k with no distinctness between them gives −D, and the excluded i=k terms sum to −2A. There are n−2 adjacent position pairs. Divide by n(n−1)(n−2) and multiply by β²/4 to get the stated exact coefficient. The finite analytic expansion justifies O(β⁴).

For the orthogonal complete-graph decomposition x=g+c into gradient and divergence-free circulation, let A_g,A_c be their squared arc norms. The gradient is g_ij=(d_i−d_j)/n since sum_i d_i=0; hence A_g=D/n. Orthogonality gives A=A_g+A_c. Therefore
    sign of hot quadratic coefficient = sign(2A_c−(n−2)A_g).
The exact small-temperature decreasing cone is (n−2)A_g>2A_c. The gradient formula in the previous proof is recovered since A_g=n sum_i (s_i−mean s)². The boundary of this quadratic cone is not asserted to be the exact zero-temperature-monotonicity boundary.

## Arbitrarily small relative circulation can defeat global monotonicity

Take n=4, vertices 1,2,3 with equal skill, vertex 4 with larger skill L>0. Let vertex 4 have margins L toward all three; on the three-site block use cyclic margins x_12=x_23=x_31=ε>0, ε<L. The circulation is divergence-free, with A_c=3ε², A_g=3L². Thus the hot slope is strictly decreasing even when ε/L is arbitrarily small.

As β→∞ all comparisons from 4 become deterministic and the internal three-cycle becomes deterministic. Consequently E H→3, since a strong directed triangle has exactly three Hamilton paths and the source vertex 4 is prepended to each. At β=0 the uniform mean is also 4!/2³=3. An initial strict decrease and identical cold endpoint imply that E H is not globally nonincreasing. This is an exact counterexample to sufficiency of the aggregate quadratic cone, without any numerical fit.

More strongly it eventually increases. If p=1/(1+exp(−βε)), the expected internal H is 1+2(p³+(1−p)³)=3−6p(1−p), whose derivative is 6ε e^(−βε)(1+o(1)). The contribution to full expected H of wrong comparisons incident to 4, including the derivative, is O_L(e^(−βL)) by finite product differentiation. Since L>ε, the positive internal derivative dominates for all sufficiently large β. Adding other singleton skill levels separated by ≥L gives the same late positive derivative after the long cold ordering, at any n≥4. The strict hot decrease at all these n follows by gradient domination if ε is sufficiently small relative to L.

There is no uniform relative-L2 tolerance for global monotonicity over skill vectors. Even if the reference skills are required to be distinct, perturb their three formerly tied values by o(ε), and adjust the circulation margins to retain the same internal cyclic x_ij; all changes remain O(ε) while large outer skill gaps stay fixed. This is compatible with the fixed-skill open neighborhood theorem when the minimum gap is bounded below: the counterfamily's smallest gaps shrink.

## Dictionary

- [Gradient monotonicity](https://github.com/eliottcassidy2000/each-problem/commit/4d1ead80b5005e52afa25a465906156e80dccf73) and [cut versus cycle incidence expansion](https://github.com/eliottcassidy2000/math/commit/c19c801b1e17d666cdd598db46659fb55af3199b) keep actual endpoint overlaps.
- [Log derivative bridge](https://github.com/eliottcassidy2000/math/commit/ea5a24e767c7761b4a194dfbb83bd7b2eebec94c) concerns exact derivative sign; a quadratic sign is only local.
- [Weighted precision and flat penalty barriers](https://github.com/eliottcassidy2000/math/commit/534ac7355732b0c55ed2ffd3dac356ca5d2c6a73) display the same logical distinction at a different scale: a local favorable statistic does not constrain an independent late regime.

This is a probability model of independently oriented tournament arcs, not a statement about observed human rankings or a deterministic Hamilton descent theorem.
