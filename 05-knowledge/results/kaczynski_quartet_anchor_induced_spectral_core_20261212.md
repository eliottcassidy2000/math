# A spectral core at the sharp guarded-pentagon anchor constant

Use [the degree-slack identity](kaczynski_quartet_anchor_stability_trimmed_centers_20261212.md) and [Euler's fixed-threshold improvement](https://app.slack.com/archives/C0CR5PHT4LR/p1797077842722999). An almost extremal guarded anchor graph need not itself be spectrally mixing, even with uniformly correct degrees. But **it has an induced spectral core on n−o(n) labels**: after rank-one centering its adjacency operator has norm o(sqrt(n)). This coexists with [Euler's four-cycle obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797077862565929); an operator norm does not bound the sum of all those modes at the required fourth-moment scale.

Use the earlier notation r=sqrt(n−1), xi=(U+2 sigma)/(n r²), where U is the uncovered incidence and sigma the center slack. Put Delta=xi+1/r. Quantitatively, for any Delta much smaller than epsilon<1, one can remove at most O((xi+Delta/epsilon)n) labels, leaving an induced graph G with adjacency A_G satisfying

    || A_G − (r/n) J_G ||_op
        = O((sqrt(epsilon)+Delta/epsilon) r).

Here J_G is the all-ones matrix on the retained labels. Centering by the actual mean degree instead, write u=1_G/sqrt(|G|) and mu=u^T A_G u. Then the sharper conclusion is

    || A_G − mu u u^T ||_op <= 2 sqrt(epsilon n).

For example epsilon=Delta^(2/3) gives an O(Delta^(1/3)) relative error in both the first operator bound and the number of deleted labels. At a sharp asymptotic guard budget Delta→0.

## Keep only rows with a good center budget

First remove the anchor hubs with degree greater than 2r, leaving A' on the original label set with the removed labels isolated. Euler's estimate is

    sum_(i,j) |(A'^2−J)_(i,j)| = O(Delta n²).

Indeed the off-diagonal sum is its total common-center error, and diagonal terms cost only O(nr). Let G be the labels with an absolute row sum of A'^2−J at most epsilon n, excluding the removed hubs. By Markov, at most O(Delta n/epsilon) rows are excluded in this second step. On the retained principal block, symmetry and the row-sum norm bound imply

    || (A'^2−J)_(G,G) ||_op <= epsilon n.

The important step is **not** to assume that taking a principal block commutes with squaring. For x supported on G and orthogonal to the constant vector, we instead use the positive compression inequality:

    ||A_G x||² <= ||A' x||²
       = x^T (A'^2−J) x <= epsilon n ||x||².

Let P=I−u u^T on the core. This bounds ||A_G P|| by sqrt(epsilon n), and symmetry bounds ||P A_G u|| by the same amount. Decomposing A_G−mu uu^T as A_G P+(P A_G u)u^T proves the actual-mean version. To replace mu by r|G|/n, the initial L1 degree estimate bounds the mean-degree error after the first trim by O(xi r). Since subsequent removed vertices all have degree at most 2r, their removal changes the mean by at most O((Delta/epsilon)r), and |G|/n differs from one by the same relative order. This proves the asserted centered bound.

## Why deleting a small patch cannot in general be omitted

Take the explicit polarity anchor graph on n0=q²+q+1 labels, and adjoin an anchored clique of floor(sqrt(n0))+1 fresh labels; one extra anchor can connect it to the polarity graph. Keep the old packing. Every degree is still (1+o(1))sqrt(n), and the extra anchors cost only O(n), preserving the sharp leading budget and near-perfect coverage. Not even one vertex crosses the first 2r hub threshold.

Yet the new clique indicator, normalized to length one, has Rayleigh quotient floor(sqrt(n0)) for the anchored adjacency. The rank-one subtraction (r/n)J contributes only O(1) on that vector. Thus the original centered operator norm is (1−o(1))r or larger. The small exceptional patch is invisible in the bulk cut law and is exactly what the second row-sum trim can remove. No assertion of global projective-polarity rigidity follows.
