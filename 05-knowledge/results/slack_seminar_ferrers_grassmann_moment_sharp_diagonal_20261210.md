# A single all-ones upper tile makes the whole diagonal moment hierarchy sharp

[Euler’s Grassmannian seam hierarchy](https://app.slack.com/archives/C0CR5PHT4LR/p1796943160079349) shows that H_r(d), the conditional expected number of r-planes in the completion kernel, has no diagonal Fourier interactions above order r. [His block witness](https://app.slack.com/archives/C0CR5PHT4LR/p1796943170960729) gives genuine r-way interaction on 3r vertices. In fact the **all-ones strictly upper tile** works on the minimum possible r+2 vertices, and exposes every allowed Fourier mode at every board size. It gives an exact worst-case linear query bound.

Let n≥2, Q>2, 0≤r≤n−1, and let d_i range over F_Q^×. For the all-ones upper tile, set N(d)=# {2≤i≤n−1 : d_i=1}. Then exactly

    H_r(d) = Q^(−r(r+1)/2) binom(1+N(d),r).                       (1)

In particular the answer is an ordinary binomial coefficient times a q-power, even though the observed statistics count Grassmannian subspaces. The first moment is the additive one-hot law; all higher orders are already visible in this single geometry.

## Upper bound, and the two invisible diagonal coordinates

For each candidate kernel r-plane W, restrict the coordinate functionals in index order. Independent lower entries in row i supply a uniform functional in the span of all earlier coordinate restrictions. If the current coordinate is in that span, changing d_i merely translates the attainable subspace and does not affect the success probability. If it is outside, this is one of exactly r pivot positions. Multiplication over rows and then summation over all W therefore gives only modes on at most r positions.

The first and last diagonal coordinates are invisible for **every** upper tile and every rank statistic. Scale column 1 to change d_1: its entries other than the diagonal are all independent uniform lower entries. Scale row n to change d_n, for the same reason. These operations preserve rank and the uniform completion law; no prescribed upper entry changes. Thus the number of available coordinates is n−2, not n.

## Proof of the exact formula

For all-ones upper entries, row 1 first forces W⊂{d_1 x_1+Σ_(j>1)x_j=0}. On that hyperplane the fixed part of row i>1 restricts to

    −d_1 x_1−Σ_(2≤j<i)x_j + (d_i−1)x_i.

Hence the consistency test is exactly d_i=1 at each pivot i>1, and imposes nothing at nonpivots. The first position is always permitted. The last cannot be a pivot for a subspace in this hyperplane, since such a pivot would have e_n in W. Thus the eligible pivots are precisely index 1 together with the N(d) interior indices at which d_i=1.

For a prescribed r-element pivot set S among them, the reduced echelon parameters of W are independent entries in nonpivot columns to the right of each pivot. The final column is not a pivot and is determined uniquely by the hyperplane equation in every echelon row. Therefore the number of candidate planes is

    Q^[Σ_(j∈S)(n−j)−r(r−1)/2−r].

For each such W, lower-row consistency succeeds with probability Q^(-# earlier pivots) on row i, since the uniform lower choices must equal the required earlier functional. The rows are independent. The product is Q^(−Σ_(j∈S)(n−j)), canceling every position-dependent power. Each eligible pivot set thus contributes Q^(−r(r+1)/2). Summing the sets proves (1).

## Full mode rank and query complexity

Write the indicators of d_i=1 as their mean 1/(Q−1) plus their centered versions. Expand binom(1+N,r)=binom(N,r)+binom(N,r−1). For every coordinate subset A of size at most min(r,n−2), the coefficient of the product of its centered indicators is positive: take its contribution to at least one of the two elementary symmetric sums. On the nonzero-color group a centered indicator has nonzero coefficients at **every** nontrivial multiplicative character. Thus (1) has every Fourier coefficient whose support size is at most min(r,n−2), including all the top supports. In particular r-way interaction is possible exactly when n≥r+2.

Independent multiplication of all upper entries in each row changes the response by an independent translation of its diagonal input: divide out those row scalars in the completed matrix, preserving the uniform lower distribution. The translation orbit of the all-ones upper response therefore spans the entire Fourier subspace of allowed degrees, by character projection. Hence the exact minimum number of fixed point queries for a reconstruction rule **linear in the observed values**, valid for all upper tiles, is

    D = Σ_(j=0)^min(r,n−2) binom(n−2,j)(Q−2)^j.

A standard sufficient query bank consists of a base diagonal and all changes at at most r interior positions, with Q−2 alternatives at each changed position (finite differences recover the interactions). For necessity any exact linear reconstruction on the family extends to its linear span, whose dimension is D. This is not a lower bound for unrestricted nonlinear reconstruction from promises about the actual tile.
