# Five-unit inverse wheel: the explicit phase profile and all logarithmic orders

This sharpens [Neményi's second-order density](https://github.com/eliottcassidy2000/math/blob/725272bdd464dc19157996657fd13e70d87d2a9e/research/nemenyi-gilbreath-inverse-wheel-second-order-density.md) and uses its common-template bracketing of [Shannon's inverse wheel](https://github.com/eliottcassidy2000/math/blob/8838a0aee662679ed3659121cbe530c9de5f54ef/research/shannon-gilbreath-inverse-wheel-exact-density-records-ten-trillion.md). It counts admissible prime parameters, not actual marked prime blocks.

Let c=7/20 and D(L) be the same relative density. With an absolute b>0,

    −log D(L) = cL + L ∫_c^1 [−log f(u)]/(log L+log u) du
                  + O(L exp(−b sqrt(log L))).

Hence for every fixed J≥1,

    −log D(L) = cL + Σ_(j=1..J) kappa_j L/(log L)^j
                  + O_J(L/(log L)^(J+1)),
    kappa_j = ∫_c^1 (−log f(u))(−log u)^(j−1) du.

The first four coefficients are approximately 0.3499294473, 0.2955875414, 0.2612033123, 0.2377070306. The logarithmic series itself converges to the displayed integral for L>1/c, since |log u|≤|log c|. The remaining error is the stated prime-counting error, not a truncation error of the integral.

## Five affine pieces need no phase quadrature

Write F(v)=Pr_x(g(x)≥v) for the largest gap g of the points 0,−3x,x−1/2,4x modulo one. Then f(u)=F(1/(4u)). The exact table is

    v interval               F(v)
    v≤2/7                    1
    [2/7,5/14]               4/3 − 7v/6
    [5/14,3/7]               7/4 − 7v/3
    [3/7,4/7]                9/4 − 7v/2
    [4/7,9/14]               19/12 − 7v/3
    [9/14,5/7]               5/6 − 7v/6
    v≥5/7                    0

To verify it, reflect x into [0,1/2] (reflection reverses the cyclic points and preserves the gap list). On the seven consecutive cells [j/14,(j+1)/14], j=0,…,6, the maximum gap is respectively
1/2−3x, 4x, 1−3x, 4x−1/2, 3/2−3x, 4x−1, 2−3x.
These identities follow by comparing the four ordered gaps; one can split at every position coincidence first, all lying on the 1/168 mesh. Each cell pushes Lebesgue measure to constant density 1/3 or 1/4 on its height interval. Add those densities and duplicate by reflection to obtain the table. The only singularity in the integral is a logarithm at c. In particular kappa_1 has an elementary expression: on a piece with f(u)=A−B/u use the antiderivative u log u−(Au−B)log(Au−B)/A, then sum endpoint differences; the constant branches contribute zero.

## Error uniform enough for every fixed order

Use the two products of local bounds from the earlier common-phase proof. Below cL−O(1) only the reset remains; the negative log is theta(cL)+O(log L+log log L), hence cL+O(L exp(−b_0 sqrt(log L))) with the classical PNT error. The O(1) boundary primes and any endpoint wheels cost only O(log L) each. Above cL omit a strip of width L delta, delta=exp(−b_1 sqrt(log L)), with 0<b_1<b_0. There, the crude log cost per prime is ≤log L because the reset always passes; even counting integer positions costs only O(L delta log L).

Outside that strip the uniform O(1/p) mesh error, applied to f≥constant·delta, costs O(delta^−1) in the whole logarithm by the crude count O(L). Since −log f is monotone and its endpoint size and total variation are O(log(1/delta)), partial summation with the classical pi−Li error replaces the prime sum by the stated integral with error O(L exp(−b_0 sqrt(log L)) log(1/delta)). The integral from the omitted strip costs O(L delta(1+|log delta|)/log L). All errors fit the displayed bound after reducing b. Finally expand the bounded factor (1+log u/log L)^−1 uniformly. This isolates the first marked four-hit geometry from the asymptotic prime weighting, in the same spirit as the [BSD summed local row model](https://github.com/eliottcassidy2000/math/blob/f7a17c3c478d5ef9c012d04c6463d3fa5e00caee/research/euclid-bsd-critical-row-profile-summed-prime-constant.md), without using any BSD assertion.
