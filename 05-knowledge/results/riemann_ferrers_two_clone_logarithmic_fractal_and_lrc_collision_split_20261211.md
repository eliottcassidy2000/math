# A logarithmic fractal inside the two-clone height fibers

An equal-response fiber can be large without looking like an interval. For the ternary reciprocal family below, its canonically centered heights approach a perfect set of Hausdorff and upper box dimension zero. The exact Hausdorff gauge is **(log(1/r))^(-log_3 2)**: the gauge measure is positive and finite. This gives a direct dictionary between a marked tournament count, a lacunary product, and an unmarked difference histogram for a runner clock. The runner's stronger collision-block signature does *not* survive; there is a nine-point counterexample.

## Finite response and centering

Use the existing [two-clone inverse](https://github.com/eliottcassidy2000/math/blob/65e6584b10aa9e20516f2a0bed9f8e1fee31004a/05-knowledge/results/hadamard_ferrers_two_clone_inverse_reversal_product_20261211.md) for the two marked right vertices of a one-apex Ferrers tournament. Credit to Euler for replacing the radix-four reciprocal product by the ternary factors A(X)=1+X+X^5 and B(X)=1+X^4+X^5: each factor's three exponent choices are a complete residue system modulo 3. In the product of k factors evaluated at X^(3^j), every exponent has at most one expansion, by peeling the residue modulo 3. Consequently the coefficients are binary and the word length is l=1+5(3^k-1)/2. The integer z is the polynomial evaluated at 2; Q=rev_l(z) and K=zQ is constant across the 2^k choices (reciprocal swaps leave the product unchanged). Take the outer reads Q and V=z. Then J=2^l K and E=G=K; the half-jumps A0=2J-E, B0=2J+G and mixed response J are all fixed. Each realizing tournament is strong, with 3l+3 vertices, since the physical rail starts L and ends R.

Let rho(x) be the binary radical inverse. Write R=2^l, T=2R and U=(T-1)z-1. The height formula is H=2A0+D(Q)+U+D(U)-1, since U is even. The standard bit sum D(x)=1-sum_{i>j} b_i b_j 2^(i-j-1)-the number of adjacent 11 pairs gives D(x)=1-x rho(x)+O(bitlen(x)). The low l+1 bits of U are the complement of z, and the high block is z-1, giving exactly

    rho(U)=(1-T^(-1))(1-rho(z))-1/(2T).

Since z rho(z)=Q rho(Q)=K/R, the height becomes

    C_k = 2A0 + 2K - 3K/R,
    H = C_k + 3z/2 + O(l).

For instance, U(1-rho(U))=(T-2+1/T)K/R+3z/2+O(1) by direct multiplication. Hence the normalized height (H-C_k)/((3/2) 2^(l-1)) is within O(l 2^(-l)) of

    P_k(a) = product_{j<k} (1 + 2^(-a_j 3^j) + 2^(-5*3^j)),   a_j in {1,4}.

This expression uses the exponents from the leading end of the word, so a_j=1 for B and 4 for A.

## Metric and gauge

The products converge uniformly to a continuous map P on infinite binary choices. If two choices first differ at index j, their values differ by constants times x=2^(-3^j), uniformly in all tails. Indeed the factor gap is x-x^4>=7x/8. The product of factors after j lies in [1,1+(4/3)x^3]: take logarithms and bound their sum by the two geometric tails x^3/(1-x^6)+x^15/(1-x^30)<(9/8)x^3. The smaller j-factor is at most 9/8, so arbitrary tails can erase at most (3/2)x^3<=3x/8 of the gap. The common prefix is positive and uniformly bounded. This argument applies equally to two finite products of the same length. In particular order is determined by the first differing factor. The smallest possible difference has scale 2^(-3^(k-1)), much larger than l 2^(-l); thus even the exact normalized heights have the same metric law at all sufficiently large k. Big-integer checks cover k=1 through 7: 254 heights, 10,795 pairs.

A depth-j cylinder has diameter comparable to 2^(-3^j). Distinct depth-j cylinders are separated at scale at least a constant times 2^(-3^(j-1)). Therefore the covering number at radius r is comparable to (log(1/r))^(log_3 2). The comparison is two-sided even at intermediate radii: shifting j by a bounded number absorbs the constant-factor ambiguity at each endpoint. This proves the upper box dimension zero. The fair Bernoulli pushforward assigns mass 2^(-j) to a depth-j cylinder. A ball centered on the limit set has mass comparable to 2^(-j) when log(1/r) lies between 3^(j-1) and 3^j (constant changes in the log scale only shift the index boundedly). Consequently it has mass comparable to h(r)=(log(1/r))^(-log_3 2). The cylinder cover gives finite Hausdorff h-measure; summing the uniform upper bound on ball mass over an arbitrary cover gives positive measure. The support is perfect by the injective continuous coding. Fair sampling of the finite tournament heights converges weakly to this measure. The Hausdorff distance between the finite normalized height sets and this limit is comparable to 2^(-3^k): truncating gives the upper bound, and opposite continuations of a depth-k prefix are separated by that order while other depth-k prefixes are much farther apart. None of these conclusions classify *all* response fibers, and this is not a prescribed Chan–Pak height construction.

## Runner dictionary: pair data is not the collision partition

The support polynomials have identical autocorrelation P(X)P(X^(-1)), not just identical evaluation after reversal at X=2. This is reciprocal-factor homometry in the sense of [Rosenblatt–Seymour](https://doi.org/10.1137/0603035). Taking the exponent supports as speeds, the number of unordered colliding pairs at any rational time p/q is identical across all choices, because it counts differences divisible by q. The stronger sorted residue-block signature used in the [14-runner collision alias](https://github.com/eliottcassidy2000/math/blob/899146df7a66f0aca13f0e082896a03e2916260c/05-knowledge/results/riemann_lrc14_identical_collision_block_profiles_distinct_safety_20261211.md) need not agree. For k=2, choose A(X)A(X^3) and B(X)A(X^3). The speeds are respectively

    {0,1,3,4,5,8,15,16,20}
    {0,3,4,5,7,8,15,19,20}.

Modulo 4 the occupied block sizes are (2,2,5) and (1,4,4). Both yield 12 colliding pairs at t=1/4, but yield 10 and 8 colliding triples. Thus the tournament response and all runner pair-collision counts can be frozen together while a third-order collision measurement already separates the boards' associated speed sets. This is a comparison of invariants, not a transfer of the lonely-runner inequality.
