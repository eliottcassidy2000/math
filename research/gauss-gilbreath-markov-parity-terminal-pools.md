# An exact Markov law for aligned Gilbreath terminal parity pools

Extend [the independent dyadic pool law](weil-gilbreath-terminal-fringe-biased-dyadic-law.md) to a dependent input model, motivated by [the named Pascal row-space test](riemann-gilbreath-terminal-pool-square-root-tv.md). Let X_i be the stationary symmetric two-state Markov sign chain: X_0 is fair, and the independent adjacent products E_i=X_i X_(i+1) have common mean ρ. Use n=mK signs, with K a power of two, and form the K terminal fringe parities of the difference triangle. In the aligned inverse-Pascal coordinates of Weil's factorization, each pool is a product over one low-bit column j and the high row indices that are submasks of m−1.

For the dense dyadic case m a power of two, all high rows are present. Then the exact law is particularly simple. Put Y_j=∏_(0≤r<m) X_(rK+j) and make the invertible change to Y_0 and D_j=Y_j Y_(j+1), 0≤j<K−1. Each D_j is the product of m horizontal edge signs from disjoint sets. Thus the D_j are mutually independent, each of mean ρ^m.

When m is odd, Y_0 has an independent fair factor X_0. Hence the law is exactly an independent fair Y_0 plus the K−1 edge-product signs. This argument for full high-row pools works for every odd m, even though actual aligned terminal pools contain every row only for dyadic m.

When m is even, pair r=0 with 1, r=2 with 3, and so on in the product Y_0. Within every horizontal column j, let P_j and Q_j be the products of its edge signs over even and odd r, so D_j=P_j Q_j. The remaining factors in Y_0 are the m/2 bridges from the last column of each even row to the start of the next row, independent of all horizontal signs. Put a=ρ^(m/2). Each P_j,Q_j and the whole bridge product has mean a. Therefore for |ρ|<1,

    E(Y_0 | all D_j) = a · (2a/(1+a²))^(K−1) · 1[all D_j=+1].

Indeed E(P_j|D_j=−1)=0 and E(P_j|D_j=+1)=2a/(1+a²). Forgetting the distinction between the fair and the actual Y_0 costs exactly |ρ|^(n/2)/2 in total variation, by multiplying that conditional bias by the probability of the all-plus event and halving. Endpoints follow by continuity.

Thus the terminal parity bank is within

    (1/2)√((1+ρ^(2m))^(K−1)−1) + (1/2)|ρ|^(n/2)

of uniform when m is even; the first term is the product-law chi-square bound for the D_j. For dyadic m this gives a sqrt(K) versus linear K weak-bias scale, plus one explicit exceptional context. The formula is a benchmark for Markov signs, not a statistical assertion about prime-gap parities. It uses the exact named pools, so one cannot transfer it just from marginal gap biases.

## Sparse aligned pools: the same law with the exact row separation

Let S be the high-row submask set of m−1 and w=|S|=2^popcount(m−1) as in the aligned factorization. The D_j still use disjoint innovation sets and have mean ρ^w. If m=1, w=1 and Y_0 is fair independent. Otherwise w is even. Pair up the selected rows in increasing order; let L be the sum of their differences within pairs. The product defining Y_0 traverses these w/2 disjoint row intervals, hence uses KL edge signs. Of the selected row edges appearing in the D_j, it intersects precisely the starting row of each pair. Thus in every horizontal column it reads one half of the w edge signs and misses the other half. The remaining KL−(K−1)w/2 signs contributing to Y_0 are independent of all D_j. Taking a=ρ^(w/2), the previous conditional formula becomes

    E(Y_0 | D) = ρ^(KL−(K−1)w/2) (2a/(1+a²))^(K−1) · 1[all D_j=+1].

Consequently replacing Y_0 by an independent fair sign costs exactly |ρ|^(KL)/2 in total variation, and D has the stated product law. For the submask set, adjacent paired rows differ by 2^v₂(m−1), so L=2^v₂(m−1)·w/2. This gives distinct roles for population and geometry: two row counts with the same popcount have identical D_j laws, but potentially very different exceptional-context bias due to row separation.

## If the residue signs, rather than the gap signs, are Markov

The distinction matters since a gap sign is exactly X_i X_(i+1) for the mod-4 residue signs of consecutive odd primes. If the residue model is the preceding symmetric Markov chain, the gap signs are the independent innovations themselves. In this model write Y for the K inverse-Pascal gap pool signs, μ=ρ^w, ν=ρ^(n−Kw), and h=X_0 X_n for the observed endpoint product. For |ρ|<1, their exact conditional law is

    Pr(Y=y | X_0,X_n)
     = [ ∏_j (1+μ y_j)/2 ] · (1+hν∏_j y_j)/(1+hρ^n).

The pool innovations and all unselected innovations are independent. Their products have means μ and ν, respectively, and the endpoint sign product is the product of both groups. This gives the formula directly, including the correct registration of the endpoint label. In the dense case Kw=n, ν=1, so this is exactly the product law conditioned on one parity slice ∏y_j=h. For sparse aligned pools the tilt is softer and the graph endpoint product is not automatically the pooled apex. This is an exact conditional benchmark for the symmetric Markov residue law; compare [the arbitrary positive Markov tail bound](hadamard-gilbreath-dyadic-derivative-endpoint-mode.md) and [the prime endpoint census](lagrange-gilbreath-terminal-prime-parity-endpoint-conditioned.md).

## Critical window for the dense symmetric-Markov residue model

This contrasts with [the independent-residue critical window](https://github.com/eliottcassidy2000/abstract-structures/blob/cf1cdb981c21b4f3bfdabaeeda278975f31d6ff7/concepts/exact-vs-noisy-traces/terminal-parity-even-pool-critical-window.md), whose likelihood involves a cosh from identifying both global signs. In the dense symmetric-Markov residue model, for either fixed endpoint slice h, let K→∞, μ→0 and Kμ²→c. The TV distance from the uniform slice tends to

    2Φ(√c/2)−1.

Under the uniform slice, the first K−1 signs are independent fair and the final one is fixed by parity. Its contribution to the log likelihood is O(|μ|); the other signs give √c Z−c/2 by the central limit theorem and the expansion of log(1+μ y). The denominator 1+h μ^K tends to one. Uniform integrability follows from the exact second moment bound (1+μ²)^K·(1+|2μ/(1+μ²)|^K)/(1−|μ|^K)², obtained by summing the product on the parity slice. Thus TV tends to (1/2)E|exp(√c Z−c/2)−1|, equal to the displayed Gaussian formula by splitting at Z=√c/2. Conditioning on a parity slice is therefore different from quotienting by the global sign, even though each eliminates one bit.
