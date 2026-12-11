# Dirichlet windows: charge only the channel used for prime orthogonality

This extends [Ramanujan's pinned-CRT adaptive window theorem](https://github.com/eliottcassidy2000/math/commit/99f1e1c401542f2c1e5917b93c8e129e5668cbee). The optimized absolute-window comparison carries over under a strictly weaker prime-tail hypothesis, even to some singular laws of the reported height. Zero displacement still needs its separate full-conductor guard. There is no claimed signed prime estimate or proof of GRH.

Keep the original pinned primitive CRT factor r, free primitive family modulo m (with optional fixed parity), q=rm, center interval [T,2T], and B=log(q(2+T)), u=L sqrt(B), V=B^(1/4)L^(-3/2). Write U_C for uniform on the free character family and U_H for normalized Lebesgue in that interval. If μ is the actual pair law, form the two reference couplings

    ν_C = U_C × μ_H,             P_C=log m,
    ν_H = μ_C × U_H,             P_H=log(2+T).

Here μ_H is the actual height marginal and μ_C the actual free-character marginal. The prime estimates for ν_C are uniform in its arbitrary height marginal (including singular marginals); those for ν_H are uniform in its arbitrary character marginal (including a single character). This is unlike the zero-density estimates.

## Quantile version

On a nonnarrow subsequence, assume there are measurable pieces G_C,G_H covering 1-o(1) of μ, with bounds μ restricted to G_j <= exp(e_j) ν_j for each piece used. Allow e_j>=0. Require on each used channel

    1+e_j = o(L^(-4)),
    (1+u)(1+e_j+log B) = o(P_j).

A single channel is enough. Then the same prime polynomial shell bound as in the original theorem holds on those pieces, possibly with different admissible cutoffs in their proofs. The original optimized absolute-window law follows if the same local-on-line hypothesis holds, or if either of the original full-conductor zero guards is available. For the latter, the pair guard uses the original product entropy D(μ || U_C × U_H), and the character guard uses only

    log r + D(μ_C || U_C) + log(2+T) = o(V).

In particular the character guard is legal even if μ is singular in height. Choose common sufficiently slowly divergent cutoff parameter h across the finitely many used prime and zero estimates; then their original width-displacement identities remain unchanged. The deterministic narrow-window case is unchanged.

**Proof of the channel refinement.** In the expanded prime polynomial moment, the equal-product contribution is exactly the diagonal independent-prime model under either reference. Under ν_C, condition on the height first. Each unequal product term is bounded by the free primitive trace uniformly in the conditioned height, even after arbitrary deterministic translations and in the derivative or increment models. Under ν_H condition on the character first. Each unequal product term is bounded by the height integral uniformly in that character, with the pin and all other character factors of modulus at most one. No reference moment bound involves the unused marginal's density or entropy. The original chaining therefore gives reference exceptional measure O(exp(-cD_j)) as long as D_j dominates 1+e_j and remains within both original asymptotic budgets with P=P_j. Then

    μ(S_C union S_H, on their respective pieces)
       <= exp(e_C) ν_C(S_C) + exp(e_H) ν_H(S_H) = o(1).

Put differently, intersect each bad set with precisely the region where its own channel is being used. No independence of the actual pair law is assumed. The deterministic transfer lemma from the original proof uses only the resulting prime bound, the original zero guard, and the same cutoffs, so it gives the same formula for its individual absolute optimum. There is no analogous interchange of conductor q with the free factor in that zero guard.

## Entropy version and separations

For a single channel the corresponding KL divergence can replace e_j, using the original two-cell entropy inequality directly:

    E_C = D(μ || U_C × μ_H) = D(μ_C || U_C) + I_μ(C;H),
    E_H = D(μ || μ_C × U_H) = D(μ_H || U_H) + I_μ(C;H).

Infinite terms are allowed; select a finite channel within its budget. The equalities are the conditional KL identities, with mutual information I_μ. Thus the cost of concentrating the unused marginal is removed, but correlation is not. Alternatively the quantile version is genuinely piecewise: one part of the actual distribution can be best controlled by the character trace while another is best controlled by the height integral, even when neither full conditional KL is useful. The inferred optimum holds in probability for their mixture.

For a singular unconditional example let q=m tend through odd primes, no pin, T=1, L=B^(-1/4), and choose a height equal to a deterministic label of the free character's bin in any partition into exp(o(B^(5/8))) nonempty bins. The actual free character is uniform. Then E_C=I(C;H)<=log(number of bins); the height may be fully discrete and correlated. The full pair entropy is infinite. The character zero guard holds since its bill is O(1) while V=B^(5/8), and the two prime budgets hold since u=B^(1/4). This is stated for the asymptotic law in probability, not for every individual character in a particular bin. No positive entropy budget in the unused height marginal is needed.

For a simple illustration of the piecewise hypothesis under the local-on-line condition, mix half a uniform character with a fixed center and half a fixed character with a uniform center. Almost surely in each branch the corresponding likelihood ratio (relative to its own reference product) is 1. The whole height law has a singular component and the total character-lane entropy is approximately half the logarithm of the free-family size, so one should not pay for either irrelevant global quantity. The pieces can be disjoint almost surely in that example.

The two paid quantities have different mathematical meaning: the chosen prime channel must furnish orthogonality, and the zero guard must still control the actual conductor and reporting region.
