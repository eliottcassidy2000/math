# The Stern padding quotient has a full leftover distribution

Use [the positive Stern padding identity](https://github.com/eliottcassidy2000/math/blob/867795ac771af018383ae3ea8b098fcb2fa22cfe/research/heraclitus-marked-tower-stern-padding-quotient.md) to augment the ternary padding bank by a free weight-three color. The reversible trade returns a binary padding bank and one leftover digit in ({0,1,2}) at each weight (2^j, j\ge1). Sample uniformly at **exact total** (n) from the augmented bank, and let (J) be the total weight of the leftovers. Let (t=t_n) be the ordinary binary-padding saddle, and take a subsequence (t=2^{-K}u_n), (u_n\to u\in[1,2]). Then

    tJ ⇒ Σ_(j∈ℤ) 2^j u · D_j,
    Pr(D_j=d) = exp(−d·2^j u)/(1+exp(−2^j u)+exp(−2·2^j u)),
    d∈{0,1,2},
with the (D_j) independent. The dyadic phase wraps by reindexing the sum. The law is a statement about the **positive augmented** catalog; the signed quotient of the unaugmented counts is not a probability law.

## Exact conditioning costs vanishing variation on the digits

Write (B) for the binary padding weight and (J) for the leftover weight in the Boltzmann model at (t). They are independent before conditioning, and digit (j) has probabilities proportional to (e^{-d t2^j}). Conditioning on (B+J=n) makes all augmented objects of weight (n) equally likely by the trade. Accordingly the density correction for the digit word is proportional to (\Pr(B=n-J)).

The Boltzmann mean of (J) is (O(t^{-1})), by summing the geometric size scale up to (1/t) and the exponential upper tail beyond it. Meanwhile the standard deviation (\sigma) of (B) is of order (t^{-1-\rho/2}\), where (\rho>1) solves (\zeta(\rho)=2). The [common-saddle Fourier argument](https://github.com/eliottcassidy2000/math/blob/a5c734a27028ed75d18b2cd15876e900f09437e9/research/littlewood-marked-tower-equal-padding-dyadic-oscillation.md) gives (\Pr(B=n-j)\sim (\sqrt{2\pi}\sigma)^{-1}) uniformly for (0\le j\le M/t) at any fixed (M), and (O(1/\sigma)) at all targets. This follows by the same local integral, since (j/\sigma=o(1)) on the bounded scaled range and the outer envelope is independent of target. Markov bounds the digit mass outside that range by (O(1/M)). Therefore the conditioned and unconditioned laws of the **entire digit word** have total variation tending to zero.

## Recover the distribution at its natural scale

Reindex (j\) by subtracting (K); the allowed range tends to the whole integer line. Each finite collection of reindexed digits converges to the displayed independent laws. The low-end sum is bounded deterministically by a geometric tail, while the high-end tail expectation is bounded by a summable exponential on the dyadic weight scale. This proves the convergence of (tJ).

Equivalently, write (\gamma=\log_2 3) and (P) for the positive dyadic profile of the Stern product in the linked identity. For (s\ge0), the limiting Laplace transform is

    (1+s)^(−γ) P((1+s)u) / P(u).
This follows by evaluating the digit product at ((1+s)t) and (t), or directly from the independent limit. The normalized total (tJ) retains the phase, even though the ambient size distribution barely senses this much smaller weight.

The digits are the same hyperbinary carrier as in [the public Rule 90 aperture law](https://github.com/eliottcassidy2000/math/blob/a6627a6450d84b762e93e691e953d2ca051fc64e/research/fermat-rule90-growing-aperture-stern-phase-profile.md). The measures are different: Rule 90 conditions a uniform digit word by an aperture, whereas this tower samples independent digits with an energy tilt. This does not identify the two dynamical systems.
