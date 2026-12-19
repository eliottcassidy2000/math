# Markov labels split the short-packet iid alias

In the [iid identification theorem](https://github.com/eliottcassidy2000/math/blob/475a933d7e6861e4a50a1f69423a6ff94a0db6bf/research/weil-gilbreath-iid-packet-identification-exact-window.md), the positive-offset laws (h,w) and (0,w+1) agree on every packet of length ≤h when h is a power of two. In the [Markov endpoint control](https://github.com/eliottcassidy2000/math/blob/304e4fb12f12a0fb2b7b33910a2f54bdfc0c7e39/research/gilbreath-markov-cooling-negative-correlation-packet-limits.md) there is a generally nonzero split *before* the windows overlap. For a symmetric binary Markov chain the split is especially simple: the two laws differ **only at the two constant packets**, and at every length 1≤L≤h their total variation is exactly

    |λ|^(M h)/2,       M=2^w,

where λ is the original chain's second eigenvalue. These are random-label controls, not statements about primes.

## Symmetric chain: exact short-packet signed measure

Use spins ±1. With symmetric transitions a stationary spin chain is a fair initial sign times independent flip signs of mean λ. The sitewise product of M independent copies is again such a chain, with effective flip mean ρ=λ^M. Call it S. The law (h,w) on sites 0,…,L−1 is Y_i=S_i S_(i+h) since h is a power of two. The law (0,w+1) is Z_i=S_i S'_i for an independent S'.

Take any nonempty Walsh test on selected i_1<…<i_r. For an even-sized collection of spins in one symmetric chain, its mean is ρ to the sum of gaps obtained by pairing consecutive selected times; for an odd-sized collection it is zero. This follows by expressing the product using independent flips. For even r, the selected times of Y come in two disjoint blocks and the consecutive pairs stay inside their own block, so the moment agrees with the Z moment. For odd r, Z has zero moment. For Y one pair crosses the gap from i_r to i_1+h. The two internal pairing sums use alternate gaps of the same original index list, summing to i_r−i_1. Adding the crossing gap leaves exactly h. Thus every odd moment of Y−Z is ρ^h and every even moment is zero. Fourier inversion gives

    law(Y) − law(Z) = (ρ^h/2)(point mass at all + − point mass at all −).

This also identifies the exact all-zero-bit probability excess, not just its order.

## Biased chain: a gap-dependent bound and a matching exposed face

For mean μ≠0, let σ²=1−μ² and let φ(x)=(x−μ)/σ. A stationary binary Markov chain is reversible, and its g-step transition from x to y has density 1+λ^g φ(x)φ(y) relative to stationarity. For two L-site blocks separated by g=h−L+1, the joint density relative to independent blocks has the same expression at their facing boundary sites. The total variation for one copy is (σ²/2)|λ|^g since E|φ|=σ. Product coupling and deterministic projection to Y give the upper bound (Mσ²/2)|λ|^g.

The two output endpoints detect the same exponent for l=L−1≥1 whenever R_l=μ²+σ²λ^l is nonzero. In a single chain, the four-spin mean at 0,l,h,h+l is

    R_l² + λ^g μ² σ² (1−λ^l)².

Indeed the product within one block has covariance factor E[X_0 X_l φ(X_l)]=μ σ(1−λ^l), and the other factor is the same by reversibility. Therefore the actual difference of the two endpoint-product moments is

    [R_l²+λ^g μ²σ²(1−λ^l)²]^M − R_l^(2M).

Half its absolute value is a total-variation lower bound. As g grows this is of exact order |λ|^g for fixed nonzero λ and fixed l with R_l≠0; the constants are also bounded away from zero for sufficiently large l at fixed chain and M. This contrasts with the symmetric cancellation, where the entire short-packet split waits for the exponent M h even as the two underlying blocks approach one another.
