# Adjacent residue signs remove the linear bias from a terminal parity bank

[Weil's exact independent parity law](https://github.com/eliottcassidy2000/math/blob/c22bc8fd43e4e3ac482d6ca9c987a1d9184fd14f/research/weil-gilbreath-terminal-fringe-biased-dyadic-law.md) and [Riemann's square-root read factor](https://github.com/eliottcassidy2000/math/blob/3b2312bcf1959d37c4dc949c3a6e6356b91d0bd7/research/riemann-gilbreath-terminal-pool-square-root-tv.md) model the parity sources themselves. For prime half-gaps these sources are **differences of adjacent residue signs**. Accounting for the resulting dependence gives a different weak-bias law.

For an odd prime sequence put z_j=(p_j−1)/2 mod 2 and x_j=(p_(j+1)−p_j)/2 mod 2. Then x_j=z_j XOR z_(j+1). This holds for actual primes without any distributional assumptions. With indexing from the right, a Pascal fringe form at depth i on x is exactly the fringe form at depth i+1 on the z word: multiply the binary mask (1+X)^i by (1+X). Thus for n=mK gaps, K a power of two, the last K gap-fringe reads are the last K residue-fringe reads on a word of length mK+1.

## The independent residue model at odd m

For the rest of the note assume residue bits z_j are iid with sign bias λ. This is a model, not a prime-gap estimate. Suppose m is odd and set μ=λ^(2^popcount(m−1)). Weil's off-alignment factorization at remainder one gives Pascal rows 1,…,K−1 of disjoint pool signs U and the single sign V0. The omitted Pascal row is exactly the difference between complete information and quotienting out the common flip of U: the retained rows span every even-weight mask. Because m is odd, the subset of high addresses for U is contained in that for V, and the excess has the same size. Thus U_j are iid of bias μ and V0=U0 W for an independent W of bias μ.

Let E_N(a)=((1+a)^N+(1−a)^N)/2 and O_N(a)=((1+a)^N−(1−a)^N)/2. With a=μ² the exact chi-square divergence of the observed terminal K bits from fair is

    (1+a²) E_(K−1)(a) + 2a O_(K−1)(a) − 1.

Indeed output characters are indexed by an even subset S of U and a flag indicating multiplication by V0. Without the flag the moment is μ^|S|. With the flag it is μ^(|S|+2) if 0 is absent and μ^|S| if 0 is present. Squaring and summing yields the formula. Every nontrivial character starts at order μ², not μ.

For growing K and Kμ²→0, total variation is asymptotic to

    φ(1) K μ²,   φ(1)=exp(−1/2)/sqrt(2π).

Under the fair reference law, use independent fair U signs and an independent fair V0, and realize the likelihood ratio by its Fourier expansion in the observable characters. The dominant term is μ² Σ_(i<j) U_i U_j = μ²((ΣU_i)²−K)/2. The other order-μ² terms are V0 and the K−1 terms with flag and S={0,j}; their L² norm is μ² sqrt(K). The terms of orders at least μ⁴ have total L² norm O((Kμ²)²) in this regime, by the coefficient formula. The half L¹ norm of the dominant term divided by Kμ² tends to E|Z²−1|/4=φ(1), by the fair-walk central limit theorem and uniform integrability from its bounded fourth moment. This is a quadratic small-bias scale, rather than the linear √K·μ scale of independent gap input.

The deterministic identity identifies exactly which residue correlations matter on consecutive primes; it does not yet control them. No integer-height statement follows from a parity law.
