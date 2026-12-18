# All-depth density transfer for the marked 0110 Collatz wall

The [100,000-step first-hit theorem](https://github.com/eliottcassidy2000/math/blob/49b4c512349c8daa17e0e62ab970f862d90602a1/research/collatz-0110-first-hit-wall-100000-latest-odd-envelope.md) is pointwise, for every starting parameter at those depths. There is a different all-depth result: the **actual** first-hit distribution over any complete depth-n address block agrees with the symbolic distribution up to an exponentially small absolute error. This transfers the oscillating ballot prefactor to actual orbit counts, but does not prove pointwise agreement at arbitrary depths.

Let A(s)=61118+531441s, m(s)=25339+196608s, and let o_j(s) be the number of odd shortcut moves through j starting at A(s). Compare two capped stopping times (record “not hit” if later than n): first true x_j<m(s), and first prefix with (o_j+11)log 3<(j+16)log 2. There exist **effective constants C,K** such that disagreement through n is possible only for s<C(n+17)^(K+1).

## Proof: at a first disagreement the carry is already under control

Set λ=531441/196608=3^11/2^16 and κ=25339−61118/λ>0. Thus A=λ(m−κ). Put Λ_j=(o_j+11)log 3−(j+16)log 2. It is nonzero by unique factorization. [Matveev's lower bound for linear forms in logarithms](https://www.mathnet.ru/php/archive.phtml?jrnid=im&option_lang=eng&paperid=314&wshow=paper) for the two fixed rational bases gives |Λ_j|≥c(n+17)^(-K) uniformly for 1≤j≤n; both integer coefficients have size at most n+16. Only its polynomial form is used.

If the true hit comes first, at that j the wall is permitted, so Λ_j>0. Positivity of all additive carries gives x_j/m≥(1−κ/m)exp(Λ_j). For m≥2κ the logarithm of the parenthetic factor is ≥−2κ/m, so this is ≥1 for m large compared with (n+17)^K, a contradiction.

If the symbolic hit comes first, all prior actual states are ≥m. Each odd shortcut multiplier is at most (3+1/m)/2; each even multiplier is exactly 1/2. Consequently x_j/m≤(1−κ/m)exp(Λ_j+o_j/(3m)). Here Λ_j<0; when m≫(n+17)^(K+1), the additional log error is strictly smaller than |Λ_j|, so the actual state has already hit too. Both cases are impossible above the polynomial threshold. No hypothesis on later states is needed.

## Transfer to actual finite-block statistics

For each n and any block of 2^n consecutive nonnegative s, the odd slope of A makes the n-bit parity word bijective. Hence the number of mismatches of the capped first-hit times in such a block is O((n+17)^(K+1)), uniformly in where it starts. The same bound controls discrepancies in counts of any event defined by the read, including simultaneous survival and a named final odd count, since one can compare on the same s. If the block starts beyond the polynomial cutoff, the two reads agree pointwise across it.

Let p_n be the symbolic survival probability. Its elementary lower bound is exp(−D n−O(log n)), with D the Bernoulli relative entropy D(β||1/2) for β=log₃2: take k=ceil(βn) ones, and cyclically rotate after a minimum partial sum to obtain a permitted word; at least 1/n of the words of that weight survive. Stirling gives the lower bound. Since D<log 2, the polynomial count error is exponentially small relative to 2^n p_n. Consequently the true survival fraction on **any complete dyadic block of nonnegative s** has precisely the same leading asymptotic as the symbolic one, including the [phase-dependent ballot factor](https://github.com/eliottcassidy2000/math/blob/18e7a22995106b60a13316e931e2c18a42c9e576/research/weil-collatz-144-1440-symbolic-first-hit-sharp-oscillating-asymptotic.md). Conditioned endpoint statistics transfer with the same vanishing total-variation error, by dividing the number of mismatched surviving samples by the survival count.

This uses a large but fixed power supplied by the two-logarithm theorem; it does not improve the best pointwise finite cutoff numerically. It does not rule out a fixed exceptional small s at an arbitrarily late depth, does not bound arbitrary short non-dyadic samples, and makes no claim of universal Collatz descent.
