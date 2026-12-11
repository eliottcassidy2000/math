# Uniform native binary clocks have a non-Gaussian flip limit

The [native pivot spectra](https://github.com/eliottcassidy2000/math/blob/0ef1f80d340d398fcdd7e51aac4378a81ace5686/05-knowledge/results/riemann_mixed_radix_pivot_flip_symmetric_group_spectra_20261211.md) describe how many layouts realize each score. Give each native binary layout its uniform law and choose different pivot banks independently. This defines a coherent random clock as depth grows. Its average Hamming flips per tick at depth k, centered by (k+1)/2, converges almost surely and in L² to a symmetric variable S with

    Var S = 1/8,       E S^4 = 139/3584,
    Pr(S>x) = exp(−Theta(4^x)) as x→infinity.

The law has a real-analytic density. There is no Gaussian limit even though each late individual pivot has a nearly binomial score. This is a null model on compatible layouts, not a law asserted for Rule 30's deterministic pivots.

## A bridge leaves all proper subcollections uniform

For radix q and preceding period N, the permutation step variables of the native pivot read are uniform independent permutations conditioned on their product being the fixed q-cycle. Any proper subcollection of the N increments is still independent uniform: after fixing it, one missing factor can always be solved for uniquely from the others. Thus for N>=3 the flip count has mean N(q−1) and variance N, the same as the sum of independent moved-point counts. Each uniform permutation has one expected fixed point and fixed-point variance one. The same argument identifies every moment of order less than N with the unconditioned moment.

In the binary case let N_j=2^(j−1). The number of nonidentity increments is K_j distributed as Binomial(N_j,1/2) conditioned odd. The pivot contributes X_j=K_j/N_j to the average Hamming score. X_1=1, X_2=1/2; for j>=3, Y_j=X_j−1/2 are independent symmetric centered variables with variance 1/(4N_j)=2^(−j−1). The centered whole-clock score is sum_(3<=j<=k)Y_j. Square summability gives its almost-sure and L² convergence, with variance 1/8.

At j=3, Y_3 is ±1/4 with equal probabilities; its fourth cumulant is −1/128. At j>=4, the fourth moment is unconditioned by the bridge and that cumulant is −1/(8N_j³)=−2^(−3j). All these cumulants are summable. For instance the fourth moment of any finite tail is three times its squared variance plus the sum of its fourth cumulants, so the series converges in L⁴ as well. Consequently

    kappa_4(S) = −1/128 − 1/3584 = −29/3584,
    E[S^4] = 3(1/8)^2 + kappa_4(S) = 139/3584.

## Analytic density and double-exponential tails

For even N and Y=K/N−1/2 with odd K, the characteristic function is

    cos(t/(2N))^N − (i sin(t/(2N)))^N.

Indeed the odd condition is the complement of the product character of its N fair signs. For each large |t| choose one available N between |t| and 2|t|. Its characteristic factor is at most 2rho^N in magnitude for a fixed rho<1, since the angle lies in [1/4,1/2] in absolute value. All other characteristic factors have magnitude at most one, so the full Fourier transform decays exponentially. Fourier inversion extends the density analytically to a strip around the real line.

For the upper tail, split the moment-generating product at N=s for large positive s. The N<s factors cost at most s/2 in log each because Y<=1/2. For N>=s use

    E exp(sY) = cosh(s/(2N))^N − sinh(s/(2N))^N <= exp(s²/(8N)).

Summing the geometric tail gives log E exp(sS) <= (s/2)log_2 s + O(s). Chernoff with s a sufficiently small constant times 4^x gives Pr(S>x)<=exp(−c 4^x). For the lower tail bound choose the maximum feasible scores at every level 3<=j<=m. Their sum is (m−3)/2+2^(−m+1), and this event has probability at least 2^(−sum_(j<=m)N_j). The remaining independent symmetric tail is nonnegative with probability at least 1/2. Taking m=ceil(2x)+4 gives Pr(S>x)>=exp(−C 4^x). Symmetry gives the same lower-side behavior.

The distinction from the physical clock is measurable: the null mean has slope 1/2 in depth with O(1) limiting fluctuations. It does not explain a sustained physical pivot toggle fraction near 3/4; that would be a statement about how the local rule selects an exceptional sequence of layouts.
