# A dense-union capacity CLT for the Erdős #930 prime certificate

The sparse-union threshold counts long exceptional gaps. For a positive proportion of intervals, even short gaps matter, and the right observable is the *capacity* C_l=sum floor(G/l) over all unmarked gaps G. This note supplies a Gaussian transition with explicit variance. It uses a uniform CRT start, not the shorter translate range.

Fix 3/2<a<b and integer l>=1. In a W-site window use the bank W^a<p<=W^b, marking valuation exactly one. For a uniform CRT translate put lambda_W=sum (p−1)/p² and q_W=exp(−lambda_W), with q_W->q=a/b. For any t∈R,

    [C_l − W c_l(q_W)]/sqrt(W) => N(0, v_l(q)),
    c_l(q)=(1−q)q^l/(1−q^l),
    v_l(q)=(1−q)[(1−l c_l(q))² q^l/(1−q^l)² + c_l(q)² Var(R)],

where R has distribution Pr(R=j)=(1−q)q^j/(1−q^l) for j=0,...,l−1. Consequently if r=W c_l(q_W)+t sqrt(W)+o(sqrt W), the probability that this bank certifies every union of r disjoint intervals of length at least l tends to Phi(t/sqrt(v_l(q))). Centering at q_W matters because the convergence of prime reciprocals is not on the sqrt W scale.

**Couple the whole bank on the relevant scale.** For each prime, its actual number of marks is Bernoulli with parameter b_p=W(p−1)/p², at a uniform site when nonzero; the prime experiments are mutually independent. Couple its one-mark experiment to a Poisson(b_p) number of uniform marks. The expected number of changed individual marks is O(b_p²): match all common zero and one probabilities, and bound the expectation of two-or-more Poisson marks by O(b_p²). By Poisson thinning the superposed surrogate yields independent site occupancies with no-mark probability q_W. The expected Hamming difference of marked site patterns is at most

    O(sum b_p²) <= O(W² sum_(j>W^a) j^(−2)) = O(W^(2−a)) = o(sqrt W).

Changing one site changes C_l by at most one, since splitting a gap replaces floor((L+R+1)/l) by floor(L/l)+floor(R/l). Thus the coupling preserves capacity at CLT scale.

**Renewal count and variance.** For independent sites with unmarked probability q, a gap G has Pr(G=j)=(1−q)q^j. The renewal length is T=G+1 and reward Y=floor(G/l). In G=lY+R, Y and R are independent, with Y geometric of ratio q^l and R as above. Hence reward/length mean is c_l and Var(Y−c_l T)/E T is the variance displayed. To obtain the CLT, sum the centered iid rewards up to the last completed renewal; the stopping index is W/E T+O_P(sqrt W), and replacing it by its deterministic center in the centered sum gives o_P(sqrt W) by the maximal inequality on a window of O(sqrt W) steps. The trailing gap is O_P(log W) by a union bound. This proof also applies to q_W->q∈(0,1), since all moments and the geometric tail bounds are uniform on a compact subinterval and the triangular iid CLT applies.

A union is uncertified exactly when every chosen interval is mark-free. The largest number of disjoint mark-free intervals of length at least l is exactly C_l, so the simultaneous certificate event is C_l<r. This is still a statistical certificate, not a proof that every ordered collection in Erdős #930 has non-power product.


## Removing the artificial 3/2 lower exponent

The same CLT in fact holds for every 1<=a<b, including the full bank starting just above W. Couple total mark counts, rather than separately coupling each prime. Given the number N of active primes, their mark locations are exactly N iid uniform sites: positional randomness is independent of the vector of active-prime indicators. Now N is a sum of independent Bernoulli variables of means b_p, with mean W lambda_W and variance W lambda_W−sum b_p². At a=1 as well, sum b_p²=O(W/log W)=o(W), by dyadically summing the elementary prime counting bound pi(x)=O(x/log x). Thus both N and a Poisson(W lambda_W) count, centered by W lambda_W and rescaled by sqrt(W), converge to the same continuous Gaussian. Couple them by common uniform quantiles; their difference divided by sqrt(W) converges to zero in probability. Supply them both with the same iid sequence of uniform site addresses, stopping at their respective total counts. The site configurations differ at no more than |N−N'| sites. Lipschitz continuity of capacity now transfers the iid-site renewal CLT exactly as above, but at the original lower cutoff W. This coupling extends at once to any fixed vector of interval lengths, using the simultaneous renewal reward covariance.

The one-dimensional quantile step is important: the earlier prime-by-prime expected number of differences can be of order W/log W and does not control a sqrt(W) fluctuation at a=1. The sites themselves need no stronger independence claim, and this refinement is still for uniform CRT starts.


## Explicit joint Gaussian at several interval lengths

Fix lengths l_1,...,l_s and let L be their least common multiple. A single geometric gap splits as G=LQ+R with independent Q and R, Q geometric of ratio q^L and R truncated on {0,...,L−1} with probabilities (1−q)q^j/(1−q^L). Let c_i=c_(l_i)(q) and V_i(r)=floor(r/l_i)−c_i(r+1). The joint covariance of the normalized capacities is

    Sigma_ij = (1−q) [L²(1/l_i−c_i)(1/l_j−c_j) q^L/(1−q^L)²
                      + Cov_R(V_i(R),V_j(R))].

This follows by applying the same renewal CLT to arbitrary linear combinations of the rewards. It gives the simultaneous probability that each of several requested interval sizes is certified, via the corresponding multivariate Gaussian orthant. For lengths 1 and 2 and q=1/2, the separate variances are 1/4 and 17/108, and the covariance is 7/36. Thus these two capacity gates are strongly correlated, but neither is determined by the other.
