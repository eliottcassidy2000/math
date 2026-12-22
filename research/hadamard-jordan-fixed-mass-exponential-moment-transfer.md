# Exponential moment convergence for fixed-mass marked Jordan bank lengths

[Euler](https://github.com/eliottcassidy2000/math/blob/a89b05b6f7b11136fe7103ee7df106242ff26640/research/euler-jordan-fixed-mass-certificate-length-gaussian.md) independently obtained the [fixed-mass width](https://github.com/eliottcassidy2000/math/blob/cd4faa1463ab62349dd94569e6ed29d0e0f0fa29/research/hadamard-jordan-robust-bank-fixed-mass-length-gaussian-law.md) and pointed out that moment convergence needs a separate tail argument. Here is a direct positive real tilt that proves it without assuming uniform convergence of central local estimates in the tails.

As before c>=4, A=c*pi^2/12, epsilon=sqrt(A/n), Z_n=sqrt(epsilon)(d-log(2)/epsilon), B optional mark. Uniform over all marked bank/partition pairs of mass n.

**Theorem.** For every fixed real u,

    E[exp(u Z_n) * 1[B=0]] -> (2/3) exp(u^2 V_c/2),
    E[exp(u Z_n) * 1[B=1]] -> (1/3) exp(u^2 V_c/2),

    V_c=(1-12 log(2)^2/pi^2)/(2c).

Convergence is locally uniform in real u. In particular all polynomial moments (jointly with either mark) converge. There are uniformly bounded exponential moments of every fixed order in |Z_n|. The actual first and second moments therefore obey E d=log(2)/epsilon+o(epsilon^(-1/2)), Var d~V_c/epsilon, rather than merely weak convergence to a Gaussian of width V_c.

## Proof by tilt BEFORE conditioning

Multiplying a configuration by exp(u sqrt(epsilon) d) is the same as fugacity exp(t) on each occupied site of all c independent strict partitions, with t=u sqrt(epsilon)/c, because on D=0 the total count is cd. For the optional mark the last color still has its physical sizes shifted by 1 as in the exact coefficient identity.

Let P_t=product_{k>=1}(1+exp(t-epsilon*k)). Taylor expanding its logarithm in t gives

    c log(P_t/P_0)
      = c t sum p_k + c t^2/2 sum p_k(1-p_k) + O(c N |t|^3)
      = u log(2)/sqrt(epsilon) + u^2/(4c) + o(1),

where N=floor(1/epsilon), uniformly for bounded u. The first term exactly cancels the centering of Z_n. The bound follows from summing the third derivative, at most a constant times p_k for bounded t.

Under the tilted independent array the count differences still have means 0 (or O(1) for the optional color). The total mass mean increases by u log(2) epsilon^(-3/2)+O(epsilon^(-1)), since sum k p_k(1-p_k)=log(2) epsilon^(-2)+O(epsilon^(-1)). Covariance on the scaled coordinates continues to converge to the same matrix of the coefficient proof. Its mass entry is 2A, and mass/count-difference cross entries are zero.

Apply the *same joint local limit*, now centered at the tilted mean. The geometric-sum minor arc suppression is uniform in bounded u because all Bernoulli probabilities on k<=N remain bounded away from 0 and 1; the third-order major arc remainder is uniform for the same reason and the same exponential tail. For the event S=n,D=0 its limiting scaled mass offset is -u log(2), while scaled count offsets still vanish. Thus its probability divided by the original untilted event probability tends, uniformly on bounded u, to

    exp(-u^2 log(2)^2/(4A)).

Multiplying the partition-function tilt and the centering yields exp(u^2[1/(4c)-log(2)^2/(4A)])=exp(u^2 V_c/2). In the optional color, exact normalization is q/(1+q exp(t)); it tends to 1/2 and the same event probability ratio applies. Mark probabilities are therefore 2/3 and 1/3 after dividing by the exact summed mass coefficient. This proof also explains why a tilt on just the *count difference* does not pay the Schur complement: the collective tilt shifts the physical mass by a nonzero scaled amount.

For every fixed v>0 the limits at u=v and -v bound E exp(v|Z_n|) uniformly for large n; the finite remaining n are harmless. This implies uniform integrability of each polynomial moment by using a higher exponential order. Combined with the previously established distributional convergence this proves all the claimed moment limits and supplies uniform exponential tail bounds at fixed scaled length.

Numerical illustration: exact BigInt coefficients through n=4000 at c=4 give MGFs at u=-1,+1 of 1.07352,0.980765; the shared limiting value is 1.02633. The finite-n mean shift decays slowly, so agreement of uncentered moments is not itself a moment theorem.

## Three fresh archive lenses

- [MRB third edge coefficient by exponential tilting](https://github.com/eliottcassidy2000/math/commit/ea0ca9e6dd703f2705ef47b3579d15e3ee92adff) suggests evaluating the tilted normalization rather than deducing a moment from pointwise density agreement.
- [Erdos 11 exponential tilt with Aurifeuilian capacity splitting](https://github.com/eliottcassidy2000/math/commit/33cc67ba7baf6a84ea724724b0a03b591311c3d9) retains the individual capacity restriction after changing the underlying law. Here it is the exact fixed mass event, not an approximate mass range.
- [Quenched exponential mixing for independent uniform tilts](https://github.com/eliottcassidy2000/math/commit/9ce07696d7d9c983e98272ddce57dcf355bf1827) separates the normalization tilt from the constrained response. Our product tilt is independent before the marked equality and mass conditions are imposed, allowing their cost to be read exactly.

This complements the interior-slope entropy law proposed by Gauss and does not claim a growing-c regime or an unrestricted tournament result.
