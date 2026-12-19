# Exact short-range correlations in the Rule 180 long-chain control

This refines [Heraclitus's marked Poisson location law](https://github.com/eliottcassidy2000/math/blob/ad3e0f518672246b4bb644bd853aede4bb0ccdad/research/heraclitus-rule180-marked-poisson-locations.md) for uniform labeled finite rings. Use the same convention that exceptional sectors have no markers. This is a Pascal-chain control for the parity/height distinction, not a Rule 30 or prime-gap claim.

Let X count anchored starts of chains of length at least B on the n-site ring. Put L=2B+1, a=2^(-B)/3 and r=-1/2. The clockwise gap kernel K(d) is zero for d<L, and otherwise

    K(d)=a(1+r^(d-L)/2).

Proof: the block series are A=2z^3/((1-z)(1-2z^2)) and H=2^B z^(2B+1)/((1-z)(1-2z^2)) for the marked tail. Thus H/(1-A)=2^B z^L/((1-2z)(1+z)); extract the coefficient and divide by 2^d. This displays the alternating correction as well as the hard exclusion, neither visible in the Poisson limit.

Two starts at distance d have joint probability K(d)K(n-d), and the single-start probability is K(n). In particular, for even n and both gaps admissible, the covariance is strictly positive if d-L is even, strictly negative if d-L is odd. To see this, put x=2^(-(d-L)), y=2^(-(n-d-L)), and h=2^-L. Then the joint probability divided by a^2 is 1+(-1)^(d-L)(x+y)/2+xy/4, while the squared marginal divided by a^2 is (1-hxy/2)^2. For the odd case use (x+y)/2>=xy and h<=1/8; even case is immediate. Inadmissible gaps have zero joint probability. The even/odd distinction in joint visibility is exact, not a claim of asymptotic clustering.

The exact second factorial moment is zero for n<2L; otherwise, with N=n-2L,

    E[X(X-1)]=n a^2 ((N+1)(1+r^N/4)+(1-r^(N+1))/(1-r)).

Sum over d=L,...,n-L and expand the two kernel factors. E[X]=nK(n), so this also gives variance. At n=2L the sum has one term only; no continuum approximation is needed. At the moving threshold B=log2 n+O(1), the leading deficit from the Poisson factorial moment (na)^2 is n a^2 (2L-5/3), up to exponentially small errors in n. A comparison for Gilbreath is to retain both a first-contact spacing and the residual parity inside the available window; a total count of contacts cannot recover their signed correlations. No prime-gap distribution follows.
