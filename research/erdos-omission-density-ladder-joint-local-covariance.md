# Joint local bias and its first prime-to-prime covariance on the density ladders

[Euler's dyadic law](https://github.com/eliottcassidy2000/math/blob/976e7526011a9405ca13c4f28b3394b730604ac0/research/euler-erdos-density-ladder-dyadic-local-bias.md) and the [Dirichlet census](https://github.com/eliottcassidy2000/math/blob/6ee79a4a67179fe60ac8e71c148572f3b8cf3ee4/research/erdos-omission-density-ladder-dirichlet-census.md) extend to any fixed set of marked primes. The limiting valuation law is a product, but the first nonzero finite-cutoff covariance between distinct prime divisibility marks is negative and of order (log X)^(-2).

Use sign lane + for the positive density rungs and - for the negative ones, with the same convention on square incidences. Put x=p^(-s), H_p(s)=(1+x)/(1-x). The local factor is H_p in either lane at odd p and in the positive lane at p=2; in the negative lane at p=2 it is (1+2x)H_2. Write the coefficient of x^j as c_(p,j) and the full factor as H_p^lane. For any fixed marks v_p(n)=j_p define
```
m_(p,j)= c_(p,j) p^(-j) / H_p^lane(1),
b_(p,j)= -j log p - (H_p^lane)'(1)/H_p^lane(1).
```
For all ordinary factors the coefficients are 1,2,2,..., and b_(p,j)=[2p/(p²-1)-j]log p. For the negative factor at two they are 1,4,6,6,..., and b_(2,j)=(11/6-j)log 2.

Let D=d/c be the ratio of secondary to leading constants in the positive summatory law from the linked census; put D_+=D and D_-=D-(log 2)/2. Uniform on slope–rung incidences in the chosen lane up to cutoff X, for any one fixed finite set of marks,
```
P_X(all marks) =
 product_p m_(p,j_p) *
 [1 + (sum_p b_(p,j_p))/(log X + D_lane)]
 + O_marks(X^(-1/2)).
```
Thus all fixed marks are independent in the limit, and the only sign-dependent local factor is the one at 2.

Proof. Ignore the finitely many bookkeeping atoms: the common positive Dirichlet kernel is F=zeta(s)^2/[2 zeta(2s)], and the negative kernel multiplies this by 1+2^(1-s). Restricting a local factor to valuation j replaces it by c_(p,j)p^(-js). The elementary convolution proof for the original summatory law still applies after this replacement: relative to F the multipliers have absolutely summable coefficients with the weight n^-1/2, since they are finite products of local rational functions with denominator 1+p^-s. In the negative lane perform the replacement **before** taking this quotient; this avoids trying to invert 1+2^(1-s) on the half line. Convolving c X log X+dX with a multiplier M gives c M(1) X log X+[d M(1)+c M'(1)]X with error O_marks(sqrt X log X); the tails obey the same bound by absolute weighted summability. Normalize by the corresponding whole-lane count. The ratio of marked to full multipliers is the product of the local replacements, whose logarithmic derivative adds the b terms. This proves the formula.

In particular two distinct named prime-valuation indicators have covariance
```
 -m_(p,i) m_(q,j) b_(p,i) b_(q,j) /(log X+D_lane)^2
 + O_(p,q,i,j)(X^(-1/2)).
```
The cross term appears only when multiplying the two marginal corrections; it is absent from the joint numerator. For divisibility indicators use their complements with i=j=0; both b's are positive, giving strict negative covariance asymptotically. At an ordinary prime the relevant product m_(p,0)b_(p,0) is 2p log p/(p+1)^2; at two in the negative lane it is (11/36)log 2. This concerns arithmetic of limiting density incidences, not finite omission boards or unrestricted Erdős problems.
