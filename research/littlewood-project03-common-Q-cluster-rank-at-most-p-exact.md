# Common Q-clusters: no deep margin is needed through rank p

Extend [Artin–Hasse stable coefficient compiler](https://github.com/eliottcassidy2000/absolute-shtuka/blob/851d2143d8c49cc8c7e040c7fcc4f8cb58c8e91f/research/erdos-project03-artin-hasse-all-rank-stable-cluster-smith.md) and [our explicit four-column tiers](https://github.com/eliottcassidy2000/math/blob/a83e2a11f68234bc572dabbc38b1d5d86f85724e/research/littlewood-project03-deep-cluster-four-minor-top-digit-stabilization.md).

Let D=d-1>=1, L=floor(log_p D), Q=p^L. Write a=floor(D/Q), b=floor(p(D-aQ)/Q), and r<=min(p,d). Take any r distinct integer addresses congruent mod Q. Let W be their pairwise collision sum and z=max(0,r-1-a).

**Theorem (all primes, all depths).** Their minimum Pascal r-minor valuation is exactly

    W-L binom(r,2) + z(z+1)/2 + max(0,z-b).

There is NO additional common-cluster precision requirement. This covers all r<=p, even when the highest digit a is smaller than r-1. In particular at rank four and p>=5 the earlier deep margin can be removed entirely. When L=0, b=0 and r<=d the correction vanishes.

## Carry monotonicity of actual Artin–Hasse coefficients

After integral translation and scaling the nodes by Q, use Erdős's integral row transformation to

    F_i(U)=[t^i] exp(U H(t)), H(t)=sum_(k=0)^L p^(L-k) t^(p^k).

A contribution to coefficient of U^j has counts m_k>=0, sum m_k=j, sum m_k p^k=i<=D, coefficient

    prod_k p^((L-k)m_k)/m_k!.

Call its valuation V(m)=sum_k[(L-k)m_k-v_p(m_k!)].

1. Removing one summand in bucket k never increases V. Indeed its old-to-new change is L-k-v_p(m_k)>=0 since m_k<=D/p^k<p^(L+1-k).
2. Replacing p copies at k by one at k+1 strictly decreases V. The factorial difference v_p(m_k!/(m_k-p)!) is the valuation of the unique multiple of p in that block of p consecutive integers, at most L-k by the same bound. Hence the old-to-new V difference is at least (p-1)(L-k)+1-(L-k)>0. The factorial change at k+1 only increases this difference. A carry at k=L cannot occur because i<pQ.
3. Consequently the digit representation of i is the unique strictly least-valution contribution among all powers of U. Its degree is s_p(i), and dividing row F_i by this leading coefficient leaves mod p precisely U^s_p(i). There is no cancellation at its leading valuation.

## Correction digits

For j<p the summands have no carry (all m_k<=j<p) and each factorial is a unit. The minimum valuation among degree-j coefficients is therefore the minimum total deficit sum (L-k)m_k under the degree cutoff D. Write h_j for it.

For fixed total deficit v, distributing the j deficits as equally as possible minimizes their weighted size sum p^(-deficit), by discrete convexity. When L>=1, all j deficits=1 are feasible because j<p and D>=Q. Hence v<=j suffices and its smallest attainable normalized size is j-v+v/p. So

    h_j = max(0, ceil((j-D/Q)/(1-1/p))).

With 0<=j<=p-1 this is precisely 0 for j<=a and j-a+1[j-a>b] for j>a. Thus h_j is nondecreasing and the sum for j=0,...,r-1 is z(z+1)/2+max(0,z-b).

## Lower and attaining minor on any common Q-cluster

For every higher coefficient degree k>=j with j<p, delete summands until exactly j remain. The cutoff is retained and the valuation cannot increase by step 1. Therefore every coefficient of degree k has valuation >=h_j. In the Cauchy–Binet expansion of an arbitrary r-row evaluation determinant, ordered monomial indices k_0<...<k_(r-1) have k_j>=j, so the corresponding coefficient minor is divisible by p^sum h_j. Dividing each monomial alternant by the node Vandermonde leaves an integral polynomial, hence the claimed valuation is a lower bound on arbitrary **integral** scaled nodes, not only deep ones.

For attainment, choose for every j<r one row i whose digit representation attains h_j, including i=0 for j=0. Distinct j yield distinct rows. After row normalization by p^h_j, the polynomial rows reduce to distinct unit monomials U^j by step 3. Their determinant divided by the monic Vandermonde therefore reduces to a nonzero scalar mod p, also when individual node values collide mod p. So the precise product of row powers times the Vandermonde is the minimum valuation. No deeper collision requirement.

Verification: direct BigInt binomial matrices and independent modular Smith elimination checked 500 deterministic scattered common-Q clusters, 100 at each p=2,3,5,7,11, random 2<=r<=p and d>=r through 131. Address offsets not required to agree mod pQ. All agreed.

## Three archive mechanisms

- [Four-grade Artin–Hasse exceptional relative Smith profiles](https://github.com/eliottcassidy2000/math/blob/db92472a377e305de026032969cf6e3ffcf4fccb/research/ramanujan-project03-artin-hasse-four-grade-and-generic-smith.md): use the actual p-typical coordinate and integral minor, not a rank heuristic. Here the carry-free columns yield a different, explicit single-cluster comparison.
- [Witt digit-lower carry pools](https://github.com/eliottcassidy2000/math/blob/db92472a377e305de026032969cf6e3ffcf4fccb/research/witt_carry_pools_digit_lower_all_weight_thresholds_20261215.md): preserving each digit-weight threshold motivates the deletion monotonicity of count vectors, which now bounds every higher Taylor degree.
- [Second bordered resonance Vandermonde spacing](https://github.com/eliottcassidy2000/math/blob/db92472a377e305de026032969cf6e3ffcf4fccb/05-knowledge/results/nemenyi_second_bordered_resonance_exact_vandermonde_price_20261211.md): separate the true pair-collision valuation from a normalized polynomial quotient; the current normalized minor is a constant unit modulo p, eliminating any exceptional residue resonance in the stated range.

For r>p, coefficients of degree j>=p can have several carried representatives, which can compete after row elimination. Neither the above formula nor the absence of a deep margin is asserted there. Mixed clusters, mixed roots, and global descent remain separate.
