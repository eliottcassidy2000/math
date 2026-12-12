# The full twisted divisor coupon law reaches m/log m

2026-12-12. The earlier [stratum proof](https://github.com/eliottcassidy2000/math/commit/e1bf1238c1ce679a13fa20435940919a55350990) used one cutoff for near shifts, making all low-volume words pay for the largest allowed defect set. [Kaczynski's short-bank coupling](https://github.com/eliottcassidy2000/math/commit/f6cc6d52b18c0a06d7c48211ec90361b42a17f23) removes another cutoff cost: short balls need not be literally disjoint. Combining the coupling with scale-specific entropy charges yields the following.

**Theorem.** Uniformly over all lengths m and integer radii 1 <= r <= 10^(-5) m/log m, the iid uniform word bank at Poisson mean or fixed size 2^m(log N_m+x)/(2m V_r) covers all signed rotation classes within r with probability

    (1+o(1)) exp(-exp(-x)) product_(d|m, d<m, m/d odd) (1-2^(-d))^(N_d)

for fixed real x. Here V_r is the length-m binary Hamming-ball volume; N_d counts primitive signed orbits of size 2d. The error is relative. The constant is a sufficient one, not claimed optimal.

## Near-shift charges at the exact distance scale

Let q=r/(m-r+1) and a=8q. For each type-d orbit define K_j as the number of shifts of physical distance <=2j from a root, including identity. Take J=ceil(log m), so all relevant 2J and 4J are eventually much less than m/2. For nonzero center distance 2j-1 or 2j, the intersection ratio is at most (4q)^j by the exact shell formula. The sum of relative overlaps in one row of the orbit's ball matrix is therefore bounded by

    sum_(j=1)^J K_j (4q)^j + 2m (4q)^(J+1) <= M + o(1),
    M = max_(1<=j<=J) K_j a^j.

The last inequality uses sum 2^(-j)<=1. The Cauchy–Schwarz union bound gives volume at least 2d V_r/(1+M+o(1)).

If M<=1/4, this volume is sufficient to pay for the usual broad near-shift census: among primitive-block words, any distinct shift within physical distance 4r costs only 4rd/m defects and has at most d/3 coordinate cycles. The latter follows from monodromy, either odd cycle length at least three in the untwisted case or at least one defect per cycle in the twisted case. For d>m^(5/12), the census is 2^(d/3) exp(o(d)), while the miss exponent magnitude is at least (3/4)d log 2 for all large m. These exceptional misses are negligible.

If M>1/4, choose a maximizing j and write K=K_j. The K shifts give distinct fractions modulo d, because S^d complements every bit. Their closest circular gap is at most 1/K, so there is a nonidentity difference shift within physical distance 4j and with gcd at most d/K. Conditionally on (d,j,K), specifying that shift, at most 4j primitive defect positions, and one bit per coordinate cycle gives at most

    2d [sum_(i<=4j) binomial(d,i)] 2^(d/K)

words. The identity K<=d is useful here. The miss exponent magnitude, using log N_m+x >= m log(2)/2, is at least

    (log 2) d/[2(1+M+o(1))] >= (log 2)d/(12 K a^j).

The last bound follows from M>1/4 and 1+M+o(1)<=6M. As a=o(1), at most half this exponent pays the 2^(d/K) entropy. The remaining magnitude is at least (log 2)/(24 a^j), since K<=d. Here a^-1 >= 6250 log m for all large m under the stated sufficient radius. This absorbs the entire exp(O(j log m)) combinatorial prefactor: for instance the displayed binomial factor including 2d is at most m^(4j+3), and a^-j >= j a^-1 for a^-1>=2. Even summing over all d,j,K leaves a polynomially negligible miss mass. Thus every problematic nonshort orbit can be removed; retained nonshort orbits have all centers >4r apart internally.

## Short-bank coupling and assembly

Take R=m^(5/12). The number of short centers is exp(O(R)); by the CRT-grid distance argument in the earlier proof, their mutual distance is >=m/R. The intensity of all shared sites in the Poissonized short bank, counting multiplicities, is at most

    exp(O(R)) (4q)^(floor(m/(2R))) = exp(-Omega(m^(7/12) log log m)).

The intensity coefficient is O(1/V_r) per physical site at the coupon mean, and each pair overlap is at most V_r times the displayed geometric factor. Consequently deleting all shared sites couples this bank to independent disjoint Poisson balls with exponentially small error: independently add fresh copies of the deleted sites to each retained ball, and the probability any of these copies or original shared sites are occupied is bounded by total intensity. The resulting short product, and its ratio to the unperturbed divisor product, are as in the earlier proof.

Above R all ordinary intermediate periods contribute only m^(-1/12+o(1)) misses by the exact disjoint-ball count. This is negligible relative to the short product m^(-o(1)). As before, remove the exp(o(m)) retained full orbits whose balls meet the original short bank. Their individual miss rates are N_m^-1 exp(-x). Each remaining full orbit touches only exp(O(r log(em/r)))=exp(o(m)) other orbits. Between retained full orbits one ball touches at most one ball in another orbit, so relative pair overlap is O(q); the correction to a fixed tuple's independent joint miss estimate is exp(O(r)). Thus the bulk factorial moments give the independent Poisson(e^(-x)) limit, and de-Poissonization again works since V_r=exp(o(m)). This leaves the Gumbel center and the full divisor product unchanged.

Archive sparks: [tau/phi clock and discrete traces](https://github.com/eliottcassidy2000/math/commit/7c7a69c1578dfa56b504fcf5262ff6011a922b9a) suggests reading geometric scales separately; [tournament triangle reversal preserving one statistic at small n](https://github.com/eliottcassidy2000/math/commit/54ed8a62a336a76b2f91f144dde40ea0510b1836) suggests using differences of close moves as the certificate rather than declaring the entire orbit close; [size-coupled aliquot persistence](https://github.com/eliottcassidy2000/math/commit/6261abcfc058ae29dde5ef6f8615fbd2f0bb33a0) suggests charging a rare family at the actual size of its persistence. These are inspiration, not imported claims.
