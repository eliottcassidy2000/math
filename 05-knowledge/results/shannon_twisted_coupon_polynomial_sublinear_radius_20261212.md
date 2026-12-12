# All polynomially sublinear radii preserve the twisted divisor coupon law

2026-12-12. Extends the [positive square-root theorem](https://github.com/eliottcassidy2000/math/commit/59f631fb0fbb8c1340dd012c05651dca3d669a91) and [Euler's gcd packing](https://app.slack.com/archives/C0CR5PHT4LR/p1797057939704739). Instead of choosing a worst-case near-shift budget, condition on how many near shifts the orbit actually has. The same number divides the entropy of that stratum.

**Theorem.** For every fixed 0<epsilon<1, uniformly in integer 1≤r≤m^(1-epsilon), the iid uniform twisted-word coupon law at mean 2^m(log N_m+x)/(2m V_r) is

    (1+o(1)) exp(-exp(-x)) product_{d | m, d<m, m/d odd} (1-2^{-d})^{N_d}

for fixed real x; Poisson and fixed-size banks both work. N_d counts primitive twisted orbits of size 2d, and V_r is the physical binary Hamming ball volume. The error is relative, at every clock length. This does not identify an optimal radius or cover linear r.

## Orbit volume and multiplicity-aware entropy

Set q=r/(m-r+1). The exact ball formula in the square-root proof bounds overlap ratio at distance j by 2^j q^{ceil(j/2)}. In particular every nonzero distance pays at most 4q, and distances j>D pay O_D(q^k), where k=ceil((D+1)/2). Fix D large enough that k epsilon>1. Across all at most 2m shifts the latter cost is then o(1), uniformly.

For an orbit of type d, write K for its number of shifts at physical distance at most D, including identity. Its union of balls has volume at least

    2d V_r / (1 + 4q(K-1) + o(1)).

This is the Cauchy–Schwarz second-moment bound on covering multiplicity; all centers have identical row sums of pair intersections. The o(1) is uniform. The type-d word can be read in its primitive d-bit block, where physical defects repeat m/d times and S^d is complementation.

For K≥2, the K shifts are all distinct modulo d, since complements cannot both be D-close for m>2D. The smallest circular gap of their fractions modulo 1 is at most 1/K. The difference of the two shifts making this gap has physical distance at most 2D and gcd with d at most d/K. Indeed the gcd is no larger than the smallest positive integer representing the circular gap times d. Given such a difference, record at most 2D defect positions in the primitive block, then one bit per permutation cycle. Hence the number of type-d words in stratum K is at most

    2d [sum_(j≤2D) binom(d,j)] 2^(d/K).

This estimate says that a dense overlap cluster is also a low-entropy word family. It is not a uniform volume lower bound at the typical coupon scale.

At the designated time, miss probabilities in this stratum are at most exp(- (1-o(1))d log(2)/(1+4q(K-1)+o(1))). Since K≥2 and q=o(1), uniformly the exponent magnitude is at least (3/2)(d/K)log(2). For example K/(1+4q(K-1)+o(1)) is increasing in K and tends to 2 at K=2. Consequently after paying the entropy count there is still a negative exponent of size Omega(d/(1+qd)), i.e. Omega(min(d,m/r)). Take the short cutoff R=m^(epsilon/2); summed over all d>R and K≥2, these exceptional misses are exponentially small in a positive power of m. The polynomial factors depend only on epsilon.

## The rest of the rare bank and the bulk

For K=1 the entire union volume is (1-o(1))2d V_r. The type-d words with an actual near shift of distance at most 4r between distinct centers have primitive-block defect count at most 4rd/m. For g=gcd(d,s), an untwisted nonidentity shift has cycle length odd and ≥3, so g≤d/3. For twisted monodromy every cycle costs a defect, so g≤4rd/m≤d/3 for large m. Counting defect sets by the binary entropy bound gives at most 2^(d/3) exp(o(d)) words uniformly for d>R (include the at most 2d shift choices). Their residual K=1 miss mass is also exponentially small. All retained orbits of size d>R now have their 2d balls exactly disjoint and internal centers separated by >4r.

The short bank has separation at least m/max(d,d') as in the CRT-grid argument in the square-root note. Since d,d'≤R, this is greater than 2r. Thus its Poissonized factor is exact; replacing its hit parameters by 1-2^(-d) has relative error 1+o(1). The factor itself is m^(-o(1)) by the divisor harmonic sum bound.

The new shorter cutoff does not cost m^(1/3)/R in the intermediate range. The exact disjoint-ball calculation gives per-period expected misses O(m^(d/m)/d). For R≤d≤m/3, the log of this expression, (d/m)log m - log d, is convex, so its maximum is at one of the two endpoints. Thus the whole intermediate miss cost is O(tau(m) max(m^(R/m)/R,3m^(-2/3)))=m^(-c_epsilon+o(1)), negligible relative to the short factor.

Finally delete the exp(o(m)) full orbits whose balls touch the short bank. For the remaining full orbits, the degree of the overlap graph is exp(O(r log(em/r)))=exp(o(m)). In any pair each ball touches at most one ball in the other orbit, by the >4r internal separation. Hence pair overlap is O(q) of orbit volume, and a fixed t-tuple of overlapping orbits has joint miss probability ≤N_m^(-t)exp(O_t(r)). There are only N_m^(t-1)exp(o(m)) such tuples, so they do not affect factorial moments. The rest contribute Poisson(e^(-x)) bulk misses, independently of the short bank. The same de-Poissonization applies since log V_r=o(m), completing the proof.

Replay: 218,196 primitive-word / integer cutoff configurations tested the small-gap and gcd certificate through width 15 (including K as large as 15).

Archive sparks, not imported claims: [tournament scissors with a secondary invariant](https://github.com/eliottcassidy2000/math/commit/30c931d145aa0ecf08d9707aba388349da24f89a) suggests keeping K alongside volume; [parameterized Fibonacci/Pell carrier](https://github.com/eliottcassidy2000/math/commit/f707ac553479a3730547dab5032b3741f009bd88) suggests replacing a fixed budget by a family of strata; [aliquot versus Collatz memory](https://github.com/eliottcassidy2000/math/commit/7e25f081c16e77f2022b2ae02614332cacf25669) suggests counting defects on the primitive block instead of paying for repeated copies.

## Nearly linear extension: r <= m exp(-(log log m)^2)

This single range eventually contains all the polynomially sublinear radii above. Put L=log log m and R=exp(L^2/2). Choose k=ceil(3 log m/L^2), D=2k. The overlap tail beyond D is still o(1) after summation over 2m shifts, since the bound is geometric in j with factor 4q per two extra disagreements, and q<=2exp(-L^2). The defect-count prefactor for the K-strata now has log O(D log m)=O((log m)^2/L^2); the minimum available miss surplus Omega(min(R,m/r))=Omega(R) overwhelms that cost. The broad near-shift count remains 2^(d/3)exp(o(d)) since d>R>>log m and r/m=o(1). Short bank disjointness and the bulk/de-Poissonization proof are unchanged.

The only new estimate is the intermediate-divisor tail. Uniformly in m, for any fixed B>0,

    sum_(d|m, d>R) 1/d = O_B(exp(-BL)).

Indeed for any fixed A>0 use theta=A/L and multiply by R^(-theta)=exp(-AL/2). The positive divisor moment sum d^(-1+theta) is at most the Euler product over p|m of (1-p^(-1+theta))^(-1). For p<=(log m)^2, bound its logarithm by O_A(1+sum 1/p)=O_A(log L), since p^theta<=exp(2A). The primes p>(log m)^2 contribute o(1): there are O(log m) of them and each logarithm is O(exp(2A)/(log m)^2). Taking A>2B proves the tail estimate.

For completeness, the short product is at least exp(-C L) for an absolute constant C. Its negative log is bounded by O(1+sum_(d|m)1/d), and the same prime split with theta=0 bounds the reciprocal divisor sum by O(L). The small-prime bound used here is product_(p<=X)(1-1/p)^(-1)=O(log X); it follows by comparison to zeta(1+1/log X), the logarithmic discrepancy being O((1/log X)sum_(p<=X)(log p)/p)=O(1) by partial summation from Chebyshev's elementary bound sum_(p<=X)log p=O(X). Taking logarithms also gives the prime harmonic bound used in the moment estimate.

For intermediate periods R<d<=sqrt(m), m^(d/m)/d<=2/d, so choose B>C+1 to make the entire miss sum negligible even relative to the short product. For sqrt(m)<d<=m/3 the log-convex endpoint bound and tau(m)=m^o(1) still give a power saving in m. The omitted proper-divisor product also changes by o(1) in log. This establishes the same relative law and center throughout the displayed nearly linear range.
