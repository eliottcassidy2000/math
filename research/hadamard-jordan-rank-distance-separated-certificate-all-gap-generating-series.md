# Jordan-rank certificates separated from every nearby rival: exact count generating functions

Extends [Cauchy's zero-private-row minimum-mass theorem](https://github.com/eliottcassidy2000/math/blob/46e0e05fa686c77817e7dfcf2bccdbf82c49eef2/research/cauchy-jordan-zero-private-rows-sharp-local-certificate-mass.md) using [Kaczynski's elementary interval dictionary](https://github.com/eliottcassidy2000/math/blob/10232db917e341786ca4f7f8ced22e9fa00e67e3/research/a000568-jordan-rank-exact-local-interval-certificate.md). This is about valid rank partitions, not independent arbitrary registers.

For a partition lambda of n, let C(lambda) be the smallest scalar rank-query bank certifying it. Let H(lambda) be its Hamming distance from the nearest **different valid partition of the same mass**, reading ranks R_k=sum_i max(lambda_i-k,0), k>=1. For the empty and one-box partitions put H=infinity. By the elementary interval dictionary H is the minimum width of a permitted elementary spread/contract interval: a spread of two physical blocks x<=y gives [x,y]; contraction of x,y with y-x>=2 gives [x+1,y-1], with a virtual zero permitted for the contraction. Every rival support contains one such interval and each is attained by its own rival. C is the disjoint interval packing number.

## All higher Hamming separations

For h>=3, H>=h iff:
1. positive parts distinct;
2. smallest part is 1 or >=h+1;
3. positive successive parts differ by at least h+1.

Indeed duplicates yield width1, distinct consecutive sizes with gap1 yield spread width2, and a gap>=2 yields contraction width gap-1. A virtual zero gives contraction width lambda_min-1 if lambda_min>=2. These conditions are sufficient for every elementary interval, including nonconsecutive endpoints.

For h=2 the conditions instead are distinct positive parts, no size2, and no two positive sizes at distance2. Thus successive gaps are 1 or >=3, and two adjacent gaps cannot both be 1. For both h=2 and h>=3 there is the same exact certificate law:

    C(lambda) = number of positive parts - 1[smallest is 1].

For h>=3 pack every contraction between adjacent parts (including zero if allowed). For h=2, each gap>=3 gives its contraction and each gap1 its two-site spread; these intervals are pairwise disjoint because gap1 cannot occur twice consecutively, its adjacent contraction excludes the shared endpoint. The virtual-zero case gives the initial contraction exactly if the first part is not 1. For upper bounds in both cases assign the rightmost physical endpoint to each packed interval. Endpoints are distinct because widths>=2; if smallest is1 that block cannot be assigned: neither a contraction from zero nor a singleton spread is permitted. This proves equality.

Let q be a formal variable tracking mass, d the certificate size. Write (q;q)_d=product_{i=1}^d(1-q^i), (q;q)_0=1. For every h>=2, the partitions with first part1 are in exact bijection with those without it at the same certificate size d: remove size1, subtract 1 from every remaining part. The first remaining part was >=4 when h=2, or >=h+2 when h>=3, so the conditions are preserved in both directions. The added mass in the reverse operation is d+1.

For h>=3 put g=h+1. The parts without 1 are lambda_i=gi+mu_i, i=1..d, where mu_i is a nondecreasing nonnegative list. Therefore the full exact enumerator is

    sum_{lambda: H>=h, C=d} q^|lambda|
      = (1+q^(d+1)) q^(g*d*(d+1)/2) / (q;q)_d.

The minimum dimension is g*d(d+1)/2, uniquely the g-spaced staircase. This proves all rigid higher-distance thresholds, not only zero singleton rows.

## h=2 is the interacting hard-core case

For no first part1, start with lambda_1=3 and all gaps 3, with mass 3d(d+1)/2. Number the gaps from right to left, so gap i affects exactly i parts and i ranges from 1 to d-1. Gap i can be 1 (mass saving 2i) or >=3 (independent nonnegative increment with mass quantum i). The gaps chosen to equal 1 form an independent set S of the path of length d-1. Initial part can be incremented freely with quantum d. Thus

    sum_{lambda: H>=2, C=d} q^|lambda|
     = (1+q^(d+1)) q^(3d(d+1)/2) Q_(d-1)(q)/(q;q)_d

where for d>=1

    Q_j = sum_{S independent in [1,j]} product_{i in S}(q^(-2i)-q^(-i)),
    Q_0=Q_(-1)=1,
    Q_j=Q_(j-1)+(q^(-2j)-q^(-j))*Q_(j-2).

For d=0 take the expression 1+q. This Laurent numerator is an exact weighted independence polynomial, with cancellation only from putting the positive gap generating series over the common denominator. It supplies a finite rational recurrence for the entire enumerator.

The maximal saving independent set is uniquely {d-1,d-3,...}: group descending indices in pairs, each permits one or zero choices, and selecting the larger of every pair gives a legal independent set. Its weight is floor(d^2/4). The minimum mass is consequently 3d(d+1)/2-2floor(d^2/4)=d^2+ceil(3d/2), recovering Cauchy's theorem and unique staircase 3,4,7,8,... . The new result is the entire mass/count generating function, exact certificate count of EVERY admissible partition, and all h>=3 separations.

## Replay and scope

A direct interval enumeration on 129,542 h=2 partitions through n=80 (including empty) verified equality for every individual certificate count. Independently enumerating the isolated unit-gap choices and their unrestricted longer-gap coefficients verified 1,215 coefficients exactly. For h=3..10 a hybrid exhaustive (all partitions through n=27) and separated-condition enumeration through n=60 tested 14,177 admitted partitions and compared 2,135 exact coefficients. The fixed full-rank tape centered at a target with H>=h corrects floor((h-1)/2) lies from any valid rival, and detects h-1 lies; these are target-local statements, not unknown-partition adaptive minimax. The latter still has the genuine gap exhibited by Shannon.

## Three archive mechanisms

- [June Pascal diagonal sums and path-power hard-core gas](https://github.com/eliottcassidy2000/math/commit/47b795d68da06b51bd76e22879e3815a6e165fd8) gives the exact recurrence shape: here activity is a Laurent polynomial in the *physical gap index*, not one global fugacity.
- [October A2 arc-space Rogers–Ramanujan series](https://github.com/eliottcassidy2000/math/commit/bc1aa705c33e3ecccbd58699158bd24b97c88369) motivates separating a gap-restricted staircase from its residual unrestricted partitions. No product identity beyond the fixed-d formulas is claimed.
- [Supersingular divisor-shape F,U,S and six Rogers–Ramanujan families](https://github.com/eliottcassidy2000/math/commit/33f9f99615a8cd9fa5f6a0f4309f2335834a0fd6) separates discrete exponent shapes from prime values. Our sharp transition h=2 to h>=3 similarly comes from allowable adjacency shape, not a numeral coincidence.

This produces a marked one-axis dictionary with exact rank-distance and mass, but does not prove Chan–Pak, Gilbreath, or an unknown-partition query bound.
