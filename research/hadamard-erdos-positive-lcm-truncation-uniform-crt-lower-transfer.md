# Positive LCM truncation: uniform one-sided transfer of mixed powerful moments

Euclid and Erdős's physical square-anchor examples show why a full untruncated finite moment cannot in general be replaced by its normalized Haar factor. Instead of subtracting an exceptional set of unknown high rows, retain a positive family of divisor receipts with a physically short joint period. This is a uniform lower transfer, and an asymptotically exact transfer for the *marked truncated statistic*, not a full moment upper bound or pointwise #367.

Fix mixed orders r_i>=2, r*=max r_i, nonnegative offsets a_i of diameter <=X with at least one zero. Let W_i(x)=B_{r_i}(x)^(1-1/r_i). At prime p set w_i(v)=1 for v<r_i and p^((1-1/r_i)v) otherwise. Write J_p for the joint Haar moment, M_{p,i} for individual local means, and A=prod_p J_p/prod_i M_{p,i}, as in the [mixed-order integer anchor ledger](https://github.com/eliottcassidy2000/math/blob/0fc75bb94366e681bd3529588cc946b382638aaf/research/hadamard-mixed-powerful-finite-anchor-bank-five-seven-threshold.md).

Set K_p=max_{i!=j}v_p(a_i-a_j), Delta=prod_{i<j}|a_i-a_j|, and define the explicit overlap period
    D=prod_{p|Delta} p^max(K_p,r*).
For a cutoff z>=2 let P_z contain every prime <=z AND every prime dividing Delta, regardless of its size. Define U=1+log z+(log(2X))^(1-1/(2r*)).

**Theorem.** There is a nonnegative divisor-marked statistic F_{z,M}(x) <= prod_i W_i(x+a_i), obtained by retaining exactly the compatible tuples of divisors supported on P_z with joint lcm <=M, such that for 1<=M<=Y,
    |Y^-1 sum_{x=1}^Y F_{z,M}(x) / (prod_{p in P_z} J_p) - 1|
       <= M/Y + C exp[-c log(M/D)/U].
Constants depend only on the fixed orders and number of sites. If D<=Y^(1-epsilon), X is at most a fixed power of Y, and log z=o(log Y), choose M=Y^(1-epsilon/2): the marked mean is asymptotically the complete P_z-Haar moment, uniformly over all the offsets. All omitted terms are positive, so the same result is an unconditional lower bound for the full actual mean.

Moreover under the same D and physical-size conditions, choosing z=Y^kappa for a sufficiently small fixed positive kappa (depending on epsilon and the fixed orders) gives the uniform lower bound
    (1/Y)sum_{x<=Y} prod_i W_i(x+a_i) >= c_{epsilon,orders} A (log Y)^n.
It accommodates all colliding primes, including those above z. No claim of equality for the original full mean is made.

## Positive expansion and finite rounding

Let c_i(p^0)=1, c_i(p^a)=w_i(a)-w_i(a-1) for a>=1. All increments are nonnegative, including zero before activation. Multiplicatively extend c_i to divisors. Expand the product using all d_i made from primes in P_z and dividing x+a_i.

For any named tuple (d_i), the CRT is consistent exactly when gcd(d_i,d_j) divides a_i-a_j for every pair. If consistent, solutions are one residue class modulo L=lcm_i d_i. Define F_{z,M} by retaining only those terms with L<=M. Its Haar mean on the finite prime bank is
    H_M=sum_{compatible, L<=M} prod_i c_i(d_i)/L.
The actual class count differs from Y/L by at most one. Because coefficients are nonnegative and L<=M, absolute rounding error of the mean is at most (M/Y) H_M. This is a relative error in the *whole marked sum*; no summation over independent moduli or phase assumptions is needed.

The unrestricted Haar divisor expansion on the finite bank is J=prod J_p. Under its normalized positive weights, the exponent A_p=max_i v_p(d_i) has local law proportional to
    p^-A_p prod_i c_i(p^a_i)
on the compatible tuples, independently across p. Thus H_M/J=Pr(prod p^A_p<=M).

## Uniform tail for the overlap-adjusted lcm

Put B_p=max(K_p,r*) at primes dividing Delta and B_p=0 otherwise. Let s>0, <=1/(2r*) and s log z<=1. At an active prime, if A_p>B_p then the maximum exponent belongs to exactly one named coordinate i, and every other exponent is <=K_p. Reducing that maximum to B_p preserves compatibility since it remains >=K_p. At most n different max-coordinate branches map to the same reduced tuple. For u>=1, increasing that coordinate from B_p to B_p+u multiplies its coefficient by at most p^((1-1/r_i)u); this also holds at the first activation threshold B_p=r_i. The Haar denominator loses p^u. Comparing with the summed reduced tuples in J_p therefore gives
    E[p^(s(A_p-B_p)_+)] <= 1+n sum_{u>=1}(p^(su)-1)p^(-u/r*).
The sum is O(s log p p^(-1/(2r*))), since p^(su)-1 <= s u log p p^(su).

At an inactive prime, only one exponent can be positive. For that coordinate a>=r_i and the coefficient-density is at most p^(-a/r_i). Thus
    E[p^(s A_p)] <= 1+sum_i sum_{a>=r_i}(p^(sa)-1)p^(-a/r_i)
                 <= 1+C s log p / p,
using s log p<=1 and r_i fixed for the first term of the geometric series.

Summing inactive log corrections uses sum_{p<=z}log p/p=O(log z). For active primes, put L=log(2X); sum_{p|Delta}log p<=O(L). Splitting at L and using Chebyshev's theta bound on the small primes gives
    sum_{p|Delta} log p p^(-1/(2r*))=O(L^(1-1/(2r*))).
This holds even for active primes much larger than z; their local estimate did not require s log p<=1. Choose s=c/U small enough. Independence now gives
    E[(L_joint/D)^s] <= E[prod_{p in P_z}p^(s(A_p-B_p)_+)] <= C.
Markov yields the displayed omitted Haar fraction. Combine with exact finite rounding. All inputs are explicit functions of the same marked offsets.

## Consequence involving the normalized A

The displayed finite-bank normalized product differs from A by a factor 1+O(1/z) because every omitted prime is noncolliding, and its normalized factor is 1+O(p^-2). For the individual local factors, M_{p,i}=1+1/p+O(p^-1-1/r_i); Mertens then gives prod_{p<=z,i}M_{p,i} ~ C_orders(log z)^n. Added active primes p>z have M>=1. With z=Y^kappa and M=Y^(1-epsilon/2), the exponential error is at most C exp(-c epsilon/(3 kappa)) for large Y (under X polynomial in Y). Choose kappa so this is <1/2. Hence the actual mean is >= a fixed positive multiple of A(log Y)^n. In an AP with all common prime exponents >=r* and fixed primitive shape, D is the common multiplier times at most a fixed-shape constant. The criterion can thus yield transfer at Y>=X^(1+epsilon) for those highly concentrated configurations. In the reciprocal-face primitive examples D instead includes the multiple physically disjoint packet periods. A rare planted all-square row can still make the full mean vastly larger than the certified marked statistic. This theorem does not deny that spike.

## Three archive routes
* [Mondrian integer two-terminal divisor law](https://github.com/eliottcassidy2000/math/blob/710822ea9d79669770262c70f2118acc6bdfe8f0/research/mondrian-integer-port-divisor-law-and-primitive-rectangle.md) keeps the mandatory lcm coordinate denominators separate from discretionary divisor splits; here D is the mandatory overlap depth and only the discretionary extra increments are tail-charged.
* [Positive Gilbreath collar's pinned terminal semigroup](https://github.com/eliottcassidy2000/math/blob/710822ea9d79669770262c70f2118acc6bdfe8f0/research/gilbreath-positive-collar-pinned-terminal-semigroup.md) reconstructs from nonnegative increments. Here positivity permits throwing away long CRT periods without producing fictitious cancellations or an invalid upper comparison.
* [Radial band filter](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/radial-band-filter/README.md) separates scales while keeping a common marked frame. The relevant scale here is the *joint lcm* rather than a per-coordinate root cutoff, so the selected terms have actual joint integer witnesses.

[Replay](https://github.com/eliottcassidy2000/math/blob/2e0bb221c986101690e245e9d77307150e868fe4/research/code/hadamard_powerful_positive_lcm_cutoff.js): 72 finite fixtures, 9,711 compatible tuples, integer CRT anchors and direct physical row replays with numerical positive weights. The absolute rounding bound and the pointwise lower relation passed all tests. The tail and uniform lower transfer are proved above, not estimated numerically.
