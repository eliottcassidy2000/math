# Mixed faults favor uniform, not two-level, incidence in wide slab pools

[Hadamard's even-distance pair theorem](https://github.com/eliottcassidy2000/math/blob/c46e037a077f39c84ea20325181cf82510553981/research/hadamard-slab-pair-query-mixed-fault-remainder-law.md) uses the two degrees a and a+2. [The odd-distance wider-pool construction](https://github.com/eliottcassidy2000/math/blob/ff75fcd9ffe156d03629a52716df9a7311391556/research/hardy-slab-larger-membership-all-lie-leading-budget.md) uses a different two-level design. For fixed even pool bound k≥4 and required distance D=2a, a≥1, the sharp large-n coefficient instead comes from a **uniform** degree-(a+1) bank:
    q_min = ((a+1)/k)n + O_(a,k)(1).
For mixed faults use D=2e+s+1. In particular four-name reads cost n+O(1) at two wrong plus one erased reply (D=6), compared with the pair-only slope 15n/8. The coefficient is unchanged by unknown calibration at large size. All k-subsets and pairs are legal as nonlocal gauge reads on sufficiently large compatible odd slabs; this is not the local short/long pair bank.

## Lower bound by incidence prices

Two name columns are distance d_i+d_j−2w_ij, with d a degree and w a common-query count. There is at most one degree below a. First discard that exceptional name from the weight accounting if it exists. Degree-a names never share a query with each other or with any degree-(a+1) name. Price a degree-a incidence at (a+1)/(ka), a degree-(a+1) incidence at 1/k, and a higher-degree incidence at (a+1)/(k(a+2)). Each counted name contributes at least (a+1)/k. Without a degree-a name a query weighs at most one. With one, it weighs at most
    (a+1)/(ka)+(k−1)(a+1)/(k(a+2)) ≤ 1
because a(k−2)≥2. This proves the coefficient, even with physical copies and variable pool sizes.

For a≥2 the lower bound is exactly ceil((a+1)n/k) once n≥a+2. It remains only to account for the exceptional name v. If d_v≤a−2, every other degree is at least a+2 and the total degree alone suffices for n≥a+2. If d_v=a−1, every other degree obeys d_i≥a+1+2w_iv. Let c=Σ_i w_iv count total co-incidences of v, and let H be the total unused slots across all queries relative to size k. The queries through v give H≥(k−1)(a−1)−c. Consequently
    kq ≥ (a+1)n−2+2c+H ≥ (a+1)n−2+(k−1)(a−1) ≥ (a+1)n.
This also explains why letting some pools be smaller cannot buy a lower even-distance slope.

## Uniform affine block

Take Q prime >max(k,a+1) and k parts of Q names. Use one query for each (x,b)∈F_Q×{0,…,a}, consisting of the names (j,x+jb) for 0≤j<k. Every degree is a+1, and two names co-occur at most once because a pair in different parts determines a line. Ordinary distances are between 2a and 2a+2, and cross-block distances are 2a+2. Uncertainty of calibration gives complementary distances q−d, which also pass for q large. The bank meets the coefficient exactly on unpadded block multiples, for which the previous lower bound proves optimality if a≥2. A bounded remainder uses a complete pair bank on at least a+2 names. The O(1) remainder is enough for n≡2 mod 4 odd-slab compatibility even when k does not divide such n.

The structural change relative to the odd-distance case is real: at distance 2a a degree-a name can only share a query with the high shore, and putting k≥4 names in a query makes a uniform middle-degree design more efficient than the pair model's bipartite degree split. This is restricted to fixed bounded arity; allowing sizes to grow with n permits the quite different logarithmic read regimes.
