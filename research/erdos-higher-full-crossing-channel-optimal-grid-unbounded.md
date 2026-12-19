# Crossing remainder menus force arbitrarily fine optimal grids

Hadamard's [laminar half-grid theorem](https://github.com/eliottcassidy2000/math/blob/59e542f8a1a3fb9b59014ca1ac8768ecee55ee8b/research/erdos-higher-full-laminar-overlaps-half-grid-ramification.md) gives a grid 1/(2L), L=lcm(p−1), for laminar odd-prime menus. There is **no bounded extra grid denominator** for crossing menus. For each m≥3 one can choose an odd squarefree threshold with m prime factors and the same crossing menu at any k≥3 sites so that the leading LP has a unique optimum, and every coordinate of 2L times that optimum has reduced denominator exactly m−1.

## A complement-of-identity menu

Let P={p₁,…,p_m}, r=∏p_i, and allow precisely the remainders p₁,…,p_m at every site. The s=p_j channel feeds all comparisons except degree p_j. Put a_j=1/(p_j−1), c_j=r+p_j and S=Σa_j. By the [homogeneous covering reduction](https://github.com/eliottcassidy2000/math/blob/8308f7c8823eae765266734b5d0c438c7856283e/research/erdos-higher-full-coupled-remainder-covering-triangle.md), the pair-pooled covering matrix is J−I and its optimal primal and dual candidates are
```
x_j = S/(m−1) − a_j,
η_j = (Σ_i c_i)/(m−1) − c_j.
```
Choose the primes in a short enough common relative interval so that all x_j are positive: it suffices that max a_j/min a_j<m/(m−1). Every η_j is positive independently of that closeness, since r>(m−1)p_j and hence Σ_i c_i>(m−1)c_j. The candidates are feasible with all inequalities tight, so they are optimal.

This is not merely a denominator of one symmetric optimum. In the original k-site LP, give each pair for comparison p_j the positive dual multiplier η_j/((k−1)(p_j−1)). This saturates each site-channel objective weight and attains the same value as the symmetric solution x/2 at every site. Consequently every pair constraint is tight at *every* optimum. For k≥3, a set of loads whose every pair sum is a_j must have each load equal to a_j/2. Inverting J−I at each site forces the unique optimum x/2. In particular asymmetry between sites cannot repair the grid.

## Make the denominator genuinely new at every size

Put L=lcm(p_j−1) and A_j=L/(p_j−1). The scaled coordinates are
```
2L z_(i,j) = (Σ A_i − (m−1)A_j)/(m−1).
```
For each prime ℓ dividing m−1, require v_ℓ(p₁−1)=2 and v_ℓ(p_j−1)=1 for j>1. These are compatible reduced residue classes, for example 1+ℓ² modulo ℓ³ for p₁ and 1+ℓ modulo ℓ² for the other primes. CRT combines them. The classical prime number theorem in fixed arithmetic progressions supplies any fixed number of distinct such primes in one sufficiently large interval [T,(1+δ)T] with δ>0 fixed and small enough for the positivity above. Then L has ℓ-adic valuation 2; A₁ is a unit modulo ℓ while all the other A_j vanish there. Thus gcd(ΣA_i,m−1)=1 and every scaled coordinate has reduced denominator exactly m−1.

A small four-prime example uses **11,13,17,19**, L=720, ΣA_i=217. The scaled coordinates at each site are (1,37,82,97)/3. The distinction is the extra denominator 3 on the *already normalized* 2L grid. This example needs no prime-distribution input.

This is the signed graph versus hypergraph distinction at the heart of the gluing: the [laminar signed-wall model](https://github.com/eliottcassidy2000/math/blob/59e542f8a1a3fb9b59014ca1ac8768ecee55ee8b/research/erdos-higher-full-laminar-overlaps-half-grid-ramification.md) has only factor-two walls, while the [covering triangle](https://github.com/eliottcassidy2000/math/blob/8308f7c8823eae765266734b5d0c438c7856283e/research/erdos-higher-full-coupled-remainder-covering-triangle.md) is the first J−I case. The [integral signed-cycle seam](https://github.com/eliottcassidy2000/math/blob/6f6bbfa2df5c84e50b3bd1ef48290dec2787bf9f/research/koizumi-cycle-both-seams-full-integral-smith-law.md) is a parallel reason to retain the actual matrix index rather than count ranks. The denominator assertion is for a finite leading LP, not a denominator for observed integer starts or a pointwise proof of #935.
