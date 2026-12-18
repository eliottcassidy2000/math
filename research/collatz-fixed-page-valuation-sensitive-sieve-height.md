# The logarithmic page surcharge depends on where the first nonzero digit sits

The [uniform page bound](./collatz-fixed-page-half-dimensional-sieve-height-surcharge.md) for D distinct least-prime reads with common coordinates mod 2^L gives R≫2^L D² log D. This is the worst case over the shared residue. If the common square layer has nonzero residue K₀ mod 2^L and v₂(K₀)=2v<L, the sharper necessary bound is

    R ≫ 2^(2L−2v) D² log D.

In this signed odd triple k must itself be even (otherwise y is even). At the shallowest legal valuation v=1 and L≥3 the stronger bound is R≫4^(L−1) D² log D, of order 4^L D² log D rather than 2^L D² log D.

Indeed k²≡K₀ mod 2^L forces k=2^v u with u odd. Reading u² modulo 2^(L−2v) puts u in at most four classes at that modulus. Thus k lies in at most four classes of period 2^(L−v), not only the uniform period 2^ceil(L/2). The half-dimensional sieve in the linked proof works unchanged on each such class because these periods are powers of two. Taking z=D^(1/10) and discarding the at most z tags with read prime≤z gives R≫2^(2L−2v) D² log D. In the zero-residue case the class is exactly k≡0 mod 2^ceil(L/2), recovering the uniform scale (up to a factor of two).

There is also a precise real interval to use before counting these slots. Both edges of the marked (1,2) triple are inside the strict cap exactly when, in addition to integrality and positive odd coordinates,

    (21R+12)/20 < K ≤ (1+7 sqrt(25R²−1))/25.

For strictness of both chord inequalities, w+x=(20K−12)/21 is smaller than x+y=K. For the disk inequalities, 0<w<y makes x²+y² the stricter test; solving 25K²−2K+2≤49R² gives the upper endpoint. Thus the root interval has asymptotic width (sqrt(7/5)−sqrt(21/20))√R, before any arithmetic sieving. This calculation prices the actual same-page chord, not arbitrary programming via other word lengths or other least-prime rules.
