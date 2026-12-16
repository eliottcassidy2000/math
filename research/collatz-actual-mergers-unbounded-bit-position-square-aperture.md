# No fixed low-bit bank at the optimal square radius for signed Collatz mergers

**Proved on both rails.** There are genuine equal-time exact mergers with different broken-gap counts for which the least low-bit precision at the first exact square aperture R tends to infinity. In this explicit family the needed precision is (1/2)log_2 R+O(1), or (1/4)log_2 m+O(1) for the smaller order m. One bit still suffices if its position is selected for that pair. For every smaller precision the square aperture must increase by at least a constant times sqrt(R), even with arbitrarily many adaptive reads.

This combines the [distance-two exact mergers](https://github.com/eliottcassidy2000/math/blob/930029d283ec293d4457564a9743fbd18295c2da/research/collatz-distance-two-seeds-exact-endpoint-different-breaks.md), the [product-gap chart](https://github.com/eliottcassidy2000/math/blob/c626a369e121c56af686a3da011e423a52a1c80d/research/collatz-actual-mergers-sharp-square-crop-parity-gap.md) and the [chosen-bit criterion](https://github.com/eliottcassidy2000/math/blob/c7dce6136bd2d2147cbc00992df922b155b46035/research/collatz-literal-cell-precision-aperture-exact-tradeoff.md).

## Growing the carry precision without losing the exact merger

For s=±1 let J_s(x)=3x+s be the unhalved odd move. For even k≥0 put D=2^k and
`X=D x+s(D−1)/3`. This is an odd integer whenever x is odd, since for positive even k the quotient (D−1)/3 is odd; for k=0 it is x. The identity J_s(X)=D J_s(x) increases precisely the first odd-hop length by k and leaves every later endpoint unchanged. Apply this to both starts in the base families on the two rails. Their hop lists are now (1+k,3,3) and (2+k,4,1). The total shortcut time is 7+k on both, the terminal heights still agree, and, because k is even, the even-length counts are still 0 versus 2.

At exactly one shortcut, both heights are D times the old ones; hence under table order 4n+s the smaller order m is D(m_old−s)+s. Varying the base progression gives all sufficiently large m in one class m_0 mod L, where L=1536D and m_0=D(297−1)+1 on plus, D(1227+1)−1 on minus. Its rival is m+g with g=12D, so the first differing bit after a common wrap is at position k+2.

## Select a square in the progression with no middle-wrap product

Take R=2L², let ρ be the least residue of −m_0 modulo L, and set d=L²+L+ρ and m=R²−d. Then m≡m_0 mod L; it is above the smallest realizable order and therefore corresponds to a genuine base pair. We have g<L and
`L² < d−g+1 ≤ d < (L+1)²`.
At (R,R) the two exact residues are d and d−g; both wrap once. Below R all products are below m because d<R. No product in a crop R+K, K=floor(sqrt(R)/2), lies in [m,m+g−1]: factor sums ≤2R−1 give P≤R²−R+1/4<m; sum 2R makes the deficit a square, which the displayed interval excludes; sums ≥2R+1 give P≥R²+R−K(K−1)>R². The largest crop product is less than 2m and its addresses exist in both tables.

Thus on the entire crop a given product wraps either in neither table or in both. In the latter case the residues differ by g, divisible by 2^(k+2) but not by 2^(k+3). For k+2 or fewer low bits every possible transcript is identical; at R the single selected bit k+2 suffices. This proves the aperture and precision claims. All scales are explicit. The statement concerns crop observations of a named finite pair and does not force a return on an arbitrary orbit.
