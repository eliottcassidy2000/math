# A named third shift can reverse the Armstrong twin-wheel bias arbitrarily

The [two-digit Armstrong twin wheel](https://github.com/eliottcassidy2000/math/blob/a854786f44d1b4dcb392c377dc59e7c29656f4df/research/armstrong-twin-wheel-octal-sign-and-exact-product.md) always favors (n,n−2) on wheels containing 3, and that same ratio persists when a third shift is averaged over a full wheel. The fixed-shift situation is different even if the two triples are both locally admissible: their infinite candidate orientation ratio is unbounded above and has infimum zero as the common shift varies over positive multiples of 6.

Let D_p^±(h) be the local surviving fraction for the three shifts {0,±2,h} in the prime-oriented Armstrong chart n=a²+(at+1)². For h a positive multiple of 6, p=2 gives ratio one, p=3 gives 4/5, and at any p≥5 both surviving fractions are positive (at most three forbidden residues). Fix h≥6 and define R(h)=∏_p D_p^+(h)/D_p^−(h). The product is absolutely convergent as a ratio.

## Separate the two collision divisors

At p≥5 the forbidden base residue n=0 is shared, and n=−h is either shared as an added constraint or collides with a twin residue. As in the [carry count](https://github.com/eliottcassidy2000/math/blob/2cf44411449af958cff90f788c4e32eb4f07a43b/research/riemann-armstrong-carry-wheel-product-law.md), for z=±2 its count N_p(z) is p+O(1). For a noncollision prime p not dividing h−2 or h+2, whether or not h vanishes mod p, the two surviving counts differ by at most 2. They are each p²−O(p), uniformly over h: even the exceptional carry row at z=1 only adds p to a forbidden count. Thus their log ratio is O(p^−2), uniformly. At a plus collision p|h−2, the + chart omits its new constraint while the − chart pays a new one. The ratio is 1+1/p+O(p^−2); at a minus collision p|h+2 it is 1−1/p+O(p^−2). A prime p≥5 cannot be in both divisors. Thus with an absolute bounded error uniform in h,

    log R(h) = log(4/5) + Σ_(p≥5, p|h−2) 1/p − Σ_(p≥5, p|h+2) 1/p + O(1).

This locates the mechanism exactly in the squarefree support of two *neighbors of the third shift*, not in the octal bias of the original two-slot question.

## Force one collision side without paying the other

For any finite set P of primes at least 5, impose ℓ≡2 mod p for p∈P and ℓ≡1 mod 3. The CRT gives a reduced residue class modulo 3∏P, so Dirichlet's theorem gives arbitrarily large odd primes ℓ in the class. Put h=2ℓ−2. This is a positive multiple of 6, all p∈P divide h−2, and the only prime ≥5 that can divide h+2=2ℓ is ℓ itself. Since the reciprocal sum of primes diverges, R(h) is unbounded above. For the reverse construction impose ℓ≡−2 mod p for p∈P and ℓ≡2 mod 3 and set h=2ℓ+2. Now only ℓ can contribute on the plus side while all p∈P contribute on the minus side; R(h) can approach zero.

The prime ℓ here selects a shift by Dirichlet's theorem. It is *not* asserted that the marked three entries are prime simultaneously. This is a rigorous obstruction to extending the uniform signed wheel comparison to any common fixed third shift, even when the p=3 factors still favor the original minus sign.
