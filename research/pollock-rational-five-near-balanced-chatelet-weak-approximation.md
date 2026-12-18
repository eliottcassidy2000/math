# Every positive rational target has five arbitrarily balanced rational tetrahedral summands

Let F(x)=(x³−x)/6. For every positive rational N and every ε>0, there are rational x₁,…,x₅>1 with Σ F(x_i)=N and |x_i−x_*|<ε, where x_*>1 solves 5F(x_*)=N. Four indices occur in two reflected pairs about one rational center. Separately, for integer N>4 and any prescribed finite set S of primes there are positive rational indices of this paired type **integral at every prime of S**. The centers and rational points in these two statements need not coincide. This does not give an integral representation: finite-place approximation does not rule out denominators at primes outside S.

## Balanced rational representations

Fix rational m>1 close to x_*, with 4F(m)<N. Tetrahedral pairing makes the equation
```
u²+v² = (N−4F(m)−F(z))/m,
(x₁,x₂,x₃,x₄,x₅)=(m+u,m−u,m+v,m−v,z).
```
Choose m with v₂(m)=−k for arbitrarily large k: odd numerators over 2^k are dense in the real interval as k grows. The monic cubic z³−z+4(m³−m)−6N has constant 2-adic valuation 2−3k for large k. This is negative and not divisible by three. Any Q₂ root would have negative valuation and its cubic term would have three times that valuation; no root exists. The cubic is therefore irreducible over Q.

At every finite prime choose w of sufficiently large positive valuation and z=−6m/w². Multiplying the right side of the conic by w⁶ gives
```
(6m)² − w⁴ + ((N−4F(m))/m) w⁶.
```
This lies in the open square neighborhood of the nonzero square (6m)² in Q_p. Thus the affine surface has a smooth local point at each p. At the real place, take z just below the positive root of F(z)=N−4F(m). The right side is positive and arbitrarily small, giving arbitrarily small real u,v. When m is close enough to x_*, this real point lies in the requested ε-box, with all indices >1.

Apply the Hasse principle and weak approximation for an irreducible-cubic Châtelet surface (Colliot-Thélène–Sansuc–Swinnerton-Dyer, [original paper](https://geodesic.mathdoc.fr/item/JRAM_1987__374_152896/), [explicit irreducible-cubic statement in Theorem 3.5](https://www.ma.ic.ac.uk/~anskor/arith_geom_files/TCCnotes.pdf#page=20)). Approximation in the real open box yields the rational representation. The affine locus is open in a smooth compactification, so the nearby rational point can be used in these same coordinates. One may also impose any finite collection of neighborhoods around the constructed finite-place local points (these need not be integral).

## A rational representation with any prescribed finite integrality set

For integer N>4 take m=2. If z³−z−6(N−4) is reducible over Q, its rational root is integral, and any integer root is ≥2 because the target N−4 is positive. Taking u=v=0 already supplies actual integral indices. In the irreducible case, choose the finite-place models differently:
- At p=2 solve F(2a)=N−4 using (4a³−a)/3, a permutation modulo 2 with unit derivative; at p=3 solve F(3a)=N−4 using (9a³−a)/2, with the same property. Set u=v=0.
- At p≥5 choose z=1 or 2 such that N−4−F(z) is nonzero modulo p. Every nonzero residue of F_p is a sum of two squares (the score is a split multiplication or the norm from F_(p²)); a nonzero representation lifts by its nonzero derivative. This yields u,v,z integral over Z_p.

The real region with z>1 and |u|,|v|<1 is nonempty as before. Weak approximation on the irreducible Châtelet surface gives a rational point in it and integral near the local points at the finitely many specified primes. The resulting four indices 2±u,2±v in the irreducible-case construction all lie strictly between 1 and 3. If u or v is nonzero its pair cannot be integral. Thus this chart shows exactly how strong the rational and every-finite-place analogue can be without implying the desired global integer theorem.

For context the [Petersen paired chart](https://github.com/eliottcassidy2000/math/blob/7276ee092d9a83fc99f497d21a6d77f7f35dc5f3/research/pollock-petersen-two-rails-fixed-height-square-root-dyadic.md) gives quantitative *positive integral* local height bounds; neither that nor the rational theorem controls the remaining denominator problem.
