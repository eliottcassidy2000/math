# Full first-detection generating function for reciprocal principal-unit triples

The [all-prime Haar law](https://github.com/eliottcassidy2000/math/blob/d8feba6e6934bd83911af120d676cb1d9f62397f/research/principal-unit-reciprocal-triple-haar-detection-law.md) and [Euler's independent calculation](https://github.com/eliottcassidy2000/math/blob/cc1e15f1f4fd03791797b446c23fbda6f78d9183/research/principal-unit-triple-reciprocal-haar-law.md) give the total mass and first atom. The same two-anchor calculation gives the **entire law**, not just a first moment.

For a Haar principal-unit triple at prime p and depth a, let B be the first cap that distinguishes entrywise inversion, B=∞ if no cap does. Put E=B−(3a+1) on finite detections, and c=1−1/p. Then
```
E_Haar[z^E ; B finite]
= 2c p^(−a−1) · { (1−2/p) + 3c z/(p²−z) }² / (1−z³/p⁵).
```
This is a subprobability generating function. At z=1 it recovers the exact published detection mass. It gives a simple independent-sum representation for the conditional law: E=U₁+U₂+3V, where the U's are independent with unnormalized weights 1−2/p at zero and 3c p^(−2j) at j≥1, and V is geometric on nonnegative integers with ratio p^(−5); all three are independent. At p=2, E=2+G₁+G₂+3V with G₁,G₂ geometric with ratio 1/4. Thus the mean finite cap at 2 is 3a+3+71/93 and the chance of detecting at the earliest possible cap *given eventual detection* is 279/512.

## Calculation

Use b=v_p(x), h_y=v_p(y)+v_p(x−y), h_z likewise for the three named coordinates in the earlier two-anchor proof. The first excess E is h_y+h_z−b; the probability over the last coordinate of any detection is 2p^(−a−1−h_y−h_z+2b), provided v_p(yz)≥b. The mass of b itself is c p^−b.

For this generating function let R=z/p, G=z²/p³, u=z/p². The low and high masses, weighting one of y,z by R^h, are
```
L_b = c(1−G^b)/(1−G),
H_b = G^b Ξ,
Ξ = 1−2/p + 2c u/(1−u).
```
Here low means v_p(y)<b and then h=2v_p(y). In the high case h=2b plus the valuation of one of two distinct unit-centered branches, whose weighted mass is Ξ. Pulling out 2c p^(−a−1), the remaining outer factor for b is (p/z)^b. Thus the high/high and two high/low terms sum to
```
[Ξ² + 2c Ξ u/(1−u)]/(1−uG).
```
For low/low with valuation sum b+t, 0≤t≤b−2, the b−1−t available pairs give the additional c²u²/[(1−u)²(1−uG)] (put b=t+2+j). Complete the square, and substitute uG=z³/p⁵. The apparent negative powers at z=0 cancel in these sums; all final coefficients are nonnegative.

## The tail carries a three-phase signature

Write K(z) for the numerator analytic factor after removing 1/(1−z³/p⁵), and k_n for its coefficients. For residue r=0,1,2,
```
lim_(j→∞) p^(5j) Pr(E=3j+r, B finite)
       = Σ_(t≥0) p^(5t) k_(3t+r) ∈ (0,∞).
```
The series converges because K's other pole is at p². Thus the mass tail decays like p^(−5n/3) up to the three bounded positive phase amplitudes; it is not the geometric law of repeatedly testing one digit. This keeps the location of the first detection, not merely the eventual success probability.

The [sparse cactus determinant factorization](https://github.com/eliottcassidy2000/math/blob/89649354d6c0d6dc6a9b66bee2bcf7dbddf65869/research/gauss-absolute-lattice-cactus-cap-cycle-holonomy.md) is a different way to assemble local valuations; the [dyadic staircase sampling distribution](https://github.com/eliottcassidy2000/math/blob/478c61edcf8be2134a9d5f912b416d6246c127bb/research/gilbreath-exceptional-root-logarithmic-staircase-distribution.md) is a parallel case where retaining the sampling phase matters. This calculation treats one dense triple and does not make overlapping triples independent or supply global descent.
