# Every fixed-width off-axis collar eventually misses the Fermat hypotenuse ray

The [old Farey/Berggren leg fence](https://github.com/eliottcassidy2000/math/blob/6c569d480e32ede605b5a9c7299aa427931da771/05-knowledge/results/fermat_farey_edges_and_berggren_leg_fence_20261209.md) gives several explicit excluded offsets. The complete fixed-width statement holds: for every fixed J, all sufficiently large Fermat rungs have no alternative positive Gaussian parameter with larger coordinate M−j and 1≤j≤J, where M=2^(2^(n−1)). The cutoff is **per fixed width** and the argument gives no usable value for it. There is also an explicit and sharp dyadic test on fixed offsets, with density 7/24 of survivors to this local test.

## A marked offset belongs to one genus-one curve

The second coordinate y would have to satisfy y²=2Mj−j²+1. For j=1 this is 2M, not a square at n≥2 (its 2-adic valuation is odd). For fixed j≥2 and n≥3 put z=2^(2^(n−3)), so M=z⁴. The necessary equation is
```
y² = 2j z⁴ + 1 − j².
```
The quartic on the right has no repeated root: its only derivative root is zero, and the constant term there is nonzero. Consequently its smooth projective model has genus one. Siegel's integral-point theorem (see [Siegel’s theorem over Q](https://people.math.harvard.edu/~pspark/siegel.pdf)) gives only finitely many integer pairs (z,y). Distinct n yield distinct z, so only finitely many n can hit any one offset j; take the union over the finitely many j≤J. This strengthens a list of excluded lanes to every bounded-width collar, without identifying an effective cutoff. For the square-coefficient subfamily 2j=L² the older elementary factor fence is stronger: (L z²−y)(L z²+y)=j²−1 yields a finite factor list.

## Exact dyadic residue fence

For fixed j≥2 and all sufficiently large n, the right-hand side is a square in Q₂ iff 1−j² is one: once the growing term is divisible by 2^(v₂(1−j²)+3), it neither changes the valuation nor changes the odd unit mod eight. Thus the square gate is elementary:
* An even j survives exactly when j≡0 mod 4.
* For odd j take ε∈{±1} with j≡ε mod 4 and write j=ε+2^t u, t≥2, u odd. Then 1−j²=−2^(t+1)u(ε+2^(t−1)u). Require t odd. At t=3 require u≡3 mod 8 if ε=+1, and u≡5 if ε=−1. At t≥5 odd require u≡−ε mod 8.

The even cases have density 1/4. For each odd t≥3 the two ε cases give one class each modulo 2^(t+3), so their total density is Σ_(t≥3 odd)2^(−t−2)=1/24. The dyadically surviving fixed offsets therefore have density 7/24, and 17/24 are already removed by this one local test. The genus-one theorem removes eventual hits on *each* of the remaining fixed offsets as well. The tests are about y, not about an unjustified claim that all primes pass or fail a fixed modular filter.

In the [archived Fermat–Berggren fiber theorem](https://github.com/eliottcassidy2000/math/blob/6c569d480e32ede605b5a9c7299aa427931da771/05-knowledge/results/fermat_berggren_fibres_moore_20261208/README.md), an alternative primitive parameter exists exactly when the Fermat number is composite. The present result instead says that infinitely many composite rungs, if established, must have their alternative parameters escaping every fixed-width collar. It neither constructs those alternatives nor proves that there are only five Fermat primes.
