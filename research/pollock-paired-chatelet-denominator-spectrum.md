# Inert denominator exponents on the Pollock paired conic

The [Châtelet weak-approximation construction](https://github.com/eliottcassidy2000/math/blob/6899251dab9dda73afab0ae096ab87b0096ba6e4/research/pollock-rational-five-near-balanced-chatelet-weak-approximation.md) supplies rational tetrahedral indices but leaves their denominator primes outside the chosen finite set uncontrolled. The paired equation nevertheless forces a sharp exponent relation at every unmarked inert prime.

Fix positive integral m and integer N. Put F(x)=(x³−x)/6 and take a rational representation with indices m±u,m±v,z. It solves
```
m(u²+v²) = N − 4F(m) − F(z).
```
Let p≡3 mod 4 be prime with p not dividing 6m. Write e_p(x)=max(0,−v_p(x)), with e_p(0)=0. Then
```
e_p(z)=2h,       max(e_p(u),e_p(v))=3h       for some h≥0.
```
In particular, the singleton's inert part away from 6m is a square, and the companions' joint inert part there is a cube, supported on exactly the same primes. This is an equality prime by prime, not a density statement. For integral m, the denominator exponents of each pair m±u, m±v are those of u,v respectively.

Indeed anisotropy mod p gives v_p(u²+v²)=2 min(v_p(u),v_p(v)) whenever the pair is not zero: factor out the lower valuation and the remaining sum of squares is a unit. The right side is integral if z is. Otherwise its cubic term has uniquely minimal valuation −3e_p(z), since 6 is a unit and the other terms have larger valuations. Comparing yields the equality. The all-zero pair obeys the formula as well, since a nonintegral z cannot have integral F(z) at such p.

Every positive h occurs on the **local** conic at each such p: take z=−6m/p^(2h). Multiplying the right-hand side after division by m by p^(6h) gives (6m)²−p^(4h)+((N−4F(m))/m)p^(6h), a unit congruent to the nonzero square (6m)² mod p. Hensel gives a square root, so v=0 and some u with exponent 3h work. The exponent statement cannot be strengthened to a denial of all inert denominator primes by this local argument.

For contrast, at any split prime p≡1 mod 4 with p∤6m, even *integral* z can coexist with arbitrarily deep denominators in both companions. In a split local frame choose u+i v=p^(−r) and u−i v=p^r D, where D=(N−4F(m)−F(z))/m∈Z_p. The product is D, but u,v both have valuation −r. Thus the pairwise quadratic score forgets a genuine cancellation direction at split primes. This illustrates why the valuation of the score is a sufficient integrality check on the inert rail but not the split one. None of these claims controls the existence of a global point with no denominators at all.
