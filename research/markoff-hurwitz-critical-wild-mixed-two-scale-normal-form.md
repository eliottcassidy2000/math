# Critical wild mixed coefficient: a rank-one read and a hidden hyperbolic plane

This is complementary to [Shannon's tame Morse normal form](https://github.com/eliottcassidy2000/math/blob/fb0b6590a77026cd8d372ed11846f9f32c18fa9e/research/markoff-hurwitz-morse-singular-lifting-and-boundary.md) and sharpens the contracting mixed-term range of the [affine lift calculation](https://github.com/eliottcassidy2000/math/blob/42fef15e3abc7b67e22eaed60b6144820ecfc73f/research/markoff-hurwitz-affine-lift-split-mixed-term.md) for the paper [arXiv:2612.27711v1](https://arxiv.org/html/2612.27711v1).

Take E=3^m, m≥1, and b=−E in that prior triangular family. In the marked unit ball with transformed signs (X,Y,Z)=(−,+,−), the critical point is (−1,1,−1), with critical value δ=a−1+E. There is a compatible local chart in which the deep marked subball has the exact normal form
```
F = δ − 3^(m+4) W² + 3^(2m+2) U V,       W,U,V∈Z_3.
```
The other two subballs of the longitudinal coordinate are regular after dividing by 3^(m+2), with different output residues. In particular the singular quadratic read hides a split plane delayed by m−2 levels relative to the square when m≥2.

## Explicit separation at the shifted critical point

The unit change (X,Y,Z)=(x,x²y,x²y²z) gives xyz=XZ/Y. In the indicated ball put X=−exp(3t), Y=exp(3u), Z=−exp(3v). Let l=t−u+v and change l to w=l−E(t+v)/(1+E). These are bijective charts on the three unit-ball parameters, since 1+E is a unit. Write l₀=E(t+v)/(1+E), B=exp(3l₀), and observe
```
F = δ + T(t,v) + B [exp(−3Ew)−1 + E(exp(3w)−1)],
T(t,v)=−(exp(3Et)−1)−(exp(3Ev)−1)+(1+E)(exp(3E(t+v)/(1+E))−1).
```
Indeed differentiating in l gives the equation exp(3l)=exp(3E(t+v−l)), solved by l₀. The t,v linear terms of T cancel. Dividing T by 3^(2m+2) yields an integral analytic series with quadratic part
```
[−t²−v²+(t+v)²/(1+E)]/2
```
and all higher coefficients in 3Z_3. This quadratic part reduces to tv modulo 3, so the integral analytic Morse change gives T=3^(2m+2)UV on the whole parameter ball. Explicitly write the scaled series as x^T A(x)x with A analytic symmetric and A(x)≡A(0) mod 3, and use the square root of A(0)^(−1)A(x), which is self-adjoint in A(0). This gives an identity-mod-3, invertible analytic map. The constant quadratic form over Z_3 is hyperbolic by lifting the two distinct isotropic lines of tv, and rescaling by its unit cross coefficient.

The bracket divided by 3^(m+2) reduces to w²(1+w)/2 modulo 3. The cubic term survives this reduction (v_3(3! )=1), even though its formal derivative vanishes modulo 3. Since T/3^(m+2)≡0 modulo 3, w≡−1 gives normalized residue zero and w≡+1 gives residue one; their derivatives are both nonzero modulo 3. For each fixed t,v, each of these two parameter balls maps bijectively onto the corresponding next-digit output coset, by Hensel. 

On w∈3Z_3 substitute w=3W₀. The bracket is then 3^(m+4)W₀² times an analytic unit congruent to 1/2≡−1 modulo 3. Its product with B has that same residue. Taking a square root after division by −1 changes W₀ bijectively to W and gives the stated normal form, independently of the t,v substitution. The coordinate changes preserve normalized Haar measure on each indicated ball, being compositions of unit linear maps and isometries from identity-mod-3 power series (up to a unit scaling).

## Two concrete consequences

- If δ is divisible by 3^(m+2), there is a regular lifting branch in w≡−1 when −δ/3^(m+2)≡0 mod 3, a regular branch in w≡+1 when its residue is 1, and no branch at the next level when its residue is 2. These assertions concern the marked sign ball, not every residue ball in the polynomial.
- For m≥4, take δ=3^(m+5) in the deep subball w≡0. Its lift test reaches level m+5 if and only if W≡0 mod 3. Every such lift dies at level m+6: its square term and the plane term are then divisible by 3^(m+6), but δ is not. The separate regular branch w≡−1 still survives. Thus a full residue-ball count alone would miss the later failure of the marked deeper branch.

The deep model permits exact congruence counts by fixing W and counting products U V in the remaining modulus. For example, for a target c modulo 3^n the product probability is 3^(−n)(1+2n/3) if c=0 there, and (2/3)3^(−n)(v_3(c)+1) otherwise, by partitioning U according to its valuation. First enforce divisibility by the coefficient of UV (or by the working modulus if this coefficient is already zero), then use this formula at the reduced depth.

The archive's [Cayley principal-unit filtration](https://github.com/eliottcassidy2000/math/blob/c4e837847694e7ae4283a45ebdc718db623ccb7a/research/beal-cayley-zeta-blind-p-primary-jacobian-jets.md) separates the wild depth, the [marked pencil Smith slots](https://github.com/eliottcassidy2000/absolute-shtuka/blob/01c4202c3b7130c639d4042389980f87ee2d73ea/sources/project04-marked-pencil-exact-two-grade-smith-thickness.md) separate rank-one and delayed plane, and the [Pythagorean ternary seam](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md) suggests aligning the first visible branch before reading the return. The result is a local marked lift calculation.
