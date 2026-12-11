# The optimal extractor's capacity domain has no algebraic Riemann map

Long's [optimal deterministic fair-coin extractor](https://hexagonmath.org/pdf/2612.01039v1#page=3) defines its slope C=1+b by logarithmic capacity of an explicit domain, and certifies 1.3773<C<1.3777. The [repository update](https://github.com/long-mathematics/deterministic-von-neumann-fair-extractor#1-unrestricted-affine-deadline) gives the improved additive allowance 7/2 at the same slope.

**Result.** At the critical slope C, the Riemann map from the disk to Long's reciprocal capacity domain Ω_b is not an algebraic function of its argument, even allowing arbitrary complex constants. So neither the inverse nor the exterior capacity map is algebraic. This is an obstruction to a solution by an algebraic map; it does not settle rationality, algebraicity or a scalar closed form for C, and does not rule out special-function expressions.

Write p=u+iv, q=1−p, x=|p| and S=|p|+|q|. The active boundary uses x S^b=1 on x≤|q|, then maps by s=pq, with two conjugate analytic branches meeting on the positive real axis. The proof splits on the arithmetic type of the unknown parameter, so it does not require deciding it.

## Irrational b: an active arc is not algebraic

If a nonzero real polynomial vanishes on a regular active s-arc, compose it with s=p(1−p) to get a nonzero polynomial F(u,v) vanishing on the lifted p-arc. It is nonzero because p↦p(1−p) has open image. Multiply F(u,v) by F(u,−v) to get a nonzero polynomial in (u,v²) with the same vanishing property. In the positive distance coordinates x=|p|, y=|1−p|, substitute

    u=(1+x²−y²)/2,    v²=x²−u².

The result is still nonzero: the map (x,y)↦(u,v²) has Jacobian 2xy, nonzero in the interior. Change from y to S=x+y. The resulting nonzero polynomial in x,S vanishes along S=x^(−1/b). The x coordinate varies on a regular arc: fixing x fixes y, which allows only two conjugate intersections of the two distance circles. But the exponents i−j/b of its substituted monomials are pairwise distinct for irrational b. Their real powers are linearly independent on any positive interval (take logarithms and a Vandermonde of derivatives). Contradiction.

An algebraic inverse Riemann map from the disk would force an algebraic regular boundary arc. In fact away from the finitely many exceptional branch points it continues algebraically through an open unit-circle arc, and its conjugate there equals the algebraic germ over the conjugated coefficients at 1/z. Its real and imaginary boundary coordinates are therefore both algebraic over C(z), so satisfy a nontrivial two-variable polynomial relation, which can be taken real. This contradicts the preceding paragraph.

## Rational b: the corner angle is irrational in units of π

At the join p=1/2+iv₀ with v₀>0, x=|q|, so S=2^(1/C) and 2v₀=sqrt(2^(2/C)−1). At that point the differential of log(xS^b), up to a positive factor, is du/2+C v₀ dv. The s-coordinate differential is ds=2v₀ dv−2iv₀ du. The upper and lower p branches are conjugate, so their two admissible half-plane tangents in the s-plane form the union

    Re(ds) < |Im(ds)|/A,    A=C sqrt(2^(2/C)−1).

Consequently the interior opening angle of Ω_b is

    α=2π−2 arctan(A) ≈ 1.3206202 π.

The approximate angle only uses the numerical slope, not the proof. If α/π is rational then ζ=exp(2i arctan A) is a root of unity, and c=(ζ+ζ^−1)/2=(1−A²)/(1+A²) lies in a totally real number field. Since C is rational in this case, 2^(2/C)=1+(1−c)/(C²(1+c)) would be totally real. Write 2/C=a/d in lowest terms. The certified slope bracket places 2/C strictly between 1.45 and 1.46 so d>2. The radical 2^(a/d) generates the same field as 2^(1/d) by Bézout, and X^d−2 is irreducible by Eisenstein. This field has nonreal embeddings for d>2. Contradiction.

Finally an algebraic map from the disk would have a convergent Puiseux expansion at the boundary preimage of the corner, with positive rational leading exponent. An analytic change to a half-plane coordinate and comparison of the leading term on both boundary rays shows the exponent is α/π; equivalently use [Lehman's analytic-corner expansion](https://msp.org/pjm/1957/7-3/pjm-v7-n3-p12-s.pdf). This contradicts the irrational angle. Inversion and taking a local inverse preserve algebraicity, giving the other map formulations.

## Small reproducibility check

```js
for(const C of [1.3773,1.37752463,1.3777]){
 const A=C*Math.sqrt(2**(2/C)-1);
 if(!(1.45<2/C&&2/C<1.46))throw Error("radical exponent window");
 console.log({C,A,angleOverPi:2-2*Math.atan(A)/Math.PI});
}
```
