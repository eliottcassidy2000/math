# Arbitrary logarithmic curvature on the curved Habiro model: an explicit Azumaya algebra

December 10, 2026. The [curved model's Frobenius decomposition](https://github.com/eliottcassidy2000/math/commit/9f73038b878054bf89725aa225952658b8401615) and [nilpotent coefficient descent](https://github.com/eliottcassidy2000/math/commit/9ad76974e58d6fa433558bb6be41fad2d8ec5a32) give an exact algebraic curvature register with no nilpotence assumption. We identify its Azumaya class in the model, prove sharp index p² on the rational torus core, and give the Artin–Schreier splitting and the cohomology support. This is the explicit curved-support model and its rational subring; no map to the actual Habiro chart or absolute shtuka is asserted.

## The curvature algebra, two independent coordinates

Let R be the curved model over k=F_p, A=Fr(R), U=u^p, V=t^p. We need only
    R=⊕_(0≤i,j<p) A u^i t^j,
with u,t invertible, and the two commuting logarithmic derivations δ_i. Algebraically R=A[u,t]/(u^p−U,t^p−V) by that free basis. Form its formal logarithmic differential-operator algebra with commuting generators x,y, [x,r]=δ_u(r), [y,r]=δ_t(r). This is an iterated Ore extension, not the image acting on the trivial module. The commuting central elements P=x^p−x and Q=y^p−y are the marked p-curvatures.

Over Z=A[P,Q] the algebra is free with the p^4 basis u^i t^j x^a y^b (all four exponents in [0,p)). This follows from the Ore basis over R and the monic polynomial reduction in x and y. The two symbol presentations are
    x^p−x=P, u^p=U, u x u^(−1)=x−1;
    y^p−y=Q, t^p=V, t y t^(−1)=y−1,
with the two pairs commuting across. Thus the curvature algebra is the tensor of those two characteristic-p cyclic symbols. This is the Laurent-coordinate instance of the [crystalline Azumaya construction of Bezrukavnikov–Mirković–Rumynin](https://arxiv.org/abs/math/0205144); the direct basis argument works over the particular A in the curved model without treating it as a finite-type smooth ring.

Adjoin α,β with α^p−α=P and β^p−β=Q. The resulting Z′ is finite étale faithfully flat of rank p² over Z. The shifted operators x−α,y−β have the ordinary F_p eigenspace idempotents. Multiplication by u and t transports one marked idempotent to every other residue, with the wrap factors U,V units. In the free Z′-module with basis u^i t^j the shifted operators are diagonal with eigenvalues i,j; the units u,t act by shifts with these wrap factors. The diagonal projectors and the shifts give every matrix unit. Comparing ranks p^4 shows the full algebra is Mat_(p²)(Z′). In particular its center is Z by faithfully flat descent, and it is Azumaya of degree p².

Equivalently, for any central curvature fiber, after the same Artin–Schreier base change any compatible coefficient module is recovered from the simultaneous zero residue for x−α,y−β. The two deck translations act on this register by moving its marked residue, not by forcing the original horizontal kernel to be nonzero. The nilpotent description is the special formal neighborhood of P=Q=0. No completeness condition in a new topology has been used.

## Sharp generic index on the rational core

Now take the rational Laurent torus core A₀=k[U^(±1),V^(±1)] and let F=k(U,V,P,Q) be its generic central field. The degree-p² algebra is a **division algebra** at this generic point. In particular every field splitting it has degree divisible by p² when the extension is finite, and the displayed Artin–Schreier cover attains the degree. No assertion is made that the index remains p² after replacing A₀ by the entire curved coefficient ring A.

To prove the claim extend F to F′=k(P,Q)((U))((V)). The joint Artin–Schreier extension of k(P,Q) is E₀=k(α,β), with independent transcendentals α,β, P=α^p−α, Q=β^p−β. The p² translations show its degree is p². Set E=E₀((U))((V)). Over F′ the algebra is the skew sum ⊕_(0≤i,j<p) E u^i t^j, where u,t implement the respective independent translations on E and u^p=U, t^p=V. Equip E with the lexicographic valuation (order in V, order in U of the leading V coefficient). The two translations preserve it. Give the basis term u^i t^j the fractional value (j/p,i/p). Distinct basis terms have distinct fractional valuation classes, so every nonzero sum has a unique least term. In a product the two least terms multiply to a nonzero term of the sum of their values; every other pair gives a strictly higher value. Consequently there are no zero divisors. Finite dimension over F′ makes the algebra a division algebra there and therefore also over F. The index is its degree p². If one curvature coordinate is instead set to zero, that symbol splits, and the same one-variable argument shows generic index p for the remaining coordinate.

This prices the mixed register: at the rational generic point both curvature directions require a coefficient splitting of degree p², not just a rank-one comparison. A simultaneous change of ordinary coordinates cannot make this central algebra split over its original generic field.

## What ordinary log de Rham cohomology retains

For an integrable logarithmic connection M, its usual log de Rham complex is the cochain Koszul complex of the operators x,y. Multiplication by x and by y is individually null-homotopic there by contraction in the corresponding coordinate. Hence multiplication by P=x(x^(p−1)−1) and Q=y(y^(p−1)−1) is also null-homotopic, using the commutativity of the operators. All its cohomology is annihilated by both curvature coordinates, and localization where either is invertible is contractible. This does not erase the Azumaya class of the coefficient category on the other fibers. The module comparison, Brauer obstruction, and ordinary cohomological readout retain different information.
