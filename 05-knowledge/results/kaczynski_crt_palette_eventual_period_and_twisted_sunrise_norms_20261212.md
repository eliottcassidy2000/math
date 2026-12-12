# Several small-prime palettes have eventual exact period; two norms extend to composite sunrise parameters

2026-12-12. Both results keep an integral residue label instead of replacing it by the average real density.

## Exact eventual palette law for any number of small primes

Continue [Hadamard's small-prime palette](hadamard_erdos1192_nonsplit_crt_small_prime_palette_20261212.md), [Euler's exact two-prime matrix formula](https://app.slack.com/archives/C0CR5PHT4LR/p1797048656770169), and [his full-block rigidity test](https://app.slack.com/archives/C0CR5PHT4LR/p1797048687103799). Fix k distinct constrained primes p_i, with the same nondegenerate-slice smooth-witness assumption. Write
```
 P=∏p_i,  Q=∏(p_i−1),  E=2^k.
```
Let µ(n) be the maximum possible number of common charts guaranteed to survive the constrained primes, for a palette of n lower-chart indices. Then
```
 floor(Qn/P)−E ≤ µ(n) ≤ floor(Qn/P).
```
For every residue r mod P there is an exactly computable integer u_r with
```
 µ(bP+r) = bQ+u_r     for every b≥ E+P(E+1).
```
In particular the optimum has genuine eventual period up to affine drift, even for palettes not assembled from full blocks. If ℓ further primes are each large enough for injective labels, the exact feasibility test at size n is µ(n)≥ℓ+1: the ℓ primes can otherwise veto the remaining charts separately, and can be made to kill at most one each for the upper construction. This counts lower-chart labels, not all height translations.

**Reduce to a product array without assuming the optimal arrangement is vertical.** Any arrangement at each constrained prime can be tested against a parallel family of veto lines, for example all slopes zero. This maps it to a nonnegative integer weight array w on ∏[p_i] with Σw=n, and its worst survival cannot exceed the minimum complement-box count for w. Conversely any array is realized by putting the local marks on one vertical line at each prime, and by CRT identifying the same integer chart index across primes. Every veto line then kills exactly the chosen height class (or fewer if its class is absent). Thus the array value equals the true optimum, without denying that [nonhierarchical full-block optimizers also exist](https://app.slack.com/archives/C0CR5PHT4LR/p1797048687103799).

**Bound the deficit without the full-block assumption.** The average survival is Qn/P. For a matching near-optimal construction use the first n consecutive integers as addresses and coordinate-reduce each modulo p_i. For every subset I of primes and fixed choices of residues on I, CRT makes the corresponding count either floor(n/∏_(i∈I)p_i) or ceil of the same number. Inclusion-exclusion over the veto classes bounds the absolute error from Qn/P by at most 2^k−1. This gives the claimed uniform band.

**The exact finite lattice calculation.** On product arrays put
```
 A = ⊗_i (J_(p_i)−I_(p_i)),       B = ⊗_i (J_(p_i)−(p_i−1)I_(p_i)).
```
Then Aw is the full vector of surviving chart counts, AB=Q I, and both matrices have constant row and column sums (Q for A, 1 for B). Fix n=bP+r and candidate minimum m=bQ+u in the above band. Write the nonnegative integer slack vector as g=Aw−m 1. Its mass is fixed:
```
 Σg = Qr−Pu.
```
The equivalent reconstruction is w = b 1 + (u 1+B g)/Q. Its integrality is exactly the congruence
```
                 B g ≡ −u 1 (mod Q).
```
For u between floor(Qr/P)−E and floor(Qr/P), the slack mass is at most P(E+1), independent of b. Each entry of A^(-1)=B/Q has absolute value at most 1. Thus for b≥E+P(E+1), reconstructed w is automatically nonnegative once the displayed congruence holds. It automatically has sum n and Aw≥m1. Choose the largest u in the finite band admitting a nonnegative g of the stated mass with that exact congruence; this defines u_r, and all larger b have exactly the same residual calculation. For smaller b one can still run this same finite calculation with the explicit additional constraint b 1+(u 1+Bg)/Q≥0. In this sense every intermediate size, not just the eventual range, has a bounded residual integer test. No assertion of efficient enumeration in k is made.

## The composite-parameter replacement for the Gaussian chart

Continue [Hadamard's Gaussian and Eisenstein norm pair](hadamard_sunrise_gaussian_eisenstein_collision_depth_20261212.md). We remove the assumption that one of the two reciprocal orientations has S=X. Fix an integer T>9 and a primitive positive lift u_i. Let S=Σu_i, L=lcm(u_i), V=ΣL/u_i, so SV=TL. There are pairwise coprime positive slots x_i,y_i and a divisor d|T with
```
 u_i=x_i Y/y_i,       X=∏x_i, Y=∏y_i, L=XY,
 S=dX,               V=(T/d)Y.
```
To prove this, at a prime dividing L some coordinate has valuation zero. The only patterns, up to ordering, are (0,0,e) and (0,e,e): an intermediate positive exponent followed by a strictly greater one would make both S and V units (each has exactly one unit summand), contradicting integer T=SV/L. Assign the unique high exponent to x_i in the first pattern, the unique missing exponent to y_i in the second. In the first pattern V is a unit and S carries the whole X-valuation plus any T-valuation; in the second the reciprocal holds. At primes outside L the entire valuation of S V is just that of T. This proves the factorization, including gcd(d,Y)=gcd(T/d,X)=1.

In particular the individual one-frame denominator law sharpens to an exact integer-T identity in the two orientations:
```
           D=dL,      D'=(T/d)L,      DD'=T L².
```
Indeed the two source denominators are S and V, and gcd(S,L)=X, gcd(V,L)=Y. Substitute in the lcm formula from [the joint-denominator height law](kaczynski_sunrise_joint_denominator_and_integer_torsion_20261212.md). The statements concern the two normalizations with source total one, not two unrelated choices of lift.

**Twisted norm at T−1.** In the quadratic ring generated by sqrt(−d),
```
       ∏_(i=1)^3 (y_i + sqrt(−d) x_i) = −Y(T−1).
```
The imaginary term vanishes because S=dX. The real term follows from V=(T/d)Y. Equivalently for r_i=x_i/y_i, Σr_i=d∏r_i and d Σ_(i<j)r_i r_j=T. Any odd q not dividing d with (−d/q)=−1 is absent from Y(T−1): if one factor vanishes mod q in the quadratic field, both coordinates vanish mod q, contradicting primitivity. Therefore at **every odd q|T−1** the divisor d must satisfy (−d/q)=+1.

**Twisted norm at T−9.** Let q>3 divide T−9 and satisfy (−d/q)=−1 (it is automatically prime to d). By the first norm it is prime to Y, so all r_i are integral at q. The scaled roots w_i=√d r_i have product equal to their sum A and second symmetric coefficient T. At T≡9 mod q the discriminant of their cubic is −4(A²−27)². The unscaled discriminant is this divided by d³, so its square class, if nonzero, would be −d. But it splits over F_q. Thus A²=27 and the cubic in scaled roots is a literal cube mod q. Consequently all the unscaled r_i coincide modulo q at a unit r with d r²=3. This forces (−3/q)=−1, hence q≡2 mod 3. Put m=min_(i<j) v_q(r_i−r_j). The identity
```
        T−9 = Σ_(i<j) (r_i−r_j)²/(r_i r_j)
```
holds since r_i are proportional to the original weights. After division by q^(2m), the leading form is a unit times 2(U²+UV+V²) where U,V are successive differences divided by q^m. At least one is a unit and the form is anisotropic since q≡2 mod 3. It follows that v_q(T−9)=2m exactly. No chosen square root √d needs to be in Q_q for this argument.

**Example where the second read is essential.** For T=39, the T−1 test at 19 leaves d=3 or 13, but each is inert at q=5, and v_5(T−9)=1 is odd. So this real positive oval has no rational lift, by the two norm reads in a common comparison. These are necessary tests for some single divisor d, not sufficient global tests and not a claim about the distribution of all surviving composites.
