# The closed-orbit correction for Paley normalization

[Euler's affine collision rule](https://github.com/eliottcassidy2000/math/blob/ff5c2cbf04d020bcd642930bef5a16e7c3b440e4/research/euler-elliptic-paley-collision-normalization.md) uses the sign of the residual square-root fibre at a rational shared root. Over extensions, a collision that is invisible at the base field may alternate between gaining and losing branches. The full correction is one signed Euler factor per closed collision orbit. Conversely even the full correction does not determine the orbit list.

Let F be a polynomial over a finite field k=F_q of odd characteristic. Write F=D²R with D monic, R nonconstant squarefree (retaining the leading coefficient of F). Let X:y²=F and Y:w²=R; take affine models, or for both take the corresponding double-cover chart at infinity. Over any k-extension the map (x,w)↦(x,D(x)w) is bijective away from D=0. At a root of D where R also vanishes the two models each have one point over it; this covers odd collision multiplicity. At a root where R does not vanish, the old model has one point and the normalization has 1+χ(R(x)). If using the double-cover chart rather than naive plane projective closure, infinity contributes the same fibre to both models: the degree parities and leading coefficients coincide and D is monic. Dividing by D after removing its pole is a unit change of the local square-root coordinate there.

For each closed point P of D with R(P)≠0, set d_P=[k(P):k] and ε_P=χ_{k(P)}(R(P)). Over F_(q^m) the contribution to #Y−#X is zero unless d_P|m, when it is d_P ε_P^(m/d_P). Indeed the orbit splits into d_P embeddings and the quadratic character under residue field extension is raised to the extension degree. Thus
```
Z(Y,T)/Z(X,T) = ∏_P (1−ε_P T^(d_P))^(−1).
```
This follows by putting the count difference in the logarithm defining zeta. For two squarefree cubics f,g take D=gcd(f,g), and at a root a use Euler's identity R(a)=f'(a)g'(a)/D'(a)². The corrected Paley point-count report in any odd extension uses the signed collision packet plus the registered product count, not just the base-field collision count. The zeta correction itself also holds in even-degree extensions where the antisymmetric Paley orientation is no longer available; one can use the raw square-root count there.

## Two exact examples over F_7

Take D=x²+1, f=Dx and g=D(x+2). The unique collision orbit has degree two and is inert: if α²=−1 then the norm of R(α)=α(α+2) is 1·5=5, nonsquare in F_7. There is no correction in odd extensions, and the correction in extension degree 2j is 2(−1)^j. Its factor is 1/(1+T²): at degree two the normalization has **two fewer** points than the raw model at the two collision locations.

For an actual collision of correction data, compare
```
D=x(x−1),  f=D(x−2), g=D(x−4);
D'=x²+1,   f'=D'x,   g'=D'(x+1).
```
In the first row, the residual values at 0,1 are 1 and 3, giving one split and one inert rational collision. In the second row, the unique degree-two collision splits: the norm of α(α+1) is 2, a square in F_7. Hence both correction factors are 1/(1−T²) since (1−T)(1+T)=1−T². In both cases the normalized projective curve is a smooth conic with points at infinity, so the raw projective zeta functions also agree. Nevertheless the named collision packets are different. Extension counts alone can therefore lose the branch assignment, even when they read the exact correction factor.

This extends the ordinary local tournament comparison; it gives no global BSD height comparison. The loss is related to but different from the [Cayley zeta-blind primary filtration](https://github.com/eliottcassidy2000/math/blob/c4e837847694e7ae4283a45ebdc718db623ccb7a/research/beal-cayley-zeta-blind-p-primary-jacobian-jets.md).
