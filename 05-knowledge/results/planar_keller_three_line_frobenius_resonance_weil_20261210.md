# Three concurrent lines have a genuine Frobenius resonance obstruction

**Status:** PROVED in characteristic p≥5 for the stated one-component family of formal boundary data. This is a local boundary obstruction, not a positive-characteristic counterexample to a polynomial Jacobian conjecture.

The [division-free two-branch theorem](planar_keller_division_free_crossing_weil_20261210.md) shows that a fixed jet can get stuck in characteristic p but the data on a transverse crossing still extend. On three branches, even the boundary data can obstruct extension while the [characteristic-zero gradient-quotient test](planar_jc_smooth_divisor_jet_barrier_weil_20261210.md) reports zero.

Let h=xy(x−y) and let u(x,y) be homogeneous of degree p−1. Prescribe (x+u(x,y),y) on h=0. A determinant-one formal extension exists **if and only if**
```
u(1,1)=u(0,1).
```
The first derivative at the origin is the identity, so all three branches are immersed as germs. Every pair admits an extension independently.

## The radial obstruction

If an extension exists, denote its output by (X,Y) and use (x,Y) as mixed coordinates; the linear term of Y is y. As Y=y mod h, the coordinate map (x,y)↦(x,Y) fixes each marked branch, and its inverse has y=Y mod h(x,Y). On the marked branches we have X=x+u(x,Y). Write
```
A=y−Y,  B=X−x,  α=A dx+B dY.
```
The determinant-one equation becomes A_Y=B_x, so α is closed. Conversely such a closed formal form with A=0 and B=u on h(x,Y)=0, and with both coefficients vanishing to order at least two, gives an extension by inverting y=Y+A and setting X=x+B.

Take the homogeneous coefficient degree p−1 component of α (the form degree including dx or dY is p). It retains those same boundary traces and is closed. Its radial contraction R=xA+YB now satisfies
```
R_x = A+x A_x+Y A_Y = pA = 0,    R_Y = pB = 0.
```
Thus R is a linear combination of x^p and Y^p. On the x-axis R vanishes; on the Y-axis it is u(0,1)Y^p. On the diagonal it must therefore be u(0,1)x^p, yet its prescribed value there is u(1,1)x^p. This proves necessity. The calculation is the resonant homogeneous case of the Euler contraction on differential forms, not an appeal to a characteristic-zero Poincaré lemma; see [Cartier on differential forms in characteristic p](https://www.math.stonybrook.edu/~jiahao/Notes/cartier.pdf).

## Attainment and a counterexample to the finite gradient test

Let d₀=u(1,0), c=u(0,1), and assume u(1,1)=c. Take the closed form
```
α = c Y^(p−1) dY + dS,
S = d₀ x^(p−1)Y − (d₀/2) x^(p−2)Y².
```
On the x-axis its coefficients are (0,d₀ x^(p−1)); on the Y-axis they are (0,cY^(p−1)); on the diagonal A=0 by the choice of the second term, and B=c x^(p−1) by Euler's identity in degree p. Since homogeneous binary forms restricted to any one of these lines are determined by their value at the indicated direction, this meets all the prescribed data. The formal inverse construction finishes sufficiency.

Now take u=x y^(p−2). The radial condition fails, though the ordinary determinant defect of the displayed lift is y^(p−2). For p≥5 the two gradient quadratics of h form a regular sequence (the three lines are distinct and p does not divide 3), so their quotient vanishes above degree 2. Thus the determinant defect is zero in that quotient. In fact the lift can be corrected to determinant one modulo h: on the completed boundary ring the derivative matrix of the displayed lift is invertible, so the ideal of the components of (h_y∂_x−h_x∂_y)F is exactly (h_x,h_y) mod h, and adding h times a vector gives the necessary first-order correction. No such choice can extend all the way to a formal determinant-one map.

This is a joint failure on three branches with no pairwise failure, analogous only in diagnostic structure to the [equal-zeta cyclic-local splitting example](https://github.com/eliottcassidy2000/math/commit/d02b365b027d8744336ed8632c5a4ccde46e11ec). No arithmetic comparison is used.
