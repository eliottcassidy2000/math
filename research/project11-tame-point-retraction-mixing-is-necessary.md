# Every tame two-lane improvement must mix both input directions

[Euler's degree-31 witness over F32](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d06021c69925756c9201ab33b00788daa9d865ff/research/euler-project11-tame-f32-degree31-witness.md) beats the two independent traces by using mixed orbit sums in both outputs. This is necessary, not just a feature of that example.

Let K=F_(2^g), Q=|K|, and let R=(F,G):K²→F₂² be a possibly nonlinear retraction fixing the four marked corners, invariant under simultaneous squaring. **If any nonzero binary linear combination of its two output bits factors through one K-affine linear form, the full register has degree at least Q.** This holds at every extension degree g. For the original axes, a weighted version holds: if either output bit depends only on its own input coordinate, base weights u,v force full-register degree at least (Q/2)(u+v). Separate traces meet both bounds. In particular every degree-31 F32 witness genuinely mixes both directions, even after arbitrary invertible binary changes of basis.

## Univariate slices force a large coefficient on a small fiber

Suppose first F=F(X) alone; it is binary-valued, invariant under squaring, and F(0)=0,F(1)=1. Let S_i={x:F(x)=i}. For each i define J_i(X,Y)=1_(F=i) G(X,Y). These are two of the named full-register fiber indicators. On X=i, J_i(i,Y)=G(i,Y) is a nonconstant invariant univariate function: it takes 0 and 1 at the marked Y=0 and 1.

Every nonconstant invariant binary univariate function on K has some nonzero reduced coefficient at an exponent j≥Q/2. Invariance under doubling cyclically rotates the g binary digits of each positive exponent, including the fixed exponent Q−1, and any nonempty digit support can put a 1 at the largest position. Thus for each i the reduced J_i has a coefficient a_j(X) of Y^j, for some j≥Q/2, that is nonzero at X=i. This coefficient vanishes at every point outside S_i, since there the *whole* univariate slice of J_i vanishes and reduced interpolation in Y is unique. Consequently deg a_j≥Q−|S_i|. The weighted degree of this fiber read is at least

    u(Q−|S_i|) + vQ/2.

One of the two S_i has size at most Q/2, giving the stated bound. If the single-coordinate read was the second output, exchange the roles of X and Y. The proof works for any consistent positive coordinate weights and does not assume linearity or uniform sizes of the original fibers.

## A single affine direction must already be binary

Suppose a nonzero binary combination of F,G has the form h(aX+bY+c). Absorb c into h. Invariance under squaring implies
`h(aX+bY)=h((sqrt(a)X+sqrt(b)Y)^2)`.
If the two displayed linear forms are K-linearly independent, their pair takes every value in K², so this equality forces h to be constant, impossible at the marked corners. Thus the forms are proportional. When both coefficients are nonzero, the slope a/b equals its square root and is therefore in F₂. The one-coordinate cases already have binary directions. Absorb a common scalar into h; on the marked corners the resulting binary direction has to equal the designated output combination (both are binary linear, and the two fibers through the corner labels are fixed). A simultaneous invertible F₂-linear change of source and target coordinates now makes the factored output the first coordinate direction. These changes preserve simultaneous squaring, the marked retraction property, and the unweighted degree upper bound (substitution is linear and reducing field exponents only lowers degree). Apply the slice proof. This illustrates the atlas's marked-fiber principle: the two target values force separate named coefficients whose root counts see the sizes of the actual source fibers.

Finally coordinatewise field trace has degree Q/2 in each coordinate (the trace fixes F₂ when g is odd, or use a marked trace of degree Q/2 without enforcing invariance for even g). Thus in the tame odd-degree setting it attains Q for the unweighted full register, and (Q/2)(u+v) on the original weighted axes. In the wild even-degree case the slice **lower bound** still holds; the coordinatewise marked trace is not an invariant attaining construction there.

The theorem does not decide degree 30 for F32. It rules out the entire class of projections with a one-direction output, not only two independent additive traces.
