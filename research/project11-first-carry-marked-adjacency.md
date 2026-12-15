# A marked residual relation in the depth-two fresh sector

This answers the local question about residual coefficients in the first nonzero Witt sector. It extends the [head/carry source split](https://github.com/eliottcassidy2000/absolute-shtuka/blob/23736199b16d89807f538761b0ef74b3bcf82aa4/notes/project11-first-stage-frobenius-residue-blocks-and-carry-obstruction.md). It does not give a common chart for all fresh outputs.

Use the depth-two allowed relation input at level one and the relation rho=x+y−z. Its image is the first positive Witt coordinate. At odd p, negation is coordinatewise, so the image is
```
G = x1+y1−z1 + C_p(x0,y0) + C_p(x0+y0,−z0),
C_p(X,Y)=(X^p+Y^p−(X+Y)^p)/p.
```
The level-one input has weight one in the first fresh stage, as in the pinned [Integration/Vanishing.lean definition](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/efefbbd2a8412928ebe6e649964f1e05a4f5bcb9/Integration/Vanishing.lean#L147-L163). For equal weights 1/4 and cutoff 1/4 it fits the second cut as well. With a single factor and constant membership multiplier on this generator, this is a named direction in the fresh space. On the head locus z0=x0+y0 the last carry is zero identically. No choice of factor membership witnesses is needed to define these coefficients.

## A common formula with an exact one-digit distinction

Write c_i=[X^iY^(p−i)]C_p, 1<=i<p. Then over the integers
```
c_1=−1,
(i+1)c_(i+1)−(p−i)c_i=0  (1<=i<p−1).
```
This is just the recurrence for the marked adjacent binomial coefficients. It recovers the signed carry from one anchor at every p-adic precision: each pivot i+1 is a unit mod p. The submatrix on columns 2 through p−1 is triangular with unit determinant at p. The recurrence is one uniform polynomial rule in the labels i,p, though the number of rows varies with p. The rational local solution has integral coefficients because they are the binomial quotients above, not because of an unmarked saturation step.

If one freezes the residue-only operator by dropping the p term, the output defect is exactly
```
i*c_i+(i+1)*c_(i+1) = p*c_i.
```
Each c_i is a p-adic unit, so the residual has valuation exactly one on each edge, not just at a generic edge. It is zero mod p and **never** zero mod p². This mod-p² lift comparison is not a precision the Lean scalar test itself supplies. It distinguishes two candidate integral comparison laws before using the coefficient vector for another operation.

## The carry survives evaluation even when the relation is exact

Let the integer inputs be (a,1,a+1) with 0<=a<=p−2. Their actual integer relation is zero and their heads satisfy z0=x0+y0. The residue of the raw higher-digit term is the negative of C_p(a,1), not independently zero. Indeed the whole genuine Witt relation is zero, and the remainder must cancel it. More explicitly the first positive digit of the integer m in this range is (m−m^p)/p mod p by the first ghost equation.

There is always such an a with nonzero carry:
```
sum_(a=0)^(p−1) C_p(a,1) = 1−p^(p−1) = 1 mod p.
```
Telescoping proves the equality. Both endpoint terms a=0,p−1 vanish mod p (the latter by reducing its argument to −1), so at least one allowed integer triple has a nonzero carry. For p=3, the triple (1,1,2) gives carry 1 and the linear higher-digit contribution −1 in F_3. Thus the lowered evaluator really does need the carry to get the zero even on this exact relation, though the full relation by itself is not a nonvanishing witness and does not decide selection.

The [marked comparison interface](https://github.com/eliottcassidy2000/math/blob/eb9ca021ad9513ba0656a7d2d48d5c306124843c/research/ramanujan_project11_mixed_precision_fresh_membership_equalizer.md) retains the same polynomial across cuts. Here the recoverable datum is one anchor and its adjacent transport, not all separate membership coordinates. The carry is a uniform operator of increasing arity; it does not make its separation rank bounded.
