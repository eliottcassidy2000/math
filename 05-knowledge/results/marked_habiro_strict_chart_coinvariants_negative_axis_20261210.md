# Strict marked chart symmetries leave an exact negative-axis register

2026-12-10. Combine [Euler's strict Frobenius-coordinate rigidity](https://app.slack.com/archives/C0CR5PHT4LR/p1796911340511789) with the [integral orbit-sum calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796911299382639). This contrasts with the [unmarked nonlinear shears](https://app.slack.com/archives/C0CR5PHT4LR/p1796910799483269), which erase every nonconstant Artin–Schreier class. On the explicit curved model, strictly preserving the integral marking leaves a small but infinite register.

Let R be the mixed curved lift, Φ its coefficient-preserving Frobenius dilation. Consider the additive quotient \(R/(\Phi-1)R\), and take its coinvariants under all continuous \(\mathbb Z_p\)-algebra automorphisms that strictly commute with Φ. The answer is
\[
       \mathbb Z_p\ \oplus\
           c_0\!\left(\{b<0:\ p\nmid b,\ (p-1)\mid b\};\mathbb Z_p\right).
\]
Here \(c_0\) means that each precision sees finitely many nonzero entries. In the corresponding mod-p Artin–Schreier quotient, with chart group restricted to reductions of these strict integral automorphisms, the answer is the same indices with finite support over \(\mathbb F_p\). These are algebraic coinvariants, with no closure of the subgroup of differences.

## Normal form and the strict group

In the integral quotient, keep the constant and one coefficient on each primitive lex-negative exponent. The family of these primitive coefficients satisfies the curved support condition at each precision. The coefficient is the sum along its forward p-ray, which converges for negative rays because the ray eventually escapes every fixed cut. Positive rays are eliminated by prefix sums, and negative zero-sum rays by tails. For the latter uniform support test, enlarge the positive-side slope parameter c in the test cut: outside it one has \(a+c f(b)<0\) for the original c, away from finitely many lattice sites, so its forward dilates stay outside the original cut by concavity. Thus a tail outside the test cut has to use one of the finitely many original support exceptions, with finitely many ancestors for each. For positive rays each original cut is forward-stable and each such ray eventually enters it. This is the same coefficient control as in Euler's integral quotient calculation. In characteristic p the same argument is carried out at a single precision.

The strict integral group is \(u\mapsto \alpha u t^B,\ t\mapsto\beta t\) with \(B\in\mathbb Z\) and Teichmüller \(\alpha,\beta\). It transforms a primitive exponent \((a,b)\) to \((a,b+Ba)\), still primitive, with coefficient factor \(\alpha^a\beta^b\). Thus the constant, the negative axis \(a=0,b<0\), and the negative rows \(a<0\) are separate invariant submodules in the normal form. (Multiplication by the coefficient factor is compatible with orbit sums since Teichmüller factors are fixed by pth power.)

## A single strict shear removes all negative rows off the axis

Take \(T:u\mapsto ut^{-1},\ t\mapsto t\). On each row a<0 it translates b by the positive integer −a. For an admissible primitive family f on those rows put
\[
                  g=-\sum_{j\ge0}T^j f
\]
as a coefficient family, not as an asserted convergent sum in an unrelated ring topology. At each target coordinate and fixed precision the row has a lower support bound, so only finitely many j contribute. The family g is admissible: for any fixed cut and precision, moving upward in b never exits the cut, so an output outside it must come from a source support point outside it. There are finitely many such source points, and each eventually enters the cut under this shift, since its fixed a<0 is outweighed by the unbounded f(b). This leaves finitely many exception outputs. Primitivity is preserved throughout by the unimodular shear. Consequently \((T-1)g=f\). This uses just one allowable strict chart difference to eliminate the entire off-axis family.

## The remaining axis

On a=0, b<0, primitivity is \(p\nmid b\); every fixed cut excludes the whole sufficiently negative axis, so the admissible families are precisely c_0 (finite support mod p). All shears and all u-scalings fix this axis. A generator β of the Teichmüller group acts entrywise as \(\beta^b\); subtracting the identity acts by a p-adic unit if \((p-1)\nmid b\), and by zero otherwise. On the discarded part divide entrywise by those units, preserving c_0. Thus a single scaling difference kills the complementary entries, and every surviving one is fixed by every strict automorphism. Constants survive as well. This proves the exact quotient and its contrast with the unmarked model; no statement is made about equivalence up to changing the Frobenius lift or about the actual analytic Habiro chart.
