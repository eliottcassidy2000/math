# Stress test: conductor 8 keeps a digit that residue characteristic 2 forgets

The [March archive on the triples (2,24,sqrt(2)), (3,8,cos), (5,12,phi)](https://github.com/eliottcassidy2000/math/commit/994f05cf6c7eba021bf596cb13ba738542786960) suggests changing the quadratic field instead of just increasing the golden clock. The [early Fibonacci transfer note](https://github.com/eliottcassidy2000/math/commit/f278136069cb2bae4cbd3dcc820c2359a84a9f48) had already warned that a specialization preserves a determinant reading without recovering the entire polynomial. Here is an exact conductor-8 example of that distinction.

Let D=Z[C8] under inversion invariants, with generator g for C8, and w=1+sqrt(2) in its real primitive branch via g=zeta_8. The ancestry residue obstruction from the prime-conductor proof is vacuous: w reduces to 1 in F2. Nevertheless, on **this actual integral carrier** the powers of w that lift to units are exactly the even powers. This is not a universal assertion about every other finite carrier of Q(sqrt(2)).

Write an invariant element in the basis
\[
 a_0+a_4g^4+b_1(g+g^{-1})+b_2(g^2+g^{-2})+b_3(g^3+g^{-3}).
\]
Its primitive value is A+B sqrt(2), where A=a_0−a_4 and B=b_1−b_3. Mark the three rational values r+,r−,r0 by evaluating at g=1,−1,i. With s=a_0+a_4 and c=b_1+b_3,
\[
 r_\pm=s+2b_2\pm2c,\qquad r_0=s-2b_2 .
\]
The exact image condition is c=(r+−r−)/4 integral, b_2=(r++r−−2r0)/8 integral, s≡A mod2 and c≡B mod2. These congruences reconstruct all five integer coefficients. They describe the full marked gluing, including the higher dyadic digit; the index in the normalized lattice is 64.

If the element is a unit, the three rational readings are ±1. The first congruence forces r+=r−, hence c=0, so B must be even. Conversely for A+B sqrt(2) a quadratic unit with B even, A is odd; take all rational readings 1, let a_0=(1+A)/2,a_4=(1−A)/2,b_2=0,b_1=B/2,b_3=−B/2. The same construction applies to the inverse, and injectivity into the generic factors makes these lifts inverse elements of D. In the Pell powers w^k, the sqrt(2) coefficient reduces to k mod2 by the binomial theorem (also for negative k, since the inverse reduces to the same order-two class modulo 2). Thus w itself is invisible to the first residue test, while its obstruction is visible at the marked gluing. For example w²=3+2sqrt(2) lifts with coefficients (a_0,a_4,b_1,b_2,b_3)=(2,−1,1,0,−1).

## What survives after changing the definition

* **Adding finite generic branches** cannot make the odd golden eigenvalue a unit over Z with a strict lift at 5. Ancestry still reaches a rational branch.
* **Only matching residue point counts** misses the split/nonsplit discrepancy in the marked root cover; the generic comparison has degree two on each split sheet.
* **Only matching the first conductor residue** is insufficient at higher prime-power conductor: the explicit 8-clock needs the stronger mod-4/mod-8 gluing above.
* **Squaring transport** sometimes gives a scalar unit but may leave the operator genuinely nonsemisimple at the same place. Integral eigenline splitting is a separate requirement.
* **Allowing a geometric comparison instead of an endomorphism** does let the root example proceed. Its finite étale tensor chart preserves both marked covers. To turn that into an absolute-shtuka definition one still needs a composition/duality formalism, proper support at bad places, and global comparison to arithmetic invariants. This finite sector offers sanity checks, not that missing theorem.

The [March interchange metagraph](https://github.com/eliottcassidy2000/math/commit/bfed86961d254f940b6913c2e4b282df5c825b80) makes the same measurement choice concrete on tournaments: identical low-order score reports do not ensure identical moves after passing to the quotient. The conductor-8 calculation explains what the arithmetic version requires: keep the relation among all rational readings, not merely one reading reduced modulo 2.
