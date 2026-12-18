# Higher third-sector Witt contact: an exact jet ladder

The [single-ratio third-sector contact](https://github.com/eliottcassidy2000/math/blob/b5a9342f9f728d3daa1b4d799fecff23f7f70b6e/research/witt-original-shear-diagonal-contact-and-two-exact-kernels.md) sees raw order e. Keeping successive Witt digits gives an exact way to cancel just the first j−1 shared orders. It is a local statement in a common overlap with generic spectator coordinates, not a certified simultaneous global polynomial.

Let p be odd and 1≤r<p. Use slots of Witt length at least r+2, with X=V+_W U, Y=V in the third adapted chart. In the generic e-jet of the source assume e≥r+2. Write w for t-adic order. Let
```
Z_n(W) = W_0^(p^n) W_n / W_1^(2p^(n−1)),    n=2,...,r+1.
```
There is an invertible matrix over K(Y_0,...,Y_r) which sends the vector of r differences Z_n(X)−Z_n(Y) to L_1,...,L_r with
```
L_j = U_0^j + (terms of raw order > r e),    w(L_j)=j e.
```
The same matrix works for all allowed e, including those divisible by p. Every nonzero combination of the L_j with spectator-rational coefficients has the order of its first nonzero term. In particular the greatest order of a nonzero spectator-rational linear combination of these r comparisons is exactly r e. All rational functions are taken at the generic spectator. Clearing denominators by spectator units on this open chart yields polynomial numerators with the same orders; it does not assert an original slot budget for those numerators.

## Taylor matrix and a nonvanishing coefficient

Work first with U=[z]=(z,0,...) and put
```
X_n = V_n + sum_(k=1)^r C_(n,k) z^k  (mod z^(r+1)).
```
Here C_(0,1)=1 and C_(0,k)=0 for k>1. Let Delta_i=X_i−V_i in this computation. Compare the integral n-th ghost components for n≥1. The term z^(p^n) has no contribution in degrees k≤r<p. Divide the coefficient equality by p^n, then reduce modulo p. For j≤r the factor binom(p^(n−i),j)/p^(n−i) is p-integral and reduces to (−1)^(j−1)/j. Thus for k≤r,
```
C_(n,k) = sum_(i<n) sum_(j=1)^k ((−1)^j/j)
                 V_i^(p^(n−i)−j) [z^k] Delta_i^j .
```
This both computes the matrix and explains its determinant. The square r-by-r minor uses rows n=2,...,r+1 and columns k=1,...,r. All rows but the last are independent of V_r. In the last row, the power V_r^(p−r) can occur only in column r, where its coefficient is ((−1)^r/r) C_(r,1)^r. Consequently the coefficient of V_r^(p−r) in the determinant is that scalar polynomial times the previous minor. The induction starts with C_(2,1)=V_0^(p−1)V_1^(p−1)−V_0^(p²−1). Every C_(r,1) is a nonzero polynomial, since setting V_0=1,V_1=...=V_(r−1)=0 makes it −1. This proves generic invertibility, not just a specialization rank guess. In the Z_n Taylor matrix the only change is multiplication of row n by the nonzero rational scalar V_0^(p^n)/V_1^(2p^(n−1)): numerator and denominator changes begin in degree p or higher.

## Passage to the genuine jet

In the adapted source chart of [M34780](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-13/src/P/M34780.lean#L14-L37) the collapsing slot has center z_1^e z_2. The [source probe derivation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/044fe39d1814ea6151dd117dcacbbbd2d04f08cb/sources/heraclitus-original-witt-local-jet-valuation-and-first-cancellation.md) extends here with probe weights (e+m+1)p^i for length m+1. The zeroth digit has w(U_0)=e; for i≤r+1 the binomial/Verschiebung expansion gives w(U_i)≥(e−i)p^i. Indeed a term with k Verschiebung factors begins at index k and its index-i order is at least (e−k)p^i; homogeneous Witt carries preserve the resulting lower bounds, and probes are strictly higher. This argument does not require binomial coefficients to be units. When e≥r+2 and r<p, all those higher coordinates satisfy (e−i)p^i>r e for i≥1. For i=1 use p≥r+1 and e≥r+2; for i≥2 the lower bound is weakest at e=r+2, where (r+2−i)p^i increases with i in the indicated range and already exceeds r(r+2) at i=2. Hence the actual jet, through raw order r e, sees exactly the Taylor matrix in U_0 with V retained as a coordinate, not frozen to its constant term. Its inverse gives the stated ladder. The valuation is trivial on nonzero spectator-rational functions because the residual Witt spectator coordinates are generic.

For example at p=5, the source exponent e=4 and length four admit two independent comparisons of raw orders 4 and 8. Merely assigning a separate linear-contact penalty to each would not identify the order-eight direction. At p=7, e=5 and length five the ladder is 5,10,15. The [exact modular replay](../04-computation/witt-higher-third-sector-contact-jet-ladder.js) realizes every r<p over F_(p²) for p=3,5,7,11. This does not diagonalize the full cross-block kernel or solve the original certificate. In the original small-exponent range e<p, the statement can be used for r≤p−3.
