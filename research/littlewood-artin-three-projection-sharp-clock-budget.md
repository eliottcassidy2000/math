# The full cubic clock has a sharp three-projection logarithmic budget

The [multiscale gap budget](https://github.com/eliottcassidy2000/math/blob/0cde797014ea2bb82bda2ce4c2c78d035f30bc01/research/integer-valued-triangle-artin-multiscale-gap-budget.md) charges both clock marginals. Uniform cubic comparison also tests their sum: the two input frequencies may be the same and differ from the output frequency. That third direction improves the bound and distinguishes independent clocks from correlated clocks.

Let X,Y>=0 and X+Y<=N almost surely. For a real random time Z, write
```
B(Z)=integral_R [-log |E exp(iu Z)|] du/u² .
```
It is invariant under translating and reflecting Z. The one-sided Poisson budget implies B(W)<=π E W for W>=0. Apply it to X, Y, and **N−X−Y**, not X+Y directly. This gives
```
B(X)+B(Y)+B(X+Y) <= πN.
```
For a shared leakage guarantee exp(−b_i) over dyadic gap bands [δ_i,2δ_i], each projection spends at least sum_i b_i/δ_i. The two axial probes come from one repeated frequency and the other unequal; the diagonal probe comes from the two inputs repeating the same frequency, unequal to the output. Thus for a bank uniform over those cubic triples,
```
sum_i b_i/δ_i <= πN/3.
```
The coefficient π/3 is sharp for the **integrated three-projection budget**; this does not assert the best constant for suppression on a specified finite set of bands.

## Equality and the price of independence

Put probability 1/3 at each of (0,0),(N,0),(0,N). Each of X, Y, N−X−Y is the same Bernoulli clock: it takes N with probability 1/3 and zero otherwise. Its transform is (2+exp(iuN))/3. It has no upper-half-plane zeros, has an analytic logarithm bounded there (the transform stays in the disk of radius 1/3 centered at 2/3), and its boundary logarithm is represented by the Poisson integral. Thus the one-sided budget is an equality, by dividing at iy by y and letting y decrease to zero, as in the [Poisson–Jensen derivation](https://people.math.harvard.edu/~siu/math213a/weierstrass_and_hadamard_factorization_of_entire_function.pdf#page=7). Consequently all three B equal πN/3. Sums of independent copies scaled to smaller lengths also realize equality without adding a new address dimension.

If X and Y are independent, their essential support diameters D_X,D_Y satisfy D_X+D_Y<=N: near their two essential upper endpoints there is a positive-probability joint event, and lower endpoints are nonnegative. A single clock of diameter D has B<=πD/2, by applying the same bound after shifting its lower endpoint to zero and then reflecting around the upper endpoint. Therefore min(B(X),B(Y),B(X+Y))<=πN/4 under independence. Equality is attained by independent fair Bernoulli clocks on {0,N/2}, since each has exact B=πN/4 and B(X+Y) is their sum. The fair case follows from continuity of the integral as the smaller Bernoulli probability increases to 1/2: the modulus decreases pointwise and monotone convergence applies.

## A correlated band construction on the same mesh

For a block assigned to band i, draw an increment from three choices: zero, put a uniform mesh time U on the X axis, or put the same law of U on the Y axis, each with probability 1/3. Its multiplier at (u,v) is (1+φ_U(u)+φ_U(v))/3. If either difference is in the assigned band and both are within the mesh's allowed range, the uniform-step law in the multiscale paper gives one magnitude at most 1/2, so the multiplier is at most 5/6. Convolve the assigned steps: each spends its support length only once against X+Y. All observations remain on the same finite addition grid, retaining the Θ(Nδ/L) multiscale order. The integrated constant and this concrete band construction are separate statements.

This improves a bound in the positive Artin-clock model; it does not address Artin holomorphy, GRH, or the arithmetic descent step.
