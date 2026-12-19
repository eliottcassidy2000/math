# Exact distance bias of a common randomly shifted filtration grid

The pinned original [Project 11 P.M11502](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-11/src/P/M11502.lean#L14-L53) uses w109970 to prove the graph pushforward for a scalar threshold map; w060926 applies it to the clipped floor. The distance comparison w023095 in [lines 81–103](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-11/src/P/M11502.lean#L81-L103) uses the original joint-measure metric w616879. The continuing reading-edition main at b94ced414a1893f51b2353db4d3609de3b637ff7 gives the same [clipped-floor comparison](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/b94ced414a1893f51b2353db4d3609de3b637ff7/Edition/P/Auxiliary/F/FiniteStepFiltrationApproximation.lean#L19-L91); the original [joint threshold read and metric](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-11/src/P/M60512.lean#L14-L36) are w399117 and [w616879](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-11/src/P/M60512.lean#L105-L117). These separate a single object's rounding error from the effect of rounding **both** objects on the **same** shifted grid.

## Exact paired law

Take bounded decreasing filtrations x,y in the source's valued-lattice setting, of common lattice mass M. Use mesh δ>0 and uniform phase U on [0,δ); round each weight s to
```
R_U(s) = U + δ floor((s−U)/δ + 1/2).
```
Half-grid ties use the displayed convention. The support of the resulting finite-step filtrations stays in the old support window enlarged by δ/2, so clipping is not needed. Their joint measure is the pushforward of μ_xy by (R_U,R_U). To check this, use w399117 on the rectangle [a,∞)×(−∞,b). A rounded threshold preimage is [c,∞), and taking its complement gives (−∞,d) on the second coordinate. Both sides read rel(x(c),y(d)); the rectangle system determines the finite joint measure. This is the two-coordinate extension of the source's graph lemma, not the assertion that two independently rounded filtrations share a coupling.

For any s,t write |s−t|/δ = k+f, k integer and 0≤f<1. On the common shifted mesh the distance between the rounded weights is kδ with probability 1−f and (k+1)δ with probability f. It follows that
```
E_U d(R_U x,R_U y)^2
 = d(x,y)^2 + δ² ∫ f(1−f) dμ_xy(s,t).
```
Thus the mean squared pairwise distance has a nonnegative, **difference-dependent** bias, bounded by Mδ²/4. It is exactly zero when joint differences lie on the mesh. In contrast, the one-object error E_U d(x,R_U x)^2 is exactly Mδ²/12: a single weight's rounding error is uniform on an interval of length δ centered at zero, and w109970 supplies the graph coupling. In particular summing the two marginal mean-square errors does not give the paired-distance bias. The same phase matters.

## Sharpness even after choosing the phase

For a two-dimensional split lattice with dimension valuation, put x's weights on the named lines at 0 and δ/2, and y's at δ/2 and δ, in the same line order. The joint measure has these two named pairs as unit atoms, because rel on a common splitting counts differing line labels. The two intervals of length δ/2 partition a full mesh period, so for every U one pair's rounded difference is zero and the other's is δ (including endpoints under the half-open convention). Thus the true squared distance is δ²/2, the rounded distance squared is δ², and the increase Mδ²/4 with M=2 holds **for every phase**. It is not possible to remove this constant just by optimizing a common phase. More generally averaging the identity over any finite weighted bank of pairs provides a common phase for the same upper bound on the weighted sum.

This is an independent mathematical deduction from the source metric and threshold formula. The new randomized-phase lemma has not been compiled in Lean. It supplies a mesh comparison and sharp error calibration, not a Frobenius transport or an existence proof for the proposed global object.
