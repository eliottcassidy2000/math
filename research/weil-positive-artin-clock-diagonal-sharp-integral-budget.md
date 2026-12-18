# The missing diagonal of a positive Artin clock

The [multiscale clock bound](https://github.com/eliottcassidy2000/math/blob/0cde797014ea2bb82bda2ce4c2c78d035f30bc01/research/integer-valued-triangle-artin-multiscale-gap-budget.md) charges the two axial slices of a cubic clock. The diagonal slice is also physically realizable: two equal frequencies can differ from the third. Accounting for it changes the coefficient in the uniform band obstruction from π/2 to **π/3**. The new coefficient is sharp for the corresponding integrated invariant, not claimed sharp for prescribed bands.

For a positive law supported on X,Y≥0 and X+Y≤T, set S=X+Y, and for any bounded real random time Z write
```
J(Z) = ∫_R −log|E exp(ivZ)| dv/v² .
```
J is invariant under translation and reflection. Apply the one-sided bound J(Z)≤π EZ for Z≥0 to X, Y, T−S. This gives the exact three-port budget
```
J(X)+J(Y)+J(S) ≤ πT.
```
For disjoint bands [δ_i,2δ_i], let b_i^x,b_i^y,b_i^s be guaranteed log suppressions on the slices (v,0), (0,v), (v,v), respectively, for |v| in band i. Each slice is possible in a spectrum of radius R whenever 2δ_i≤2R. Then
```
Σ_i (b_i^x+b_i^y+b_i^s)/δ_i ≤ πT .
```
In particular the same bound b_i ≥ cTδ_i on all slices and on L bands implies c≤π/(3L). The obstruction holds without any independence of the ports. Spending the entire expected time on X+Y leaves S deterministic and hence gives zero diagonal suppression. More quantitatively, at any one frequency v giving diagonal suppression b, the reverse triangle inequality and |1−exp(it)|≤|t| show T−ES≥(1−exp(−b))/|v|.

## Exact evaluation and integrated saturation

On the grid Z=hK, let P(z)=E z^K. For simplicity take K≥0, P(1)=1, and count roots with multiplicity. Then
```
J(Z)/(πh) = P'(1) − Σ_{P(a)=0, |a|<1} (1−|a|²)/|1−a|² .
```
To see this, periodize the real integral after scaling by h. The kernel becomes Σ_{j∈Z}(θ+2πj)^−2 = 1/(4sin²(θ/2)). Divide P by the Blaschke factors (z−a)/(1−āz) for interior roots. The remaining logarithmic modulus has the same boundary values and is the Poisson integral of those values. This last fact follows factor-by-factor, including boundary-root factors by radial limiting (their boundary logarithms are integrable); see [Poisson–Jensen notes](https://people.math.harvard.edu/~ctm/home/text/class/berkeley/205/95/course/course.pdf#page=9). Take the inside radial derivative at 1. The Poisson kernel divided by 1−r tends to 1/(2sin²(θ/2)); convergence follows by dominance, since P(1)=1 and the nonnegative negative log is O(θ²) near zero. The boundary radial derivative of a removed factor is (1−|a|²)/|1−a|². This proves the formula and includes a pure delay (a root at zero cancels one unit of mean).

For simultaneous saturation of all three slices, let (X,Y) be uniform on the three corners (0,0),(T,0),(0,T), with T>0. Each of X,Y,T−S has law (2/3) at 0 and (1/3) at T. Taking h=T gives P(z)=(2+z)/3, whose only root is −2. Thus J(X)=J(Y)=J(S)=πT/3, and no smaller common integrated coefficient is possible. Concatenate independent copies of such corner steps at any positive mesh durations with sum T: the logs add, the total time cap survives, and the same integrated equality holds. A single step, however, has exact revivals vT∈2πZ. Thus the integrated sharpness cannot be sold as uniform suppression on arbitrary bands. For a particular prescribed set of bands, the prior uniform-step construction still supplies the matching order, not necessarily a sharp constant.

## Archive links

- [Sparse exception charging](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/sparse-exception-charging/README.md): three contributions share one summable charge across geometric bands, rather than separate budgets for each scale.
- [Radial band filter](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/radial-band-filter/README.md): the third filter direction is forced by repeated frequencies; no individual spectral ordinate needs identification.
- [Marked binary matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md): the shared sum port carries a constraint which is invisible in the two marginals alone. Complementing the sum around T identifies the actual third slack coordinate.

This is a positive finite-clock comparison, not a theorem on the zero spectrum or an arithmetic descent.
