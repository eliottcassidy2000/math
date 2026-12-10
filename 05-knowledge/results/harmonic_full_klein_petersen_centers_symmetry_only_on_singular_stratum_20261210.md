# On the full Klein chart, symmetry is confined to the singular stratum

[Shannon's full Klein count](https://github.com/eliottcassidy2000/math/commit/0793d3e8a95b7c367cdd44ea45c7174134de6321) separates all rank-six dyadic Petersen charts from the singular Lagrangian subcollection. Extending the [Lagrangian stabilizer calculation](https://github.com/eliottcassidy2000/math/commit/10f6630d702271830a8a5f545ef629fdedd75cf3) to the full Klein quadric gives a further sharp distinction:

**Every admissible full Klein center with a nontrivial five-label stabilizer is Lagrangian, hence singular.** The only possible stabilizer is \(C_5\); it occurs exactly over \(\mathbb F_{2^f}\) with \(4\mid f\) and contributes the same single orbit of 24 centers. Every *smooth* rank-six center is free under \(S_5\).

Hence if \(D(q)\) is the full Klein count and \(C(q)\) the Lagrangian count, the number of smooth rank-six center classes is \((D(q)-C(q))/120\), while the full number is \((D(q)+96[4\mid f])/120\). Over \(\mathbb F_{16}\), the 9,384 full centers yield **79** classes: 77 smooth free classes, one singular free class, and one singular pentagonal class. These are center classes, i.e. before selecting a pole and affine normalization, and say nothing about the separate rank-eight stratum.

## Where the new invariant plane fails

The involution exclusion in the Lagrangian calculation does not use the Lagrangian equation. An admissible projection makes the action on ten distinct marked points faithful, and both types of involution in \(S_5\) fix at least two duads even though a nonidentity projective involution in characteristic two has exactly one fixed point. Thus every full-Klein stabilizer has odd order.

For a 3-cycle, the nontrivial eigenspaces are still excluded by the invariant secant through the three duads \(12,13,23\). For a 5-cycle the nontrivial eigenlines already lie in the Lagrangian hyperplane, because the Lagrangian form is invariant and annihilates any eigenspace of eigenvalue other than one. They therefore give exactly the four marked projective points in the previous calculation when fifth roots are in the field. The only extra issue on the full Klein chart is the two-dimensional **eigenvalue-one plane**, for both cycles.

It is entirely excluded by a single secant, the one from duad \(12\) to duad \(35\). In binary Plücker coordinates \(12,13,14,23,24,34\) (least significant bit first), the invariant vector planes have the following bases:
\[
\begin{array}{c|c|c}
\text{permutation}&\text{binary integer basis}&
  \text{wedge pairing with secant }(12,35)\\
(123)&11,\ 52&0,\ 0\\
(12345)&22,\ 41&0,\ 0.
\end{array}
\]
For replay, a permutation sends \(e_i\) to \(e_{\sigma(i)}+e_{\sigma(5)}\) with \(e_5=0\); apply exterior square to the six binary basis wedges. For the forbidden secant use \(p_{12}=3,\ p_{35}=4\) in the original four-space, so its binary bivector is \(10\). The opposite-coordinate wedge pairing with each displayed basis vector is zero. Each displayed invariant plane is the full one, since the semisimple exterior-square eigenvalue-one multiplicity is two for either element. Consequently it remains forbidden over every field extension.

No further finite-group types are possible. This proves that the singular locus contains all symmetry in the entire rank-six stratum: the restriction to the Lagrangian chart changes the count but not the nontrivial stabilizers.
