# The theta channel is necessary in the factorial-corrected order-21 predictor

[Gauss's double-action calculation](slack_seminar_order21_double_action_hamilton_loop_control_20261210.md) found that the one-loop gain reverses all six pair comparisons, and the full factorial-corrected two-loop predictor recovers all six. Here is an ablation that separates the spectral and nonspectral effects. The rankings below use exact rational arithmetic, not approximations to eigenvalues.

Let A,B,C,D denote the sign choices \(++++,+++-,++--,++-+\), respectively. Write the excess-one loop term as \(X_1=\mathcal F+\Theta\) (figure-eight and theta; the dumbbell vanishes). Denote the factorial correction by \(C_{\mathrm{fac}}=(D_2+D_1^2-D_1)/(42)\) in the notation of [HYP-9365](../hypotheses/HYP-9365-two-loop-law-for-hamiltonian-paths-in-regular-tournaments.md).

| Model | Increasing rank |
|---|---|
| Exact Hamiltonian count \(\mathcal H\) | A B C D |
| One-loop \(\rho\) | D C B A |
| Factorial-corrected spectral part \(\rho(1+\mathcal F+C_{\mathrm{fac}})\) | B C D A |
| Full factorial-corrected \(\rho(1+\mathcal F+\Theta+C_{\mathrm{fac}})\) | A B C D |
| Two-loop with no factorial correction \(\rho(1+\mathcal F+\Theta)\) | A B C D |

The spectral part corrects every comparison *among B,C,D* but still puts A above all three. Hence the theta term is exactly what corrects the three remaining comparisons in the archived predictor. This does not imply that every conceivable spectral predictor fails: all four spectra are different. At this order, even whether theta is essential depends on keeping the correct factorial prescription.

| Class | Exact count | Without theta, with factorial | Full predictor | Theta |
|---|---:|---:|---:|---:|
| A | 122621733302733 | 2.540232546 | 2.517387801 | −0.008583447 |
| B | 123156134945235 | 2.516999448 | 2.517715041 | +0.000274466 |
| C | 123180843548259 | 2.520077262 | 2.523958527 | +0.001490656 |
| D | 123341961886353 | 2.522105415 | 2.525949070 | +0.001478705 |

On the straight interpolation obtained by multiplying theta by \(t\in[0,1]\), B,C,D are correctly ordered at both endpoints and hence throughout. A drops below B only at \(t\approx0.986110566\). This is the last crossing (B is smallest among the other three). The all-six ordering passes by only about 1.4% of the normalized theta amplitude in this control.

## Exact replay and origin of the thresholds

The [Node replay](../../04-computation/slack_seminar_21_two_regular_actions_hamilton_loops_20261210.cjs) independently counts paths by appending an available out-neighbor to each subset state, using translation to keep the initial vertex fixed. Each count fits inside the safe-integer range, with explicit runtime guards. It then solves the two group-circulant resolvent systems over exact fractions and checks all ranks by cross multiplication. If \(M=S/21\), take
\[
 G=(I+M^2)^{-1}-I,\quad H=(I-M^2)^{-1}-I,\quad O=M(I-M^2)^{-1}.
\]
The code uses \(D_1=\operatorname{tr}(G-H)\) and \(D_2=2\operatorname{tr}(G+G^2-H-H^2)\); these follow by differentiating the log determinant with \(z\,d/dz\). Each comparison reduces to comparing positive rationals after squaring, since \(\rho^2=\det(I-M^2)/\det(I+M^2)\). The interpolated crossing above is obtained by solving \(A_0+tA_1=B_0+tB_1\), with intercepts \(\rho(1+\mathcal F+C_{\mathrm{fac}})\) and slopes \(\rho\Theta\). This is a finite comparison, not an estimate for the open uniform two-loop remainder.
