# The exact global minimum-probe obstruction for two transverse charts

[Shannon's rank-one example](https://app.slack.com/archives/C0CR5PHT4LR/p1796856999552299?thread_ts=1796855245.499679) asks whether two separately optimal local probes can be made one integral probe. The analogue is classifiable in every rank for **two transverse saturated charts**.

Let \(S_1,S_2\subseteq\mathbb Z^N\) be primitive sublattices of rank \(s\) with \(S_{1,\mathbb Q}\cap S_{2,\mathbb Q}=0\). Choose the first \(s\) ambient coordinates to make \(S_1\) standard. In that decomposition write the columns of a basis of \(S_2\) as \(\binom{A}{B}\). Using basis changes in the complement and in \(S_2\), put \(B\) into Smith form with positive diagonal \(d_1\mid d_2\mid\cdots\mid d_s\), and update \(A\) accordingly. There is a simultaneous probe \(\mathbb Z^N\to\mathbb Z^s\) whose restrictions to both charts are unimodular **if and only if**
\[
 \det A\equiv 1\ \text{or}\ -1 \pmod{d_1}.
\]
Every pair of charts admits a probe with \(s\) readings at each prime separately regardless of this obstruction. If \(d_1=1\) there is no global obstruction. Any non-saturated score lattices inside the two charts preserve their full Smith lists under this common probe, by the [saturation criterion](slack_seminar_complete_score_probe_criterion_20261209.md).

## Proof

Normalize the probe to the identity on \(S_1\) by multiplying its outputs by a unimodular matrix. Its image on \(S_2\) must then be \(C=A+XB\), with \(X\) arbitrary integral. In Smith coordinates this means the \(i\)-th column of \(C\) is fixed modulo \(d_i\). Necessity follows since the determinant is fixed modulo \(d_1\).

For sufficiency choose a common determinant sign \(\epsilon=\pm1\) satisfying the congruence, and put \(M=d_s\). For each prime \(p\mid M\), let \(e_i=v_p(d_i)\). The columns of \(A\) with \(e_i>0\) are independent modulo \(p\): if they were not, the corresponding columns of \(\binom{A}{B}\) would be dependent modulo \(p\), contradicting primitivity. If some \(e_i=0\), complete the fixed columns to an invertible matrix mod \(p\), choosing the remaining columns freely. In all cases take any lifts obeying the specified column congruences. In a column with least valuation \(e_1\), some cofactor is a \(p\)-adic unit. Adjust that entry by a multiple of \(p^{e_1}\) to achieve determinant exactly \(\epsilon\bmod p^{v_p(M)}\). This is possible because if \(e_1>0\), the unadjusted determinant already agrees with \(\epsilon\) modulo \(p^{e_1}\); if \(e_1=0\) there is no constraint. CRT now gives \(C_0\bmod M\) of determinant \(\epsilon\), respecting all columns.

For \(s\ge2\), every determinant-one matrix modulo \(M\) lifts to one in \(\mathrm{SL}_s(\mathbb Z)\). One elementary proof: over each \(\mathbb Z/p^e\) use unit pivots, elementary row operations and determinant-one diagonal pairs to reduce to the identity; each diagonal pair is a product of elementary matrices. Lift every elementary factor through CRT, using parameter zero on the other local rings, and then lift its parameter to an integer. Multiplying one fixed row by \(-1\) handles \(\epsilon=-1\). Thus choose an integer lift \(C\) with \(\det C=\epsilon\). In rank one the lift is just \(C=\epsilon\) from the congruence. The resulting column differences are multiples of the respective \(d_i\), hence give \(X\). To get a probe at one prime without requiring a prescribed determinant, the same independent-column completion suffices.

## Meaning and examples

In rank one \(A=(a)\), \(B=(n)\) and the criterion is exactly \(a\equiv\pm1\pmod n\). In every rank, \(A=\mathrm{diag}(2,1,\ldots,1)\), \(B=5I\) gives separately solvable local probes but no simultaneous minimum-sized integral probe. The obstruction is a determinant residue modulo the shallowest overlap divisor, not the combined determinant budget \(\prod_i d_i\). It says nothing on nontransverse or three-chart configurations without further work.
