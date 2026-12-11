# Both Golay sheets require exactly 2s−1 short-error side trits

December 11, 2026. Let the base syndrome modulo \(3^s\) be the quotient by the [optimal shared-carry sum \(L_\Sigma\) of the two Golay sheets](hadamard_golay_two_sheets_shared_carry_tower_20261211.md). For either sheet separately, Euler's full-depth scalar costs \(s-1\) extra trits. For the sum the exact cost is **\(2s-1\)**, even allowing arbitrary nonlinear side information. Two fixed scalar readings suffice, with one lowest digit omitted.

Write errors as \((x,t_0,t_1)\), with ten duads and two ports. Let \(U\) be the common four-space on the duads, \(E=U^\perp\), \(u=\mathbf1_{10}\), and \(V_0\) any one signed norm row. Use the readings
\[
 f_1=t_0+\langle u,x\rangle,\qquad f_2=t_1+\langle V_0,x\rangle .
\]
The reduction of the primitive saturation is \(E\oplus\mathbb F_3^2\): the port difference and saturated carry give independent port coordinates, and the signed norm rows together with \(u\) span \(E\). The unsaturated first-digit reduction instead has the equation \(t_0+t_1=2\langle V_0,x\rangle\). This holds on the six repaired rows by \(VV^\top\equiv J\), and on both invariant sheet words, so describes the seven-dimensional reduction exactly.

The signed incidence test shows \(E\) has no nonzero word of weight below four. Its weight-four words project to the \(u\) or \(v\) axis in the [short-error line geometry](hadamard_petersen_golay_short_error_lines_20261211.md). The duad sum detects the former; the norm row, with quotient class \(2v\), detects the latter. The choice of axis row is irrelevant on \(E\), because differences of rows lie in \(U\).

If two errors of weight at most two have the same base syndrome and the same two scalar readings, divide their difference by its lowest common power of 3. Its nonzero reduction lies in the primitive saturation and has support at most four. It is either pure port or pure duad: a mixed word with nonzero duad part already has weight at least five. The two scalar readings detect every nonzero pure port word, and the two duad functionals detect every permissible pure duad word. This proves sufficiency at full depth.

At the first digit, \(f_1\) alone suffices. The pure port differences in the unsaturated image have \(t_0+t_1=0\), and pure duad weight-four differences have \(\langle V_0,x\rangle=0\), so \(f_1\) detects both. The base syndrome mod 3 and the first digit of \(f_1\) therefore determine the first digit of the actual error and of \(f_2\). Send all \(s\) digits of \(f_1\) and only \(s-1\) digits of \(f_2\).

For necessity, the \(3^{2s-1}\) pure port errors with \(t_0+t_1\equiv0\bmod3\) all have zero base syndrome: the repaired sum contains the port difference and three times the common-port vector. They all have weight at most two and must be distinguished by any auxiliary report. Thus \(2s-1\) trits are necessary.

Finally \(f_1\) is ambient-invariant, so one invariant scalar is enough at depth one. At depth \(s\ge2\), any bank of invariant ambient scalars still misses a signed alternating 4-cycle on the five labels with zero ports and nonzero \(v\)-projection, scaled by \(3^{s-1}\). The primitive alternating cycle is in the saturation, and the index-three inclusion puts the scaled word in the repaired sum. Invariant scalars are constant on the duads and see zero signed sum. Splitting the word into two weight-two errors gives the collision. Hence at deeper levels some exterior-frame reading is essential, even though its restriction to \(E\) is independent of the chosen axis.
