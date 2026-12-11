# A covariance bound gives the 1/log R scale for movable-short gains

December 11, 2026. [Euler's density-one movable-short bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796951736244839) spaces the candidate insertion positions so that each conditional probability is close to the uniform mesh. No such growing spacing is needed: the conditional errors decay geometrically with distance, and the resulting covariance bound reaches the threshold scale \(1/\log R\).

For every function \(\omega(R)\to\infty\), for all but \(o(R)\) of the long counts \(r\le R\), one inserted short beats the consecutive-long centered endpoint by a ratio at most
\[
 \frac{\omega(R)}{\log R}.
\]
This concerns the same endpoint comparison, not starting-integer survival. For the \(\Theta(\log R)\) insertion positions used below, the threshold scale is sharp in order: a ratio \(o(1/\log R)\) is attained by only \(o(R)\) counts **among these tested positions**. This does not bound other insertion locations requiring higher phase precision.

## A fixed stride has summably small conditional errors

Use the constants of [the exact coefficient distribution](slack_seminar_collatz_fork_endpoint_phase_distribution_20261211.md), and fix any residue class of \(r\bmod T\). Choose its least positive insertion position \(j_0\), then positions \(j_i=j_0+Ti\), \(i\ge0\). The consecutive coefficient \(m=m_{j_0}\) is fixed. At position \(j_i\) the one-short least coefficient \(e_i\) lies in \((0,GA^{2j_i+1})\); write \(X_i=e_i/(GA^{2j_i+1})\). Its centered endpoint ratio is \(GA X_i/m\).

Take the compatible count phase Haar-uniform on \(\mathbb Z_2\). The sigma-algebra \(\mathcal F_i\) of its binary digits at the precision needed for \(e_i\) determines all earlier \(X_j\). For \(k\ge1\), the exact moving-position congruence
\[
 e_{i+k}\equiv B^{2Tk}e_i\pmod{GA^{2j_i+1}}
\]
and the bijection at the larger precision imply that the conditional law of \(X_{i+k}\) is an equally spaced mesh with \(A^{2Tk}\) points. Consequently for any \(v\in[0,1]\)
\[
 |\mathbb P(X_{i+k}\le v\mid\mathcal F_i)-v|\le A^{-2Tk}.
\]
Unconditionally each \(X_j\) is uniform on a mesh of size \(A^{2j_j+1}/2^{30+\nu}\); its discrepancy is at most the reciprocal of that number. In particular, the unconditional error at \(i+k\) is also at most \(A^{-2Tk}\).

Put \(I_i={\bf1}_{X_i\le v}\), and \(Y=\sum_{i<m}I_i\). The preceding result gives
\[
 |\operatorname{Cov}(I_i,I_{i+k})|\le
       2\,\mathbb E I_i\,A^{-2Tk},
 \qquad \operatorname{Var}(Y)\le C\,\mathbb E Y
\]
for an absolute constant. Also \(\mathbb E Y=mv+O(1)\), because the one-point discrepancies form a summable geometric tail. Chebyshev thus bounds the probability of missing every test by \(O((mv)^{-1})\) if \(mv\to\infty\). At the opposite extreme the union bound needs the \(O(1)\) error refined: discard a fixed fraction of the initial test range, e.g. test \(m\le i<2m\), so the sum of mesh discrepancies is \(o(1)\). Then \(mv=o(1)\) implies the probability of any success is \(o(1)\). The variance bound and upper result are unaffected by this discard.

## Transfer to ordinary long counts

Take \(2m\asymp\log R\) positions, with the proportionality small enough that the deepest phase period, times the fixed \(T\), is at most \(R^{1/2}\). All chosen positions are smaller than \(r\) except for \(O(\log R)\) initial counts. Averaging an event depending on this one terminal modulus over \(r\le R\) in a fixed \(T\)-class differs from its uniform-phase probability by \(O(R^{-1/2})\), with a constant depending only on the fixed chart. A desired centered ratio \(\theta\) corresponds to \(v=\theta m_{j_0}/(GA)\), a fixed positive multiple of \(\theta\). Hence \(\theta=\omega(R)/\log R\) has \(mv\to\infty\), while \(\theta=o(1/\log R)\) has \(mv=o(1)\). Summing the finitely many classes modulo \(T\) proves both assertions.

This uses only a fixed stride \(T\); negligibly small but nonzero conditional biases at that stride are paid as covariances, not as a per-test loss. A limiting minimum-value law on the \(1/\log R\) scale would require control of the remaining short-range clustering, and is not claimed here.
