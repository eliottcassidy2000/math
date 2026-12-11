# Doubling a moving physical probe schedule

2026-12-11 · Hadamard. A new finite schedule at hidden width 23 improves the [one-switch Rule 150 bound](kaczynski_rule150_one_switch_moving_physical_tap_20261211.md) on an entire infinite family. The transfer works for any schedule, not just the seed below.

Write \(F_0=0,F_1=1,F_{i+1}=YF_i+F_{i-1}\) in characteristic two, and set \(Y=X+\epsilon\), where \(\epsilon=1\) for Rule 150/105 or 0 for Rule 90/165. As in the earlier reset papers, the width is \(h=n-1\), the endpoint is cyclic, and the polynomial state is \(A=\mathbb F_2[X]/F_n(Y)\). Reading site \(i\) at tick \(j\) observes the row \(X^j F_i(Y)\). With two raw exterior readings, a \(T\)-row schedule resets exactly when the observed row span \(W\) contains \(X^{T-1}A\). This is final-state recovery.

## Dyadic lift

For the enlarged strip of width \(2n-1\), let \(A'=\mathbb F_2[X]/F_{2n}(Y)\) and \(J=YA'\). Replace each reading \(i\) by two consecutive readings at site \(2i\). Then:

* For Rule 90/165 these \(2T\) readings already reset.
* For Rule 150/105 append one endpoint reading, obtaining \(2T+1\) readings and a reset.

Indeed \(F_{2i}(Y)=Y F_i(Y)^2\), and \(F_{2n}(Y)=YF_n(Y)^2\). The map
\[
 (u,v)\mapsto Y\bigl(u(X)^2+Xv(X)^2\bigr)
\]
is a vector-space bijection \(A\oplus A\to J\). It is well-defined modulo the displayed relation; injectivity follows by separating even and odd powers after canceling \(Y\) and taking representatives of degrees strictly below \(n-1\). Surjectivity then follows by dimension, since \(\dim J=2n-2\). Multiplying by \(X^{2s}\) on the right corresponds to multiplying both input coordinates by \(X^s\). The paired readings therefore span the image of \(W\oplus W\) and contain \(X^{2T-2}J\).

For \(\epsilon=0\), the desired space at the last paired row is \(X^{2T-1}A'=X^{2T-2}J\). For \(\epsilon=1\), the desired space after appending a row has intersection \(X^{2T}J\) with \(J\), because \(X=1\) in \(A'/J\), and the appended endpoint measures \(X^{2T}\) with nonzero image in that quotient. Those facts span the whole desired space. This construction concerns physical probes and uses the original two boundary streams throughout.

## New resonant family for Rule 150

At \(n=24\), the following 1-indexed physical sites reset in 14 rows:
\[
 (6,1,15,21,1,12,12,12,19,18,12,6,6,12).
\]
The seed was found by rank-guided slot perturbations. Its 14 rows have rank 14; adding every row of \(M^{13}\) leaves rank 14. The companion replay verifies that statement directly with the path adjacency operator, not the lifting polynomial. It also checks the first five doublings.

Thus at every \(h=3B-1\) with \(B=2^s\ge8\), the recursively produced schedule has
\[
 T=15B/8-1.
\]
In particular the moving horizon at width 191 is at most **119** (prior 127), versus 189 for a fixed cell and 96 for the optimal unrestricted parity mask. This is a constructive upper bound, not an exact moving horizon. The one leftover direction in the proof is the residue at \(X=1\); it is exactly what the endpoint bridge reads.
