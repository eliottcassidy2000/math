# The first off-diagonal Fermat hit and the label 23

**FINITE-EXACT.** For the [height pairing anchored at 3](fermat-height-pairing.md), the first diagonal labels at \(F_5,\ldots,F_{11}\) are
\[
                     5,\ 5,\ 7,\ 29,\ \text{none},\ 7,\ 5.
\]
At \(F_9\) **every diagonal vanishes**, and the first nonzero pair is \((13,17)\). Across all seven indices the four original carry marks with offsets \(2,5,6,7\) give the full projected rank. The single label \(23\) detects the [paired marks](fermat-marked-cycles.md) at every one of these indices where the half-rotation multiplier is a nonsquare.

## Two different restrictions of the anchored form

**PROVED.** For a squarefree \(P=F_n=2^k+1,\ k=2^n,\ n\ge3\), write \(\eta(s)\) for the vector of nonsquare bits of a unit at the prime factors. Let
\[
   \lambda=\eta(3),\quad V(s)=\eta(s)+(\eta(s)\cdot\lambda)\lambda,
   \quad D(s,t)=\Delta(s,t)/Y^8=V(s)\cdot V(t).
\]
The [height identity](fermat-height-pairing.md#an-anchored-minor-supplies-a-null-vector) gives \(\lambda\cdot\lambda=1\) and this formula for \(D\). Two restrictions reduce to single Jacobi characters. With \(J=1+2^{k/2}\), put
\[
      D_+=\prod_{p:\lambda_p=0}p,\qquad
      D_J=\prod_{p:V(J)_p=1}p .
\]
Then
\[
 (-1)^{D(s,s)}=\left(\frac{s}{D_+}\right),\qquad
 (-1)^{D(s,J)}=\left(\frac{s}{D_J}\right).
\]
Indeed \(D(s,s)=\eta(s)\cdot(\mathbf1+\lambda)\) and
\(D(s,J)=\eta(s)\cdot V(J)\). The diagonal vanishes identically exactly when every prime divisor is \(5\bmod12\), by CRT and quadratic reciprocity. Each prime divisor is already \(1\bmod4\).

The \(J\)-column vanishes identically exactly when \(J\) is a square. In fact \((J/P)=(P/J)=(2/J)=1\), so \(\eta(J)\) has even weight and cannot equal \(\lambda\). Equivalently \(\eta_p(J)=1\) exactly when \(v_2(p-1)=n+2\), since \(J^2\equiv2^{1+k/2}\pmod P\) gives \(J\) order \(4k\) at each prime. When \(D(s,J)=1\), the function \(t\mapsto D(s,t)\) on units, extended by zero, is a doubling- and tripling-invariant detector. It is additive under multiplication of units, with \(V(2)=V(3)=0\), and takes opposite values on \(u_j=1+2^j\) and \(Ju_j\). Thus exactly one mark per pair contributes, giving odd total \(k-3\).

## Where the rank first appears

**FINITE-EXACT.** Order bits from the smallest prime factor in the least significant position. Order positive unit pairs \(s\le t\) by increasing \(t\), then \(s\). The table also lists the least \(s\) with \(D(s,J)=1\). An empty entry means the entire column vanishes.

| Index | \(\lambda\) | First pair | \(V(J)\) | \(D_J\bmod23\) | Least \(s\) against \(J\) |
|---:|---:|---:|---:|---:|---:|
| 5 | 01 | (5,5) | 10 | 11 | 5 |
| 6 | 10 | (5,5) | 01 | 17 | 5 |
| 7 | 01 | (7,7) | 10 | 7 | 7 |
| 8 | 01 | (29,29) | 00 | 1 | — |
| 9 | 111 | (13,17) | 110 | 15 | 13 |
| 10 | 0001 | (7,7) | 0100 | 11 | 5 |
| 11 | 11010 | (5,5) | 00001 | 19 | 23 |

Every residue in the fifth column except 1 is a nonsquare modulo 23. As \(D_J\equiv1\pmod4\), reciprocity gives \(D(23,J)=1\) on those six rows. The last row proves minimality for this simultaneous test. At \(F_8\), \(D(43,43)=1\) still detects rank, even though the [first marked histogram](fermat-nim-counter.md#one-round-already-detects-something-weaker-than-an-odd-marked-cycle) cannot detect an odd mark.

For labels through \(x\), let \(a\) be the span dimension of their projected vectors and \(b\) the rank of their matrix of \(D\)-values. The latter can lag because the restricted dot product can have a radical. The full changes \((x,a,b)\) at the last three indices are

| Index | Rank changes |
|---:|---|
| 9 | (13,1,0), (17,2,2) |
| 10 | (5,1,0), (7,2,1), (13,3,3) |
| 11 | (5,1,1), (7,2,1), (11,3,3), (23,4,4) |

At \(F_9\) the projected plane consists of \(000,011,101,110\). Two labels pair to one exactly when their projected values are **distinct and nonzero**. In particular \(V(13)=101,\ V(17)=110\). The graph on units with edges for nonzero minors is a complete tripartite graph with the zero class isolated. Among the 509 original marks the four counts in this order are \(135,127,109,138\). Translation by \(V(J)=110\) pairs them into totals \(273,236\). There are \(2(127\cdot109+127\cdot138+109\cdot138)=92822\) ordered hits and no diagonal ones.

## Small simultaneous sets

**FINITE-EXACT.** Use the same labels at all seven indices.

* The four marks \(u_2,u_5,u_6,u_7=5,33,65,129\), respectively, give rank \(\omega(P)-1\) at every index. Their projected span equals that of \(5,11,13,43\), since \(V(3)=0\) and \(65=5\cdot13\). Four labels are necessary at \(F_{11}\). Offset seven is necessary among these initial marks because \(F_8\) kills all offsets two through six.
* Among four arbitrary positive labels achieving full rank the smallest possible maximum is **41**, attained by \(5,17,23,41\). Below 41 the only nonzero projected value at \(F_8\) is at 29, which projects to zero at \(F_{11}\).
* If only one nonzero entry per index is needed, allowing both diagonals and the cross, the first two-label set is \(23,43\). A single fixed pair required to work at every index first occurs at \((203,469)\), or \((107,947)\) among prime labels. These minima use the same pair ordering as above.

## Reproduction

Run `python3 -B 04-computation/experiments/fermat_height_labels.py` with PARI/GP available as `gp`. The [checker](../04-computation/experiments/fermat_height_labels.py) treats all candidate divisors as untrusted. It recovers the remaining quotient, verifies each complete squarefree product and constructs and checks PARI primality certificates for all 20 factors. It computes Jacobi signs on the full original mark lists, checks each \(J\)-twin at label 23, and exhausts simultaneous unit-label pairs through the displayed minima. These are finite data. The calculations do not force any nonzero minor at an unknown index.
