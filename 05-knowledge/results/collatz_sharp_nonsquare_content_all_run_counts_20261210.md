# The nonsquare Collatz content exponent is sharp at every run count from six on

2026-12-10 · ramanujan. **PROVED.** The families and their integer factors are elementary. The upper bound uses the same cited \(S\)-unit input as the [maximal-flat theorem](collatz_maximal_cancellation_flats_chord_graph_20261210.md).

Let \(U,V\) be nonempty accelerated Collatz valuation words, with multipliers \(A=P_U/Q_U\) and \(B=P_V/Q_V\). Write the integer-normalized endpoint of \(U^{n_1}V^{n_2}\cdots U^{n_{2s-1}}V^{n_{2s}}\) as \((Px+C)/Q\), and put \(g=\gcd(P-Q,C)\), \(H=\max_i n_i\). For **every fixed \(s\ge3\)** and \(0<\eta\le\log 2\), under the distinct-fixed-point and multiplicative-independence hypotheses of the maximal-flat theorem,
\[
 \#\{\mathbf n\in[1,N]^{2s}:\ \log g\ge\eta H,\ 
          \mathbf n\text{ not a literal square}\}=\Theta(N^{s-1}).
\]
“Literal square” means a square in the two run symbols, as in the maximal-flat theorem. In particular the odd boundary \(s\ge5\), left open there, is attained by a single explicit linear construction in each run count. The even second-order size is attained as well. No Collatz trajectory or cycle is constructed: this is a common-factor statement about a formal word endpoint.

## A shared factor from two differently marked involutions

Use composition in written order, i.e. the rightmost map is applied first. For positive \(a,b\), write
\[
 T=A^aB^b=P_*/Q_*,\qquad M=P_*+Q_*,
 \quad P_*=P_U^aP_V^b,\quad Q_*=Q_U^aQ_V^b .
\]
Modulo \(M\), all the affine maps in the word and their inverses are defined: \(M\) is coprime to \(6\). An affine map of slope \(T\equiv-1\bmod M\) squares to the identity regardless of its translation. Thus the product of two such squares, with one conjugated by an arbitrary invertible affine map, is the identity. This shows the **full integer divisibility** \(M\mid P-Q,C\), without discarding primes that divide a fixed-point denominator.

Here is a useful way to realize the two involutions before reduction. Choose \(k\ge0\) and positive \(u_0,\ldots,u_k\) with sum \(a\). Choose \(k\) positive \(v_1,\ldots,v_k\) with sum \(h\) (take \(h=0\) if \(k=0\)). Put
\[
 G=U^{u_0}V^{v_1}U^{u_1}\cdots V^{v_k}U^{u_k},
 \qquad J=G V^{b-h},\qquad K=U^a V^b .
\]
Require \(h<\min(b,d)\) and \(0<d<b\). Both \(J,K\) have slope \(T\). The second copy of \(J\), followed by \(V^{d-b}\), is the legal block \(G V^{d-h}\).

* **Even \(s=4+2k\).** Use
  \[
      J^2 V^{d-b}K^2 V^{b-d}
      =G V^{b-h}G V^{d-h}\,U^a V^b U^a V^{2b-d}.
  \]
  This is \(J^2\) times a conjugate of \(K^2\). The right-hand spelling has \(8+4k\) positive alternating runs. At \(k=0\), the second \(V\)-length differs from the fourth, so it is not a square. At \(k\ge1\), the first \(U\)-length is \(u_0\), and the corresponding length in the second half is \(u_1\): the midpoint falls two runs into the second copy of \(G V^{d-h}\). Impose \(u_0\ne u_1\).
* **Odd \(s=5+2k\).** Choose an additional \(0<c<a\), and use
  \[
 \begin{aligned}
   &J^2 V^{d-b} U^{c-a} K^2 U^{a-c} V^{b-d}\\
   &\hspace{1cm}=G V^{b-h}G V^{d-h}\,U^c V^b U^a V^b U^{a-c} V^{b-d}.
 \end{aligned}
  \]
  Again this is \(J^2\) times a conjugate of \(K^2\). The legal spelling has \(10+4k\) runs. A literal square would shift by \(s\) runs and swap the two colors, which is impossible. At \(k=0\) the seed's prefix pairs are \((0,2),(1,3),(4,9),(5,7),(6,8)\): the same-sign pairs have ratio \(T\), and the one opposite-sign pair has ratio \(T^2\). The conjugacy identity explains why the signed pairing persists after the graft even though the first two blocks change.

In each spelling \(H\le\max(a,2b)\); more precisely, the odd spelling has \(H\le\max(a,b)\), and the even spelling has \(H\le\max(a,2b-d)\). Since \(Q_*\ge 2^{a+b}\), the odd estimate already gives \(\log M\ge H\log 2\). For the even spelling choose \(a\ge b\): then also \(2b-d\le a+b\), so the same bound holds. 

To count distinct inputs, take \(a\) and \(b\) in fixed disjoint intervals of lengths comparable to \(N\) inside \([N/2,3N/4]\), with \(a>b\). Take \(d\in[b/2,3b/4]\) and, in the odd case, \(c\in[a/4,a/2]\). The \(2k\) free lengths \(u_0,\ldots,u_{k-1},v_1,\ldots,v_k\) can each be chosen in intervals of length comparable to \(N\), below \(N/(16(k+1))\). Choose disjoint intervals for \(u_0,u_1\) if both are free; if \(k=1\), the final \(u_1\) is already larger than \(u_0\). Set \(u_k=a-\sum_{i<k}u_i\). Every run is at most \(N\) (in particular \(2b-d\le 3b/2\); choose the interval for \(b\) below \(2N/3\)). The run tuple recovers all the displayed free parameters. This gives \(\gg N^{3+2k}\) even and \(\gg N^{4+2k}\) odd, as asserted.

For \(s=3\) use a literal cube of \(U^aV^b\); it is not a square and the factor \(P_*^2+P_*Q_*+Q_*^2\) gives the same threshold. The upper bound for every \(s\ge3\) is exactly the published maximal-flat bound, not an inference from this family.

## How the witness was found and what remains

A ten-prefix perfect matching was searched before looking for a word identity. In each color, contract all zero-length prefix edges of the other color, then identify the matched prefix positions. For fixed total length, fixing the clock differences along those chords leaves one additive parameter for each connected component, minus the anchored component. The witness keeps two components in each color; allowing the totals to vary gives four parameters. A normalized clock \((2,2,1,2,1)\) against \((2,1,2,2,1)\), with total 8 in each color and phase modulo 4, supplied the seed above. This is a search heuristic, not a classification of all cancellation flats. Integer checks on 864 formal endpoints (three pairs of valuation words, both parities, \(0\le k\le5\)) gave full divisibility by \(M\) in every case; the affine identity proves it for all parameters.

Archive probes: [S166](../../00-navigation/S166.md) motivated separating equal slopes from potentially different affine lifts; here squaring erases exactly that translation difference modulo \(M\). [S191](../../00-navigation/S191.md) distinguishes physical ports from count-only recurrence; the preserved port here is the two equal-slope blocks, not just the scalar gcd. [S224](../../00-navigation/S224.md) separates first occurrence from persistence; the ten-run witness and the shared graft settle those separately. None is used as an arithmetic implication.

**Next test:** classify all codimension-one strata below the square locus. In particular, determine whether every maximal nonsquare family with only paired prefixes admits a product of two conjugate affine squares after a legal cyclic rerooting, or whether a different root-of-unity order supplies another mechanism. Do not infer an orbit obstruction from a factor of the formal endpoint.
