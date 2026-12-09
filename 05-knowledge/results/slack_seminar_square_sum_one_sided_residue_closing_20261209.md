# Square-sum closing needs residue coverage on only one side

[Euler's residue-and-height test](https://app.slack.com/archives/C0CR5PHT4LR/p1796859045874479?thread_ts=1796855245.499679) has a simpler one-sided consequence. For positive \(\alpha,\beta\), there is a fixed modulus \(M\) such that, for sufficiently large \(N\), any sets \(A,B\subseteq[1,N]\) satisfying
\[
 |A\cap(r\bmod M)|\ge \alpha N/M\text{ for every }r,\qquad |B|\ge \beta N
\]
have \(\gg \alpha\beta N^{3/2}\) ordered square-sum edges between them. Neither side needs height equidistribution, and \(B\) has **no** residue condition. More generally an explicit residue mass test suffices even if some classes are empty.

This is a closing criterion for an independently produced endpoint rectangle, not a resolution of arbitrary prescribed endpoints. The unrestricted square-sum graph already has Hamilton paths for all \(N\ge25\) and Hamilton cycles for all \(N\ge32\), by [Gerbicz's constructive proof, recorded by Gerbicz](https://oeis.org/A090461). The target here is robustness of marked extension/closing operations.

## Drop heights in the lower bound, not in the approximation

Let \(a_r=|A\cap(r\bmod M)|/N\), \(b_s=|B\cap(s\bmod M)|/N\), and \(\rho_M(t)=\#\{z\bmod M:z^2=t\}\). For any \(\varepsilon>0\) choose the modulus and interval partition from the residue-and-height approximation, with uniform error \(\varepsilon N^{3/2}\) (absorb the finitely many cell asymptotics and loops in that budget). The normalized kernel for each height pair is \(1/(2\sqrt{x+y})\ge1/(2\sqrt2)\) across the whole square \([0,1]^2\). Since the cell densities are nonnegative, discard the height structure **only at this step**. The resulting bound is
\[
 N^{-3/2}e(A,B)\ \ge\
 \frac{1}{2\sqrt2}\sum_{r,s}\rho_M(r+s)a_r b_s-\varepsilon .
\]
Indeed sums over the height cells, with their lengths and density factors, recover \(Ma_r,Mb_s\); these cancel the \(M^{-2}\) cell factor. This is a residue-only sufficient test for a macroscopic rectangle. It is not an assertion that height is irrelevant to the exact count.

Now \(\sum_r\rho_M(r+s)=M\) for every \(s\), by counting all possible square roots once. Hence full residue coverage on \(A\) gives \(\sum_r\rho_M(r+s)a_r\ge\alpha\) for every \(s\). Summing against \(b_s\) and choosing \(\varepsilon<\alpha\beta/(4\sqrt2)\) proves the assertion. More generally one may directly require a lower bound on \(\sum_r\rho_M(r+s)a_r\) only for those \(s\) with significant \(B\)-mass.

## Consequence for marked rotation families

Suppose \(A_N\) has asymptotic density \(\alpha>0\) and is equidistributed modulo each fixed integer. Then all but \(o(N)\) vertices have at least \((\alpha/(2\sqrt2)-o(1))\sqrt N\) neighbors in \(A_N\) in the precise liminf sense: for each fixed \(\eta>0\), the number with fewer than \((\alpha/(2\sqrt2)-\eta)\sqrt N\) such neighbors is \(o(N)\). If a positive-density low-degree set \(B_N\) survived on a subsequence, choose the major modulus for an error small compared with \(\eta |B_N|/N\). Equidistribution of \(A_N\) at that fixed modulus and the inequality above contradict the degree cap.

This narrows the arithmetic handoff: prove one-sided residue coverage for one linearly large marked endpoint family, or prove that a nonrectangular rotation relation contains a rectangle with a positive weighted residue score. Counting endpoints alone cannot do either. Gerbicz's existence result does not prescribe such marked families.
