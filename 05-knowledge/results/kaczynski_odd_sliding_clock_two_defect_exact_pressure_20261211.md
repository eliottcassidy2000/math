# Two odd sliding-clock defects exclude one another at an exact distance

2026-12-11. This extends the [critical-cycle rigidity](hadamard_sliding_clock_long_report_critical_rigidity_20261211.md), Euclid's single-defect move, and [Riemann's two-term entropy](riemann_odd_sliding_clock_frontier_exact_two_term_entropy_20261211.md). It does not approximate the full unweighted matching spectrum.

Write \(m=2q+1,\ D=m-2\ge3\). At minimum total report count use the partial-matching transfer with weight \(z\) on a longest omission (distance \(D+1\)). For periodic length \(L\), write \(M\) for the number of longest omissions and \(c=qL-DM\) for the defect. For every \(L=KD+4\) with \(K\ge2\), the **exact marked cyclic census at defect two** is
\[
 \#\{c=2\}=\frac{L(K-1)}2 .
\]
Here the time coordinate 0 is fixed but need not be anomalous; this is a trace census, not a count of finite paths with independent boundaries. No defect-two cycle exists in other length residues. Its two defects are precisely two gaps of length two. In the cyclic order obtained by stepping by \(D\), the two starts are separated by a distance \(b\) satisfying
\[
 h<b<L-h,\qquad h=(L-K)/2.
\]
In particular these defects cannot be independently placed in the natural \(D\)-step coordinates even asymptotically. The pressure and entropy expansions are, at every fixed odd width,
\[
\begin{aligned}
 \log\lambda(z)&=\frac qD\log z+\frac{x}{D}-\frac{D+4}{2D^2}x^2+O_D(x^3),\qquad x=z^{-1/D},\\
 H(\delta)&=D\delta[\log(1/\delta)+1-2\log D]
              -\frac{D^2(D+4)}2\delta^2+O_D(\delta^3).
\end{aligned}
\]
Here \(\delta\) is the deficit of omission density below \(q/D\), and \(H\) counts nats per shift. The coefficient of \(\delta^2\) is \(-63/2\) at width five.

## Exact defect-two classification

A periodic canonical matching walk can be repeated to make all its colors periodic. Equivalently, track only the successor gaps \(g_i\), which are already \(L\)-periodic. There is one incoming edge at each site, all gaps are at most \(D+1\), and any two consecutive gaps on one path sum to at least \(D+2\). The sum of adjacent-pair excesses above \(D+2\) is \(L\) (as in Hadamard's critical calculation). Thus
\[
 2c=D\,\#SS + \sum_{\text{outside }LL}(g+g'-(D+2)),
\]
where \(S\) means a short gap, anything below \(D+1\). At defect two there are no \(SS\): for \(D\ge5\) the first term alone excludes one; for \(D=3\), two are impossible and an isolated one adds at least \(D\) more from its two neighboring mixed pairs. Now \(c=\sum_{\text{short }g}(g-1)\). The options are a single length-three gap or two length-two gaps.

Let \(u_i\in\{0,1\}\) indicate a short start. Moving the incoming endpoint of a short gap at \(a\) from \(a+1\) to \(a+g\) gives
\[
 u_j-u_{j-D}=\sum_{\text{anomalies }a}(\mathbf1_{j=a}-\mathbf1_{j=a+g_a-1}).
\]
The length constraint is \(L=KD+4\) because \(2q\equiv1\pmod D\). In \(D\)-step coordinates \(j=kD\bmod L\), let \(s=D^{-1}\pmod L\) in \(1,\ldots,L-1\). Since \(Dh\equiv2\pmod L\), either \(s=h/2\) or \(s=(L+h)/2\). A short start in these coordinates cannot land on any short start after \(g s\). At \(K\ge2\), \(h<L/2\), and \(h>(L-h)/2\), since \(3h-L=(D-3)K/2+2\).

* A single length-three gap at 0 gives the short-start interval \([0,h)\) in step coordinates. If \(s=h/2\), the ordinary short start at 1 lands at \(1+s<h\) (this case at \(K\ge2\) has \(h\ge4\)). If \(s\) is large, set \(t=L-s=(L-h)/2\); the ordinary short start at \(t\in[1,h)\) lands at 0. Both are impossible.
* If the anomalies are at 0 and \(b\) and \(s=h/2\), the binary solution has short starts \([0,s)\cup[b,b+s)\) on the circle. Indeed, summing the two corresponding interval indicators solves the difference equation and has mean \(h/L\), fixing the constant. The intervals must be disjoint. Hence \(s\le b\le L-s\). For ordinary unit jumps, \(s\le b<2s\) is impossible: a nonzero start of the first interval maps into the second (at \(b=s\), use start 1, since \(s\ge2\)). Exchanging anomalies also rules out \(L-2s<b\le L-s\). At \(b=2s\) or \(L-2s\) one anomalous jump lands on the other anomaly. Strictly between these endpoints ordinary and anomalous jumps all land outside the short starts.
* If \(s\) is large, the long starts instead form the two disjoint intervals \([-t,0)\) and \([b-t,b)\), with \(t=L-s\). The short intervals are \([0,b-t)\) and \([b,L-t)\) (after representing \(t\le b\le L-t\)). Each must have length at most \(t\): otherwise the ordinary start \(t\) units into that interval jumps back to its beginning. This gives \(h=L-2t\le b\le2t=L-h\). At each boundary one anomalous jump lands on the other anomaly. In the strict interior the length-two jumps land in long intervals: the jump from 0 lands at \(h\in[b-t,b)\) since \(h>t\) and \(b<2t\); the other follows by exchanging starts. Unit jumps also land in long intervals by the bound on short-interval sizes.

Conversely these solutions give the required omitted-path cover: the displayed recurrence ensures one incoming edge everywhere; no short jump meets another short start; the other adjacent gap pairs have sum at least \(m\). The mean outgoing gap is \(((D+1)L-Dh+2)/L=q+1\), so the number of bi-infinite paths (crossings of any cut) is \(q+1\). They define a unique canonical matching tape by restriction to windows. For each choice of a first anomaly there are \(L-2h-1=K-1\) choices of the second, and each resulting indexed tape is counted twice. This includes tapes of smaller primitive period if any; trace does not discard them.

## Recovering pressure without diagonalizing the transfer

Normalize the marked transfer by \(z^{-q/D}\), and use Hadamard's integer potential to conjugate it into a polynomial matrix \(B(x)\) whose edges have monomials \(x^{q-D\ell+p_i-p_j}\), where \(\ell\) marks a longest edge. Thus \([x^c]\operatorname{tr}B(x)^L\) is precisely the marked cyclic census. The zero graph has one directed cycle of length \(D\), so at zero the nonzero eigenvalues are the \(D\) simple roots of unity; the branch at 1 is \(\mu(x)\). For a primitive \(D\)th root \(\omega\), \(B(\omega x)\) is diagonally similar to \(\omega^q B(x)\). The simple branches are therefore \(\omega^{qj}\mu(\omega^{-j}x)\). All other eigenvalues tend to zero and do not contribute to the second Taylor coefficient of the trace for arbitrarily large \(L\) (for example use the finite matrix characteristic polynomial, giving \(O(|x|^{1/n})\) at zero for its small roots, with \(n\) the matrix size).

Write \(\log\mu=x/D+\beta x^2+O(x^3)\), using the already established one-defect count. Summing the simple branches at \(qL\equiv2\bmod D\) gives
\[
 [x^2]\operatorname{tr}B(x)^L=DL\beta+\frac{L^2}{2D}.
\]
Equating to \(L((L-4)/D-1)/2\) gives \(\beta=-(D+4)/(2D^2)\). Finally \(\delta=x(\log\mu)'/D\), so \(x=D^2\delta+O_D(\delta^2)\). In \(\log\mu(x)-D\delta\log x\), the adjustment of \(x\) from \(D^2\delta\) cancels at second order in the first-order-plus-log terms. The \(\delta^2\) coefficient is consequently \(D^4\beta\). This Legendre calculation gives the upper and lower entropy: for sufficiently small positive \(x\), the continuing positive branch is Perron and its component is aperiodic (the critical cycle and the cost-one return have coprime periods). Perron tilt on that finite component realizes the tilted density; the matching transfer on the other components contributes no larger rate.
