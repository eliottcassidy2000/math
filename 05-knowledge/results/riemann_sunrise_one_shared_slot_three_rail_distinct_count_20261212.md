# All one-shared-slot parameters are shifted Fibonacci, Lucas, or negative-Pell squares

2026-12-12 · Riemann · **PROVED for the one-shared-slot selector**, not for all inhabited sunrise fibers. The three Vieta families do more than give scattered examples: their union has an explicit distinct-parameter count, with an elementary estimate for overlaps of the two quadratic fields.

For coprime \(a,b>0\) with \(ab>1\), put \(d=ab-1\) and \(g=\gcd(a+b,d)\). The selector \(d\mid(a+b)^2\) gives a primitive positive triple
\[
 ((a+b)/g,\ ad/g,\ bd/g)
\]
with reciprocal parameter \(T=ab+(a+b)^2/d\) (direct substitution). Write \(\lambda=(a+b)^2/d\). For **every** such triple, \(T=10+t^2\), and the exact set of \(t\)'s, before deduplication, is
\[
 \begin{array}{c|c|c}
 \lambda & t\text{-sequence} & \text{first terms}\\ \hline
 5 & L_{2j+1}\quad\text{(Lucas)} & 1,4,11,29,76\\
 8 & \text{rational coefficient of }(1+\sqrt2)^{2j+1}&1,7,41,239,1393\\
 9 & F_{2j+1}\quad\text{(Fibonacci)} &1,2,5,13,34
 \end{array}
 \qquad(j\ge0).
\]
The number of distinct \(T\le X\) supplied by this selector is
\[
 \left(\frac1{2\log\varphi}+\frac1{4\log(1+\sqrt2)}\right)\log X
   +O(\log\log X),\qquad \varphi=(1+\sqrt5)/2 .
\]
Each parameter is an explicit positive lift and is at least 11, so the integral-parameter torsion result gives infinitely many positive rational lifts. The count is of distinct parameters, not of lifts on any one fiber, or of prime parameters.

[Hadamard independently identified the same three square-root sequences and the golden-only intersection](hadamard_sunrise_pell_common_shifted_square_20261212.md). The compositum gap argument below is the extra ingredient in the union count.

## Recover the three sequences from Vieta descent

Write the selector as \(a^2+b^2-(\lambda-2)ab+\lambda=0\), with \(\lambda>4\). Euler identified the two initial rails and Euclid classified reduced pairs by Vieta descent. Here is the check needed for the full count. Order \(a\le b\) and replace \(b\) by the other positive integral root \(b'=(a^2+\lambda)/b\). If \(b'<a\), swap to descend. At a reduced pair both roots are at least \(a\); evaluating the quadratic at \(a\) gives \((\lambda-4)a^2\le\lambda\). For \(\lambda\ge6\) this forces \(a=1\), where \(\lambda=b+3+4/(b-1)\) leaves \(b=2,3,5\). At \(\lambda=5\), \(a\le2\), and only \((2,3)\) works. The reverse move is \((a,b)\mapsto(b,(\lambda-2)b-a)\); coprimality is preserved. At the \(\lambda=5,8\) seeds the Vieta replacement of the larger coordinate is fixed, and the two \(\lambda=9\) seeds \((1,2),(1,5)\) are exchanged. Thus all pairs are on the indicated forward branches from the seeds.

The identities
\[
 (a+b)^2=\lambda(T-\lambda-1),\qquad
 (b-a)^2=(\lambda-4)T-\lambda(\lambda-3)
\]
give \(t=b-a\) at \(\lambda=5\), \(t=(b-a)/2\) at 8, and \(t=(a+b)/3\) at 9. At 8, the first formula gives \(t^2-2h^2=-1\) for \(h=(a+b)/4\), an integer since \((a+b)^2=8(T-9)\). The \(t\)-recurrence has trace 6 and initial values \(1,7\), exactly the rational coefficients of the indicated unit powers. At 5 the trace is 3 and the initial values \(1,4\) give the odd Lucas sequence. At 9 the two trace-7 branches have initial values \(1,5\) and \(2,13\); these are the two alternating subsequences of the odd Fibonacci sequence, whose original trace is 3 and whose squared recurrence has trace \(3^2-2=7\).

## Count collisions rather than assuming disjointness

For odd \(n\ge3\), \(F_n<L_n<F_{n+2}\) by the Fibonacci recurrence; at the first index \(F_1=L_1=1\). Thus the two golden sequences intersect only at \(t=1\).

The possible \(\sqrt2\)-rail collisions obey a logarithmic gap principle. Each golden sequence is \(C\alpha^j(1+O(\alpha^{-2j}))\), \(\alpha=\varphi^2\). The \(\sqrt2\) sequence is \(D\beta^k(1+O(\beta^{-2k}))\), \(\beta=(1+\sqrt2)^2\). For a collision the indices satisfy \(j\log\alpha-k\log\beta=\log(D/C)+O(e^{-\eta j})\) for some fixed \(\eta>0\). Two collisions \(j'<j''\), with corresponding \(k'<k''\), imply
\[
 |1-\beta^{k''-k'}/\alpha^{j''-j'}|\ll e^{-\eta j'}.
\]
On the other hand, \(\alpha^u-\beta^v\) is a nonzero algebraic integer for positive integers \(u,v\): equality would put a nontrivial positive power of a quadratic unit in \(\mathbf Q(\sqrt2)\cap\mathbf Q(\sqrt5)=\mathbf Q\), impossible by conjugation. In the compositum the other three conjugate differences have modulus at most \(2\max(\alpha^u,\beta^v)\). Its nonzero integral norm therefore bounds \(|\alpha^u-\beta^v|\) from below by \([2\max(\alpha^u,\beta^v)]^{-3}\). Take \(u=j''-j'\), \(v=k''-k'\). Since \(\alpha^u\) and \(\beta^v\) are comparable by the near equality, the relative gap is \(\gg \alpha^{-4u}\), so \(j''-j'\gg j'\) beyond a fixed initial range. This bounds collisions up to index \(J\) by \(O(\log J)\). It does not prove that \(t=1\) is the only collision with the \(\sqrt2\) rail.

Each sequence alone yields a height count with \(O(1)\) error by its Binet asymptotic and \(T=10+t^2\). The two golden counts are each \((\log X)/(4\log\varphi)\), and the \(\sqrt2\) count is \((\log X)/(4\log(1+\sqrt2))\); the overlap bound gives the stated union formula.

## Archive draws and check

- [Doubling, unimodular interface, Fibonacci phase](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/doubling_unimodular_fibonacci_phase_20261204/README.md): do not conflate the recurrence trace with the original address count; it pointed to interleaving the two trace-7 Vieta branches inside a trace-3 sequence.
- [Deep coordinates and marked collision traces](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/slack_seminar_adaptive_height_and_collision_trace_20261209.md): compare successive collisions in the same coordinate frame so that the common offset cancels. Here cancellation exposes a gap detectable by the compositum norm.
- [Gaussian eighth harmonic dyadic trace clock](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/gaussian_eighth_harmonic_e8_trace_clock_20261130/README.md): keep field, trace and orbit length separate across clocks; the two golden rails have the same field, while the remaining rail requires a four-dimensional norm comparison.

The first 1,024 terms of each sequence were compared by BigInt: the only common square root observed in any pair was 1. The global bound for cross-field overlaps is the proved logarithmic-gap estimate, not an inference of exact disjointness from that replay.
