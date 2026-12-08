# A tournament relay for Dirichlet GRH

**Status.** Exact tournament encoding and equivalent spectral criterion; not a new proof of the analytic estimate. Alpöge and Claude's announced Dirichlet GRH proof and Sernau's shorter rewriting have independently passed Lean proof checks; see [announcement](https://alpo.ge/remark.pdf) and [Rubinstein's verification reports](https://www.math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/). This is about Dirichlet L-functions, not an automatic result for arbitrary automorphic L-functions.

## What the attached note does, and does not, prove

In *Generalizing The Generalized Riemann Hypothesis*, the radial-amnesia condition is an equivalent formulation of critical-line confinement. For the vertical mirror \(\tau(\rho)=1-\bar\rho\), the normalized mirror-pairing is always exact, even for \(\rho=0.6+it\), paired with \(0.4+it\). But the self norm \(|2^{-\rho}|^2\) has exponent \(-2\Re\rho\) and equals \(1/2\) only at \(\Re\rho=1/2\). The PDF's theorem invoking Alpöge is the source of the needed nonvanishing, not a consequence of mirror closure. This is the same distinction between a named continuation and an automatic fold in the [metagraph forms](https://github.com/eliottcassidy2000/math/blob/9e15d2f8da5dd28e995f54e57b0b668a5c4a1de2/05-knowledge/results/metagraph_walsh_sheet_forms_20261208/README.md).

## A finite tournament with the exact prime transfer

For \(G=(\mathbf Z/q\mathbf Z)^\times\), take input ports \(I_u\) and output ports \(O_v\) indexed by \(G\). For each unit prime power \(n\le X\) and each \(u\in G\), add a relay vertex \(J_{n,u}\). Orient \(I_v\to J_{n,u}\) iff \(v=u\), and \(J_{n,u}\to O_v\) iff \(v=nu\). Reverse the nonmatching edges and complete all remaining comparisons arbitrarily. Tape/port restrictions count only a directed two-edge walk with one vertex in each marked layer. Give its middle vertex weight \(w_n=\Lambda(n)(1-n/X)\). All weights are nonnegative. The resulting marked transfer is the convolution \(K_X=\sum_n w_n P_n\), where \(P_n f(u)=f(nu)\). The tournament is literal; the observable is a weighted marked-walk count, not the unmarked Hamiltonian count of the board.

Characters of \(G\) diagonalize the commuting translations. Their eigenvalues are
\[
A_\chi(X)=\sum_{n\le X}\Lambda(n)\chi(n)(1-n/X).
\]
Write \(P_0\) for projection to constant functions. Then **Dirichlet GRH is equivalent** to
\[
\|K_X-\tfrac{X}{2}P_0\|_{\mathrm{op}}\ll_{q,\epsilon}X^{1/2+\epsilon}
\quad\text{for each }q,\ \epsilon>0.
\]
GRH gives the bound by integrating the [usual conditional estimate on \(\psi(x,\chi)\)](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/17.0_pp_419_451_Conditional_estimates.pdf#page=7). In the reverse direction, for \(\Re s>1\) the Mellin transform of the centered eigenvalue is
\[
\int_1^\infty(A_\chi(X)-\delta_\chi X/2)X^{-s-1}\,dX
=\frac{-L'/L(s,\chi)}{s(s+1)}-\frac{\delta_\chi}{2(s-1)}.
\]
The asserted growth makes the left side holomorphic for \(\Re s>1/2\) (take a smaller epsilon on each compact set). A zero there gives a nonremovable log-derivative pole, since the only centering pole is at 1 and is the principal pole correction. The functional equation for primitive characters completes confinement in the critical strip; imprimitive Euler factors have no zeros there.

There is also an exactly equivalent self-pairing criterion: the squared Hilbert–Schmidt norm of the centered matrix is \(\sum_\chi|A_\chi-\delta_\chi X/2|^2\). For fixed q, the energy bound \(O_{q,\epsilon}(X^{1+\epsilon})\) for all epsilon is equivalent to the operator bound. An off-line zero would force unbounded energy relative to \(X^{2\theta}\) for every \(\theta\) between \(1/2\) and its real part. It cannot be hidden by pairing opposite shifts as in the PDF's unconditional mirror product.

## Exact even/odd port for the existing proof

The [one-sided prime remainder in the Alpöge route](https://www.pmf.unizg.hr/_news/82685/grh.pdf#page=10) has the weight \(\Lambda(n)(1-\eta(n))\) on \(n\equiv1\bmod q\), where \(\eta(n)=(n/d)\) for the auxiliary odd prime d. Use the nonnegative weight \(\Lambda(n)(1/n-1/X)\) in the relay. Duplicate each port onto two sheets. If \(\eta(n)=1\), route straight; if it is −1, route crossed. For \(\eta(n)=0\), route equally to both sheets, each branch with half weight. Separate marked relay vertices implement these alternatives with no conflicting arc. The even sector sees weight 1 and the odd sector sees weight \(\eta(n)\). At the address \(1\to1\), their difference counts exactly
\[
\sum_{\substack{n\le X\\n\equiv1\bmod q}}\Lambda(n)(1-\eta(n))(1/n-1/X).
\]
In particular the ramified term cannot be dropped just because it carries zero sign. Subtract \((\log X)/\varphi(q)\) and the remainder constant \(c_{d,q}\) of the paper to get \(R_{d,q}(X)\). The same relay therefore supplies a positive, signed, and neutral dictionary for the actual upper-bound target \(R_{d,q}(X)\le X^{-1/2+\epsilon}\) at the appropriate moduli and auxiliary primes. The estimate itself comes from the arithmetic theta-lift argument, not from tournament orientation.

## What a replacement proof would have to use

The relay construction works for arbitrary nonnegative input weights. Concentrate a weight of order X on a single residue class and the transfer is a large multiple of a single permutation. Every nontrivial character sees the full mass in absolute value. All sheet and reflection identities still hold. Thus an estimate derived just from the local routing, normality, or the existence of the even/odd split cannot furnish square-root cancellation. A tournament-based proof would need a geometric restriction special to the actual prime-power family: for example, a way to transfer the integral short-versus-long comparison in the known proof to a new, independently bounded path system. This note encodes the exact target and gives a hostile control; it does not exhibit that missing restriction.

Run \`node replay.js\` for a literal 304-vertex instance at q=8,d=7,X=120, the character-sector checks, and a nonzero ramified contribution.
