# The first unordered ghost packet has a single prime-power clock test

This simplifies [Gauss's affine orbit-and-trace test](https://app.slack.com/archives/C0CR5PHT4LR/p1796914632248829) at the first packet size. Let the characteristic be \(p\), \(Q=p^f\), and assume at least one missing positive index. Let \(g\) be the prime-to-\(p\) part of their gcd. There are exactly \(p\) roots, counted with multiplicities; the unordered tuple is required to be \(\mathbb F_Q\)-rational. The missing ghost constraints are that all positive multiples of each missing index vanish. We ask for \(G_r\ne0\).

**The exact condition** is that some prime \(q\) with \(a=v_q(r)+1\) satisfies
\[
q^a\mid g
\qquad\text{and}\qquad
\operatorname{ord}_{q^a}(Q)\le p.
\]
It is enough to test these single critical prime powers: no search through affine shifts, choices of several orbits, or individual trace cancellations is necessary. If the cut passes, a witness consists of one orbit of roots of unity and enough copies of 1 to reach \(p\) roots. For split roots the same criterion uses order exactly 1. For \(p=2\), order at most 2 gives the already observed \(Q-1\) or \(Q+1\) condition (an odd prime power dividing \(Q^2-1\) divides one of those factors).

## Rational centering kills all affine shifts

The standard power-sum grouping says that for each missing \(b\), each nonzero common \(b\)-power fiber must have size divisible by \(p\): applying all powers of the distinct nonzero fiber values gives an invertible Vandermonde after cancelling one nonzero factor on each column. Conversely the multiplicity condition is sufficient. If the measured ghost is nonzero, there is a nonzero root. At size \(p\) all roots must lie in its same nonzero fiber for every missing index. Thus the tuple lies in \(z\mu_g\).

Choose \(\zeta\) primitive of order \(g\). Frobenius stabilizes the tuple, hence its coset and some affine action \(j\mapsto Qj+c\) on its labels \(\alpha_i=z\zeta^{j_i}\). But the barycenter \(m=p^{-1}\sum_i j_i\bmod g\) exists because \(p\nmid g\), and the Frobenius invariance of the multiset forces \(Qm+c=m\). Replacing \(z\) by \(z\zeta^m\) therefore makes the center \(\mathbb F_Q\)-rational, and leaves only the ordinary multiplication clock \(j\mapsto Qj\). Equivalently a stable size-\(p\) packet in a prime-to-\(p\) torsor always has a rational center by taking its centered product. Multiplication by that nonzero rational center does not affect ghost nonvanishing.

## One orbit suffices, and its existence is arithmetic

For a Frobenius orbit \(O\subset\mu_g\) with length \(L\), put
\[
\delta(O)=\sum_{u\in O}u^r-L\quad\text{in characteristic }p.
\]
Any invariant multiset of size \(p\) has ghost equal to the sum of its orbit discrepancies with multiplicity, since its total length is zero in the field. So some orbit of length at most \(p\) has nonzero discrepancy. Conversely any one such orbit can be padded by \(p-L\) copies of 1. If its points have order \(n\), then \(n\nmid r\) and \(L=\operatorname{ord}_n(Q)\le p\). Choose a prime with \(v_q(n)>v_q(r)\); its critical power \(q^a\) divides \(n\) and its clock divides \(L\). This proves necessity.

For sufficiency use \(n=q^a\) given by the criterion and \(L=\operatorname{ord}_n(Q)\). On \(\mu_n\), examine
\[
P(X)=\sum_{i=0}^{L-1}X^{rQ^i}-L
\quad\bmod X^n-1.
\]
If \(L<p\), the constant coefficient is \(-L\ne0\) because \(n\nmid rQ^i\). If \(L=p\), the order of \(Q\bmod q\) is also \(p\): the kernel of reduction from units mod \(q^a\) to units mod \(q\) is a \(q\)-group and \(q\ne p\). Since \(v_q(r)=a-1\), all \(p\) exponent residues \(rQ^i\bmod n\) are then distinct; \(P\) is again nonzero. As \(X^n-1\) is separable, some \(u\in\mu_n\) has \(P(u)\ne0\). If its true orbit length is \(L'\mid L\), then \(P(u)=(L/L')\delta(O)\); in particular \(\delta(O)\ne0\). Pad that orbit with 1 as above. All points share every missing power because \(n\mid g\), so this is a witness in the prescribed radical fiber.

This is an exact reduced finite-field witness at the first packet size. Higher packet budgets can use several overlapping missing-power fibers; the centering argument is not a classification of that regime.
