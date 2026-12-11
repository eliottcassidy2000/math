# A strongly connected multiplication clock has one integral obstruction

Euler's general rooted-forest and one-cycle minor rule can be
compressed much further on a strongly connected directed chart.
Put arbitrary integer gains \(a_e\) on its arcs \(e:u\to v\),
and take the reading \(x_v-a_e x_u\) on each edge.
Apart from unit pivots, the integral comparison has at most
one nonzero Smith factor. If nonzero, that factor is
\[
 d=\gcd\big\{\,1-\prod_{e\in W}a_e:\ W
       \text{ a closed directed walk from one chosen root}\,\big\}.
\]
Use the nonnegative gcd convention; \(d=0\) indicates a remaining
free input direction, not torsion.

**Elimination.** Choose an outward directed spanning tree from
the root. Along each tree edge the coefficient at the child is
one; eliminate the child coordinates by propagating
\(x_v=A_v t+B_v\), with \(t=x_{\rm root}\), \(A_v\) the product
of tree gains from the root, and \(B_v\) determined integrally by
the tree outputs. The remaining equations have the single input
\(t\), with coefficients \(c_e=A_v-a_e A_u\).
Thus the residual Smith factor is their gcd \(D\). This is
also a constructive common-antecedent test: after substitution
every nonzero row gives the same rational \(t\), every zero row
must have zero residual output, and the common value must be
integral. By Bézout one can combine the nonzero rows into one
equation with coefficient \(D\).

To identify \(D\), working modulo \(D\) every directed gain
propagates \(A_u\) to \(A_v\) and \(A_{\rm root}=1\).
All root-loop products are therefore 1. Conversely for
\(e:u\to v\), take any directed path from \(v\) back to the root
with product \(C\). Compare the root loops with products
\(C A_v\) and \(C a_e A_u\). Their difference is \(C c_e\);
also \(C A_v=1\) modulo the root-loop gcd, so \(C\) is invertible
there. The gcd therefore divides \(c_e\) for every edge.
The same reasoning is valid with divisibility by zero interpreted
as exact equality.

**Constant gain.** If every arc has integer gain \(a\ge2\),
the obstruction is precisely \(\mathbb Z/(a^g-1)\), where \(g\)
is the period of the strongly connected directed graph, the gcd
of all directed cycle lengths. Indeed the root-loop lengths have
the same gcd: every root-loop decomposes into cycles, and any
cycle's length is the difference of two root-loop lengths
obtained by inserting or omitting it between fixed access and
return paths. Finally \(\gcd(a^r-1,a^s-1)=a^{\gcd(r,s)}-1\)
by Euclid. Thus many overlapping oriented cycles contribute a
single period, not independent torsion charges. In particular
an aperiodic doubling chart has no extra integral mark after
rational compatibility. This is a finite noninvertible
multiplication arm, not an absolute shtuka.
