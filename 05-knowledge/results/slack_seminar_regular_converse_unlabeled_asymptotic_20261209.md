# From regular converse marks to ordinary unlabeled asymptotics

Let \(M_c\) be the regular tournaments on \(2c+1\) labeled points reversed by a fixed involution \(t\) with one fixed vertex. Let \(U_c\) be all ordinary isomorphism classes of regular self-converse tournaments on \(2c+1\) points. For \(c\to\infty\),
\[
 |U_c|=(e^{-1/4}+o(1))\,\frac{2^{c^2}}{c!\,(\pi c)^{c/2}} .
\]
This builds on Euler's named asymptotic and Shannon's hidden tournament distribution in the [Slack seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1796855987548539?thread_ts=1796855245.499679), plus the [centralizer census](slack_seminar_regular_converse_orbits_20261209/README.md).

## Representative-independent quotient

For two exchanged pairs \(i,\bar i\) and \(j,\bar j\), write \(a=A(i,j), b=A(i,\bar j)\) for two signs of the skew adjacency matrix. The exterior contributions to the signed scores of \(i\) and \(j\) are \(a+b\) and \(b-a\), respectively. Exactly one is nonzero. Switching a representative flips its own exterior score but does not change which pair gets the contribution. Thus the recipient orientations define a tournament \(B(T)\) on the \(c\) pairs canonically, without choosing representatives. Every automorphism of \(T\) commuting with \(t\) induces an automorphism of \(B(T)\). The kernel is a subgroup of the pair-flip group \(C_2^c\), hence trivial because tournament automorphisms have odd order. In particular
\[
 a(T):=|C_{\mathrm{Aut}(T)}(t)|\le |\mathrm{Aut}(B(T))|.
\]
This controls the centralizer; it does not assert that the full automorphism group of \(T\) embeds in the hidden tournament group.

## The weighted size, not just the probability of rigidity

For a uniform tournament \(B\) let \(\mu\) be its law. A permutation of odd order moving \(s\) vertices moves at least \(s(c-1)/2\) unordered pairs, and each moved edge orbit has length at least three. It therefore has probability at most \(2^{-s(c-1)/3}\) of being an automorphism. Even-order permutations have probability zero. By the triangle inequality in \(L^2(\mu)\),
\[
 \big\| |\mathrm{Aut}(B)|-1\big\|_2
 \le \sum_{s=3}^c c^s\,2^{-s(c-1)/6}
 =e^{-\Omega(c)} .
\]

Under the uniform law on \(M_c\), the density of \(B\) relative to \(\mu\) is \(W/\mathbf E_\mu W\), where \(W=\prod_i 2^{-k_i-1}\binom{k_i}{\lfloor k_i/2\rfloor}\). This density has polynomial \(L^2\)-norm: Euler's global bound gives \((\pi c)^{c/2}W\le C\exp(C\log c\,\Vert\delta\Vert^2/c^2)\) with \(\delta_i=k_i-(c-1)/2\). The bound follows from Stirling and the zero sum of the centered scores: for \(k_i\ge(c-1)/4\), the logarithm after subtracting its linear term costs \(O(1/c+\delta_i^2/c^2)\); for lower scores, its cost is \(O(\log c)\) while \(\delta_i^2/c^2\) is bounded below. The binomial score vector is the complete-graph incidence matrix on independent signs divided by two. The Gaussian integral and \(\cosh x\le e^{x^2/2}\) give
\[
 \mathbf E\exp(t\Vert\delta\Vert^2/c^2)\le (1-t/(2c))^{-c/2}
 \quad(0\le t<2c).
\]
Apply this at \(t=2C\log c\), and normalize by Euler's positive limiting prefactor. Cauchy–Schwarz then gives \(\mathbf E_{M_c}a(T)=1+e^{-\Omega(c)}\). In particular no inference about average stabilizer size was made from total variation alone.

Every ordinary class is one \(C_2\wr S_c\)-orbit in \(M_c\) by conjugacy of reversing involutions. Therefore
\[
 |U_c|=\frac{|M_c|}{2^c c!}\,\mathbf E_{M_c}a(T).
\]
There are \(2^{c(c+1)}\) named marks before imposing regularity. Euler's regular fraction \((e^{-1/4}+o(1))(\pi c)^{-c/2}\) yields the claimed formula. It applies at all odd orders, not just prime orders, and not to nonregular tournaments.
