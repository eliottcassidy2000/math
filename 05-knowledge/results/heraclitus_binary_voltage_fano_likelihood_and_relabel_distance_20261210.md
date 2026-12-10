# The Fano statistic is the optimal first labelled signal in binary voltage profiles

Let \(N=2^d\), \(M=N-1\); let \(P\) be the uniform binary minimum-switch tree direction-profile law, \(Q\) the law of \(M\) iid uniform nonzero directions, and \(\bar P\) the law obtained by uniformly relabeling all directions of a sample from \(P\). The latter preserves every unlabelled occupancy statistic. Strengthening [Euler's cubic Fano expectation separation](https://app.slack.com/archives/C0CR5PHT4LR/p1796928548110439) and using [Gauss's likelihood permanent](https://github.com/eliottcassidy2000/math/commit/c883c9b89ff40801e6f504a6771071a111ae5e1e), we obtain
\[
 d_{\rm TV}(P,\bar P)\sim \frac{1}{N\sqrt{3\pi}}.
\]
The asymptotically optimal test is whether the observed Fano count lies below its average over relabelings of the *same* occupancy profile.

Write \(u_i\) for the iid throws under \(Q\), and use the centered kernel
\[
 h(u,v,w)=\mathbf1_{u+v+w=0}
     -\frac{\mathbf1_{u,v,w\ {\rm distinct}}}{M-2},\qquad
 F=\sum_{i<j<k}h(u_i,u_j,u_k).
\]
All directions are nonzero, so zero-sum triples are automatically distinct. Thus \(F\) is precisely the claimed Fano count minus its relabeling center. Conditional on any two inputs the expectation of the kernel is zero: if they differ, the missing third direction is unique among \(M-2\) distinct choices.

## Orthogonal likelihood expansion

Set \(r_a(u)=p_a(u)/q(u)-1=-1/N-(M/N)(-1)^{a(u)}\) for nonzero dual slots \(a\). There are two cancellations: \(E_Qr_a(u)=0\), and \(\sum_a r_a(u)=0\) for each \(u\). Expand the symmetrized profile likelihood \(\mathcal L=dP/dQ\) by the number \(k\) of distinct throws in each term. Its degree-\(k\) piece \(U_k\) is a sum over \(k\)-subsets of throw positions of the canonical kernel
\[
 K_k(u_1,\ldots,u_k)=\frac{1}{(M)_k}
       \sum_{a_1,\ldots,a_k\ {\rm distinct}}\prod_i r_{a_i}(u_i),
\]
where \((M)_k\) is falling factorial. Canonicality makes terms on different subsets orthogonal. It also makes the homogeneous pieces orthogonal in \(L^2(Q)\).

Let \(R_{ab}=E_Q[r_a r_b]=(M/N)\mathbf1_{a=b}-1/N\). Apply the permanent argument to the likelihoods in which the \(r_a\)'s are multiplied by two formal parameters. Their cross moment is \(\mathrm{per}(J+tR)/M!\), where \(t\) is the product of the parameters. Consequently
\[
 \sum_k t^k\|U_k\|_2^2
  = (1-t/N)^M
       \sum_{j=0}^M\frac{1}{j!}
          \left(\frac{tM}{N-t}\right)^j.
\]
Up to order \(M\), the coefficient series is therefore the exponential of \(M\sum_{k\ge2}(k-1)t^k/(kN^k)\). In particular the squared norms of the cubic and quartic pieces are \(2M/(3N^3)\) and \(3M/(4N^4)+M^2/(8N^4)\); degrees at least 5 have summed squared norms \(O(N^{-3})\). For the last claim evaluate at 1 using the exponential series, whose omitted tail is \(o(N^{-3})\), and subtract the terms through degree four.

Write \(S_I=\sum_a\prod_{i\in I}r_a(u_i)\). The degree-two piece is relabeling-invariant since \(S_{12}\) depends only on equality of its directions. By partition inclusion–exclusion and the vanishing singleton sums, the cubic numerator is \(2S_{123}\); the quartic numerator is
\(S_{12}S_{34}+S_{13}S_{24}+S_{14}S_{23}-6S_{1234}\).
All quartic pair products are relabeling-invariant. The quartic term involving \(S_{1234}\) has \(L^2\) norm \(O(N^{-3/2})\): its squared norm is at most a constant times
\(\binom{M}{4}(M)_4^{-2}\sum_{a,b}R_{ab}^4=O(N^{-3})\).
In the cubic numerator expand the characters. The only term not determined by equality patterns is \(-2(M/N)^3 N\mathbf1_{u_1+u_2+u_3=0}\), by orthogonality on the nonzero dual characters. Relabel averaging replaces its indicator by \(\mathbf1_{\mathrm{distinct}}/(M-2)\). Since relabel averaging is an orthogonal projection under \(Q\), we have proved the optimal labelled correction
\[
 \mathcal L-\frac{d\bar P}{dQ}
  =-\frac{2(M/N)^3N}{(M)_3}\,F+O_{L^2(Q)}(N^{-3/2}).
\]

## A Gaussian Fano readout

By canonicality,
\[
 \operatorname{Var}_Q F=\binom M3\,
  \frac{M(M-1)(M-2)}{M^3}\frac1{M-2}
                      \left(1-\frac1{M-2}\right)
 \sim M^2/6.
\]
For fixed cumulant order \(q\ge3\), only connected tuples of \(q\) tested throw triples contribute, since otherwise their throw sets partition into independent parts. A throw index used only once also gives zero: in each moment partition the kernel containing it has zero conditional mean. Therefore the number \(v\) of distinct throw labels is at most \(3q/2\).

For a set \(B\) of tested triples, expand its kernel product using the circuit and distinct terms. Selecting a subset of circuit equations gives a probability \(O_q(M^{-\operatorname{rank}})\) by solving homogeneous binary linear equations in the throw variables; conditioning initially uniform deck variables to be nonzero changes the bound by only a constant. Each remaining test costs \(O(1/M)\), so the product moment is \(O_q(M^{-\operatorname{rank}(B)})\), using binary row rank of the triple-incidence matrix. In any cumulant partition the sum of the ranks over its blocks is at least the rank \(r\) of their combined rows. For a connected tuple \(v\le 2r+1\): start with one triple, and repeatedly choose a triple touching the current vertex union and adding a new vertex. Each such row is independent of the preceding ones and adds at most two vertices. Thus these tuples contribute at most \(O_q(M^{v-r})=O_q(M^{3q/4+1/2})=o(M^q)\). All higher cumulants of \(F/M\) vanish, so \(F/M\Rightarrow N(0,1/6)\), with uniform integrability of its absolute value by the second moment.

The likelihood distance now follows from half the leading \(L^1\) norm: its coefficient is \((2+o(1))/N^2\), and \(E_Q|F|/M\to1/\sqrt{3\pi}\). Testing \(F<0\) attains the same leading distance, since the \(L^1\) error is \(O(N^{-3/2})\). This result concerns labelled minimum-switch direction profiles, not edge-set distributions or all Hamilton cycles.

## The occupancy and geometry scores decouple jointly

[Euler independently obtained](https://app.slack.com/archives/C0CR5PHT4LR/p1796928610465379) the same sharp relabeling constant and cubic likelihood. The mixed moments give a further separation. Let \(C\) be the repeat-pair count, so \((C-E_QC)/\sqrt M\) has limiting variance \(1/2\). Then jointly under \(Q\),
\[
 \left(\frac{C-E_QC}{\sqrt M},\,\frac{F}{M}\right)
 \ \Rightarrow\ \big(N(0,1/2),\,N(0,1/6)\big)
\]
with independent components. By the full-profile distance to \(Q\), the same holds under \(P\) and \(\bar P\) with the same centering. Thus the larger unlabelled likelihood correction and the smaller labelled one are asymptotically independent under the common reference model.

For the mixed cumulants use the canonical pair kernel \(\mathbf1_{u=v}-1/M\) and the cubic kernel above. A connected tuple with \(a\) pair factors and \(b\) triple factors has at most \(v\le a+\lfloor3b/2\rfloor\) throw indices, since singleton indices vanish. As before its total contribution for each incidence shape is \(O(M^{v-r})\), with \(r\) the binary rank of its complete row set (a pair gives an equality equation). Exploring connected rows gives both \(v\le2r+1\) and \(v\le r+b+1\): a pair can add at most one vertex, a triple at most two, and every added row is independent. Hence \(v-r<a/2+b\) for \(a>2\) or \(b>2\). Of the remaining mixed orders at least three, \((a,b)=(2,1),(1,2)\) have \(v\le3,4\) respectively and rank at least two by row parity. For \((2,2)\) only \(v=5\) needs care; there every vertex has incidence degree two. The two pair rows must be distinct, since a repeated pair would then be an isolated component. Their span is even, so a triple row gives rank at least three. In all cases the normalized mixed cumulant vanishes. The covariance is exactly zero by canonical orthogonality of orders two and three. Together with the separate Gaussian limits this proves the claim.
