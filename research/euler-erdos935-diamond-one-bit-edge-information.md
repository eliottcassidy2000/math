# One endpoint-distance bit reads a fixed share of the diamond's information

This is a finite readout for the macroscopic component of the nine-probe diamond, not a prime-run result. It extends the [full edge-information law](https://github.com/eliottcassidy2000/math/blob/d1a454bbce97ed233c8506c5d63302b3871d4fad/research/erdos935-diamond-mutual-information-edge-law.md). The symmetry separating the two endpoints is free to forget; the distance to the nearer seam is not.

Let \(T\in(0,1)\) be the normalized total, \(U\in(0,1)\) the split, and \(V=Z\min(U,1-U)\). The joint density relative to \(2t\,dt\,du\) is \(W_Z/m_Z\), where
\[
 W_Z(t,u)=F(1-e^{-Ztu},1-e^{-Zt(1-u)})/F(1,1),\qquad
 F(x,y)=\frac{(x+y)^6}{(1+2x)(2+x)(1+2y)(2+y)(x+2y)(2x+y)}.
\]
Write \(R(w)=F(1-e^{-w},1)/F(1,1)\), \(h(x)=x\log x-x+1\), \(\mathcal J(f)=\mathbb E h(f(T_0))-h(\mathbb E f(T_0))\), and \(T_0\sim\operatorname{Beta}(2,1)\).

**One-bit theorem.** For every fixed \(L>0\), \(B_L=\mathbf1[V\le L]\) satisfies
\[
 I(T;B_L)=\frac{C(L)}Z+o(Z^{-1}),\qquad
 C(L)=2L\,\mathcal J\!\left(t\mapsto\int_0^1 R(Lst)\,ds\right).
\]
Here \(C(L)>0\), it tends to zero at both ends of \(0<L<\infty\), and it attains a positive maximum there. For every \(L\), \(C(L)<C_\infty=2\int_0^\infty\mathcal J(t\mapsto R(vt))\,dv\), the coefficient for the full split. Numerical quadrature (not an optimality certificate) gives \(C(11.33)\approx0.09286\), \(C_\infty\approx0.15229\): this bit alone reads roughly 61% of the leading information. The left/right endpoint label by itself reads exactly zero at every horizon, and appending it to \(V\) adds nothing.

**Proof.** The unnormalized joint \(T\)-density of the \(B_L=1\) event relative to \(2t\,dt\) is \((2L/Z)G_Z(t)\), with \(G_Z(t)=L^{-1}\int_0^L W_Z(t,v/Z)\,dv\). It is bounded uniformly, and for every \(t>0\) tends to \(G_L(t)=\int_0^1R(Lst)\,ds\). The total marginal \(W_{Z,T}\) tends to 1 for \(t>0\); \(m_Z\to1\). The conditional bit probability is \(p_Z(t)=(2L/Z)G_Z(t)/W_{Z,T}(t)\). This is \(O_L(Z^{-1})\) **uniformly in \(t\)**: indeed \(F(x,y)\asymp (x+y)^4\) on the square, and for any \(u\in[0,1]\) the sum \(x+y\) lies between \(1-e^{-Zt}\) and \(2(1-e^{-Zt})\). Hence the ratio \(G_Z/W_{Z,T}\) is bounded, even near the tiny-total corner. For a rare bit with mean \(\bar p_Z\), its mutual information is \(\mathbb E[p_Z\log(p_Z/\bar p_Z)]+O_L(Z^{-2})\) under the actual total marginal: the linear term in the complementary bit cancels. Dominated convergence gives the formula. Reflection \(u\mapsto1-u\) makes the side label a fair coin independent of \((T,V)\).

The explicit function \(R(w)=81(1+x)^6/[64(1+2x)^2(2+x)^2]\), \(x=1-e^{-w}\), is strictly increasing and satisfies \(R(0)=81/256\) and \(1-R(w)=O(e^{-w})\). Strict convexity gives \(C(L)>0\). At small \(L\), \(G_L(t)=R(0)+\tfrac12LtR'(0)+O(L^2)\), so
\[
 C(L)\sim \frac{R'(0)^2}{72R(0)}L^3.
\]
At large \(L\), \(|1-G_L(t)|\ll\min(1,(Lt)^{-1})\), so \(C(L)=O(\log L/L)\). Continuity yields attainment of a maximum. To bound it by the full read, use convexity of \(\mathcal J\) as a functional of \(f\): it is \(\mathbb E[f\log(f/\mathbb E f)]\), jointly convex in \(f,\mathbb E f\) by the log-sum inequality. Thus \(C(L)\le 2\int_0^L\mathcal J(t\mapsto R(vt))\,dv<C_\infty\).

**Finite refinement.** Any fixed bank of distance bands \([a_i,b_i]\) partitioning \([0,M]\), with one remaining outside bucket, has leading coefficient
\[
 2\sum_i(b_i-a_i)\,\mathcal J\!\left(t\mapsto
 \frac1{b_i-a_i}\int_{a_i}^{b_i}R(vt)\,dv\right).
\]
Proof: apply the uniform rare-event expansion separately to each named band; the complement's linear term still cancels. Splitting a band never reduces the coefficient by the same log-sum inequality. For refining meshes on \([0,M]\) this converges to \(2\int_0^M\mathcal J(R(v\,\cdot))\,dv\), by continuity and boundedness; then let \(M\to\infty\). This gives a precise dictionary from a marked seam to a finite read: fold the symmetric copies exactly, and refine the *distance*, not the side.
