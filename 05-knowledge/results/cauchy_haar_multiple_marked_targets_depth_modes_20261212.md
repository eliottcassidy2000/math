# Several marked Haar targets: exact depth law and leading obstruction mode

2026-12-12. [Erdős's augmented-column method](erdos_marked_haar_lift_geometric_mixture_20261212.md) treats one target. With several simultaneous targets the correct read is the rank of a projection of the same random finite kernel. In the overdetermined regime this can move the slowest survivor mode away from the \(j=1\) tail, and the exact change is determined by the rank shortfall.

Let \(G\) be Haar \(m\times n\) over a complete DVR with residue field of size \(q\), and \(B\) independent Haar \(m\times\ell\), \(\ell\ge1\). Ask whether every column of \(B\) belongs to the image of \(G\) modulo \(\pi^h\). Write \(x=q^{-1}\), \(N=n+\ell\), \(p=\min(m,N)\), \(g=|m-N|\) and \(d_0=N-p\). For the augmented matrix \([G\mid B]\), let \(K_h\) count the Smith slots with valuation at least \(h\). Define
\[
F_\ell(d)=\prod_{i=0}^{\ell-1}\frac{1-x^{d-i}}{1-x^{N-i}} \quad (d\ge\ell),\qquad
F_\ell(d)=0\quad(d<\ell).
\]
Then the exact simultaneous success probability is \(S_h=\mathbb E\,F_\ell(d_0+K_h)\), using the same Erdős rank chain with initial state \(p\) and gap \(g\). Integral success is exactly \(F_\ell(d_0)\). For \(n\ge m\), that is
\[
 S_\infty=\prod_{i=1}^{\ell}\frac{1-q^{-(n-m+i)}}{1-q^{-(n+i)}}.
\]
For \(n<m\) it is zero.

Indeed, solvability requires the last-\(\ell\)-coordinate projection of the finite kernel to be onto, equivalent to onto reduction over the residue field: lift \(\ell\) independent projected columns and invert their unit minor, giving all specified target basis vectors. The reduced finite kernel, conditional on its dimension \(d=d_0+K_h\), is a uniform \(d\)-plane by right Haar invariance. To compute its surjectivity probability, count instead the chance that a rotated fixed \(\ell\)-plane in the dual has injective restriction to a fixed \(d\)-plane. Select an ordered independent \(\ell\)-tuple in the dual. The total count is \(\prod_i(q^N-q^i)\). Those with independent restrictions number \(\prod_i(q^d-q^i)\,q^{(N-d)\ell}\), because each restriction has \(q^{N-d}\) lifts. Their ratio is \(F_\ell(d)\). Compactness and eventual absorption of \(K_h\) yield the integral result.

**Leading finite-depth tail.** Put \(j_*=\max(1,\ell-d_0)\). Then
\[
 S_h-S_\infty\ \sim\
 [F_\ell(d_0+j_*)-F_\ell(d_0)]\,
 \frac{W_{j_*}(p)}{W_{j_*}(j_*)}\ q^{-j_*(g+j_*)h},
\]
where \(W_j\) is Erdős's explicit eigenfunction. The bracket is positive and lower positive \(K_h\) give zero change. By the conditioned rank-chain law, \(\Pr(K_h\ge j)\) is asymptotic to \(W_j(p)q^{-j(g+j)h}/W_j(j)\). The next \(j\) is exponentially smaller (or absent), so the smallest effective state alone gives the displayed tail. In particular for \(m\ge n+\ell\), one needs **all \(\ell\)** high-valuation slots and \(S_h\) decays at rate \(q^{-\ell(m-n)h}\). When \(n<m<n+\ell\), the high-slot threshold is instead \(m-n\), and the same exponent \(\ell(m-n)\) results. Thus in the overdetermined case \(\ell\) simultaneous columns multiply the exponential rate by \(\ell\), even though the events are not independent.

The result is for the joint affine Haar read, not a sign-palette or an absolute-shtuka claim. It retains the target coordinate space before discarding labels, in the same marked seam and exact-residual archival session.
