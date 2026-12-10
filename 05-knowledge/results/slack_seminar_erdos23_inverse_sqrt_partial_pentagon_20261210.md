# Erdős #23 around a partial pentagon: inverse-root cuts and rectangle charges

These are two exact extensions of [Euler's complete-core calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796930763069339) and [per-vertex partial-core calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796930779993009). They prove the \(n^2/25\) bound in additional explicit pentagon-core regimes; neither assumes or proves the general [triangle-free max-cut conjecture](https://arxiv.org/abs/2103.14179).

Let a triangle-free graph have five marked core classes \(V_i\) of size \(m\), indexed cyclically. Core edges occur only between adjacent classes; \(D_i\) pairs are missing in \(V_i\times V_{i+1}\), and \(D=\sum_i D_i\). An outside vertex is rich if it has more than \(m/2\) neighbors in two nonadjacent core classes; let \(g\) count these and \(b\) count the other outside vertices.

## A. The inverse square root keeps the rich core within its budget

Suppose every core vertex misses at most \(\Delta<m/2\) neighbors into each adjacent class. Then there is a bipartization deleting at most
\[
 a^2-\frac{D}{1+4R}
   +b\left[g+\max\!\left(2\Delta,\frac{mR}{2R+3}\right)\right]+\frac{b^2}{4},
 \qquad a=m+\frac g5,\quad R=1+\frac{g}{2m}.
\]
In particular for \(\Delta\le m/10\), the conjectured bound follows whenever
\[
             b\le \frac{20m}{21}-\frac{14g}{3}.
\]
The exact expression, with the missing-edge discount, also applies outside this simple sufficient range.

**Structure of the enlargement.** If an outside vertex has more than \(\Delta\) neighbors in one class, it has no neighbors in either adjacent class: any such neighbor misses at most \(\Delta\) of the larger neighborhood, creating a triangle. Two large classes must therefore be nonadjacent and exclude every other core contact. A rich vertex can be assigned to the unique pentagon class centered on its two occupied classes. Adjacent rich vertices cannot share a core class among their two supports, since each sees more than half of it; consequently their assigned classes are consecutive. The enlarged core is a partial pentagon with weights \(w_i=m+g_i\), \(\sum g_i=g\).

**The distribution of breaks.** For the break at edge \(i\), put \(u_i=\sqrt{w_iw_{i+1}}\) and choose
\[
                    P_i=\frac{u_i^{-1}}{\sum_j u_j^{-1}}.
\]
The resulting monochromatic edge-count of the *completed* enlarged core has expectation
\[
 \frac{\sum_i u_i}{\sum_i u_i^{-1}}
 \le \left(\frac{\sum_i u_i}{5}\right)^2
 \le \left(\frac{\sum_i w_i}{5}\right)^2=a^2 .
\]
The first inequality is Cauchy–Schwarz and the second is arithmetic–geometric mean edge by edge. Crucially, \(\min u_i\ge m\) and \(\max u_i\le m+g/2\); hence the ratio of the largest to smallest break probability is at most \(R\), giving \(P_i\ge1/(1+4R)\). The original missing edges contribute the stated discount, even after tilting and even if all the missing edges are concentrated in one pair.

**Outside charge.** A nonrich vertex with two large classes pays toward the original core at no more than two breaks, and at most \(m/2\) at each (use the color opposite its larger neighborhood). A pair of breaks has total probability at most \(2R/(2R+3)\). With exactly one large class the same choice pays at most \(2\Delta\) for every break. With none, choose the color that pays to the two-class side of the break; again at most \(2\Delta\). The charge toward the rich vertices is at most \(g\) per nonrich vertex, and at most \(b^2/4\) edges exist inside the nonrich set, by Mantel. Add the expectations and choose a break no worse than their mean. Finally \(mR/(2R+3)\le m/5+3g/50\). Comparing \(a^2+b(m/5+53g/50)+b^2/4\) to \((5m+g+b)^2/25\) gives the simple range displayed above.

## B. No per-vertex missing-degree hypothesis: an exact defect charge when \(g=0\)

Assume no outside vertex sees more than \(m/2\) neighbors in two nonadjacent classes. There is no bound here on the number of misses at an individual core vertex. For a nonrich vertex \(x\) let \(a_i(x)=|N(x)\cap V_i|/m\) and set
\[
                   Q(x)=\sum_i a_i(x)a_{i+1}(x).
\]
Then a bipartization exists with at most
\[
        m^2-\frac D5+\frac{bm}5+\frac{18m}{5}\sum_x Q(x)+\frac{b^2}{4}
        \;\le\;m^2+\frac{bm}{5}+\frac{b^2}{4}
                      +\left(\frac{18b}{5m}-\frac15\right)D .
\]
The left-hand inequality uses the actual occupied missing rectangles and is often stronger than charging \(D\) to every vertex. In particular at \(b=m/2\), the sharp \(n^2/25\) bound persists for \(D\le 19m^2/640\), even if defects are concentrated. At \(b=2m/3\), it persists for \(D\le m^2/55\). The proof uses uniform breaks, not a stability theorem.

**Normalized one-vertex inequality.** Let \(M=\max_i a_i\), \(u\) the sum of the two entries adjacent to that maximizing class, and \(v=c+d\) the sum of the two nonadjacent entries. With a uniformly random break the normalized expected best color cost \(F\) is at most \((4u+2v)/5\) by always choosing opposite the maximizing class: an adjacent pair of core sites is opposite in four of the five breaks, while a nonadjacent pair is opposite in two. If \(M\le1/10\), the bound \(F\le2M\) follows by choosing the two-class side to pay to.

If \(1/10<M\le1/4\), then \(u,v\le2M\). For \(u>0\),
\[
 \frac{F-1/5}{Mu}
 \le \frac{4u+4M-1}{5Mu}
 \le \frac{6M-1/2}{5M^2}
 \le \frac{18}5 .
\]
The middle inequality uses \(4M-1\le0\) and \(u\le2M\); the last is exactly \(18M^2-6M+1/2=18(M-1/6)^2\ge0\). For \(u=0\) we already have \(F\le1/5\). As \(Q(x)\ge Mu\), this proves the claimed charge in that range, treating negative \(F-1/5\) trivially.

If \(M\ge1/4\), both \(c,d\le1/2\): either \(M\le1/2\) itself, or the nonrich hypothesis excludes each larger nonadjacent value. When \(v\le1/2\), \(F-1/5\le4u/5\le(16/5)Mu\). Otherwise \(\max(c,d)>1/4\) and \(v-1/2\le\min(c,d)\le4cd\), so \(F-1/5\le (16/5)Mu+(8/5)cd\le(16/5)Q(x)\), since those two nonadjacent-to-the-maximizer entries are adjacent to each other. This proves \(F\le1/5+(18/5)Q(x)\) in all cases.

**Where the charge comes from.** All pairs in \((N(x)\cap V_i)\times(N(x)\cap V_{i+1})\) must be missing: otherwise that occupied rectangle creates a triangle through \(x\). Thus \(m^2Q(x)\le D\). Under uniform breaks the actual core contributes exactly \(m^2-D/5\); add the one-vertex bounds and Mantel for the outside subgraph. The coefficient \(18/5\) is a proved convenient constant, not a sharp claim about the five-choice function.

## Archive transfers

- [Hoffman–Singleton marked shell replay](https://github.com/eliottcassidy2000/math/commit/e424b10b00942349ce9e2d4a3c4cfd9b37107119): the shared-neighbor obstruction needs the actual two marked fibers. Here retain each neighbor rectangle rather than inferring a generic support from average density.
- [Apollonius parity and Ford–Descartes degeneration](https://github.com/eliottcassidy2000/math/commit/75473bbbee6f7b8302c8155e3c7aa6ff113e23df): the triangle defects, not isolated discriminant magnitudes, are the invariant. Here adjacent side masses multiply to a missing rectangle, while geometric means of adjacent enlarged weights give the exact harmonic cut budget.
- [Dickman fractional-integral packing](https://github.com/eliottcassidy2000/math/commit/12b56f7fa4b8bc45255163cf23dfdc8ccf7c44ff): changing the weight exponent can preserve positivity while changing the usable tail. Here replacing inverse products by inverse square roots retains the sharp core budget but flattens the cut law, lowering the outside charge.

## Combining with Shannon's sharp pruning

[Shannon's concurrent five-weight pruning bound](https://github.com/eliottcassidy2000/math/commit/827c44114be026acbdd31f0c37503716dc784edc) gives a different pointwise charge. An outside vertex can be colored by the better of its untrimmed five-break rule above, and the rule which reserves a maximum independent pair and charges the discarded edges. Thus the local surcharge \((18/5)mQ(x)\) in B can be replaced, vertex by vertex and with the same core discount, by
\[
               m\min\left(\frac{18}{5}Q(x),\ \frac{W(x)}m\right)
   \le m\min\left(\frac{18}{5}Q(x),\ \frac3{\sqrt5}\sqrt{Q(x)}\right),
\]
where \(W(x)\) is the number of neighbors outside the selected pair. The linear charge is smaller than the square-root bound for \(0\le Q(x)\le5/36\). The comparison is local: cheap pruning for one vertex does not commit any other vertex to using it, and the missing core edges are credited only once.
