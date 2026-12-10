# Dense finite seed tomography with optimal logarithmic-precision patterns

December 10, 2026. This complements the [sparse adaptive decoder](harmonic_finite_seed_sparse_contact_tomography_20261210.md) and [Euler's single-pattern high-precision code](https://app.slack.com/archives/C0CR5PHT4LR/p1796874284937039). At the opposite, logarithmic-precision end, there is a nonadaptive protocol with the information-theoretic number of patterns. Each pattern is a **single physical seed set**; it does not need to suppress seeds differently for different observed roots.

Let the hidden board be a simple hypergraph on \(n\) named vertices, with edge sizes between 2 and a fixed \(r\ge2\). Each pattern seeds a deterministic set. Independently retain every edge with the same fixed probability \(c=n^{-O_r(1)}\), and read the separate reach probabilities at **unseeded** roots. Then
\[
 \boxed{\quad O_r(n^{r-1}/\log n)\text{ shared patterns and }
                 O_r(\log n)\text{ bits per scalar suffice.}\quad}
\]
Both orders are optimal in combination, since there are \(2^{\binom nr}\) possible pure \(r\)-uniform boards and each pattern produces at most \(n\) scalars. This is a simultaneous rooted observation problem. The classical [additive-query hypergraph problem](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.STACS.2010.2496) instead reads a single whole-board count per query.

## Integer decoding at one thinning level

Write \(A\) for the unseeded set. For \(v\in A\), let \(D_v(A)\) be the number of edges through \(v\) meeting \(V\setminus A\). If the board has at most \(M_0\) edges, the reach probability \(P_v(A)\) satisfies
\[
 |P_v(A)-cD_v(A)|\le 2 M_0^2c^2 .
\]
Indeed a single retained edge can hit a seed iff it is one of the counted edges. The probability of at least two retained edges and the Bonferroni correction to the union of directly hitting edges are each at most \(M_0^2c^2\). Choose \(c=1/(32(M_0+1)^2)\), with \(M_0=\sum_{j=2}^r\binom nj\), and record probabilities to absolute error \(\le c/8\). Dividing by \(c\) and rounding recovers \(D_v(A)\) exactly. This bound is polynomial in precision even for worst-case dense boards.

## One coin-weighing family works after every root's mask

There are \(m=O(n/\log n)\) subsets \(W_1,\ldots,W_m\) of \(V\) such that for every root \(v\), the subfamily \(W_j\ni v\) detects all binary vectors on \(V\setminus\{v\}\), even with a binary intercept. More precisely, it detects \((b,x)\in\{0,1\}\times\{0,1\}^{V\setminus\{v\}}\) from \(b+\sum_{i\in W_j\setminus\{v\}}x_i\), and it also does so from \(b+\sum_{i\notin W_j}x_i\).

Proof: choose independent fair bits for the \(m\times n\) incidence array of the \(W_j\)'s. For each \(v\), with probability \(1-e^{-\Omega(m)}\) there are at least \(m/3\) rows containing \(v\). Condition on these row indices for that root; every other column is still independent fair bits in those rows. A possible difference of two binary reports has \(l\) nonzero coordinate differences in \(\{-1,+1\}\). For \(l=0\), a nonzero intercept difference is never missed. For \(l>0\), the probability of a miss in one retained row is at most \(\min(1/2,C/\sqrt l)\), uniformly in the intercept: flipping bits on the negative coordinates turns their signed sum into a shifted binomial. The complement version has the same bound. There are at most \(3\binom nl2^l\) candidate differences at size \(l\). For \(l\le n/(\log n)^2\) their total is \(\exp(o(n/\log n))\), overcome by \(2^{-m/3}\). For \(l\) larger, the miss probability is \(O(\log n/\sqrt n)\), so a sufficiently large constant in \(m=C_0 n/\log n\) beats all \(3^{n+1}\) differences. Union-bound over both versions and all \(n\) roots. This proves existence of one common deterministic family; an exhaustive decoder suffices for the stated query bound, which is not a claim about decoding time.

## Recover all arities with shared seed sets

Work downward in the number \(h\) of mates of a rooted edge, starting at \(r-1\). When at level \(h\), subtract the already reconstructed larger-edge contributions from each integer \(D_v(A)\). Denote the remaining value \(D_v^{\le h}(A)\).

For \(h\ge2\), run the following common patterns for every \((h-1)\)-set \(U\), every \(J\subseteq U\), and each base row \(W_j\):
\[
                  A=J\cup(W_j\setminus U).
\]
Use this family at root \(v\notin U\) only in the rows \(W_j\ni v\). The root then really is unseeded in **all** \(J\)-patterns used for that row. Take the negative alternating sum over \(J\). The unknown rooted degree cancels because \(U\ne\varnothing\). The remaining containment sum retains exactly those contacts whose mate set contains \(U\) and lies in \(U\cup W_j\). Such contacts have mate set either \(U\) itself or \(U\cup\{i\}\) for one \(i\notin U\cup\{v\}\). Thus the alternating readout is
\[
 \mathbf 1_{\{U\cup\{v\}\text{ is an edge}\}}
   +\sum_{i\in W_j\setminus(U\cup\{v\})}
       \mathbf 1_{\{U\cup\{v,i\}\text{ is an edge}\}}.
\]
The coin-weighing intercept is deliberate: the still-unknown smaller contact does not require a separate privileged-root baseline pattern. Decode the mate-extension vector from the rows containing \(v\); the coordinates in \(U\) are simply set to zero. Repeating over \(U,v\) recovers all size-\((h+1)\) edges.

At \(h=1\) no alternating read is needed. Use \(A=W_j\) and roots \(v\in W_j\); what remains is the ordinary neighbor count in \(V\setminus W_j\), recovered by the complement version of the same coin family. This last step also covers \(r=2\) and never needs a separate per-root degree query. All patterns for all levels can be chosen and measured at the beginning; only the subsequent degree subtractions are ordered. The total is
\[
 O(n/\log n)\left(1+\sum_{h=2}^{r-1}2^{h-1}\binom{n}{h-1}\right)
   =O_r(n^{r-1}/\log n).
\]

In this precision regime a pattern can give many integer readings at once, but seeing every root is not the same as seeding it. The row-masked detector and the intercept are what prevent a hidden extra factor of \(n\) or \(\log n\) in the measurement budget. This does not contradict the Boolean-type blind spaces: here patterns separate named vertices within a type rather than assigning one common seed rate to the entire type.
