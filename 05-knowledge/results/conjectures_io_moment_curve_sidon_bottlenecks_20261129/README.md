# Conjectures.io overnight: two finite-field bottlenecks for additive bases and Sidon extensions

This pass studies [Erdős 1192](https://conjectures.io/problems/erdos1192-erdos-1192) and [Erdős 44](https://conjectures.io/problems/erdos44-erdos-44). These are partial results about particular constructions, not resolutions of either general problem or Lean submissions.

## 1192: a necessary logarithmic number of translated moment-curve labels

The target asks for an integer asymptotic basis of order $r$ with representation counts bounded in square mean. A finite-field analogue would choose $B\subseteq\mathbb F_q^r$ with $rB=\mathbb F_q^r$ and ordered representation energy $\sum_{\mathbf a}(1_B^{*r}(\mathbf a))^2=O_r(q^r)$. Such a local model, even if realized, would still need a global gluing argument. The usual moment curve $M=\{(x,x^2,\dots,x^r):x\in\mathbb F_q\}$ controls collisions by Newton identities but does not cover the group. Can a fixed number of vertical translates fill its holes?

**No.** Let $r\ge2$, $\operatorname{char}\mathbb F_q>r$, and $S\subseteq\mathbb F_q$. Put $B=M+S e_r$ and use $D=rS$ for the sumset with repetitions, $k=|D|$. For each fixed $\varepsilon>0$ and $q$ sufficiently large in terms of $r,\varepsilon$, if $k\le(1/2-\varepsilon)\log_2 q$, then $rB$ is not the whole group. In particular, coverage forces $|S|\gg_r(\log q)^{1/r}$ and energy $\gg_r q^r(\log q)^2$. This rules out this repair at the critical energy scale.

**Proof.** For a prescribed first $r-1$ coordinates in $rB$, Newton identities determine the first $r-1$ coefficients of the polynomial whose roots are the $r$ parameters of the chosen summands. The last ordinary moment determines its constant coefficient with slope $-1/r$; an output last coordinate can come from any label $d\in D$. Choose the common first coordinates to be the ones for $F_u(X)=X^r-r u^{r-1}X$. Let $t$ be deviation of the prescribed last moment from the last moment for $F_u$. For a label $d$ the polynomial to split is
$$
F_u(X)-(t-d)/r.
$$
We only need the necessary test that its discriminant $\Delta_d(t)$ is zero or a square. The roots of the discriminant polynomial in $t$ are its critical values, namely $d+r(1-r)u^r\zeta$ for $\zeta^{r-1}=1$ in the algebraic closure. For $u\ne0$ these $r-1$ values are distinct. The discriminant polynomial has degree $r-1$ (equivalently, take its resultant against the derivative), so it is squarefree. For distinct labels $d,e$, coincident critical values with unequal $\zeta,\xi$ rule out at most $r$ values of $u$ for each pair of roots. Equal roots do not coincide across labels. Thus for $q-1>r(r-1)^2\binom{k}{2}$ some $u\in\mathbb F_q^\times$ makes the $k$ discriminants pairwise coprime.

Let $\chi$ be the quadratic character with $\chi(0)=0$. Expand $2^{-k}\sum_t\prod_{d\in D}(1-\chi(\Delta_d(t)))$. Every nonempty subset gives a nonconstant squarefree polynomial and the [quadratic Weil bound](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/subgraphs-of-the-projective-norm-graph/0E40F7783A6A1E41E4D7285DCEDB6DDB) bounds its character sum by its degree times $\sqrt q$. The empty subset gives $q/2^k$; the others contribute an absolute error at most $(r-1)k\sqrt q/2$ by averaging subset sizes. At most $(r-1)k$ values are roots of any discriminant. Consequently at least
$$
q2^{-k}-(r-1)k\sqrt q/2-(r-1)k
$$
values have every discriminant nonsquare, and so are missing. This lower bound is positive throughout the stated range. Finally $k\le\binom{|S|+r-1}{r}$ and Cauchy–Schwarz gives energy at least $|B|^{2r}/q^r=q^r|S|^{2r}$.

This generalizes the diagnostic idea in the [Pollock moment work](../pollock_morse_moment_bands_20261128/README.md): moments one through $r-1$ fix the coefficient chart and the final output varies along one line. The output obstruction is not that labels miss locally in each separate chart, but that a *common* nonsquare output persists after all the labels are offered. The obstruction does not address other directions of translation, other curves, or stopping at a large subset of residues before integer gluing. In particular it does not rule out the integer conjecture. Compare the distinct positive result of [Pilatte, an asymptotic Sidon basis of order 3](https://arxiv.org/abs/2303.09659).

## 44: exact deletion cost for an external anchor on the parabolic Sidon template

Unlike the [perfect-difference-set extension problem refuted by Alexeev–Mixon](https://arxiv.org/abs/2510.19804), Erdős 44 only asks for near-optimal integer Sidon density after extending a prescribed finite prefix. The following barrier is for a different template, the parabola in an additive finite-field plane.

Let $P=\{(x,x^2):x\in\mathbb F_q\}$ over odd $q$, and prescribe an external point $(u,v)\notin P$. For the augmented set to be Sidon against collisions of the shape
$$
(x,x^2)+(y,y^2)=(z,z^2)+(u,v)
$$
one must delete at least $\lceil(q-1)/4\rceil$ points of $P$. More precisely the exact minimum for this *one collision shape* is $h-\nu(J)$, with the explicit graph $J$ below. Other collision shapes, such as $2(u,v)$, can only add constraints for full Sidonicity.

The parabola itself is Sidon because the first coordinate determines the root sum and the second determines the root product (2 is a unit). For the displayed mixed collision, put $s=x-u$, $t=y-u$, and $\kappa=(u^2-v)/2\ne0$. The equation is equivalent to $st=\kappa$ and $z=u+s+t$. Thus each unordered pair $\{s,t\}$ under involution $s\mapsto\kappa/s$ on $\mathbb F_q^\times$ supplies one obligation to delete at least one of the points indexed by $\{s,t,s+t\}$ after shifting indices by $u$. There are $h=(q-1+\#\{s:s^2=\kappa\})/2$ such obligations. Each point is in at most two: it appears in at most one input pair, and at most one output since $X^2-(s+t)X+\kappa$ determines the unique input pair. Thus the lower bound is $\lceil h/2\rceil$.

Make $J$ have one vertex per obligation and join two vertices if they share a point that can be deleted. Any deletion plan assigns each obligation to one chosen point, grouping at most two; grouped pairs form a matching in $J$, proving the lower bound $h-\nu(J)$. For the upper bound, cover the pairs in a maximum matching by shared points and cover each leftover obligation by any of its points. This proves the identity. Direct each edge from the obligation's output to the obligation whose input pair it belongs to (ignore direction or multiplicity for matching). Each vertex has outdegree at most one, so the underlying simple graph has at most one cycle per component. Where the outgoing edge exists, the output label follows the rational rule $s+t\mapsto (s+t)+\kappa/(s+t)$. In contrast to an arbitrary obstruction hypergraph, this is a functional graph with elementary tree/cycle matching.

This is a finite-field statement and does not carry over to the integer problem without controlling carries. For context, the elementary guarded-block construction reaches the ratio $1/\sqrt 2$ asymptotically for **every** fixed seed: take a near-optimal integer Sidon block of length $L$ from a classical [Singer difference set](https://doi.org/10.1090/S0002-9947-1938-1501951-4), shift it to $[L+N+1,2L+N]$ beyond the old prefix $[1,N]$ (take $L>N$), and eliminate one point from the block for each internal block difference belonging to the positive seed differences. At most $\binom{|A|}{2}$ deletions are needed. The shift separates sums using zero, one, or two new points; within the one-new-point sums the removed differences were exactly the clashes. Thus any $\varepsilon>1-1/\sqrt2$ is attainable by this construction. The hard part is approaching 1 without an entire empty interval of guard space.

## Replay

The standalone Node script checks parabolic deletion against independent brute-force vertex deletion for primes through 17. E.g. at $q=17$, $\kappa=1$, there are nine obligations and the optimum is six, stronger than the crude incidence bound. For $r=3$ it independently enumerates the $p_1=0,p_2=6$ fiber for $S=\{0,1\}$ and verifies the four nonsquare tests against actual noncoverage. At $q=65537$, 3,982 points are excluded by all four character tests and 31,735 are actually missing on the line. The computation is not needed for either theorem.
