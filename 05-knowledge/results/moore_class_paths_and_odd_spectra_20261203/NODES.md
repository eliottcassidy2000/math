# Which endpoints can a Moore-compatible path use?

Use the common reading of the two triangular halves in the [diagonal atlas](../moore_diagonal_tiling_atlas_20261203/README.md). A graph on $n$ sites gives a tournament on $n+1$ positions. For a graph ordering $v_0,\ldots,v_{n-1}$, start with the forward order and reverse $i\to j+1$ exactly when $i<j$ and $v_iv_j$ is an edge. The displayed positions form a directed Hamilton path. In a fixed unmarked tournament, a *compatible* path is a spanning directed path whose decoded graph is the chosen Moore isomorphism type.

## Three possible starts, three possible finishes

**PROVED.** For a diameter-two Moore graph of degree $d\ge3$ and order $n=d^2+1$, every compatible path starts at a tournament vertex of maximum outdegree $n-d$ and ends at one of minimum outdegree $d$. There are at most three maximum-score vertices and at most three minimum-score vertices. If the three maximum-score positions are $0,i,k$ in increasing order, then $i=1$ or $i=k-1$. Reversal gives the corresponding suffix condition. The bound three is attained at each end separately by placing a graph path on three sites at that end.

Write $l_j$ for the number of neighbors of $v_j$ earlier in the order. At internal tournament position $k$, the score is
$$
s_k=n-k-d+l_{k-1}+l_k.
$$
This follows by counting backward arcs to earlier sites and subtracting forward arcs reversed to later ones. Put $u=v_{k-1}$, $v=v_k$, and $P=\{v_0,\ldots,v_{k-2}\}$. The sum $l_{k-1}+l_k$ counts the sites of $P$ meeting $u$ or $v$, plus their common neighbors in $P$, plus the indicator of $uv$. The last two terms total at most one by the Moore conditions. Hence $l_{k-1}+l_k\le k$. The initial score is $n-d$, so this is the maximum. At equality every site of $P$ meets the pair, and either $uv$ is an edge or its unique common neighbor lies in $P$.

Take the last maximum-score position $k>0$. If $uv$ is an edge, its earlier private neighbors induce an independent set: a private edge within one shore closes a triangle and an edge between shores closes a quadrangle. If $uv$ is absent, its common neighbor in $P$ is isolated there and any other induced edges form a matching between its two private neighborhoods. Indeed no site can meet two sites of the opposite shore that already share a neighbor. In both cases $G[P]$ consists of isolated sites and a matching. Within $P$ every $l_j\le1$. A maximum-score position there other than 0 can only have index 1: reaching the required sum 2 at index 2 would require two edges in a matching on the first three sites.

If $k-1$ is also a maximum and $k\ge3$, then $|P\setminus N(u)|=l_{k-2}\le1$. An early maximum at 1 requires an edge joining the first two sites of $P$. With an independent $P$ this is impossible. With a matching, this edge uses the only possible private neighbor on the $v$ side, so it is the only edge of $P$. Its later endpoint must be $v_{k-2}$ since $l_{k-2}=1$. This would leave just two sites in $P$, both endpoints of that edge and neither the required isolated common neighbor. Thus 1 and $k-1$ cannot both supply additional maxima. The cases $k\le2$ already have at most three. Finally, reversing the order gives the converse tournament after reversing its position labels, so the upper proof also handles the minimum.

**FINITE-EXACT, Petersen.** Classify all 30,240 adjacency matrices by the number of top-score vertices (rows) and bottom-score vertices (columns). The resulting board counts are
$$
\begin{pmatrix}7048&3016&1432\\3016&4096&3160\\1432&3160&3880\end{pmatrix}.
$$
Only 6,036 of the 22,060 unmarked classes realize every candidate endpoint pair. For fixed endpoints within a fixed class, the largest number of compatible paths is six. Both classes having **seven** compatible paths have the following endpoint counts up to transposition and independent row/column permutations:
$$
\begin{pmatrix}0&1\\1&1\\1&3\end{pmatrix}.
$$
Thus the seven are distributed over five pairs. These entries count only the Petersen-compatible markings. In 2,000 seeded orders of Hoffman–Singleton, three orders had three candidates at both ends. The quantified endpoint theorem at degrees 7 and 57 is independent of this sample. [Census and exact arithmetic](nodes_check.py)

**FINITE-EXACT, proximity of markings.** Join two markings in the same Petersen node when their [shared consecutive arcs, after removal of conflicts](OVERLAP.md), preserve at least seven of the ten decoded graph sites. Among the 22,060 nodes, 21,862 yield a connected marking graph, 190 yield two components, six yield three and two yield four. In each size-seven node the component sizes are $3+4$; in each size-twelve node they are $2+10$. Thus the sufficient overlap certificate can leave several components even when all markings are known to decode the same graph.

## A weighted bound on the number of distinct unmarked classes

**PROVED with a finite-exact numerical comparison.** As the ordering of a *single fixed graph* varies, the 51-vertex lifts of Hoffman–Singleton occupy more than $10^{27}$ tournament isomorphism classes. A hypothetical degree-57 Moore graph occupies more than $10^{7032}$ classes of 3,251-vertex tournaments. Both improve the [worst-case score-window bounds](../moore_diagonal_tiling_atlas_20261203/README.md). These are lower bounds on the size of the image; they give no upper bound on the number of Moore graphs.

Choose a uniformly random ordering of the graph. Put $\rho=d/(n-1)$, $a=1-2\rho$, $b=n-d-\rho$, and assign tournament score $s$ the predicted position $x(s)=(b-s)/a$. Let $N=n+1$. The average squared prediction error across all orderings and all positions is exactly
$$
 V=\frac1N\mathbb E\sum_{k=0}^n(k-x(s_k))^2
   =\frac{d^5-d^4-d^3+d^2+6}{3(d-2)^2(d^2+2)}.
$$
It is $50/11$, $4706/1275$ and $196984706/9834275$ at degrees 3, 7, 57, respectively.

To calculate it, fix an internal position $k$ and expose its two graph vertices $u,v$. Write $e=[uv\in E]$, $m=n-2$, and $p=k-1$. On the other $m$ sites, use weights $[wu\in E]+[wv\in E]$. Their sum is $2(d-e)$ and their squared sum is $2(d-e)+2(1-e)$. The sum $l_{k-1}+l_k$ is $e$ plus the weight of a uniform $p$-subset. Its mean before exposing $u,v$ is $(2k-1)\rho$. Its variance is
$$
 \frac{p(m-p)}{m-1}U+\rho(1-\rho)(1-2p/m)^2,
 \qquad
 U=\frac{2(d-\rho)+2(1-\rho)}m
      -\frac{4(d^2-(2d-1)\rho)}{m^2}.
$$
The two terms are the average conditional variance of sampling without replacement and the variance of its conditional mean. Sum over $0\le p\le m$, add the two endpoint squared score errors $2\rho^2$, and divide by $Na^2$. This gives the displayed rational function at $n=d^2+1$.

Give a board the weight $\exp(-\lambda\sum_k(k-x(s_k))^2)$. There are $B=n!/|\operatorname{Aut}G|$ distinct boards, sampled uniformly by random ordering. By convexity their total weight is at least $B\exp(-\lambda NV)$. On one unmarked class $T$, form the matrix $W_{vk}=\exp(-\lambda(k-x(s(v)))^2)$. Every compatible marking contributes its weight to $\operatorname{per}(W)$ and a distinct board accounts for at least one such marking. Thus this permanent bounds above the total board weight carried by that class.

To bound it draw independent uniform thresholds $t_v\in[0,1]$ and keep entry $(v,k)$ iff $W_{vk}\ge t_v$. The expected zero-one permanent is $\operatorname{per}(W)$ by multilinearity in independent rows. For a row with $r$ retained positions put $f(0)=0$ and $f(r)=(r!)^{1/r}$ for $r>0$. The zero-one permanent is at most the product of the $f(r)$, by Brègman's theorem. For every integer $0\le r\le3251$, $f(r)\le0.38r+0.73$; the replay checks by raising to power $r$ and using integers. The row sizes are independent and their means are the row sums of $W$. [Permanent inequality and proof](https://www.tcs.tifr.res.in/~jaikumar/Papers/EntropyAndCounting.pdf)

For $0<\lambda\le1/9$, every row sum is at most $D=(1+10^{-12})\sqrt{22/(7\lambda)}$. Indeed the Gaussian sum over all integer positions has Fourier expansion $\sqrt{\pi/\lambda}\sum_{j\in\mathbb Z}e^{-\pi^2j^2/\lambda}e^{2\pi i jx}$. This follows by integrating the periodized Gaussian over one period. The sum of the nonconstant coefficient magnitudes, relative to the constant, is at most $2e^{-81}/(1-e^{-81})<10^{-12}$, and $\pi<22/7$. Combining the row inequalities proves
$$
 \#\{[T]\}\ \ge\
 \frac{n!}{|\operatorname{Aut}G|\,\big[e^{\lambda V}(0.38D+0.73)\big]^{n+1}} .
$$

For Hoffman–Singleton use $|\operatorname{Aut}G|=252000$ and $\lambda=1/9$. At degree 57 the Mačaj–Širáň theorem gives $|\operatorname{Aut}G|\le375$ and we use $\lambda=1/48$. Rational upper bounds for the respective bracketed factors are $4.145714$ and $8.192352$. The claimed powers of ten follow by integer comparison. [Hafner on Hoffman–Singleton](https://www.math.auckland.ac.nz/~hafner/his.pdf) · [Mačaj and Širáň, *Search for properties of the missing Moore graph*](https://www.sciencedirect.com/science/article/pii/S0024379509003735) · [Integer certificates and Petersen census](nodes_check.py)

Run `python3 -B nodes_check.py` in this directory. The Petersen replay fixes successive graph sites modulo the remaining permutations of the five ground symbols and canonically refines every lifted tournament. All its final partitions are discrete. Thus the endpoint counts there have no residual automorphism factors.
