# Finite edit atoms force three contributions to the native plane slope

Let $Q$ be the Collatz parity code, $D_uQ(x)=Q(x)\oplus Q(x\oplus u)$, and $K(u,s)=\Pr(D_uQ(X)=s)$ for Haar $X$ and ordinary finite masks. Include $K(0,0)=1$ only when zero is expressly included in a sum. The Hilbert–Schmidt norm $\|K\|_{\rm HS}$ below refers to the positive masks. For the ordinary native energy $E_h=\sum_{d,s} B_h(d,s)^2$,
$$
 \boxed{\displaystyle\liminf_{h\to\infty}E_h/h\ \ge\ 3\bigl(1+\|K\|_{\rm HS}^2\bigr).}
$$
**PROVED**, including an infinite right side. The exact edit census at 17 bits gives $7316975187/2147483648=3.4072320847\ldots$ as a lower bound. The proposed slope $11/3$ requires $\|K\|_{\rm HS}^2\le2/9$. The proof counts all three directions of actual native four-corner configurations. [Finite atom census](EDIT-MASS.md) · [Earlier wavelet bound on increments](WAVELET-LIMIT.md) · [Repeated-section lower bound](NATIVE-SLOPE-MOTIFS.md)

## A measure for the two masks of a direction

For $N=2^h$, the finite cell $B_h(d,s)$ counts, with normalization $N^{-1}$, raw inputs having input difference $d$ and output difference $s$. Place the cells at their ordinary integer representatives in $\mathbb Z_2^2$. Let $X,Y$ be independent Haar addresses and put
$$
 (V,W)=(X\oplus Y,Q(X)\oplus Q(Y)),\qquad
 H_u=\{D_uQ(X)=D_uQ(Y)\}.
$$
**PROVED.** For every nonnegative continuous $f$ on $\mathbb Z_2^2$,
$$
 \liminf_{h\to\infty}\frac1h\sum_{d,s}f(d,s)B_h(d,s)^2
 \ \ge\ \sum_{u,s\ge0} f(u,s)K(u,s)^2
          +2\sum_{u\ge0}\mathbb E\big[f(V,W)\,\mathbf1_{H_u}\big].
$$
Both sums include zero. In particular every finite weak subsequential limit of the energy measures dominates an atom of mass $K(u,s)^2$ at each finite edit transition $(u,s)$. The second summand is absolutely continuous relative to the native joint law of $(V,W)$, and its two coordinate marginals are absolutely continuous relative to Haar measure. Its total mass is $2\sum_{u,s}K(u,s)^2$, since each finite edit has a purely atomic law. At $u=0$ it contains twice the full native joint difference law. These conclusions impose conditions on any proposed limiting measure even when the scalar slope is unknown. [Classification of all atom-bearing directions](WAVELET-LIMIT.md)

### Separating one direction of a plane

It suffices first to take $f$ constant on cylinders modulo $2^l$. Fix a finite set $D$ of ordinary masks containing zero. Choose a seed width $r\ge l$ with $D\subset[0,2^r)$. For $u\in D$ say a seed $a<2^r$ is closed if the arithmetic sections of $Q$ at $a$ and $a\oplus u$ have the same slope and endpoint. Their lower output edit $s_a$ is then the full edit on that cylinder. As $r$ increases, these events exhaust measure one for each $u$: above its last raw bit the two arithmetic states form a fixed affine pair over the common Haar tail and absorb almost surely. [Affine absorption and its hypotheses](AFFINE-MERGE-TIME.md)

Work at $r\le k<h$, with a prospective distinguished direction
$d=u\oplus 2^k d'$ for odd $d'\bmod 2^{h-k}$. For independent starting vertices $x,y$, let $a,b$ be their $r$-bit seeds. Retain ordered seeds such that

* both close for $u$, with $s_a=s_b=s$,
* neither $a\oplus b$ nor $a\oplus b\oplus u$ belongs to $D$.

Thus the other directions $x\oplus y$ and $x\oplus y\oplus d$ lie outside every seed cylinder centered on $D$. Including zero in $D$ excludes degeneracy. The distinguished direction is in exactly one such cylinder, and its nonzero distance from that center specifies exactly one $k$. Consequently the unmarked planes drawn at different $(u,k)$ are disjoint. The restrictions on $a,b$ are invariant under exchanging the three other choices of initial corner and ordering the two edges parallel to $d$: swapping the two seeds or changing either seed by $u$ leaves closure and the shared edit intact.

### The section count for one pair of seeds

At level $k$ the addresses above $a$ have refined prefixes $a+2^ri$, $0\le i<2^{k-r}$, and likewise above $b$. Closure at $r$ ensures that for every refined prefix the partner obtained by XOR with $u$ has the same high section, and its output prefix differs by $s$. Denote the high section on the first list by $F_i$ and on the second by $G_i$.

For this fixed pair $a,b$, the fraction $m_k$ of indices with $F_i=G_i$ tends to one. In fact the two arithmetic starts just after $r$ are $3^jz+t$ and $3^{j'}z+t'$ on a common Haar $z$. Their relative slope and offset meet the affine absorption hypotheses. After $k-r$ common extension bits absorption makes the two remaining maps equal, including their slopes and endpoints. This depends only on $i$. The identity case is immediate.

Let $B^{\rm odd}_{h-k}(F_i)$ denote the derivative matrix of $F_i$ restricted to odd input and output differences. It is square and doubly stochastic, since this dyadic permutation preserves the opposite-parity relation. At fine prefixes $i,i'$, the normalized number of surviving plane triples, summed over $d'$ odd, gives the inner product of the two odd derivative matrices: equality of low output edits has already been imposed, and above bit $k$ one compares the two high derivatives at the common direction $d'$. Averaging over all $i,i'$ from the two seed cylinders and discarding the indices where the two lists fail to agree gives the lower bound
$$
 4^{-r}\left\|2^{-(k-r)}\sum_{i:F_i=G_i} B^{\rm odd}_{h-k}(F_i)\right\|_{\rm F}^{2}
 \ \ge\ 4^{-r}m_k^2 .
$$
The last inequality is rowwise Cauchy–Schwarz using the row sum $m_k$. This estimate uses a common matched list, followed by independent indices in the square. It is uniform in $h-k$.

### Recovering both other directions

At the precision of $f$, the three corresponding (input, output) differences on any counted plane are
$$
 (u,s),\qquad (a\oplus b,Q_r(a)\oplus Q_r(b)),\qquad
 (a\oplus b\oplus u,Q_r(a)\oplus Q_r(b)\oplus s).
$$
Here $Q_r$ denotes reduction modulo $2^r$. Each unmarked nondegenerate plane contributes eight triples for each designated direction. The set already counted has one distinguished direction per plane. Giving its eight triples the **sum** of these three $f$-values therefore records the contribution in all orientations exactly. This sum is constant on the seed pair and invariant under changing the choice of starting corners. In particular for $f=1$ the multiplier is three.

For fixed $D,r$ there are finitely many seed pairs. Sum in $k$ and divide by $h$: the Cesàro mean of $m_k^2$ tends to one for each pair. In the resulting independent seed average the two exclusions involving $D$ discard mass at most $2|D|/2^r$ per $u$, uniformly before imposing closure. Take $r\to\infty$ at fixed $D$. The remaining seeds yield exactly $H_u$ in the limit. Under $H_u$, replacing $Y$ by $Y\oplus u$ interchanges the second and third marked directions and preserves joint Haar measure and the event. Their expected weights are equal. Increasing $D$ exhausts the nonnegative sums. Approximate a general continuous $f$ from below by its cylinder infima to finish the proof.

## The odd stratum

Let $p_{u,e}(s)=\Pr(D_u Q(X)=s\mid X\equiv e\bmod2)$. Test whether the input direction is odd. If $u$ is odd, a plane with this distinguished direction has exactly two odd directions; its coefficient is $2\sum_s K(u,s)^2$. If $u$ is even, the other two directions are both odd precisely when the starting vertices have opposite parity. Hence
$$
 \liminf_h\frac1h\sum_{d\ {\rm odd},s}B_h(d,s)^2
 \ \ge\ 2\sum_{u\ {\rm odd},s}K(u,s)^2
        +\sum_{u\ {\rm even},s}p_{u,0}(s)p_{u,1}(s).
$$
The zero edit contributes one. **FINITE-EXACT.** Positive output masks below $2^{17}$ already give, including the zero contribution, $644985427/536870912=1.2013789769\ldots$. Thus the odd excess over its Haar-tree mean has lower linear coefficient greater than $0.20137$. Run `python3 -B 05-knowledge/results/nim39_fraction_dynamics_20261210/native_slope_kernel.py` to reproduce both bounds. The exact cells are obtained by grouping all width-$r$ raw addresses by their arithmetic section and separating the two starting parities. [Checker](native_slope_kernel.py) · [Haar-tree reference](RANDOM-TREE.md)

**Frozen width-24 check.** Let $L_r$ be the total slope certificate using every output mask below $2^r$. The width-23 value is $3746571253719/1099511627776$. Before reading width 24, the prediction is $0.628<(L_{24}-L_{23})/(L_{23}-L_{22})<0.632$. This concerns one finite increment. A rate for the infinite tail still requires a uniform estimate.

**FINITE-EXACT.** Through 24 bits the lower coefficient is **119890499205975/35184372088832 = 3.4074929319…**, and the odd-stratum coefficient is 42272746677083/35184372088832 = 1.2014637229…. The width-24 ratio is 0.629375387, inside the frozen interval. Of the $2^{24}$ raw prefixes, all **393,665,494** unordered pairs with the same odd count and endpoint were evaluated. Each pair contributes its two orientations to the same exact cell. The counter sorts cells within one raw difference residue at a time, preserves their starting parities for the odd bound, and checks that its partition accounts for every pair. Its 17-bit results agree exactly with the independent Python enumeration. Reproduce with `c++ -O3 -std=c++17 05-knowledge/results/nim39_fraction_dynamics_20261210/native_slope_census.cpp -o /tmp/native-slope`, then `/tmp/native-slope 17 24`. The certified slope remains below $11/3$.
