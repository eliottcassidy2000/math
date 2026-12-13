# Two abscissae recover a point, and triangle counts recover its odd cycle

**PROVED.** There are two different ways to put a ternary hierarchy on the same number of tournament vertices. In the circle construction an odd group cover preserves the *average signed triangle count on each lifted arc*. In the lexicographic construction every cross-fiber direction is preserved. Their identical score distributions conceal different graphs and symmetry groups. This extends the [Moore covering tower and the Berggren address map](../nested_bucket_ternary_moore_cover_berggren_20261208.md).

## An invertible pair of even readings on a marked curve

Take a fixed smooth short Weierstrass curve $E:y^2=x^3+Ax+B$ over a field of characteristic different from two and three. Its origin is $O$. Mark $P=(u,v)$ with $v\ne0$. A single abscissa folds $Q$ and $-Q$ together. The pair
$$
              (X,Z)=(x(Q),x(Q+P))\in\mathbb P^1\times\mathbb P^1
$$
recovers $Q$ on the entire projective curve. Indeed another preimage would have to be $-Q$, and equality of the second coordinates would give $Q+P=\pm(-Q+P)$. The two possibilities force $2Q=0$ or $2P=0$, respectively. In the first case the points were equal and the second is excluded by the mark. On the affine part $X\ne u$, the chord law explicitly gives
$$
 2v\,y(Q)=H-Z(X-u)^2,\quad H=(X+u)(Xu+A)+2B.
$$
The equation of the image in these coordinates is
$$
 (X-u)^2Z^2-2HZ+(Xu-A)^2-4B(X+u)=0 .
$$
Its quadratic discriminant in $Z$ is $16v^2(X^3+AX+B)$. This follows by squaring the reconstruction formula and canceling $(X-u)^2$. Interchanging the two abscissae corresponds to $Q\mapsto-Q-P$. Subtracting the values with opposite marks gives the odd function
$$
        x(Q-P)-x(Q+P)=\frac{4v\,y(Q)}{(X-u)^2}.
$$
These are two *point readings on one marked curve*. The coefficients $(A,B)$ specify the ambient short equation. The two [tournament score moments](TOURNAMENT-TOPOLOGY.md) specify yet another short equation.

## Which regular tournaments contain a recoverable Moore cycle?

In a regular tournament $T$ on $N=2m+1$ vertices let $a(u,v)$ be the number of directed triangles containing their arc. For $u\to v$, splitting the other vertices by their two comparisons gives
$$
 a(u,v)=1+\#\{w:u\to w\to v\}
       =\tfrac12|N^+[u]\mathbin\triangle N^+[v]| .
$$
Here $N^+[u]$ consists of $u$ and its out-neighbors. For the first equality subtract the two equal outdegrees. For the second, both sets have size $m+1$ and their intersection consists of $v$ and the common out-neighbors. Thus $a$, extended by zero on the diagonal, is a metric. The [metric study](TRIANGLE-METRICS.md) treats the information in its higher distances.

**PROVED.** The arcs with $a=1$ form disjoint directed paths and cycles, allowing isolated vertices. The cyclic components are exactly the regular carousel modules of size at least three. A module is a subset that each outside vertex either beats in full or loses to in full. In particular a regular tournament has a spanning cycle of such arcs if and only if it is a carousel.

To see this, an arc $u\to v$ with $a=1$ says that $v$ beats every other out-neighbor of $u$. Thus $u$ has at most one such successor. Reversal gives at most one predecessor. Along such a cycle, if any member beats an outside vertex then every successor does too, proving the module property. The internal scores are now equal, since every member has the same external wins. For fixed cycle vertex $z$, the vertices beating $z$ form a consecutive segment ending at its predecessor, by the same propagation rule, stopping only at $z$. Thus every vertex beats its next half-cycle, the carousel orientation. Conversely within a carousel module the successor arcs have precisely one cyclic completion and outside vertices supply none. This proves the characterization. For the established local-transitivity characterization of the carousel, see [Goodall, Nešetřil and Ossona de Mendez, §5.1](https://iti.mff.cuni.cz/series/2015/631.pdf).

The real identity component $E(\mathbb R)^0$ is a circle group. Choose its orientation so $y>0$ on the forward semicircle. Inversion exchanges the two arcs between $O$ and the nonzero real point of order two on this component. On its subgroup of odd order $N$, let $P$ be the first positive step and orient $Q\to R$ when $y(R-Q)>0$. The steps $1,\ldots,m$ are positive. For $0\to j$ with $1\le j\le m$, the closing steps use the third vertices $m+1,\ldots,m+j$. Hence $a(0,j)=j$. The arcs with one triangle recover the directed cycle $C_N$ intrinsically. Its underlying graph has degree two, diameter $m$, and achieves the Moore bound $2m+1$. The single abscissa folds this cycle to a path on $0,\ldots,m$ with a loop at $m$; if necessary regard the abscissa at the origin as infinity. Two successive abscissae distinguish its $N$ ordered states. [Real elliptic curves and the group law](https://math.mit.edu/~poonen/papers/elliptic.pdf)

## One arc measures the least pole order of the whole odd function

**PROVED.** Fix any smooth real elliptic curve, its odd subgroup of order $N=2m+1>1$, and the first positive generator $P$. Prescribe an arbitrary cyclic tournament by its odd sign $f(j)$ on steps $jP$, with $f(0)=0$. The least pole order at the origin of an odd rational function regular everywhere else and inducing all these signs is exactly
$$
                      2a(0,P)+1 .
$$
Thus the count on one *marked* arc measures the complexity of realizing every comparison. Relabeling via any unit $u$ changes the answer to $2a(0,uP)+1$.

Indeed put $s=\#\{1\le j<m:f(j)\ne f(j+1)\}$. In the cyclic sum $K=\sum_j f(j)f(j+1)$ pair $j$ with $-1-j$. The product at the fixed position $m$ is $-1$. The terms at $0$ and $-1$ vanish. Hence $K=2(m-1-2s)-1=N-4(s+1)$. On the other hand $K$ is the dot product of two skew-sign rows at distance one step, so $K=N-4a(0,P)$. This gives $s=a(0,P)-1$. On the positive sheet the $m$ abscissae occur in monotone order. An odd regular-away-from-origin function is $y h(x)$, and each sign change requires one intervening real root of $h$. Putting exactly one simple root in each such gap attains degree $s$ and pole $3+2s$. [Pole interpolation theorem](ELLIPTIC-ODD-TOURNAMENTS.md)

There is a correction formula for a step $uP$ generating a proper nontrivial subgroup $H$. On each coset $C\ne H$ count sign changes $t_C$ around the cyclic list $f(x),f(x+u),\ldots$ once around that coset. Opposite cosets have equal counts. Writing $a_H$ for the triangle count in the induced subtournament gives
$$
           a(0,uP)=a_H(0,uP)+\sum_{\{C,-C\},\ C\ne H} t_C.
$$
To prove it, the contribution to the correlation from $H$ is $|H|-4a_H$. Each outside coset contributes $|H|-2t_C$. In particular the arc count survives restriction exactly when all outside cosets are constant, equivalently when $H$ is a module. This supplies a one-arc test for the information lost by subgroup restriction.

**Corollary.** The [classification of cyclic ultrametric tournaments](TRIANGLE-METRICS.md) makes the construction explicit. Let $p$ be the prime number of top-level children in its hierarchy. Each has size $N/p$, and the quotient Paley tournament has $(p+1)/4$ triangles on every arc. Every generator crosses top children, so the least pole is
$$
             \ell=1+\frac{N(p+1)}{2p},\qquad
             p=\frac{N}{2(\ell-1)-N}.
$$
Restrict to the index-$p$ subgroup on the same real curve and repeat. These pole orders recover the whole ordered list of prime factors, while the two possible sign choices at each level leave them unchanged. At $N=21$ the two orders of $3,7$ give least poles 15 and 13. At prime $N=19$ the Paley sign needs pole **11** and the circular sign needs pole **3**, on the same curve with the same torsion points and the same total of 285 directed triangles. At $11$ and $7$ the corresponding Paley pole orders are $7$ and $5$.

### The full plane of elliptic torsion

**PROVED.** On full geometric $p$-torsion $E[p]\cong\mathbb F_p^2$ in characteristic zero, let $p$ be an odd prime and retain translation invariance. An orientation with ultrametric triangle counts exists precisely at $p\equiv3\pmod4$. Every such tournament chooses a line $H$, compares the $p$ cosets by a Paley sign on $E[p]/H$, and compares within each coset by a Paley sign on $H$. There are exactly $4(p+1)$ labeled sign functions and one abstract tournament in these coordinates. Over $\mathbb C$ there is no choice of positive real sheet on this whole subgroup. Prescribed signs can instead be realized as the *values* $+1,-1$ of $y h(x)$, by polynomial interpolation on the distinct inverse pairs.

Here is the restriction that forces a line. An equidistant regular tournament of order $n$ would have distance $(n+1)/4$ by averaging. This is nonintegral at $n=p^2$. Balls of a translation-invariant ultrametric centered at zero are subgroups, so their orders must now be $1,p,p^2$. On the Fourier characters of the quotient by the order-$p$ ball $H$, and on the remaining nontrivial characters, the skew-sign Fourier transform has constant squared magnitude within each of the two classes, by the [ball decomposition of the distance matrix](TRIANGLE-METRICS.md). Its nonzero purely imaginary values belong to $\mathbb Q(\zeta_p)$ and square to rational integers. The unique quadratic subfield forces $p\equiv3\pmod4$. The magnitudes are then $a\sqrt p,b\sqrt p$ for positive integers $a,b$: the rational multipliers must be integers since $p$ is squarefree. Parseval on the $p-1$ top and $p^2-p$ remaining characters gives $a^2+pb^2=p(p+1)$. Hence $p\mid a$ and $a=p,b=1$.

The top squared magnitude is $p^3=n(4R-n)$, where $R$ is the maximum distance. Every child of size $p=4R-n$ therefore attains the [sharp module criterion](TRIANGLE-METRICS.md). Both its quotient and its internal subgroup are cyclic of prime order, forcing the two Paley kernels. Conversely each choice works. The $p+1$ lines are recovered from the metric one at a time as its smallest nontrivial ball at the origin, so the count has no duplicates.

At $p=3$ this accounts for **all 16** possible odd sign functions on the nine flex points. The recovered three distance-one triangles are a parallel class of flex lines: a coset $Q+H$ sums to $3Q=0$, the elliptic collinearity criterion. On cyclic order-nine torsion only **four** of its 16 sign functions give an ultrametric. Thus even the order and the ambient Weierstrass equation together can hide which torsion group supplies the ternary tree.

## Odd covering degree and a tensor of signed triangle counts

Let $q=2s+1\ge3$ and use the compatible cyclic coordinates on the order $qN$ and $N$ subgroups. Elliptic multiplication by $q$ sends the first positive generator to the first positive generator. It therefore induces the standard covering $C_{qN}\to C_N$. In a carousel let $L_N(i,j)$ be $a(i,j)$ signed positively when $i\to j$, with zero on the diagonal. This is exactly the centered residue of $j-i$ in $[-m,m]$.

**PROVED.** Fix a source lift and a target fiber over an ordered pair of base vertices. Writing $r=L_N(i,j)$, the multiset of all lifted signed counts is exactly
$$
                   \{r+Nh:-s\le h\le s\}.
$$
These integers are precisely the centered residues modulo $qN$ congruent to $r$ modulo $N$. Their mean is $r$ and their variance is $N^2(q^2-1)/12$. For a nonzero base difference a fraction $(s+1)/q$ of the lifted orientations agree with it. Thus majority recovers the orientation, while averaging the signed counts recovers its entire directed distance. For example above step one on $C_{19}$ the three readings on $C_{57}$ are $-18,1,20$. The unsigned diameter goes from $9$ to $28$ by $D\mapsto3D+1$ because the odd length triples.

There is also an exact matrix consequence. Let $S_M$ be skew adjacency, $L_M$ the signed count matrix and $U$ the isometric pullback $(Uf)(i)=q^{-1/2}f(i\bmod N)$. Summing a row over each target fiber gives
$$
        S_{qN}U=US_N,\qquad L_{qN}U=q\,U L_N.
$$
The first equality uses the excess of one forward lift over backward lifts, or zero over the same vertex. The second uses the mean just proved. Every skew-adjacency eigenvalue on the base survives at each depth. In the lexicographic construction below the corresponding factors are $q$ for skew adjacency and $q^2$ for signed counts: every cross-fiber sign is identical, every cross-fiber count is $q$ times the base count, and internal signed rows sum to zero.

At depth $k$ in a tower of ternary covers, the conditional generating Laurent polynomial of the signed counts, with each lift counted once, factors as
$$
 z^r\prod_{j=0}^{k-1}(z^{-N3^j}+1+z^{N3^j}).
$$
Uniform lifting therefore adds independent balanced ternary digits. Conditional on every previous lift the mean is unchanged. This is an exact tensor for the circle tower. The known [Berggren address dictionary](../nested_bucket_ternary_moore_cover_berggren_20261208.md) uses the three symbols $-1,0,+1$ and interchanges the outer ones under leg swap. The factorization controls signed distances at a marked base point. The binary Nim tensor and its Collatz asymptotic require different transition weights. The universal graph cover of $C_N$ is an infinite line. Three children appear in the tree of successive *real torsion lifts*; multiplication by three on the full complex elliptic curve has degree nine.

## A second ternary construction with identical two score variables

Write $R_M$ for the carousel and replace each vertex of $R_N$ by $R_q$, directing all cross-fiber games by $R_N$. In this lexicographic product $R_N[R_q]$ the triangle count of an internal arc is its original count. An external arc of base step $j$ has $qj$ triangles, since one may choose the third vertex in precisely $j$ whole fibers. Thus its distance-one cycles are exactly the $N$ fiber cycles. Automorphisms must permute these cycles and induce rotations on the base; independent rotations within each fiber are free. The group is $C_q^N\rtimes C_N$, of order $Nq^N$. In $R_{qN}$ there is one distance-one Hamilton cycle, giving the group $C_{qN}$ of order $qN$.

Both tournaments are regular and vertex-transitive, have discrete triangle topology for $qN\ge5$, and have the same score cubic $y^2=x^3$. Their strong-component and orbit topologies are both indiscrete. The example $N=5,q=3$ gives 140 cyclic triangles in each tournament. The distance-one graph is one 15-cycle or five triangles, and the symmetry orders are 15 and 1,215. The [smooth doubling construction](TOURNAMENT-TOPOLOGY.md#a-ternary-family-in-the-same-smooth-fiber-as-the-moore-cycles) gives the same failure of reconstruction over a smooth cubic at all ternary depths.

In the depth-$k$ lexicographic power of $R_3$, a pair has triangle count $3^j$ when it first separates at a vertex with child blocks of size $3^j$. There are $3^{k+j}$ such unordered pairs. This follows by counting $3^{k-j-1}$ parent nodes, three child pairs, and $3^{2j}$ choices of points. Its distance is ultrametric and its balls recover the rooted ternary hierarchy. In the connected carousel the same arc statistic is the usual shortest-path metric on the odd Moore cycle. In particular on $N\ge5$ successive distances $1,1,2$ violate the ultrametric inequality. The indexed triangle counts distinguish the two geometry types even when the global topology and cubic agree.

The distinction persists at infinite depth. In the lexicographic tower the **first** differing level decides the arc permanently. Its cylinders give the product topology on ternary addresses, and the comparison is locally constant off the diagonal. In the connected circle tower let $r_k$ be the signed count of a uniformly lifted difference above a fixed nonzero base difference, with the independent balanced digits above. Its sign is decided by the **last** nonzero digit, using the base sign if all digits vanish. Indeed a new digit of magnitude $N3^k$ dominates $|r_k|$. Consequently
$$
 \Pr\big(\mathrm{sign}(r_{k+h})\ne\mathrm{sign}(r_k)\mid r_k\big)
       =\frac{1-3^{-h}}2 .
$$
All intervening digits vanish with probability $3^{-h}$; conditional on any nonzero digit, the last such sign is fair. Both digit signs occur infinitely often almost surely, so the finite-level arc orientations have no almost-sure pointwise limit under uniform lifting. The signed-count martingale and the majority formula still hold at every finite depth. This is a concrete difference between the two towers on the very same ternary addresses.

## A Nim game that distinguishes the two geometries at 19

Fix a target $z$ in a regular tournament. A token at $u$ may move along an arc $u\to v$ if $a(v,z)<a(u,z)$. Reaching $z$ ends that token. Strict decrease makes this a finite impartial game; several independent tokens play by ordinary disjunctive sum.

**PROVED.** In a carousel $R_{2m+1}$ the Grundy value is $a(u,z)$ when $u\to z$ and zero when $u=z$ or $z\to u$. In a lexicographic tower of regular equidistant quotients the same statement holds with $a(u,z)$ replaced by the **number of nonzero distance levels up to that pair along the target branch**, counting the separating level itself.

For the carousel take $z=0$. Each token at $-r$, $1\le r\le m$, reaches zero and every $-t$ with $0<t<r$. A move from $+r$ to a closer position must land at a negative $-t$ with $t>0$, since smaller positive positions lie behind it in the circular orientation and it loses to zero. Induction in $r$ gives option values $0,\ldots,r-1$ for $-r$, with any other options also within this set. For $+r$ every available option is nonzero. For the tower, all strictly closer positions lie in the child containing the target. A winning source may move to every vertex there, and a losing source to none. Each quotient is regular and nontrivial so winning sources exist at each level. Taking the least excluded nonnegative integer at each step proves the formula.

At $19$, individual tokens on the circular tournament have values $0,1,\ldots,9$. The Paley tournament permits only $0,1$, despite equality of the two score variables. In a sum the losing positions are precisely those with XOR zero. This distinguishes the two orientations even though an unmarked triangle count gives the same 285.

The win/loss rule has a sharp test on an arbitrary regular tournament. For every target, the zero positions are exactly the target and its out-neighbors if and only if every transitive triple $z\to u\to v$, $z\to v$, satisfies $a(z,u)\le a(z,v)$. Necessity excludes moves between two zero positions. For sufficiency every predicted nonzero position can move immediately to the target, and every move from a predicted zero position ends at a predicted nonzero one. At order nine the upper-triangle word `111010001110100111010111011110111111` gives $0\to5\to1$, $0\to1$ with arc counts $3,3,2$ respectively, violating the criterion. [Exact checks](elliptic_moore_covers.py)

## The split nodal limit

The marked abscissa calculation has a multiplicative counterpart on $Y^2=X^2(X+1)$. On its split normalization put $X=4t/(1-t)^2$, $Y=4t(1+t)/(1-t)^3$; inversion $t\mapsto t^{-1}$ fixes $X$ and reverses $Y$. The folded coordinate $T=t+t^{-1}$ gives $X=4/(T-2)$ and tripling takes $T$ to $T^3-3T$. For a nonzero mark $c\ne\pm1$, let $S=ct+(ct)^{-1}$. Then
$$
 t=\frac{S-c^{-1}T}{c-c^{-1}},\qquad
 T^2+S^2-(c+c^{-1})TS+(c+c^{-1})^2-4=0.
$$
This identifies the earlier [trace cubic](CUBIC-CLOCKS.md) with the folded tripling law on this singular model. At the cusp or on a smooth curve the corresponding group and tripling formulas change.

**FINITE-EXACT checks.** Run `python3 -B elliptic_moore_covers.py` from this directory. It checks the marked equations on small smooth finite-field curves including the projective special points, the distance-one characterization on cyclic examples, and the cover and lexicographic counts.
