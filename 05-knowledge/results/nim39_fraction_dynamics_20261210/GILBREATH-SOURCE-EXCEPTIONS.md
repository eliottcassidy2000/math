# How rare a cheap route is, and a full Pascal triangle inside the primes

The [uniform gcd argument](GILBREATH-ROUTE-GCD.md) gives a compulsory payment in long windows. The [simultaneous route estimate](GILBREATH-SIX-LOSS.md) gives many payments early from most seeds. Two further results separate a small **absolute** loss from a small **fraction** of the source. Both are statements about the actual prime tape $g_s=(q_{s+1}-q_s)/2$, $q_0=3$.

## A superpolylogarithmically small exceptional set

**PROVED.** Use the first $N$ gaps. Let $L=\log N$, $\ell=\log L$, $0\le\beta<1$ fixed,
$$
 B=\lfloor L^\beta\rfloor,\qquad r=\lfloor(1-\beta)\ell/\log 2\rfloor,
 \qquad C_\beta=\frac{(1-\beta)^2}{2\log2}.
$$
Count source indices with **some** left/right route of length $r$ in the prefix, all of whose sibling readings are at most $B$. The old interval need not win. The count is at most
$$
 N\exp(-\tfrac12 C_\beta\ell^2+O_\beta(\ell\log\ell)).
$$
For sources with $g_s\le L^A$ for any fixed $A\ge0$, the factor $1/2$ can be removed (the error constant can depend on $A$). Thus for any fixed seed bound $H$, the count of roots $g_s\le H$ with even **one** orange descendant at depth $\ge\lfloor\log_2\log N\rfloor$ is at most
$$
 N\exp(-\ell^2/(2\log2)+O_H(\ell\log\ell)).
$$
For the last assertion take $\beta=0$ and replace $B=1$ by the constant $H$ throughout. A winner never pays more than its seed.

**Proof.** Restrict first to $g_s\le E$. Step $j$ adds one new gap through $j-1$ folds to a sibling of prescribed height. The other inputs are already known. Thus the number of shapes of prime tuples, including the choices of directions, is at most
$$
 E\,2^r(B+1)^r 2^{r(r-1)/2}.
$$
If $G$ bounds all previously exposed gaps, the new gap is at most $B+(j-1)G$ by reversing these folds, since differences do not raise a maximum. All prime offsets therefore fit in diameter $2(r+1)(r+1)!\max(B,E)$. For $\log E=O(\ell^2)$ the [uniform sieve bound (3)](GILBREATH-RARE-CUTS.md) applies to $k=r+2$ offsets, using $X\asymp NL$. Discard the $O(\sqrt X+r)$ possible starts close to the initial primes before applying it. Each tuple and directed order locates at most one seed. The resulting log count relative to $N$ is at most
$$
 \log E-(1-\beta)r\ell+\tfrac12(\log2)r^2+O(\ell\log\ell)
 =\log E-C_\beta\ell^2+O(\ell\log\ell).
$$
Take $E=L^A$ for the bounded-source version. For arbitrary sources take $\log E=C_\beta\ell^2/2$ and add $O(NL/E)$ by telescoping. The extra factor compared with the [free-cut bound](GILBREATH-RARE-CUTS.md) comes from controlling one new gap at a time instead of two arms.

This controls the number of source indices. Multiplying by the number of later descendants without controlling their widths would invalidate a claim about the number of orange cells near the wall.

## Every fixed Pascal triangle occurs at high relative contrast

**CITED input.** [Pintz, *On a conjecture of Erdős, Pólya and Turán on consecutive gaps between primes*, Theorem 2](https://arxiv.org/pdf/1504.06860#page=3) gives, for each fixed $r\ge1$, unbounded limsup of the ratio of one prime gap to the largest of its $r$ neighboring gaps on each side.

**PROVED from this input.** Given any integer $r\ge1$ and $0<\eta<1/2$, infinitely many sources $s$ realize the following **entire** pattern simultaneously. For all $0\le t\le r$, $0\le l\le t$, put $H=g_s$. Then
$$
 \left|\frac{A(t,s-l)}{H}-
 \left(\binom tl\bmod2\right)\right|<\eta.
$$
Every high site belongs to that same source by the larger-parent rule and pays less than $\eta H$ in total. At depth $t$ the number of high sites is $2^{\operatorname{popcount}(t)}$. Through depth $2^a-1$ their count is $3^a$. At depth seven all eight positions retain nearly the full seed, and at depth eight only the two outer ones do.

Indeed choose $M=\max_{1\le|i-s|\le r}g_i$ so $2^r M<\eta H$. Compare the actual tape divided by $H$ with a unit impulse on this interval. Each differencing at most doubles the sup norm error. The impulse evolves by exact XOR, giving the stated pattern. A one in this pattern has a unique parent one. Since $\eta<1/2$, that parent's actual value strictly wins. The payments telescope, and the count follows from factoring $(1+z)^t$ in characteristic two. The [single-gap calculation](GILBREATH-SIX-LOSS.md) also gives the exact offsets of these readings once the threshold is exceeded.

This is an obstruction to **any** fixed-depth rule charging a fixed positive fraction on every winning route, even on consecutive primes and even on routes that turn. It gives no counterexample at depths proportional to $s$. The double contact at $113\to127$ is especially instructive because the turned contact lies in the eventual *low* part of the pattern. For that finite height the ancestry still leads to the same spike.

## How the growing period bound changes the strip test

Use the [first-hit cap-two formula](../../../research/gilbreath-cap-two-first-hit-phase-transfer.md). For the full prime array write $L(s)$ for the initial all-even run length in row $s$. Then for every fixed $\epsilon>0$ and all sufficiently large $s$,
$$
 L(s)<s^{1+\epsilon}.
$$
Otherwise the half-gap word of length $\lfloor s^{1+\epsilon}\rfloor$ would be even throughout its available row $s$. This contradicts the [power-period theorem](GILBREATH-POWER-PERIODS.md) with depth exponent strictly between $1/(1+\epsilon)$ and one. Every fixed $L(s)$ is finite by the same theorem with growing window. Consequently, in a strip where the cap-two formula applies, for any fixed $\alpha<1$ no contact from a time $s\le t^\alpha$ can contribute to the wall at sufficiently large time $t$. The age gate $t-s<L(s)$ fails, choosing $\epsilon$ with $\alpha(1+\epsilon)<1$. This removes the old contacts before testing the Lucas parity of their routes. It does not establish the cap-two premise.

## A disjoint decomposition where every actual tree is finite

**PROVED, including height one.** Mark each positive child by its larger parent and iterate until the top. The [source trees](../../../research/gilbreath_disjoint_triangle_wedge_obstruction_marked_colors_20261213.md) are disjoint even if the full input triangles overlap. Every one of these trees on the infinite prime tape is **finite**, yet their depths are unbounded. More quantitatively, as $t\to\infty$,
$$
 \min\{s:\text{a positive cell at depth }t\text{ has winning source }s\}
/\log\log t\longrightarrow\infty.
$$
An empty minimum means infinity. The same holds on restricting births and descendants to orange.

To see the qualitative assertion, an infinite tree with at most two children per vertex would have an infinite path by choosing an infinite subtree at every step. The column can decrease only finitely often, and the nonnegative integer height can strictly decrease only finitely often. Eventually a fixed column would be constant forever, contrary to the [power-period theorem](GILBREATH-POWER-PERIODS.md). Unbounded depths already follow from the actual prime patterns above.

For the quantitative statement put $n=t+1$, assume $s\le\log n$ (larger indices already suffice) and fix $0<b<1$. Form disjoint time bands $[\lfloor u^b\rfloor,u)$ starting at $u=n$ and replacing $u$ by $\lfloor u^b\rfloor$ until $u<(\log n)^3$. On each band the path either makes a left move internally or stays at a single column $x\le s\le \sqrt u$. In the latter case statement 4 of the power-period theorem forces both parities on the band, so at least one odd payment occurs internally. Uniformity in the starting column is essential. Thus
$$
 s+g_s\ \ge\ \#\text{bands}\ \ge\
 (1-o(1))\frac{\log\log n}{|\log b|}.
$$
Indeed while above the cutoff the logarithms follow $v\mapsto bv+O(1)$, giving bounded additive error in $v$ for fixed $b$. Left moves cost at most $s$ in total and odd payments at most $g_s$. By the prime number theorem $q_s\ll(s+1)\log(s+2)$ and [the short interval estimate used for the route gcd](GILBREATH-ROUTE-GCD.md) puts a prime in $(q_s,q_s+q_s^{3/4}]$ for all large $s$. Thus $g_s=O(s+1)$. Letting $b$ tend to one proves the assertion.

This is a bound on how far out sources must originate. To give the sharp wedge by a uniform lifetime estimate alone one would need control on a linear scale, for example $t\le s/4$ since $x\ge s-t$. The finite branch at $113\to127$ already shows why conditions on age alone can be stronger than conditions on the actual marked position.
