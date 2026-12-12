# Joint-noise CRT recovery: the read rank, spread, and amount of padding

Let $p,q$ be probability vectors on $D$ shared CRT marks. Observe the old divided Gram spectrum and one padded eigenvalue, after appending $m\ge1$ empty marks. Number the eigenvalues of the padded block on the original $D$ coordinates increasingly; the appended structural zero is not counted. Fix a read rank $2\le j\le D$. If the old spectra agree to within $\epsilon$ in sorted sup norm and the two rank-$j$ reads agree to within $\epsilon$, then
\[
 \|p^\uparrow-q^\uparrow\|_\infty\le C_D\epsilon^{1/M},
 \qquad M=\max(2,j-1,D-j+1).
\]
This matches [Euclid's rank-dependent cluster obstruction and joint-noise approach](https://github.com/eliottcassidy2000/math/commit/b9771ba9d4a56ac6273dc2b9355226a94a52d5d8) using a separate bridge-critical-point argument. The extra result here tracks the amount of padding and the profile spread quantitatively, uniformly even when $m$ grows. In particular the best middle rank has exponent $1/\max(2,\lceil D/2\rceil)$, strictly better than the largest read for $D\ge4$. The bottom read still has the earlier $1/D$ bound. This is an inverse theorem for a restricted shared CRT chart, not a resolution of [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## Data and the bridge critical point

Write $P(z)=\prod_i(z-p_i)$, $Q$ for the other occupancy polynomial. The [old and padded characteristic polynomials](https://github.com/eliottcassidy2000/math/blob/f5861a87582e6d208bc45bd73ea228907ae1ed0b/05-knowledge/results/shared_crt_gram_empty_mark_sharp_noisy_inverse_erdos_20261212.md) are $zP'(z)/D$ and $F_P(z)=(mP(z)+zP'(z))/(D+m)$. Thus old noise matches the ordered critical points $c_i$ of $P$ and $\tilde c_i$ of $Q$ to within $\epsilon$, after removing one structural zero. Write $\lambda,\tilde\lambda$ for the padded read. Negative rank-one interlacing gives $p_{j-1}\le\lambda\le p_j$ in increasing order.

In every nonzero gap $(a,b)=(p_i,p_{i+1})$, its intervening critical point is at least $(b-a)/D$ from either endpoint. Indeed the log derivative at the critical point $c$ has equal positive and negative reciprocal sums. The term $1/(c-a)$ on the left is bounded by $(D-1)/(b-c)$ on the right; similarly for the other end. This identifies a *bridge* critical point inside the read gap, $c_{j-1}$, which cannot sit too close to either end relative to that gap.

## Root-disk comparison at the marked rank

Take the union of disks of small radius $r\ge\epsilon$ about the roots of $P$. At a boundary point $z$ choose a reference root $x$ with $|z-x|=r$. Put $L=|x-\lambda|$ and $A_i=r+|x-c_i|$. Since $z$ is outside every open root disk,
\[
 |P(z)|\gg_D r\prod_i A_i .
\]
For this inequality assign each $c_i$ between successive roots to the outer one on its side of $x$, thereby using each root except one copy of $x$ once. The root distances from $x$ in this matching dominate the respective critical distances from $x$. Also $|z-p_i|\gg r+|x-p_i|$ by the triangle inequality and the disk boundary.

If $x<\lambda$, it is a root at or to the left of $p_{j-1}$. Call the critical indices $i\ge j-1$ good. For $i\ge j$ the critical point lies at or to the right of $\lambda$, and for the bridge $i=j-1$ the gap bound gives $|x-c_i|\ge L/D$. The latter follows by adding the distance from $x$ to $p_{j-1}$ and at least $1/D$ of the read gap; if the gap has length zero, it holds directly. The number of bad indices is $j-2$. If $x>\lambda$, use the mirror argument: good indices are $i\le j-1$, again including the bridge, and there are $D-j$ bad indices. If $x=\lambda$, take every index good and $L=0$.

Consider the straight segments from $\lambda$ to $z$ and from $\lambda$ to $\tilde\lambda$. For all points on them, factors measuring distance to either $c_i$ or $\tilde c_i$ are bounded by
\[
 B_i=
 \begin{cases}
 C_D A_i&\text{if good},\\
 C_D A_i(1+L/r)&\text{if bad}.
 \end{cases}
\]
The good bound follows by distance at the two endpoints, using $A_i\gg_D r+L$; for the other factors use the triangle inequality. Here $\epsilon\le r$. One may additionally cap these bounds by an absolute constant since the whole calculation takes place in a fixed complex neighborhood of $[0,1]$.

Telescoping the products bounds $|P'-Q'|$ along either segment by $C_D\epsilon\sum_k\prod_{i\ne k}B_i$. At the anchor the root equation gives
\[
 (P-Q)(\lambda)=-\frac{D+m}{m}F_Q(\lambda)-\frac{\lambda}{m}(P'-Q')(\lambda).
\]
The derivative of $(D+m)F_Q/m$ is $(1+1/m)Q'+zQ''/m$. Use $\tilde\lambda$ as the exact zero, and only then integrate $P'-Q'$ from $\lambda$ to $z$. Keeping this last segment's length $O(L+r)$ gives
\[
 |P(z)-Q(z)|\ll_D\epsilon\left[
   \prod_i B_i +(L+r+1/m)\sum_k\prod_{i\ne k}B_i\right].
\]
This length and the factor $1/m$ are important: bounding both by one loses the padding-dependent estimate.

Set $b$ equal to the number of bad factors on this side. The ratio of the full product to $\prod A_i$ is $O_D((1+L/r)^b)$. If a bad factor is omitted, its denominator is at least $r$ and there are only $b-1$ bad numerators; if a good factor is omitted, its denominator is at least $(r+L)/D$. Thus the ratio for any omitted-factor product is at most $C_D(1+L/r)^b/(r+L)$, also for $b=0$. Dividing by the boundary lower bound yields the sharper estimate
\[
 \frac{|P(z)-Q(z)|}{|P(z)|}
   \ll_D\frac{\epsilon}{r}(1+L/r)^b
       \left(1+\frac1{m(r+L)}\right).
 \tag{*}
\]
The absolute distance $L$ is bounded by the known spread $S=\max p_i-\min p_i$ because the nonbottom read is inside that occupied interval.

For $D\ge3$, put $B=\max(j-2,D-j)\ge1$. Estimate (*) is less than one on the whole boundary, by a dimension-dependent margin, if
\[
 r=C_D'\left[
   \epsilon+(\epsilon S^B)^{1/(B+1)}
      +\sqrt{\epsilon/m}+(\epsilon S^{B-1}/m)^{1/(B+1)}
 \right],
\]
with $S^0=1$. Indeed expand the two factors, use $b\le B$, and bound $(1+L/r)^B$ and $(1+L/r)^{B-1}$ by constants times one plus the respective powers of $S/r$. For $D=2$, $b=0$ and the sufficient radius is $C'(\epsilon+\sqrt{\epsilon/m})$. This covers small $\epsilon$; for larger noise there is a trivial bound. Increase the radius slightly if circles are tangent. The [root-disk form of Rouché's theorem](https://aalexan3.math.ncsu.edu/articles/polyroots.pdf) matches roots in each connected component, whose diameter is at most $2Dr$. Thus the displayed radius bounds sorted matching up to a dimension constant. In particular $S\le1$ and $m\ge1$ give the headline exponent. Fully repeated roots and endpoints are included.

For two marks the padding interpolation is sharp uniformly. From the uniform pair to $(1/2-h,1/2+h)$ the old read is exact, and the upper padded root moves by
\[
 \epsilon=\frac{\sqrt{1+4m(m+2)h^2}-1}{2(m+2)},\qquad
 h^2=\frac{(m+2)\epsilon^2+\epsilon}{m}.
\]
This follows by solving the quadratic padded polynomial. For example, the square-root loss survives at $\epsilon\ll1/m$, whereas the error is linear in $\epsilon$ when $\epsilon\gg1/m$.

## Several reads, with the same quantitative padding bound

Choose any nonempty set of nonbottom ranks at the same padding $m$ and assume each chosen read is accurate to $\epsilon$. Place cuts after occupancies with indices $j-1$ for the chosen ranks $j$, and let $B$ be the longest block length minus one. The same quantitative radius, including its dependence on $S$ and $m$, holds with this $B$.

To see this, for a reference root $x$ in a block between cuts $a$ and $b$, choose the closer available anchor among the padded reads in the gaps at $a$ and $b$. For the extreme blocks there is only one adjacent read, so use that one. If $L$ is the anchor distance then any critical point outside the block, other than the two bridge points, is at distance at least $L$ from $x$: it is beyond one of the adjacent read gaps. Each available bridge point is at distance at least $L/D$ by the same gap estimate, whether or not its read was chosen as anchor. Hence every critical factor outside the interior indices $a+1,\ldots,b-1$ satisfies the good-factor bounds, leaving at most the block length minus one bad factors. Apply (*) without any other change. A root that is itself also a read can simply use that exact-location anchor.

## Why the exponent is sharp

For $D\ge3$, put $m=\max(j-1,D-j+1)$. Form a cluster of $m$ roots of width $\eta$ at a positive interior level and take all other roots as fixed distinct outliers on one side. If $m=j-1$, place the cluster below the outliers. At collision the rank-$j$ padded eigenvalue is the isolated read in the first gap above that cluster. If $m=D-j+1$, put the cluster above the outliers. The rank-$j$ padded eigenvalue is now the isolated read in the gap below the cluster. The strict gap roots follow from the negative rank-one secular equation on the space spanned by the cluster constant vector and the distinct outlier positions; all overlap weights there are positive. For $j=D$ or $j=2$, this is the same one-separated-root mechanism as in the earlier top-read example.

For any fixed $m$, a vertical shift of the occupancy polynomial by a small nonzero constant times $\eta^m$ leaves the old spectrum unchanged. In cluster coordinates it changes a fixed simple real-rooted polynomial by a small fixed nonzero constant, so its sorted roots move by order $\eta$ while remaining real and positive. The simple isolated padded read shifts by order $\eta^m$. Trace normalization is unaffected by the vertical shift. For $D=2$, the symmetric pair near $p=(1/2,1/2)$ gives the known square-root example. Rational profiles can approximate the constructed positive profiles more closely than their spectral difference, since both Gram spectra are Lipschitz in occupancies via their compression forms.
