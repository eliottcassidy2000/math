# The logarithmic split heap is optimal for every critical power cost of order at least two

This extends [Euclid's quadratic logarithmic heap](https://github.com/eliottcassidy2000/math/commit/a59ea86b012d328a7451ba1b197242db8c142aa8). Start from unit mass and split one positive part into two at each step. With $k$ parts write $S_k^{(r)}=\sum_i m_i^r$. For every fixed real $r\ge2$,
$$
\inf\sum_{k=1}^n k^{r-2}S_k^{(r)}
=
\frac{1-2^{1-r}}{(r-1)(\log2)^r}\log n+O_r(1).
$$
The same holds for integer splits starting from $n$ unit rows, after normalizing masses by $n$. The same single log-heap schedule (with rounding in the integer case) achieves the bound for every such $r$.

## Sharp entropy exchange at one split

Let $q=1-p$, $t=pq$, $h=-p\log p-q\log q$, and $g_r=1-p^r-q^r$. We claim
$$
h^r\le \frac{(\log2)^r}{1-2^{1-r}}\,g_r .
$$
The elementary binary entropy bound is $h\le(\log2)\sqrt{4t}$. For completeness put $x=|p-q|$ and subtract $h$ from $(\log2)\sqrt{1-x^2}$. The derivative is $\operatorname{atanh}x-(\log2)x/\sqrt{1-x^2}$; the sign changes only once, from positive to negative, since $\operatorname{atanh}x\sqrt{1-x^2}/x=u/\sinh u$ for $x=\tanh u$. The difference vanishes at both ends.

Also
$$
\frac{g_r}{t}=(r-1)\int_0^1[(p+qy)^{r-2}+(q+py)^{r-2}]\,dy .
$$
The product of the two bases is $y+(1-y)^2t$, at least $4t$ times the symmetric product $((1+y)/2)^2$. By AM–GM and $r-2\ge0$, the integrand is therefore at least $(4t)^{(r-2)/2}$ times its symmetric value. Multiplying back by $t$ gives $g_r\ge(1-2^{1-r})(4t)^{r/2}$ and proves the claim, sharp at $p=q$. A split of mass $m$ adds entropy $mh$ and decreases power sum by $m^r g_r$.

## Lower bound with an additive constant

Put $W_j=\sum_{i=1}^j i^{r-2}$, and $\Delta_j=S_j^{(r)}-S_{j+1}^{(r)}$. Then the cost is $W_n S_n^{(r)}+\sum_{j<n}W_j\Delta_j$. Hölder after the one-split inequality gives
$$
\sum_{j<n}W_j\Delta_j\ \ge\
\frac{1-2^{1-r}}{(\log2)^r}
\frac{H_n^r}{\left(\sum_{j<n}W_j^{-1/(r-1)}\right)^{r-1}},
$$
where $H_n$ is final Shannon entropy. The denominator base is $(r-1)^{1/(r-1)}\log n+O_r(1)$ by summing $W_j=j^{r-1}/(r-1)+O_r(j^{r-2})$. Jensen gives $H_n\ge-\log S_n^{(r)}/(r-1)$.

Write $y=n^{r-1}S_n^{(r)}\ge1$. The terminal term is at least $c_r y$ for a constant $c_r>0$. Also $H_n\ge L-u$, where $L=\log n$ and $u=\log y/(r-1)\in[0,L]$. The convexity inequality $(L-u)^r\ge L^r-rL^{r-1}u$ makes the entropy term at least $B_r\log n-O_r(1)-C_r\log y$, for the asserted $B_r$ and a constant $C_r$. Minimizing $c_r y-C_r\log y$ over $y\ge1$ costs only $O_r(1)$.

## Upper bound and integer transport

Use mass $\log(1+1/i)/\log2$ at heap node $i$. It is exactly the sum of the masses at $2i$ and $2i+1$. Splitting in index order leaves the frontier $k,\ldots,2k-1$. Its power sum is
$$
(\log2)^{-r}\sum_{i=k}^{2k-1}\bigl[\log(1+1/i)\bigr]^r
= B_r k^{1-r}+O_r(k^{-r}).
$$
Hence the weighted cost has leading term $B_r\log n$ and bounded remainder.

For integer rows, stop this schedule at $K=\lfloor n/3\rfloor$ (small $n$ are irrelevant). The smallest mass then exceeds $1/n$ for all sufficiently large $n$. Round cumulative masses in physical leaf order to the $1/n$ grid; every old block is a contiguous union of leaves, hence has mass error at most $1/n$, and no rounded leaf vanishes. At frontier $k\le K$, each mass is $O(1/k)$, so the power sum changes by $O_r(k^{2-r}/n)$ by the mean-value inequality. After multiplying by $k^{r-2}$ and summing, this is $O_r(1)$. At the rounded frontier all original integer blocks have bounded size, so splitting them to singletons gives $S_k^{(r)}=O_r(n^{1-r})$ for the remaining stages and adds $O_r(1)$ weighted cost. This proves the same sharp leading constant with bounded error on the actual integer tiling.
