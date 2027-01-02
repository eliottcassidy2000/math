# Odd-source contamination in the moving-rank endpoint test

For the odd map $Sx=(3x+1)/2^{v_2(3x+1)}$ put $f(x)=1+1/(3x)$ and $Q_n(x)=\prod_{j<n} f(S^jx)$. Use [Plasma's support description](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/profile_endpoints.tex#L15-L91): at a **nonperiodic** target $y$ coprime to 6, $m(y)$ is the infimum of reciprocal products over all unit-source histories. Every hit there is a first hit.

The [moving finite rank argument](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/profile_endpoints.tex#L1331-L1397) uses $Q_n(x)^{-1}\ge m(y)^2$ for arbitrary odd sources of depth at least three. One can separate the two signs more strongly.

**Theorem.** For every odd $x$ with $S^n x=y$ nonperiodic and $n\ge4$ put
$$b_n=1-(2/3)^n-\frac1{2^n-2},\qquad c_n=\frac{3}{13b_n-3}.$$
Then, uniformly over the source and rank,
$$Q_n(x)^{-1}\ge m(y)^{1+c_n},\qquad c_n\downarrow 3/10.$$
For a nonunit the ratio of its product to the supremal unit product is at most $1+3/(13x)$ at **every** positive depth. This is an upper estimate, not a sharpness claim.

## Pay for the missing predecessor

Only $3\mid x$ needs attention. The odd unit $w=4x+1$ has $Sw=Sx$. From $w$ continue backwards using at each stage an odd unit predecessor with exponent at most four (the first eligible parity and its successor two later cannot both yield multiples of three). This is the direct branch in the [prefix-cut optimizer](https://github.com/eliottcassidy2000/math/commit/0a37d70817393cfb7cdf2735ef0032b1c053e82b); optimality is not needed.

The successive sources are at most
$$U_j=(16/3)^j(w-1/13)+1/13,\quad U_0=w,$$
since $3U_j=16U_{j-1}-1$. Their factors are at least $f(U_j)$, whose product over $1\le j\le r$ telescopes to $(16/3)^r w/U_r$. The actual paths are finite unit witnesses to the same target. Letting $r\to\infty$ gives
$$m(y)Q_n(x)\le\frac{f(x)}{f(w)}\frac{w-1/13}{w}=1+\frac3{13x}.$$
With only $r$ extra steps the right side increases by $(3/16)^r/(52x)$.

## Price the first nonminimal exponent

Write $H_j$ for the total number of divisions at the first $j$ odd steps, $H_0=0$. The exact affine expansion is
$$Q_n(x)=1+\frac1x\sum_{l=1}^n \frac{2^{H_{l-1}}}{3^l}\ge1+A/x,\qquad A=1-(2/3)^n.$$
We show $x\log Q_n(x)\ge b_n$. If $x\ge2^{n-1}-1$, use $\log(1+t)\ge t-t^2/2$ directly. Otherwise a first exponent greater than one occurs at step $j\le n-2$: $j-1$ successive minimal steps force $2^j\mid x+1$ because $S^i x+1=(3/2)^i(x+1)$ on that run and $S^i x$ is odd.

Every term after step $j$ is at least twice its minimal value. The extra sum inside the factor $1/x$ is thus at least
$$(2/3)^j-(2/3)^n\ge(5/9)(2/3)^j\ge 2/(3x).$$
For the last step use $x\ge3$ at $j=1$ and $x\ge2^j-1$ at $j\ge2$, with minimum $x(2/3)^j\ge4/3$. Now $Q_n(x)\ge1+A/x+2/(3x^2)$. Applying $\log(1+t)\ge t/(1+t/2)$ gives $x\log Q_n(x)\ge A$ since $A(A+2/(3x))/2\le11/18<2/3$.

Finally $\log(mQ_n)\le3/(13x)\le3\log Q_n/(13 b_n)$, proving the assertion.

## Signed consequence

Let $R=(Q_n^{-1}-m)/(Q_n^{-1}+m)$. The negative part is at most $\tanh((c_n/2)\log(1/m))$. At fixed nonperiodic $y$, a nonunit source at depth tending to infinity must tend to infinity, because each fixed start can visit $y$ at most once. The first estimate therefore kills the negative part uniformly on any finite set of such targets. Using the [large-target limit and $G<6/5$ in the source](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/profile_endpoints.tex#L1229-L1409) yields
$$\limsup_{n\to\infty}\sup_{y\ \mathrm{nonperiodic},\,S^nx=y}(-R)_+\le\tanh((3/20)\log G)<0.02735.$$
In contrast, the positive limiting supremum on this sector is $(G-1)/(G+1)$ for the source's moving ranks, by the fixed-depth offset and taking targets large first. This does not imply $G=1$ and says nothing about the negative limit on extra cycles.

Exact checks on 1,500 odd multiples of three below 9,000 verified the five finite backward rebates and 25,500 forward rational lower tests through depth 20. The checks concern the path inequalities, not a numerical evaluation of the infinite support infimum.
