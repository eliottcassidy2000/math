# The exceptional exponent survives deletion of shell pairs

**PROVED reduction for the true disk.** There is a two-label
test directly at the exceptional shared roots. It retains the exact
growth exponent of **every fixed untrimmed moment**, and the
maximum exponent. One may exclude all direct dilation matches,
a band around them almost as wide as the squared peak height, and
all Gaussian point pairs sharing a sufficiently large square divisor.
The result concerns signed excess. Its required upper bound remains
**OPEN**.

## What is being compared

Use the [adaptive blocks](torus-hardy-exceptions.md). Write
$t_j=(\delta j)^{2/3}$, $x_j=t_j^2$, $R=t_J$, $I=(J,2J]$ on the
integers, $D\subset I$ for the adaptive all-depth returns, $B\subset D$
for the specified exceptional roots and $V_j$ for the chain mean square.
We use dyadic $J$ tending to infinity. Write
$Y(x)=x^{-1/4}LP(x)$, $Y_j=Y(x_j)$. The upper bounds from the
grid proof imply $|Y_j|\le R^{o(1)}$ off $B$ in $D$, by absolute
summation of the low cutoff.

Use the compact shell weight of
[the six-label argument](torus-hardy-primitive.md#a-compact-shell-observable).
For $x=r^2$, $Q=(1,80,2000,160000)$ and signs $c_q=(1,-1,-1,1)$,
$$
 \begin{aligned}
 W(v)&=\mathbf1_{v\le0}-\tfrac12\int_{-1}^1\mathbf1_{v\le u}\,du,\\
 a_{x,h}(n)&=\sum_{q\in Q}(c_q/q)W((n/q-x)/h),\\
 S(x,h)&=\sum_{0\ne z\in\mathbb Z[i]}a_{x,h}(|z|^2),\qquad
 S(x,r)/\sqrt r=Y(x)+O(1).
 \end{aligned}
$$
Here $W(0)=1/2$. The last identity uses the
[first mean](../05-knowledge/results/cassidy_tournament_20261229/BLOCKS.md#an-unconditional-first-mean)
and holds for $r\ge2$. The positive and negative readings compare
shells on opposite sides of the center and include the two minus signs
of the four-count filter. Squaring $S$ compares like and unlike signs.

Fix $0<\kappa<2$. At each $x=x_j$, use a symmetric forbidden relation
on positive norm labels, containing all equalities and of maximum degree
$$
                \Delta_x\le R^{o(1)}(1+|Y(x)|)^{2-\kappa}.             \tag{1}
$$
Here and throughout, subpower bounds are uniform over a block.
One explicit choice forbids every pair satisfying
$$
 |80^a2000^b n-80^c2000^d m|
       \le (1+|Y(x)|)^{2-\kappa},
 \qquad 0\le a,b,c,d\le\lceil\log R\rceil .
$$
Each choice gives at most $O(1+(1+|Y|)^{2-\kappa})$ possibilities
for $m$ given $n$. This includes all direct $400^2$ contacts across
the entire adaptive chain. The proof allows even data-dependent
relations. No sign or orientation is assigned to ties.

Take $K=\lceil\exp((\log R)/\sqrt{\log\log R})\rceil$. For Gaussian integers
$z,w\ne0$ let $\mathfrak d=(z,w)$ be the common divisor ideal,
and put
$$
         s(\mathfrak d)=\prod_{\mathfrak p}
                  \mathfrak p^{\lfloor v_{\mathfrak p}(\mathfrak d)/2\rfloor}.
$$
This is the largest common square **root** in ideal divisibility.
Write $\mathcal P(x)$ for the sum of
$a_{x,r}(|z|^2)a_{x,r}(|w|^2)$ over ordered pairs of nonzero
Gaussian integers for which

* $(|z|^2,|w|^2)$ is allowed, and
* $N s(\mathfrak d)\le K$, where $N$ denotes ideal norm.

We retain pairs whose common divisor may have a large squarefree
part. The result does not assert pairwise coprimality. The
observable on the roots is
$$
                  Z_j=\left(\frac{[\mathcal P(x_j)]_+}{t_j}\right)^{1/2}.
$$

## Moment and count theorems

Use the normalized $\ell^p$ norm over the displayed index set. Put
$$
   \alpha_p(F,E)=\limsup_{J\to\infty}
          \frac{\log(1+\|F\|_{p,E})}{\log R}.
$$
For each fixed $2\le p\le\infty$,
$$
 \boxed{\displaystyle
   \alpha_p(Y,I)=\alpha_p(Y,D)=\alpha_p(\sqrt V,D)
      =\alpha_p(\mathbf1_B Z,D)=\alpha_p(Z,D).}                      \tag{2}
$$
In particular all five exponents are zero for $2\le p\le262/27$
by the [published-input peak estimate](torus-hardy-peaks.md#moment-range-and-the-remaining-obstruction).
For $p=p(J)\to\infty$ all five exponents again agree and equal
the maximum exponent. Indeed each displayed norm lies between
the corresponding maximum and $J^{-1/p}$ times that maximum.
The argument does not show that they are zero at all orders.

There is also a count criterion. For **every** $\epsilon>0$, require
for all sufficiently large blocks
$$
         \boxed{\#\{j\in B:\mathcal P(x_j)>t_j R^{2\epsilon}\}
                        \le R^\epsilon.}                            \tag{3}
$$
This is equivalent to Hardy. If Hardy fails then for some $\eta>0$
there are arbitrarily late blocks containing at least
$R^{\eta-o(1)}$ exceptional roots with
$$
           \mathcal P(x_j)=(1+o(1))t_j|Y_j|^2,\qquad
           |Y_j|\ge R^\eta .                                       \tag{4}
$$
Thus even the permitted pairs in (3) have to account for essentially
the full peak energy at those roots.

## Integer evaluation and the critical divisor sum

All coefficients in this test can be recovered as integers. Define
$$
 c_K(\mathfrak b)=\sum_{\mathfrak a\mid\mathfrak b,\ N\mathfrak a\le K}
                    \mu_G(\mathfrak b/\mathfrak a)
$$
with the Gaussian ideal Möbius function. Then $c_K(1)=1$,
$c_K(\mathfrak b)=0$ for $1<N\mathfrak b\le K$, and
$|c_K(\mathfrak b)|\le\tau_G(\mathfrak b)$, the ideal divisor count.
Indeed the sum of $c_K(\mathfrak b)$ over all divisors of a given
ideal $\mathfrak s$ equals $\mathbf1_{N\mathfrak s\le K}$ by
Möbius inversion. For fixed shell labels $n,m$, the multiplicity
before removing forbidden pairs therefore is exactly
$$
      \sum_{\mathfrak b} c_K(\mathfrak b)\,
                   r_2(n/g^2)r_2(m/g^2),\qquad g=N\mathfrak b.        \tag{5}
$$
Both points are divisible by $\mathfrak b^2$ precisely in the
subcount obtained by multiplying two Gaussian integers by a
generator of $\mathfrak b^2$. This explains the square in the
arguments. Formula (5) uses the same shell integers at smaller
norms. They can be read from a [window of shared readings](torus-hardy-window.md)
centered near the descendant with $400^s R\asymp R^{7}$,
since the labels are $O(R^2)$ and $7(1/3-\epsilon)>2$ for
$\epsilon<1/21$. The [distant variant](torus-hardy-descendant.md)
can also be used, with a constant enlargement of its base radius
to cover the fixed factor $160000$. These readings are additional
data, not just the values from $B$.

Dropping the forbidden relation temporarily, the sum is
$$
       S(x,r)^2 +\sum_{g>K}\ \sum_{N\mathfrak b=g}
                  c_K(\mathfrak b)\, S(x/g^2,r/g^2)^2 .               \tag{6}
$$
All sums have $g\ll R$. In particular
$\sum_{N\mathfrak b=g}|c_K(\mathfrak b)|\le g^{o(1)}$ as $g\to\infty$,
uniformly in $K$. One may use at most $\tau(g)$ ideals by the
two-square formula and at most $\tau(g)^2$ divisors per ideal,
since at most two prime ideals lie above a rational prime.

The forbidden part of (6), divided by $r$, is bounded by
$$
                       R^{o(1)}\Delta_x .                           \tag{7}
$$
Indeed in a fixed ideal there are $O(1+R/g^2)$ labels after
division by $g^2$. The relation pulled back to these labels still
has degree at most $\Delta_x$. Each label carries subpower
multiplicity. Sum over $g\ll R$, using
$\sum_{g\ll R}(1+R/g^2)\ll R$. This proof uses absolute values
only on the removed edges. In particular it cannot remove an
arbitrary relation of degree comparable to a power peak squared.

## Transferring all untrimmed moment exponents

Fix $p$ in (2). Write $A_J=1+\|Y\|_{p,I}$. The spacing of the
radii $t_j$ in a block is comparable to $R^{-1/2}$. The
[adjacent change estimate](torus-hardy-moments.md#why-angular-selection-preserves-even-a-divergent-moment)
also applies to any two real radii within $R^{-1/2+o(1)}$ of
one another, with error $R^{o(1)}$, by counting the intervening
integer shells. Therefore the exponents on the full and selected
grids agree. More explicitly, put $W_J=\lceil e^{\sqrt{\log R}/64}\rceil$.
Mapping each index to a selected index within $W_J$ steps has
multiplicity at most $2W_J+1$. Thus
$$
   \|Y\|_{p,I}\le (2W_J+1)^{1/p}\|Y\|_{p,D}+R^{o(1)},\qquad
   \|Y\|_{p,D}\le (2 W_J)^{1/p}\|Y\|_{p,I}.
$$
Use the usual convention $1/\infty=0$. For the chain norm the
initial term gives $\sqrt{V_j}\ge |Y_j|/\sqrt L$. Conversely
each list of descendant indices embeds in a bounded number of
dyadic blocks at radius $\asymp400^s R$ at a density cost
$O(W_J 8000^s)=R^{o(1)}$ for $s<L$. The triangle inequality
and $L=R^{o(1)}$ prove the third equality of exponents.

Here is the estimate for the dilated terms in (6). For
$K<g\ll R$ put $u=R/g$ and
$$
 T_g(j)=(t_j/g)^{-1/2} S(x_j/g^2,t_j/g^2).
$$
For $u$ above a fixed constant,
$$
       \|T_g\|_{p,I}\ll_p
               \max_{t_{J'}\asymp u} A_{J'} + O_\tau(u^\tau)         \tag{8}
$$
for every fixed $\tau>0$. Here and below $J'$ ranges over a
bounded number of dyadic blocks, with absolute comparison factors.
At bounded $u$ use $O(1)$ with the fixed dilations understood.
To prove (8), the average defining $S$ uses, for $-1\le z\le1$,
the radii
$$
             f_z(t_j)=\sqrt{t_j^2+zt_j}/g .
$$
These lie at scale $u$ with consecutive gaps comparable to
$R^{-1/2}/g=u^{-1/2}g^{-3/2}$. Map to the closest grid points
there. The multiplicity is $O(g^{3/2})$, canceled by the ratio
of the two block sizes in normalized averages. The variation
cost is $O_\tau(u^\tau)$ by the shell bound at the **smaller**
radius. All changes of normalization are bounded. Apply the
triangle inequality to the central term and average over $z$.
The mesh argument does not require the smaller sites to be shared
returns.

Let $\alpha=\alpha_p(Y,I)$. By its definition (8) gives
$\|T_g\|_{p,I}\ll_{p,\tau}(1+R/g)^{\alpha+\tau}$.
Dividing (6) by $t_j$ gives the weight $1/g$ on $T_g^2$.
This is the critical harmonic sum. Since $p/2\ge1$, use the
triangle inequality in $L^{p/2}$, the divisor bound and
$|D|\gg J/W_J$. The resulting upper exponent of the normalized
pair sum is at most $2\alpha$, on letting $\tau\downarrow0$.
For (7) use $\|\Delta\|_{p/2,D}\le R^{o(1)}
(1+\|Y\|_{p,D})^{2-\kappa}$. This proves both upper bounds on
the right of (2). It also finishes the proof if $\alpha=0$.

Suppose $\alpha>0$. Choose $0<\beta<\alpha$ and select an infinite
sequence of dyadic blocks setting new records for $A_J/R^\beta$.
For these blocks, all the blocks $J'$ used for $g>K$ are earlier,
so (8) with $\tau<\beta$ gives
$$
                   \|T_g\|_{p,I}\ll_{p,\beta} g^{-\beta} A_J .
$$
For bounded $u$ this follows from $A_J/R^\beta\to\infty$.
Consequently the entire tail of (6), divided by $t_j$, has
$L^{p/2}(D)$ norm at most
$$
 C_{p,\beta} W_J^{2/p} A_J^2
        \sum_{g>K} g^{-1-2\beta+o(1)}
          \ll_{p,\beta} W_J^{2/p} A_J^2 K^{-\beta}.                 \tag{9}
$$
The choice of $K$ makes this $o(W_J^{-2/p} A_J^2)$.
The bound (7) is also negligible on this scale by (1) and
$A_J\ge R^\beta$. The central square $S(x_j,t_j)^2/t_j$
differs from $Y_j^2$ by $O(1+|Y_j|)$, negligible in the same
norm. Meanwhile
$\|\mathbf1_B Y\|_{p,D}\gg W_J^{-1/p} A_J$ since off $B$ the
observable is subpower. Taking positive parts is 1-Lipschitz.
We obtain $\|\mathbf1_B Z\|_{p,D}\gg W_J^{-1/p} A_J$ along
these records. Its upper exponent is therefore at least $\beta$.
Letting $\beta$ increase to $\alpha$ proves (2), including
$p=\infty$. This proof is at each fixed order. No uniformity
in a varying order is needed.

## Many roots in the very same block

If Hardy fails, the [adaptive maximum criterion](torus-hardy-exceptions.md)
implies $\alpha_\infty(Y,I)>0$. Use the preceding records for
$p=\infty$. On each such block (7) and (9) give the uniform
absolute estimate
$$
            \sup_{j\in D}
            \left|\mathcal P(x_j)/t_j-Y_j^2\right|=o(A_J^2).
$$
Within the block there are at least $R^{\beta-o(1)}$ consecutive
sites with $|Y_j|\ge A_J/2$ by the adjacent change bound, using
the longer side of a maximizing index and $A_J\ge R^\beta$.
Here one can take $\beta<1/2$ by the elementary area bound.
Break these sites into windows of $W_J$ indices. Each supplies a
distinct root in $D$, necessarily in $B$. This gives (4) for
any $0<\eta<\beta$ and contradicts (3) for $\epsilon=\eta/2$.
Conversely Hardy gives $\alpha_\infty(Z,D)=0$ by (2) so the
set in (3) is eventually empty at every fixed positive exponent.

## A sharp degree boundary for arbitrary deletions

The exponent two in (1) cannot be included uniformly over forbidden
relations on the putative power-peak blocks. This is a conditional
statement about the shape of such a failure. It does **not** prove
that these blocks exist.

Start with the diagonal alone forbidden. Take the roots in (4)
where the pair sum is $(1+o(1))r|Y(x)|^2$. Write $U=|Y(x)|$
and choose $D_0=\lceil C U^2\rceil$ for a sufficiently large
**fixed** $C$. There is an additional relation of maximum degree
$O(U^2)$ making the remaining signed sum negative. It suffices to
forbid distinct pairs inside each of the bins of width $D_0$
partitioning $[x-r/2,x]$, allowing a shorter last bin.

In fact $U\ll r^{1/6+o(1)}$ by the truncated circle formula
with cutoff $\lfloor r^{2/3}\rfloor$, so $D_0=o(r)$.
Only the $q=1$ band occurs on this interval, with weight at
least $1/4$. It contains $(\pi/2+o(1))r$ lattice points by the
same elementary circle estimate at its endpoints. Cauchy–Schwarz
on bin populations gives $\gg rD_0$ ordered pairs, with absolute
implied constant. Repeated norms cost $r^{1+o(1)}=o(rD_0)$
by the divisor bound and the power lower bound on $U$.

For two distinct norms in the same bin to share a squared ideal
of norm $g^2$, we need $g^2\mid n-m$, so $g\le\sqrt{D_0}$.
For each $g>K$ up to this bound there are $O(r/g^2)$ possible
first labels and $O(D_0/g^2)$ possible second labels. Uniformly
for $n,m\ll R^2$, the two multiplicities together are at most
$\exp(O(\log R/\log\log R))$, by the elementary prime split in
[the adjacent change proof](torus-hardy-moments.md#why-angular-selection-preserves-even-a-divergent-moment).
There is no need to count ideals here since divisibility of both
norms is necessary. Thus the loss is at most
$$
    O\left(rD_0 K^{-3}\exp(O(\log R/\log\log R))\right)=o(rD_0).
$$
This is why we chose the larger subpower $K$. The removed
positive contribution is at least an absolute constant times
$rD_0$, larger than the original sum for $C$ large enough.
The construction describes a hostile choice of relation. It
does not assert that a symmetric dilation rule applied to all
four bands at this width would have the same effect.

## What remains

For the explicit relation in (1), recovering the shell integers
fixes (5) exactly. The unresolved step is a uniform bound on how
often the positive imbalance of the remaining signed pairs exceeds
the threshold in (3). The [fixed-order transfer for aligned bands](../05-knowledge/results/cassidy_same_shells_20261229/BANDS.md)
compares other observables. It does not supply this upper bound.
For related recovery results, [erasure correction](../05-knowledge/results/cassidy_same_shells_20261229/ERASURES.md)
uses weighted physical counts, while the
[local four-count theorem](torus-hardy-window.md) uses the
actual angular readings. Neither treats integer identification
as a substitute for signed cancellation.

**FINITE-EXACT.** Run
`python3 -B 04-computation/experiments/torus_hardy_pairs.py` from the repository root.
The script checks all 4096 ordered pairs of positive labels through 64
at $K=1,2,4,8$, including empty shells. It also checks a single disk
at natural width and all four dilations in a narrower rational test
window chosen for direct enumeration. The [finite check](../04-computation/experiments/torus_hardy_pairs.py)
compares (5) to Gaussian integer gcds and tests the exclusion of ties
and dilation contacts. See the [exact output](../04-computation/experiments/torus_hardy_pairs.txt).
