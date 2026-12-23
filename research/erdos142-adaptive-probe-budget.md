# The logarithmic cost in the fixed-length sampling theorem

**PROVED.** In [the sparse transferred-length theorem, §§1–3](erdos142-sparse-transferred-lengths.md)
replace the single-length bound for the number of readings and cells by
$$
    O_k\!\left(J^{\beta_k}(\log J)^2\right),
    \qquad \beta_k=\frac1{\lceil\log_2 k\rceil}.                   \tag{1}
$$
This keeps relative error $O(1/\log J)$, all six powers $1,2,3,4,6,9$,
the common-grid conclusion and the restriction to nearby available
integer lengths. The latter can now be the [golden-word targets](chan-pak-golden-four.md)
within $v^{7/8}$ above $v$, by taking $\epsilon=1/8$ there. Take
the old unrestricted transferred windows if the final content test is
needed. Constants in (1) concern oracle queries. Locating a witness or
computing its extremal set is not charged.

**Why five matters.** At $k=3,4$ the power of $J$ is $1/2$. At
$k=5,6,7,8$ it is $1/3$. The fixed-$k$ input is
[O'Bryant's progression-free construction](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v18i1p59).
The integer $\lceil\log_2 k\rceil$ also counts the minimum binary
width needed for one of $k$ labels. This width interpretation alone
does not prove the construction bound. The earlier exponent five on
$\log J$ came from estimating search costs, so it cannot serve as
an invariant of the [quintic block substitution](chan-pak-golden-quintic-twins.md).
The actual connection to that problem is the supply of nearby integer
arguments, with almost no change in the observed densities.

## Refine using a bound on downward variation

Write $F_k(n)=\log n-\log r_k(n)$, $\tau=1/\log J$,
$B=\lceil\log_2(1024/\tau)\rceil$, $D=1+F_k(2^{19J})$.
Keep the buffered search in [§2](erdos142-sparse-transferred-lengths.md#2-two-exterior-readings-detect-every-large-excursion).
All readings of $F_k(w)$ at $s(w)$ have exponentially small errors by the
[separated-copy estimate (4)](erdos142-sparse-transferred-lengths.md#2-two-exterior-readings-detect-every-large-excursion),
also when the shift is $O(w^{7/8})$. At a bisection depth with
typical width $w$ in dyadic exponents, the buffered intervals have
overlap $O(1+B/w)$ on unit steps. The widths differ by at most one
at each depth. Since the dyadic losses telescope, at most
$O((1+B/w)D/\tau)$ cells fail there. Summing over geometrically
decreasing widths down to one gives
$O((\log J+B)D/\tau)$ queries and $O(BD/\tau)$ failed unit shells.

For each such shell $[2^j,2^{j+1}]$ and each $i$ put
$$
 a=2^{ij-B},\qquad b=2^{i(j+1)+B},\qquad T=F_k(b)-F_k(a)\ge0 .
$$
Let $\widehat T$ be the observed difference, $H=\max(0,\widehat T)+\tau$.
Then $T\le H\le T+2\tau$. Define $C_H=8\min(1,H)$.
For any two integers $x\le y$ in the powered shell,
$$
      F_k(y)\ge F_k(x)-C_H\log(y/x)-\tau/64.                    \tag{2}
$$
Indeed for $H\ge1$ use monotonicity of $r_k$. Otherwise partition
the added $y-x$ integers into pieces of length at most $a$. Writing
$\delta=r_k/\mathrm{id}$ gives
$$
 \frac{\delta(y)}{\delta(x)}
 \le 1+\frac{y-x}{y}\left(\frac{\delta(a)}{\delta(x)}-1\right)
             +\frac a y\frac{\delta(a)}{\delta(x)},\qquad
 \frac{\delta(a)}{\delta(x)}\le e^T(1+x/b).
$$
The latter bound partitions $b$ into pieces of length at most $x$.
Now $x/b,a/y\le\tau/1024$ and $e^T\le1+2T$ for $0\le T\le1$.
Taking logarithms proves (2).

Bisect the failed shell in $\log n$, rounding to integers and
sharing the endpoint. Stop a subcell $[l,r]$ when for each $i$
$$
 C_H i\log(r/l)\le\tau,\qquad
 \widehat F_k(r^i)-\widehat F_k(l^i)\le\tau ,
$$
where $H$ depends on the shell and power and hats denote the nearby
readings. By (2) from both sides the oscillation on that cell is at
most $4\tau$. Only $O(\log(1/\tau))$ depths are needed by (4).

At a given depth the first test fails at most $O(H/\tau)$ times
per shell and power by summing widths. For the second test, take
all disjoint interiors where it fails. Each true increase exceeds
$\tau/2$. Their sum is at most the net change on the shell plus the
downward variations across the gaps, including end gaps. The net
change is at most $T+2\tau/1024$ by the exterior readings. If there
are $m$ failures, (2) bounds the total gap cost by
$C_H i\log 2+(m+1)\tau/64$. Absorb the last term to get
$m=O(H/\tau)$. Across all failed shells and powers $\sum H=O(BD)$
by overlap and the shell count. The fine search costs
$$
         O\left((BD/\tau)\log(1/\tau)\right)
           =o\left((D/\tau)\log J\right).
$$
The additional cuts to control $\log\log n$ and the final readings
fit in the same bound. Apply $D=O_k(J^{\beta_k})$. This changes
neither the fixed-length residual criterion nor the simultaneous
argument across all $k$.

## A matching lower power in the oracle model

**PROVED for scalar comparison sequences.** For each fixed $0<\beta\le1/2$
and any constant $K>0$, a deterministic algorithm guaranteeing relative
error at most $K/\log J$ over the class below needs
$\Omega_{\beta,K}(J^\beta(\log J)^2)$ queries in the worst case.
It may query at arbitrary integers. Thus the bounds match in this model.

Use $f_0(x)=c((1+x)^\beta-1)$ with $c=1/50$, $x=\log n$ and
$Y=J\log 2$. Form
$$
             a(n)=\left\lceil n\exp(-f_0(x)-b(x))\right\rceil .
$$
Set $h=10(K+1)/\log J$ and $w=100hY^{1-\beta}/(c\beta)$.
Pack $\lfloor Y/w\rfloor$ disjoint intervals of length $w$ into
$[Y,2Y]$. In each interval put a single rising ramp from zero to $h$
of width $20h$, starting at one of the positions $40hj$ in the first
half, relative to its left endpoint, with the entire ramp in that
half. Stay at $h$ until the midpoint, then fall linearly to zero
over the second half. Take $b=0$ elsewhere. For large $J$ the rise
slope is $1/20$ and the fall slope in magnitude is
$2h/w<c\beta(1+2Y)^{\beta-1}$. Thus $0\le(f_0+b)'\le1/10$ off the
corners. The [scalar inequalities in §5](erdos142-sparse-transferred-lengths.md#5-sharpness-for-the-elementary-inequalities)
follow unchanged, since $h$ tends to zero. In particular the counts
are nondecreasing, subadditive, satisfy $a(3n)\ge2a(n)$ and
$a(2nm)\ge a(n)a(m)$, and have logarithmic loss
$c(\log n)^\beta+O(1)$.

There are $\asymp Y^{1-\beta}$ possible positions independently in
each of $\asymp Y^\beta\log J$ intervals. Two different choices
differ by the full $h$ at some point in the first half with room
for rounding to the nearest integer length after exponentiating.
The count ratio there is $e^h(1+O(e^{-0.9Y}))$, greater than
$(1+K/\log J)/(1-K/\log J)$. They require different transcripts.
At any fixed query there are at most three replies. The fall is
fixed, the plateaus give two values, and at most one of the disjoint
possible ramps contains the query in its interior. A ternary decision
tree therefore has depth at least the base-three logarithm of the
number of choices, as claimed.

The comparison sequences need not be progression-free maxima.
The bound locates the limit of the elementary estimates, without
supplying the missing asymptotic values at the selected lengths.
