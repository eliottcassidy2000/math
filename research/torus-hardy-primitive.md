# Six distinct recovered shell labels at an exceptional root

**PROVED reduction.** A power-sized near-record error at a shared
return forces positive signed excess among sextuples of Gaussian
points whose norms are all distinct and whose common Gaussian
divisors are units. The excess is tested at that very root. The
upper bound for it remains **OPEN**.

## A compact shell observable

Write $x=R^2$, $Y(x)=x^{-1/4}LP(x)$, and use
[the four disk dilations](torus-hardy-grid.md),
$Q=\{1,80,2000,160000\}$, with signs $c=(1,-1,-1,1)$.
Here $N$ includes the origin. Put
$$
 W(v)=\mathbf1_{v\le0}-\tfrac12\int_{-1}^1\mathbf1_{v\le u}\,du,
 \qquad
 a_{x,h}(n)=\sum_{q\in Q}\frac{c_q}{q}
              W\left(\frac{n/q-x}{h}\right),
 \qquad
 S(x,h)=\sum_{z\in\mathbb Z[i]}a_{x,h}(|z|^2).
$$
This weight has absolute value at most one per point, is zero
outside the four bands $|n-qx|\le qh$ and retains the convention
at the central jump. For $0<h<x$ the origin does not contribute.
The sum equals $LP(x)$ minus its uniform average on $[x-h,x+h]$,
since the linear main term cancels. By the
[first mean](../05-knowledge/results/cassidy_tournament_20261229/BLOCKS.md#an-unconditional-first-mean)
the integral of $LP$ from zero to $t$ is $O(t^{3/4})$.
Consequently, with $g$ a positive integer,
$$
  (R/\sqrt g)^{-1/2}S(x/g,R/g)
            =Y(x/g)+O(\sqrt g)\qquad (g\le x,\ R\ge2).               \tag{1}
$$
The implied constant is absolute for these fixed dilations.
In particular $S(x,R)/\sqrt R$ recovers the actual $Y(x)$
within $O(1)$ directly at the selected root.

## The primitive reading

Let $C(x)$ be the sum of
$\prod_{i=1}^6 a_{x,R}(|z_i|^2)$ over ordered sextuples of nonzero
Gaussian integers satisfying
$$
   (z_1,\ldots,z_6)=\mathbb Z[i],\qquad
            |z_i|^2\ne|z_j|^2\quad(i\ne j).
$$
The ideal condition is collective. Pairwise coprimality is not
required. In terms of six distinct squared norms $n_i$, the
multiplicity for this test is exactly
$$
  \sum_{g\mid\gcd(n_1,\ldots,n_6)} u(g)\prod_{i=1}^6 r_2(n_i/g),
  \qquad
  u(g)=\sum_{\mathfrak a:\,N\mathfrak a=g}\mu_G(\mathfrak a).        \tag{2}
$$
Here $\mu_G$ is the ideal Möbius function of the Gaussian integers.
Indeed multiplication by a generator of $\mathfrak a$ identifies
the points of norm $n$ in that ideal with the full shell of norm
$n/N\mathfrak a$, or the empty set when the quotient is nonintegral.
Inclusion-exclusion gives (2). Thus this reading uses only the
same integer shell list that enters the disk. If obtaining it
from [signed returns](torus-hardy-recovery.md), use a larger block
of radius comparable to $R^7$ and any fixed loss below $1/21$.
That recovery range eventually covers all $n_i\ll R^2$. Evaluation
of (2) itself only requires the local parent shell labels and
their divisors.

Let $C_{\rm all}(x)$ denote the primitive reading allowing repeated
norms. With $A=\sup_{1\le y\le 2x}|Y(y)|+1$ we have
$$
  C_{\rm all}(x)=\sum_{\mathfrak a}\mu_G(\mathfrak a)
                      S(x/g,R/g)^6,\qquad g=N\mathfrak a,
  \qquad
  |C(x)-C_{\rm all}(x)|\ll_\epsilon R^{3+\epsilon} A^4 .            \tag{3}
$$
To prove the second assertion, note that for $R\ge2$ and every
$g$,
$$
         |S(x/g,R/g)|\ll A\,(R/\sqrt g)^{1/2}.                      \tag{4}
$$
For $g\le x/2$ this follows by the average identity and the
envelope definition. For $x/2<g\le 2\max(Q)x$ all counts are
bounded and the normalizing factor is bounded below by a fixed
constant. Beyond that range all weights vanish.

In each ideal use inclusion-exclusion on equalities among the six
norms. Every resulting nontrivial partition factors into $a\le4$
singleton blocks, each contributing $S(x/g,R/g)$, and $b$ blocks
of sizes $k\ge2$, each contributing
$$
         \sum_n r_2(n)^k a_{x/g,R/g}(n)^k
                    \ll_\epsilon R^\epsilon(1+R/g).
$$
There are $O(1+R/g)$ possible norm labels and
$r_2(n)\ll_\epsilon n^\epsilon$. For $g\le R$ each partition
therefore costs $O_\epsilon(R^{3+\epsilon} A^4 g^{-3/2})$
because $a/2+b\le3$ and $1+R/g\le 2R/\sqrt g$ with $R/\sqrt g\ge1$. For $g>R$ use the
absolute bound $O_\epsilon(R^\epsilon)$ for all six factors
combined, including singleton blocks. The number of ideals of
norm at most $T$ is $O(T)$ by disk area and the four units.
This proves (3), including the absolute convergence used there.

## A strict contraction for the negative Möbius coefficients

Write $Z(s)=\sum_{\mathfrak a}(N\mathfrak a)^{-s}$. Absolute
Euler products for $s>1$ give
$$
    \sum_{\mu_G(\mathfrak a)=-1} (N\mathfrak a)^{-s}
       =\frac12\left(\frac{Z(s)}{Z(2s)}-\frac1{Z(s)}\right).
$$
Indeed $\mu_G^2$ selects the squarefree ideals and the signed
series equals $1/Z(s)$. At $s=3/2$ the left side is
$\lambda<41/45<1$. By the elementary two-square formula,
$Z(s)=\zeta(s)\sum_{k\ge0}(-1)^k(2k+1)^{-s}$. Use the integral
test after two terms in the zeta factor and three terms of the
alternating series in the other to get
$$
 Z(3/2)\le(1+2^{-3/2}+\sqrt2)(1-3^{-3/2}+5^{-3/2})<5/2,
 \qquad Z(3)>1+1/8.
$$
The strict contraction uses the Möbius signs. Bounding the whole
nontrivial ideal sum by a positive sum discards that saving.

## Transferring a record to the actual exceptional set

A minor adjustment of the envelope avoids assuming regular growth
of successive records. Suppose Hardy fails. By
[the pointwise criterion](torus-hardy-grid.md#addition-in-the-sampling-coordinate)
there are arbitrarily large radii $T$ with
$\sup_{1\le y\le T^2}|Y(y)|\ge T^\eta$ for some $\eta>0$.
Take a point $x_*$ within 1 in value of this supremum in absolute
value, set $R_*=\sqrt{x_*}$ and choose a root $x=x_j$ of the
[adaptive chain test](torus-hardy-exceptions.md) at or immediately
below $x_*$. The window property across dyadic endpoints gives
$x_*-x\le R_*^{1/2+o(1)}$. The shell divisor bound at each fixed
dilation implies
$$
    |Y(x)|\ge T^\eta-R_*^{o(1)},\qquad
    A_0=1+\sup_{1\le y\le x}|Y(y)|=(1+o(1))|Y(x)|.
$$
In particular $R\to\infty$, $A_0\gg R^\eta$ and the root belongs
to the common exceptional set, since the low cutoff is subpower.
For $g\ge2$ the averaging interval lies below $x$. Hence (4)
holds with $A_0$, and (1) gives the sharper constant $1+o(1)$
in (4) with $A_0$ for each fixed $g\ge2$. For $g=1$,
$|S(x,R)|/\sqrt R=(1+o(1))A_0$ by (1). Thus the repeated-norm
proof uses $A_0$ throughout at these roots.

Divide the Möbius expansion in (3) by $R^3 A_0^6$. Keep the
unit ideal and all negative coefficients for a lower bound.
For each fixed nonunit ideal the upper limit of the normalized
sixth power is at most $g^{-3/2}$. By (4) it is bounded for all
ideals by a constant times that summable majorant. The cost of
repeated norms in (3) is $o(1)$ after division since $A_0$ is
power-sized. Consequently along these exceptional roots,
$$
     \boxed{\displaystyle
         C(x)\ \ge\ (1-\lambda-o(1))R^3 |Y(x)|^6 .}                 \tag{5}
$$

**Equivalent target.** Hardy holds if and only if
$[C(x_j)]_+\ll_\epsilon R^{3+\epsilon}$ for every $\epsilon>0$
at the exceptional adaptive roots. Sufficiency follows from (5).
Necessity holds even at all real centers by (3)–(4), since under
Hardy $A\ll_\epsilon R^\epsilon$. For sufficiency one can even
restrict to near records satisfying $A_0\le1.01 |Y(x)|$, since
the selected roots eventually have this property.

Equation (5) leaves a signed six-shell estimate open. An absolute
sum over the shell tuples loses the thin-annulus cancellation.
In particular, recovering the integer multiplicities in (2) is
different from proving the required upper bound for their signed
sum.

## Removing direct competition with the dilation chain

The distinct-label restriction can be strengthened. At each $R$
choose any symmetric set of forbidden pairs of positive integers,
including the diagonal, with maximum degree $R^{o(1)}$ on the
relevant labels. The set can even be chosen after seeing the shell
counts. Keep only primitive sextuples avoiding **all** forbidden
pairs. Equations (3) and (5) and the equivalent target still hold
for this stricter reading.

Indeed expand avoidance by inclusion-exclusion on the fifteen edges
among six positions. For a given ideal norm $g$, the relation on
labels $n$ is pulled back from the relation on $gn$. Its maximum
degree cannot increase. Each nontrivial connected component on $k$
positions contributes at most $R^{o(1)}(1+R/g)$. Choose the first
label in its bands and then follow a spanning tree with at most
$R^{o(1)}$ choices per edge. Each multiplicity is subpower.
Isolated positions retain their signed factor $S(x/g,R/g)$.
This is exactly the partition estimate of (3).

For instance forbid pairs $m,n$ satisfying
$$
      |80^a2000^b m-80^c2000^d n|\le W
$$
for any nonnegative $a,b,c,d\le\lceil\log R\rceil$ and any fixed
choice $W=R^{o(1)}$ with $W\ge1$. This has degree
$O((1+W)(1+\log R)^4)$ and includes all direct contacts under
$160000=400^2=20^4$ throughout the adaptive chain. Thus a failure
forces a positive six-label excess even after every such direct
resonance is removed. The argument uses signed cancellation on
the isolated positions. It does not discard arbitrary sparse
six-variable events by absolute values.
