# Passing every cut before the last after a change of binary coordinates

**PROVED for recoded comparisons.** For the full prescribed-prime
ensemble of [the seven-cut note](chan-pak-centered-comparison-rank.md),
a single choice of invertible binary maps, fixed **before** the rounds,
makes $252\widetilde Q_s<\widetilde W_s^2$ hold simultaneously at
all $0\le s\le t-2$ for sufficiently large $N$. At each scale one
rule of polynomial description length in $\log N$ works for every
such prime and sevenfold-prime target simultaneously. It can leave
the [proved initial digits](chan-pak-seven-cut-prefix.md) unchanged.
The same choice works
even after deleting every exact hit. This changes the intermediate
comparisons. The initial ensemble, the retained prefix and the final equality
test are unchanged. In particular this does not bound the original $Q_s$.

## Even after deleting all exact hits

Use the notation $U=N^\alpha$, $Y=N/U$, $0<\alpha<1/3$,
$D=2^{\lfloor(1-3\alpha)\log_2 N/16\rfloor}$, $R=Y/D^2$,
$M=8^t$ with $R<M\le8R$. Let $Z$ count $e=0$ and $n_*=W_0-Z$.
In this ensemble
$$
 n_*/M\gg U^{0.258}.
$$
Indeed for each eligible left port the
[prescribed-partner proof, §5](chan-pak-prescribed-partner-density.md#5-many-witnesses-per-possible-error-in-every-binary-class)
gives $\gg Y/(UD^2)$ triples. At **any fixed** $e$, there are only
$O(\sqrt{Y/U})$ per left port. To see this, fix the low
$l=\lceil\frac12\log_2(Y/U)\rceil$ bits of $v-1$. The canonical word's
binary fraction then equals a fixed $c$ up to $2^{-l}$, so
$b(v)=cv+O(Y2^{-l}+\log Y)$ by the binary slope formula.
The equation $N+2he=hb(v)+2uv$ restricts $v$ to an interval of length
$O(Y2^{-l}+\log Y)$. It is also in one class modulo $h2^l$,
since $2uv=N\bmod h$ and $h$ is odd and coprime to $u$.
Hence $O(1)$ choices per low-bit class. The fixed-error fraction is
$O(D^2\sqrt{U/Y})=O(N^{-(3-5\alpha)/8})$. Summing over the
$\ge U^{1.258}$ available left ports proves the bound.

## One rule indexed by the shared address

Write each of $\lfloor(b-1)/(2D)\rfloor$ and
$\lfloor(b_0-1)/(2D)\rfloor$ modulo $M$ in $t$ octal digits.
Identify a digit $i=0,\ldots,7$ with the three-bit expansion of
$\theta(i)$ where
$$
 \theta=(7,6,4,1,2,5,3,0).
$$
The seven signs $(-1)^{a\cdot\theta(i)}$, $0\ne a\in\mathbb F_2^3$,
are exactly the seven projective cuts, as their positive triples
besides infinity are $013,026,045,124,156,235,346$.
Let $x,y$ be the concatenated binary words, low digit first, and
$z=x\oplus y$. Since the original two integers before reduction differ
by $e/D$, we have $z=0$ exactly at $e=0$.

Choose $l=0$ or keep the first $l$ octal digits in their original
order with $\log_2(D8^l)\le (7/2-\epsilon)\log_2 D$, for any fixed
$0<\epsilon<5/2$. The [prefix estimate](chan-pak-seven-cut-prefix.md)
with $\epsilon/2$ implies $W_l=(1+o(1))W_0/8^l$. Moreover at every earlier round
the same estimates for the signed sums, up to $o(W_s)$, hold on
deleting all exact hits. Indeed $Z/W_l\ll 8^l N^{-(3-5\alpha)/8}
=o(1)$ as $8^l\le N^{5(1-3\alpha)/32}$. The modulus $M$ will
now be replaced by $M'=8^{t-l}$, with
$$
              c_*=\frac{W_l-Z}{M'-1}\gg U^{0.258}.
$$
For each $v$ keep the first $l$ blocks unchanged, multiply the
remaining two suffixes by the **same** matrix $A_v$ in
$\mathrm{GL}(3(t-l),2)$ and read successive blocks of three bits.
One may decode each block by $\theta^{-1}$ to use the original
projective cuts. The address $v$ is shared by the actual and formal
partners. At fixed $v$, $x$ is fixed. Each remaining syndrome $z$ occurs at most twice
there among triples surviving the unchanged prefix, since the
first $3l$ bits of the full syndrome are zero. Indeed the allowable integers $e/D$ lie in $[-R,R]$ and
a given $z$ fixes their residue modulo $M$. Each possible $e$
fixes $b_0$ and hence $h=Nb_0^{-1}\bmod 2v$, uniquely as $h<2v$,
and then $u$. This multiplicity bound uses the actual word model.

A short random rule suffices. Pad the binary digits $r_j$ of $v-1$
to a common length $d=6t$. This suffices since $N\le 2^{(9/2)t}$
from $R\ge N^{2/3}$ and $R<8^t$. Use their Rule 90 boundary
$\beta_i=\sum_{j\le i}\binom ij r_j\bmod 2$, $0\le i<d$.
It is triangular with diagonal one, hence distinct addresses give
distinct vectors. Choose independent uniform matrices
$T_*,T_0,\ldots,T_{d-1}$ in the same general linear group and set
$$
              A_v=T_*\prod_{i=0}^{d-1}T_i^{\beta_i(v)}
$$
in increasing index order. These maps are uniform and pairwise
independent. For two different addresses, condition on all matrices
except $T_*$ and one factor whose bit differs. One output is uniform
by $T_*$ and, given that output, the other is uniform by the remaining
factor. The role of the Pascal boundary is injectivity. It supplies
no extra randomness.

## Simultaneous estimate and the terminal obstruction

For $l\le s<t$ put $k=t-s$ and $B=8^k$.
Let $F_{s,a}$ be the sum of sign products in the next block over
triples passing the first $s$ recoded comparisons. For the nonzero
$z$ alone the observables on $A_v z$ are the indicator of the first
$3(s-l)$ bits vanishing and that indicator times the next nontrivial
character. On the $M'-1$ nonzero vectors their sums are $B-1$
and $-1$, respectively, and both sums of squares are $B-1$.

Distinct nonzero vectors at one $v$ are linearly independent over
$\mathbb F_2$, hence their images are a uniform ordered distinct
pair. Two evaluations of the same observable therefore have
nonpositive covariance by sampling without replacement. Across
addresses use pairwise independence. Multiplicity at most two gives
$$
 \mathbb E\widetilde W_s=Z+(B-1)c_*,\qquad
 \mathbb E F_{s,a}=Z-c_*,\qquad
 \max(\operatorname{Var}\widetilde W_s,\operatorname{Var} F_{s,a})
     \le 2(B-1)c_*.
$$
Chebyshev's inequality and a union bound over the eight observables
at all $t=O(\log N)$ rounds give simultaneous errors $o((B-1)c_*)$
with probability tending to one. For example take relative tolerance
$c_*^{-1/4}$ and use $c_*\gg U^{0.258}$. Deleting the $Z$ zeros
simply subtracts $Z$ from all eight observables, so the same estimates
apply to the deleted ensemble with the very same maps.

For $k\ge2$, each negative part divided by $\widetilde W_s$ is at
most $1/63+o(1)<1/42$, proving the asserted inequalities since
$252\cdot7=42^2$. Even the deleted ensemble reaches the last test
with $(7+o(1))c_*$ survivors. At $k=1$ the signed sums are
$Z-c_*+o(c_*)$, while $\widetilde W_{t-1}=Z+7c_*+o(c_*)$.
Consequently for these maps the final inequality passes if
$Z/c_*\ge35/43+\epsilon$ and fails if $Z/c_*\le35/43-\epsilon$,
for every fixed $\epsilon>0$ and sufficiently large $N$.
The threshold comes from $42(c_*-Z)_+=Z+7c_*$. With $Z=0$
the ratio $252\widetilde Q_{t-1}/\widetilde W_{t-1}^2$ tends to
$36$. Thus nearly ideal progress in **every earlier round** is
compatible with an empty final fiber in a subfamily of actual words.

## One family for all the prescribed targets at once

The preceding pairwise construction gives high probability per
fixed target. The following refinement removes that dependence.
Fix $\alpha,\epsilon$. Fix $t,l$ and choose an integer $r$ with
$0.258\alpha r/2>2$. For every partial specification of at most
$2r-1$ of the $d$ boundary bits, assign an independent uniform
matrix in $\mathrm{GL}(3(t-l),2)$. At an address $v$ multiply
the matrices of the specifications it satisfies, in a fixed
lexicographic order. This requires $O_r(t^{2r-1})$ matrices.

These products are $2r$-wise independent. Indeed for at most $2r$
distinct addresses, each chosen address can be isolated by
specifying one distinguishing bit against each of the others.
The corresponding factors are distinct and each occurs in just
one of the selected products. Condition on all other factors.
Left and right multiplication by fixed matrices preserve uniformity.
This proves the assertion even though multiplication need not commute.

For any one of the eight observables at any one round, center the
contribution from each address and write it as $X_v$. On every
outcome at most $2(B-1)$ nonzero-syndrome triples at one address
can survive to that round, by invertibility and the multiplicity
bound. Hence $|X_v|\le4B$ and $\sum_v\mathbb E X_v^2\le2Bc_*$.
The $2r$-th moment is the same as for full independence.
In the expansion only products with no singleton index contribute.
With $j\le r$ different indices, bound each power above two by
the uniform bound and sum the remaining variances. Thus
$$
 \mathbb E\left|\sum_v X_v\right|^{2r}
 \ll_r\sum_{j=1}^r (4B)^{2r-2j}(2Bc_*)^j
 \ll_r B^{2r}c_*^r .
$$
The chance of exceeding $(B-1)c_*^{3/4}$ is $O_r(c_*^{-r/2})$.
Sum over rounds, allowed choices of $l$ and both types of target.
The resulting error is bounded by a constant times
$$
 \sum_{N:\ 8^{t-1}\le R(N)<8^t}
                  (\log N)^2 N^{-0.258\alpha r/2}=o(1)
$$
since the tail of the series converges. Use a separate matrix table
for each suffix length. For each sufficiently large $t$ there
is therefore a choice of these tables simultaneously valid for
every specified target at this scale. This is an existence argument,
without a polynomial-time search guarantee.

The near-terminal test is sensitive to the coordinate choice.
With all nonzero errors deleted the final round is trivial, whereas
with every exact error deleted its normalized negative energy tends
to 36. The preceding estimates apply in the latter case without
changing the maps. For the true ensemble the quantity that still
needs a lower bound is $Z$. Mixing suffixes alone gives no such
bound. Compare the [failure at many odd targets](chan-pak-seven-cut-terminal.md)
for the original, unmixed windows.
