# Sampling the fixed-length problem at transferred Chan–Pak counts

**PROVED reduction and uniform relative approximation. OPEN numerical equivalent.**
For $k\ge3$, let $r_k(n)$ be the largest size of a subset of $[0,n)$
with no nonconstant arithmetic progression of length $k$. Put
$\delta_k(n)=r_k(n)/n$ and $F_k(n)=-\log\delta_k(n)$.
There is a sparse set of lengths supporting a relative approximation
to all these functions. The sample locations can themselves be
simultaneous Chan–Pak counts, with the block transfer retained.

The [dossier](https://github.com/0thernes/erdos-142-frontier-dossier)
treats [dyadic oscillation](https://github.com/0thernes/erdos-142-frontier-dossier/tree/main/lab/dyadic_regularity)
and [variation for growing progression lengths](https://github.com/0thernes/erdos-142-frontier-dossier/tree/main/lab/scale_limits).
Here we use an adaptive search with two exterior readings to find the
exceptional scales without testing every shell. We also put **all**
forbidden lengths on one grid. The [mixed residual](erdos142-mixed-residual.md)
is the fixed-length application. An upper bound on the number of
samples says nothing about how hard it is to evaluate one sample.

## 1. What can be recovered

Let $J$ be a sufficiently large integer. Fix the transfer parameters
$d\ge1$, $\epsilon=1/4$, modulus one of the
[transferred window theorem](chan-pak-transferred-windows.md).
Call its successful base counts available. Every integer $v$ sufficiently
large has an available $s(v)\in[v,v+v^{3/4}]$. More generally the proof
only needs this interval property of the available set. Without a
restriction on sampling take $s(v)=v$.

**Single length.** For each fixed $k\ge3$ put
$\beta_k=1/\lceil\log_2 k\rceil$. In the band $2^J\le n\le 2^{2J}$
one can partition the integers into at most
$$
                O_k\big(J^{\beta_k}(\log J)^5\big)               \tag{1}
$$
intervals with one representative $v$ in each, so that, uniformly in
$n$ in the interval and $i\in\mathcal I=\{1,2,3,4,6,9\}$,
$$
 \boxed{\displaystyle
 r_k(n^i)=\frac{n^i}{s(v^i)}r_k(s(v^i))
               \left(1+O(1/\log J)\right).}                     \tag{2}
$$
We may insist on $|\log\log n-\log\log v|=O(1/\log J)$.
The number of adaptive queries of $r_k$ needed, including those
selecting the intervals, also satisfies (1). All can be made at
available lengths. The lengths in a query may be larger or smaller
than the one being estimated. No cost of finding $s$ is counted.

**Common grid.** There is one partition into at most $J^{1/2+o(1)}$
intervals for which (2) holds simultaneously for every $k\ge3$.
The partition uses at most $J^{1/2+o(1)}$ adaptive scalar queries
in total for $k\le\lceil\sqrt J\rceil$. After the partition is known,
each desired $k$ uses at most six readings per interval. The number
of distinct *lengths* is $J^{1/2+o(1)}$ even if all $k$ are requested.
The total number of pairs $(k,n)$ is not bounded by this latter count.

**Nonadaptive consequence.** Fix $0<\sigma<1/2$. Except for at most
$J^{1-\sigma+o(1)}$ integer shell indices $j\in[J,2J]$, simultaneously
for all $k\ge3$ and all $n,n'$ in the band with
$|\log_2 n-j|,|\log_2 n'-j|\le J^{1/2-\sigma}$, one has
$$
              \frac{r_k(n^i)}{r_k((n')^i)}
      =\left(\frac{n}{n'}\right)^i(1+O(1/\log J)),\qquad i\in\mathcal I .
$$
Indeed discard indices within $J^{1/2-\sigma}+2$ of a boundary on the
common grid. For one fixed $k$ the same conclusion holds with windows
$J^{1-\beta_k-\sigma}$, for $0<\sigma<1-\beta_k$, by (1).
It is possible for exceptional indices to recur indefinitely.

## 2. Two exterior readings detect every large excursion

We give the search so a density-one assertion is not accidentally
used for the pointwise claim. For $b\ge a$ partition into intervals
of length at most $a$. Then
$$
 F_k(b)\ge F_k(a)-\log(1+a/b),\qquad
 F_k(2^j)\text{ is nondecreasing in }j.                          \tag{3}
$$
The second assertion uses exact divisibility. For short shifts,
subadditivity and the two separated copies $r_k(3h)\ge2r_k(h)$
give, with $\nu=\log_3 2$,
$$
 |F_k(n+h)-F_k(n)|\le C(h/n)^\nu\qquad(0\le h\le n).
                                                                    \tag{4}
$$
For $h>0$ iterate the copy inequality $\lfloor\log_3(n/h)\rfloor$
times to bound $r_k(h)/r_k(n)$. The constants are absolute for
$k\ge3$. Thus every requested $F_k(w)$ with $w\ge 2^{J/2}$ can be
read at $s(w)$ with exponentially small error.

Set $\tau=1/\log J$, $b_0=\lceil\log_2(16/\tau)\rceil$. For each
$i\in\mathcal I$ and a cell of integer exponents $[l,r]\subset[J,2J]$,
test the endpoint difference
$$
       F_k(2^{ir+b_0})-F_k(2^{il-b_0}).                          \tag{5}
$$
Read both endpoints at available lengths to error $<\tau/16$. If
every observed difference is at most $\tau$, certify the cell.
By (3), every $F_k(n^i)$ for $\log_2 n$ in this cell lies between the
two true endpoint readings, with a margin $\le2^{-b_0}$ on each
side. The oscillation is at most $2\tau$. The buffers are necessary
here. A dyadic monotonicity statement by itself would give no
pointwise assertion inside a shell.

Otherwise, one true difference exceeds $\tau/2$. At widths at least
two bisect at an integer midpoint and repeat on the children. At
width one subdivide the failed shell in $\log_2 n$ with mesh at most
$\tau^2$. For example start at $n=2^l$ and increase by
$\max(1,\lfloor n\tau^2/4\rfloor)$ to the end of the shell. The
relative change after every fixed power in $\mathcal I$ is
$O(\tau^2)$. By (4) and $2\nu>1$, this suffices even for these last
cells. Shared endpoints may be assigned either way.

At a fixed tree depth the cells have disjoint interiors. For each
$i$ the buffered exponent intervals in (5) overlap with multiplicity
$O(1+b_0)$ on unit steps. Therefore (3) bounds the number of failures
at that depth by
$$
              O\big((1+b_0) F_k(2^{19J})/\tau\big).
$$
There are $O(\log J)$ depths. Each failed leaf produces $O(\tau^{-2})$
final cells. Split also at multiples of $\lfloor J/\log J\rfloor$
on the exponent axis to keep $\log\log$ variation small. This gives
at most
$$
          O\big((1+F_k(2^{19J}))(\log J)^5\big)                  \tag{6}
$$
cells and queries, counting all six tests and final readings. There
is no need to query the value of the bound in (6).

The [Rankin-type construction in O'Bryant's theorem](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v18i1p59)
gives $F_k(2^{19J})=O_k(J^{\beta_k})$ for each **fixed** $k$.
This proves (1), and exponentiating the uniform estimates and applying
(4) to each representative gives (2).

## 3. All forbidden lengths at once

For $k\le K=\lceil\sqrt J\rceil$, take the common refinement. We
claim that
$$
                    \sum_{k=3}^K F_k(2^{19J})\le J^{1/2+o(1)}.
$$
Indeed given $\zeta>0$, choose a single fixed $k_0$ with
$\beta_{k_0}<\zeta$. All $k\ge k_0$ have $F_k\le F_{k_0}$ by inclusion.
The finitely many smaller terms are $O_{k_0}(\sqrt J)$ each. This
argument needs no uniformity in the constants of the cited theorem.
The numbers of cuts add under common refinement, proving the
small-$k$ assertion by (6).

For the other $k$ use a coarse version of the prime-block comparison
in [Growth II](https://github.com/0thernes/erdos-142-frontier-dossier/blob/main/lab/scale_limits/GrowthII.tex).
Here is a direct proof for the required range. Take a prime
$K/2<p\le K$ by Bertrand's postulate. For $k\ge K$ and
$u,v\ge2^J$ within a factor two, put $a=\lfloor v/p\rfloor$.
An optimal set of length $a$ dilated by $p$ and translated by
each of $0,\ldots,p-2$ gives a free set in $[0,v)$. Indeed a step
nonzero modulo $p$ would meet the omitted residue within $p$ terms,
and a step divisible by $p$ would give a forbidden progression in
the original set. Thus
$$
     \frac{\delta_k(u)}{\delta_k(v)}
         \le\frac{\lceil u/a\rceil v}{u(p-1)}
         \le 1+O(1/K).
$$
The last inequality uses $v/a=p+O(p^2/v)$ and $v/u\le2$.
Exchange $u,v$ to control the other direction. Add a grid of width
$\lfloor K/\log J\rfloor$ on the exponent axis. Chaining over factors
of at most two now costs $O(1/\log J)$ for all six powers, with at
most $O(\sqrt J\log J)$ extra cells. Refinement preserves the
oscillation bounds already proved. Querying at the new representatives
for any chosen $k$ completes the common-grid claim.

## 4. An exact fixed-length criterion using only these samples

For a fixed $k$, perform the single-length search on $J=2^j$.
At each representative $v$ use $F_k(s(v^i))$ for the six entries
$F_k(v^i)$ in the [mixed residual and ratio](erdos142-mixed-residual.md#statement).
Denote the resulting values by $\widehat R_v,\widehat\rho_v$.

**PROVED equivalence.** The relative formula
$$
       r_k(n)\sim n(\log n)^{-\alpha}\exp(-C(\log n)^t-B)
                  \qquad (C,t>0)
$$
for some parameters holds exactly when $\limsup\widehat\rho_v>1$ and
there exist constants $D,L$ such that
$$
   \max_{v\ {\rm in\ band}\ j}
       |\widehat R_v-D\log\log v-L|\longrightarrow0 .
$$
Indeed (2) gives additive $O(1/\log J)$ errors in the six logarithms
throughout the corresponding cell. The residual is Lipschitz there
with a constant independent of the band, since $MF/F$ is bounded
on a tail and $F\to\infty$ for fixed $k$. This follows from section 1
of the mixed-residual proof. The extra spacing condition controls
$D\log\log n$. Thus the sample conditions are equivalent to the
pointwise ones there, including spikes on exceptional shells.

The only property transferred from the tournament problem is the
availability of nearby integer lengths. No bijection maps tournament
witnesses to extremal progression-free sets. In particular (2) is an
oracle reduction, **not** a numerical asymptotic for $r_k$.
The values at the sparse lengths, including those selected in failed
shells, remain the missing input.

## 5. Sharpness for the elementary inequalities

**PROVED for scalar sequences only.** Up to logarithms, the power
$\beta_k$ in (1) cannot be improved from subadditivity, monotonicity,
the separated-copy and padded-product lower bounds and the order of
the construction bound alone. This statement allows arbitrary adaptive
deterministic sampling, even without the restriction to available
lengths.

Fix $0<\beta\le1/2$. Write $x=\log n$, $c=1/50$ and
$$
   f_0(x)=c((1+x)^\beta-1),\quad
   f(x)=f_0(x)+b(x),\qquad a(n)=\left\lceil n e^{-f(\log n)}\right\rceil .
$$
For a large parameter $Y$ pack disjoint intervals of length
$Y^{1-\beta}$ in $[Y,2Y]$. In each choose independently either zero
or a triangular bump for $b$, vanishing at its ends with height
$h=c\beta/16$ at the midpoint. Take zero elsewhere. The same choices
can be made in infinitely many disjoint bands.
On those intervals the base derivative is at least
$(c\beta/3)Y^{\beta-1}$, whereas the absolute bump slope is only
$(c\beta/8)Y^{\beta-1}$. Hence $0\le f'\le1/10$ away from corners.

Put $v(t)=t\exp(-f(\log t))$ for real $t\ge1$. Its density is
nonincreasing, and $v$ is increasing, so $v$ is subadditive.
Rounding upwards preserves both subadditivity and monotonicity of
the counts. We have $1\le a(n)\le n$ and $a(n)\le1.1v(n)$.
For $n\ge13$ use $v(n)\ge n^{0.9}>10$. For smaller $n$ use
$a(n)\le n$ and $\exp(f_0(\log 12))<1.1$. In particular
$a(3n)\ge 3^{0.9}v(n)\ge 2a(n)$. Concavity of $f_0$ and $f_0(0)=0$
give
$$
 f(\log(2nm))\le f(\log n)+f(\log m)+c\log 2+h.
$$
Thus $a(2nm)\ge 2e^{-c\log 2-h} v(n)v(m)\ge a(n)a(m)$.
All these sequences have
$\log(n/a(n))=c(\log n)^\beta+O(1)$.

There are $\lfloor Y^\beta\rfloor$ adjustable intervals. If a search
on the zero-bump input leaves one interior unqueried, turning on that
bump leaves the whole adaptive transcript unchanged. At the integer
nearest the exponential of the midpoint the count ratio tends to
$e^{-h}\ne1$. A common relative error tending to zero is impossible.
Take $Y=J\log 2$ to compare with (1). Repeating a bump in infinitely
many bands gives an integer sequence with the same leading logarithmic
defect but no constant relative correction. These are not asserted
to be maxima of any progression-free problem. A further gain has to
use information beyond these scalar estimates.

## 6. The exact loss through a whole tree of parity repairs

**PROVED.** Here take $k=3$ and $M=2^L n$. The
[asymmetric matching formula, section 1](heraclitus-erdos142-one-lane-matching-and-scalable-cover-gap.md#1-exact-asymmetric-repair-mandatory-singletons-plus-bipartite-matching)
keeps the actual midpoint relation. In particular we use the one-sided
formula independently obtained there and in
[Hadamard's computation](https://github.com/eliottcassidy2000/each-problem/commit/3953bf6c73c8b4c6b380d50d323cde0bf5be39a9).
Sections 2–3 of the local note rule out using a joint fractional
cover as an exact price for arbitrary parents.

Start with **any** progression-free set $P_\varnothing$ of length
$M$. Split it into parity classes, compress each to a set of length
$M/2$ and extend each independently to **any** progression-free
superset. Repeat on these new sets down to length $n$. Write $P_v$
for the set at node $v$. Inclusion-maximal extensions always work.
Cardinality-maximizing extensions are not required and might not
contain the designated subset.

At an internal node put
$$
 c_v=|P_{v0}|+|P_{v1}|-|P_v|\ge0.
$$
In the expansion back to the parent, write $E,O$ for the two child
sets on the physical even and odd sites, respectively. Keep the
specific even set $U=P_v\cap E$. Write $B(U)$ for the odd candidates
that are midpoints of two distinct points in $U$. On $O\setminus B(U)$
join two candidates precisely when their midpoint lies in $U$, giving
a bipartite graph $G_U$ between odd residues 1 and 3 modulo four.
With this $U$ the exact one-sided cost satisfies
$$
    |E\setminus U|+|B(U)|+\nu(G_U)\le c_v.                         \tag{7}
$$
Indeed the original odd set in $P_v$ is feasible, and after removing
the mandatory midpoints the remaining optimization is a bipartite
vertex cover. The same bound holds with the roles exchanged. At a
cardinality-maximizing node there is equality, since a cheaper repair
would improve that node. At other nodes an optimal replacement can
lose a vertex needed by an ancestor. Keeping the actual prescribed
set costs exactly $c_v$ and avoids that issue.

The key point is to extend the **already enlarged** set at the next
split. Summing charges gives the exact identity
$$
 \sum_{|v|<L}c_v+\sum_{|w|=L}(r_3(n)-|P_w|)
                    =2^L r_3(n)-|P_\varnothing|.                  \tag{8}
$$
Every nonroot internal cardinality cancels once. Thus even summing
over all depths and including all leaf deficits costs only one
endpoint loss. In particular minimizing the left side over compatible
trees gives $2^Lr_3(n)-r_3(M)$, also if all nonroot nodes must be
inclusion-maximal. This last assertion follows by extending an actual
optimizer downwards. Replacing the charges by unpinned local minima
need not preserve compatibility.

**Consequence for actual extremizers.** Fix $0<\sigma<1/2$.
Outside $J^{1-\sigma+o(1)}$ shell indices in $[J,2J]$, take
$\lfloor\log_2 n\rfloor=j$ and any
$L\le J^{1/2-\sigma}-1$ with $M$ still in the band. For every
$P_\varnothing$ of size at least $(1-\theta)r_3(M)$, the right side
of (8) is
$$
                       O\big((\theta+1/\log J)r_3(M)\big).
$$
This follows from the nonadaptive consequence in section 1 at $i=1$.
It bounds the **sum** of (7) over the tree with either orientation
chosen separately at each node. There is no multiplier $L$.
To see the strength of the quantifier, follow a uniformly random
root-to-leaf path and normalize each $c_v$ by $r_3(M/2^{|v|})$.
Its expected total normalized cost is at most
$\sum c_v/r_3(M)$ since $2^{|v|}r_3(M/2^{|v|})\ge r_3(M)$.
Markov's inequality gives the corresponding bound divided by $s$
for the probability of ever paying even one normalized cost above
$s>0$. The large-gap examples for arbitrary parent pairs do not
contradict this near-optimal, compatible-tree statement.

For exceptional shells (8) is still exact. A small cost there
cannot be inferred from the identity. Controlling those endpoint
losses, and then the much more precise signed residual, remains open.
