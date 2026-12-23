# Seven balanced cuts for the prescribed centered integer

**PROVED** comparison inequality and local identities.
**FINITE-EXACT** examples on actual tournament ports.
**CONDITIONAL** lower bound for every sufficiently large prescribed
prime and its sevenfold multiple. The cut estimates required at all
depths are **OPEN**. The [paired sieve](chan-pak-paired-central-sieve.md)
instead gives unconditional simultaneous bounds on many rough bases.

## Scope of the seven-cut hypothesis

* **PROVED** for a [growing prefix of the original digits](chan-pak-seven-cut-prefix.md)
  at every sufficiently large prime and sevenfold-prime target.
  The same note uses the 39 packing chart to isolate a weaker
  three-difference test and gives **FINITE-EXACT** failures in the
  original narrow windows, including both 1,000,003 and 7,000,021.
* **PROVED** [through the penultimate comparison after recoding](chan-pak-seven-cut-flags.md).
  A Rule 90 boundary indexes the suffix changes. The conclusion still
  holds with every exact hit deleted, which isolates the final issue.
* **PROVED** [last-digit failures on unbounded odd targets](chan-pak-seven-cut-terminal.md)
  coprime to 70, and [large exact fibers in the same narrow windows](chan-pak-seven-cut-exact.md)
  on many targets without small prime factors in the cofactor. The
  arithmetic arguments do not select a prescribed prime.
* **OPEN** for all levels in the original order at every sufficiently
  large prescribed prime and sevenfold-prime target. The smaller
  examples below use a different window, as specified there.

## A test with no prescribed off-center error

For $N=p$ or $7p$, use the [rooted join and its error](chan-pak-centered-wedge-census.md).
With a primitive left port $(h,u)$ and right second coordinate $v$,
compare the realized $b=b(v)$ with the requested $b_0=(N-2uv)/h$.
Keep only positive odd integral $b_0$ and primitive $(b_0,v)$. Use
the canonical strong one-apex right word, with $v-1$ written
low-first and complemented, and impose $h<2v$. At $e=(b-b_0)/2=0$,
$v$ determines $b$ and then $h$ uniquely by $h=Nb^{-1}\bmod 2v$,
hence $u$. This is why it suffices to count triples $(h,u,v)$.

Take a finite set of such triples, initially with $D\mid e$,
$|e|\le DR$. Let $m$ be a power of two, $t$ least with $m^t>R$.
At stage $s<t$ retain triples with $Dm^s\mid e$. For each such
triple read
$$
 i=\left\lfloor\frac{b-1}{2Dm^s}\right\rfloor\bmod m,\qquad
 j=\left\lfloor\frac{b_0-1}{2Dm^s}\right\rfloor\bmod m .
$$
Agreement of the lower digits is already known. Thus agreement
now is precisely divisibility by $Dm^{s+1}$, including for negative
errors. Write $K_{ij}$ for counts, $W_s$ for their sum. Then
$W_{s+1}=\operatorname{tr}K$, and $W_t$ counts **only** $e=0$.

Let a nonabelian finite simple group act transitively on these
$m$ labels. By the CFSG-based [Guralnick theorem, Corollary 2](https://doi.org/10.1016/0021-8693(83)90190-4)
it acts doubly transitively. The exceptional prime-power degree 27
is excluded. Take any balanced sign vector and permute it uniformly
by this action, obtaining $\sigma$. Put
$$
  F(\sigma)=\sum_{ij}\sigma_i K_{ij}\sigma_j,\qquad
  E_s=\mathbb E_\sigma\big[\max(0,-F(\sigma))^2\big].
$$
This counts same-side pairs minus opposite-side pairs in a balanced
cut. Positive biases can be arbitrarily large. For unequal labels,
$\mathbb E\sigma_i\sigma_j=-1/(m-1)$ by summing the zero row sum
over the other $m-1$ positions. Cauchy–Schwarz gives
$$
 \boxed{\quad W_{s+1}
   =\frac{W_s+(m-1)\mathbb E F}{m}
   \ \ge\ \frac{W_s-(m-1)\sqrt{E_s}}m .\quad}                 \tag{1}
$$
The group acts on comparison labels only. No symmetry of an actual
tournament or distribution of primes is being inferred. Explicit
doubly transitive groups suffice without classification.

For $m=8$ take $\mathrm{PSL}_2(7)$ acting on the projective line
with $7$ coding infinity. The orbit of $\{\infty,1,2,4\}$ has
14 sides, paired by complementation. Use the seven containing
infinity. Their signs together with the constant sign give an
order-eight Hadamard matrix. Indeed each column has squared length
eight and two distinct columns are orthogonal by the preceding
average. Thus with
$$
          Q_s=\sum_{\text{seven cuts}}\max(0,-F)^2
$$
one has $E_s=Q_s/7$. In particular
$$
             252 Q_s\le W_s^2
        \quad\Longrightarrow\quad W_{s+1}\ge5W_s/48.          \tag{2}
$$
This uses seven separate scalar comparisons of the actual and
requested readings. It is sufficient, and can lose information
when large positive and negative biases occur together.
It is sharp as a bound in terms of $E_s$ when all $F$ are equal
and nonpositive. For example $K=\mathbf1\mathbf1^\top-I$ gives
$F=-8$ for every cut and no central hits at the next step.
The all-ones matrix has exactly the same unequal entries, $F=0$
and eight hits. Uniformity off the diagonal is insufficient.

## A conditional theorem for every prescribed prime

Fix $\alpha=1/4$, or more generally $0<\alpha<1/3$. Write
$U=N^\alpha$, $Y=N/U$, $\delta=(1-3\alpha)/16$ and
$D=2^{\lfloor\delta\log_2 N\rfloor}$. Use all distinct primitive
left ports of strong content-one tournaments with
$U/2\le u\le U$, $0.8\le h/u\le0.9$. Take
$$
 \frac{N}{2u+3h/4}\le v\le
 \left(1+\frac1{200}\right)\frac{N}{2u+3h/4}.
$$
Require right content one, all the opening tests, $D\mid e$ and
$|e|\le Y/D$. The right **actual** port is automatically primitive
at zero. It need not be primitive beforehand. Put $R=Y/D^2$.
The [prescribed-partner proof, §5](chan-pak-prescribed-partner-density.md#5-many-witnesses-per-possible-error-in-every-binary-class)
with real center and residue zero gives the unconditional initial
bound $W_0\gg U^{0.258}R$, before the pigeonhole step. This is
where the content density enters. Its 63.813 percent alone gives
no estimate on any one cut.

**Hypothesis.** For these actual sets at every stage $0\le s<t$,
in both lanes for all sufficiently large primes, (2)'s seven-cut
inequality holds. No independence between stages is required.

**Consequence.** For each of the two targets there are at least
$$
 W_t\gg U^{0.258} R^{-\log_8(6/5)}
   \gg N^{0.258\alpha-(1-\alpha-2\delta)\log_8(6/5)}
$$
distinct right coordinates realizing $e=0$. Indeed multiply (2) and
use $R<8^t\le8R$. The exponent exceeds $0.00148$ at $\alpha=1/4$
and $0.01712$ at $\alpha=0.30$. This would prove the two lanes
above the onset of the hypothesis and the initial estimate.
The remaining finite prefix would still need verification through
that onset, by [THM-4094, two-prime-lane completeness](../01-canon/theorems/THM-4094-hamiltonian-matching-deficit-and-two-prime-lane-completeness.md).

One may trade more labels for a weaker fraction per step. Take
$m=2^{\lceil\sqrt{\log_2 N}\rceil}$. If $(m-1)\sqrt{E_s}
\le(1-\eta)W_s$ at every step for any fixed $0<\eta<1$, (1)
instead gives $W_t\gg U^{0.258}N^{-o(1)}$ since $m^t\le mR$
and $t=O(\sqrt{\log N})$. Neither hypothesis follows from CFSG.
The signed sums must be controlled on the actual surviving triples.

## A rank certificate with errors allowed

Here is another route to a one-step estimate. Let $a$ be the mean
of the unequal entries, and let $\Delta$ be the Frobenius norm of
the off-diagonal deviations from $a$. Equivalently by double
transitivity,
$$
 \Delta^2=\frac1{2|G|}\sum_{g\in G}\sum_{i\ne j}
                    (K_{ij}-K_{gi,gj})^2 .
$$
Suppose $K$ is within Frobenius distance $\epsilon$ of a matrix $L$
such that $L-a\mathbf1\mathbf1^\top$ has rank at most $m-k$.
Take an orthogonal projection $P$ of rank $k$ annihilating its columns.
Then
$$
               W_{s+1}\ge ka-\sqrt{k(1-k/m)}\Delta
                                      -\sqrt{k}\epsilon .      \tag{3}
$$
Indeed $\operatorname{tr}(P K)$ differs from
$a\operatorname{tr}(P\mathbf1\mathbf1^\top)$ by at most
$\sqrt k\epsilon$. Subtract the unequal entries from both traces.
The squared norm of the off-diagonal part of $P$ is
$k-\sum P_{ii}^2\le k-k^2/m$. Finally $0\le P_{ii}\le1$ and the
counts are nonnegative. This proves (3). A decomposition of the
input triples into $r$ Cartesian products of digit lists, counting
all cross pairs once per product, would give $k\ge m-r-1$ at
zero approximation error. No such decomposition is assumed proved.
Rank alone also fails, as an outer product supported on disjoint
row and column labels shows.

## A finite test on actual right words

Use the [698,497 left ports](chan-pak-centered-wedge-census.md#3-finite-lower-bounds),
allowing the singleton. Impose $v\ge3$ odd, $h<2v$, $0<b_0\le v$,
$\gcd(b_0,v)=1$ and $\gcd(b,P_{\rm right}(2))=1$.
Test $-256\le e<256$ with $D=1$ and three octal digits. The
following examples use this finite box, **without** the asymptotic
size and slope conditions. They were chosen from the shared-left
examples and the large-range minimizer of that census.

| Target | $W_0,W_1,W_2$ | $Q_0,Q_1,Q_2$ | Lower bound from (2) | Direct $W_3$ |
|---:|---|---|---:|---:|
| 1,000,003 | 10447, 1234, 159 | 150645, 5000, 25 | 12 | 36 |
| 7,000,021 | 30089, 3730, 460 | 140035, 22820, 36 | 35 | 74 |
| 1,956,653 | 16776, 2085, 259 | 63900, 9452, 0 | 19 | 54 |
| 13,696,571 | 37382, 4623, 604 | 184628, 3330, 696 | 43 | 91 |

The lower bound column is $\lceil W_0(5/48)^3\rceil$.
All 12 tests use integer arithmetic. The comparison threshold was
selected after exploratory computation. These are exact examples,
with no statistical claim about untested primes.

    set -o pipefail
    clang++ -std=c++17 -O3 04-computation/experiments/chan_pak_centered_wedge.cpp -o /tmp/cp-wedge
    (for n in 3 4 5 6 7 8 9; do gentourng -q "$n"; done) | /tmp/cp-wedge --comparisons | python3 -B 04-computation/experiments/chan_pak_centered_comparison.py --comparisons
    python3 -B 04-computation/experiments/chan_pak_centered_comparison.py

## What the two attached papers contribute

Akhmedov and Park, *Braided tori and small simply connected
four-manifolds*, Proposition 4.2, p. 11, use the content of a
cross product for a quotient of integral kernels. Here is the
lattice calculation for this problem, independent of any topology.
Take
$$
 r=(h,2u,0),\qquad s=(-v,b,m),\quad m\ge1,\qquad J=hb+2uv .
$$
The first row is primitive. Even if the second is not, choose
$s'=s+kr$ primitive by avoiding at most one residue of $k$ for
each prime of $m$, using the Chinese remainder theorem. This is
a change of the auxiliary row before taking the quotient. Then
$$
 r\times s'=(2um,-hm,J),\qquad
 \left|\mathbb Z^3/(\ker r+\ker s')\right|=\gcd(m,J).
$$
Indeed take an integral basis with $s'=(0,0,1)$. The quotient is
cyclic of order the gcd of the first two entries of the transformed
$r$, and the ideal of minors is unchanged. For odd target $N$,
$m=N$ and $0<J<3N$, order $N$ forces $J=N$ by oddness. At $3N$
this fails. Replacing $s$ by $s'$ does not make the original right
tournament primitive.

Baykur and Hamada, *Exotic symplectic $S^2\times S^2$ and
$\mathbb{CP}^2\#\overline{\mathbb{CP}}^2$ via pencils*
(arXiv:2612.33972v1), Proposition A.1, p. 32, distinguish normal
generation after capping from the mod-two test of whether a boundary
class is in the span. The distinction suggests keeping a parity
test here even after solving the integer equations. In the
[shared-left equations](chan-pak-centered-wedge-census.md#2-both-lanes-from-the-same-left-tournament)
the step $V-7v=ht$ forces opposite parities for odd $t$. Thus
canonical right words on both sides exclude $t=\pm1$, even though
other rooted tournaments admit those steps. This is an analogy
only. Neither paper supplies a tournament realization theorem.

## The three prime sums and the intact sieve

The listed prefixes agree with [Prime Sums, equations 42–44](https://mathworld.wolfram.com/PrimeSums.html).
For odd prime $\ell$ set $a=(\ell-1)/2$. They have the formulas
$$
 \begin{aligned}
 A &= \sum_{h=1}^{\ell-1}\lfloor h^3/\ell\rfloor
     =(\ell-2)a(a+1),\\
 B &= \sum_{j=1}^{(\ell-1)(\ell-2)}\lfloor(j\ell)^{1/3}\rfloor
     =(\ell-2)a(3a-1),\\
 C &= \sum_{i,j=1}^{\ell-1}\lfloor ij/\ell\rfloor
     =(\ell-2)a^2 .
 \end{aligned}
$$
All three start at zero for two. At 19 the third is **1377**.
For $A$ pair $h$ and $\ell-h$ to sum the cubic residues with
multiplicity, then subtract from the sum of cubes and divide by
$\ell$. For $C$ each nonzero multiplier permutes the residues.
For $B$ count the other side of the curve below. This gives
$A+B=4C$.

Specifically take an odd prime $\ell\nmid N$ and all-unit formal
solutions of $hb+2uv=N$ over $\mathbb F_\ell$. Choosing
$s=hb\ne0,N$ and arbitrary units $h,x=2u$ gives
$b=s/h$, $v=(N-s)/x$. For the positive residue representative
$[\,\cdot\,]$ set
$$
         j=(\ell-1)([s/N-1]-1)+[x].
$$
This is a bijection to the grid $1\le h\le\ell-1$,
$1\le j\le(\ell-1)(\ell-2)$. The strict sides $h^3>\ell j$
and $h^3<\ell j$ have sizes $A,B$ respectively. Equality is
impossible. No floors are clipped since
$\lfloor(\ell-1)^3/\ell\rfloor=(\ell-1)(\ell-2)$.
Independent sign changes on $(h,b)$ and $(x,v)$ have $C$ orbits.
For each $s$, exchange the sign classes of $h$ and $x$ and
recompute the partners. The antisymmetric dimension, summed over
$s$, is
$$
        (\ell-2)\binom a2=C-A/2=(B-A)/4 .
$$
This realizes the wedge on different sign classes. The split by
the cubic inequality need not descend to sign orbits.
Compare the [alternative frame action and singular Cramer law](chan-pak-two-intact-readings.md).

For two nonzero rows $(h,x),(-v,b)$ with determinant $N$ the
local counts are $\ell(\ell^2-1)$ if $\ell\nmid N$ and
$(\ell-1)(\ell^2-1)$ otherwise. Fix the first row and count
the line of second rows, deleting zero when necessary. In the
second case $(\ell-1)^3$ are all-unit. Thus the fraction at
$7\mid N$ is $3/4$. Each primitive solution has $\ell^3$ lifts
per next prime power because one coefficient is a unit.
This measures both formal rows. The [intact block sieve](chan-pak-conditioned-bridge.md#keeping-the-entire-left-block-intact)
fixes a right port, puts a source before the block of counts
$(H,K)$ and uses $J'=bH+2vK$. For modulus coprime to $6b$
and the stated growing-range conditions, the simultaneous
content and primitivity survival at modulus one tends to
$6/\pi^2$. A prime of the modulus dividing the target multiplies
this by $\ell/(\ell+1)$, hence $7/8$ at seven. A prime missing
from the target instead gives $(1-\ell^{-2})^{-1}$. These
normalizations use different sample spaces. None is a density
at an individual integer.

## Divisor labels and the sporadic groups

For a positive split $c+2d=N$, the [wedge census](chan-pak-centered-wedge-census.md#1-which-arrows-reverse)
tests complementary divisors in each product. In the [strict
distinct-parent convention](chan-pak-wedge-double.md#which-arrows-change)
the doubling edges have to be supplied before their orientation
can be changed. Reversal alone cannot create a missing edge.

In the [proper divisor classification](../05-knowledge/results/trijection_reset_20261020/arithmetic.md)
the number of divisors strictly between one and $n$ equals
the prime count there plus the squarefree count there just for
$p,p^3,p^2qr$ with distinct letters in the last case. The two
sets overlap. These types have respectively zero, one and five
strict unordered nonunit factorizations, since none is a square.
The prime labels in the mixed case can stand for the nonsquarefree
divisors via $x\mapsto p\,\operatorname{lcm}(p,x)$. These are
counts of questions at a product node, before port availability.

Using the ATLAS orders of the [Monster](https://brauer.maths.qmul.ac.uk/Atlas/spor/M/)
and [Baby Monster](https://brauer.maths.qmul.ac.uk/Atlas/spor/B/),
the [valuation chain](../05-knowledge/results/session32_square_monster_20261023/VALUATION_CYCLE_AND_QUOTIENT.md)
of the shared-prime excess $L=2^5 3^7 5^3 7^4 11\,13^2$
is $13\to2\to5\to3\to7\to4$, with $11\to1$. The full order
ratio includes the additional factor $29\cdot41\cdot59\cdot71$.
The [2184 calculation](../05-knowledge/results/monster_baby_2184_projective_subgroup_residual_20261205/README.md)
gives
$$
             L=2184\cdot572\cdot315^3,\quad
             572=2^2\cdot11\cdot13,\quad315=3^2\cdot5\cdot7 .
$$
Both bases have the mixed profile. The actual involution centralizer
is $2.B$, so using its index replaces 572 by 286 and breaks the
profile. See [MISTAKE-668](../01-canon/MISTAKES.md).
The local determinant count at $13\nmid N$ is exactly
$13(13^2-1)=2184$ with $4C=1584$ all-unit solutions. This is
the order of $\mathrm{SL}_2(13)$, also the order of
$\mathrm{PGL}_2(13)$, with different group structures. No Monster
action on tournament witnesses follows. In particular identifying
4 with 13 would discard the primality of the inputs.
