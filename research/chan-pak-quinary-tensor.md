# Five-digit comparison with a movable four and a quintic substitution

**PROVED.** For every sufficiently large prescribed prime $p$, a
growing prefix of base-five digits of the requested and actual readings
is jointly equidistributed, even with the multiplicative transfers in
both $p$ and $7p$ built into the test. The theorem counts surviving
candidates before the integer equality test. It remains true at a
shorter growing prefix if every exact hit is deleted.

**CONDITIONAL.** A one-sided bound on ten integer counts in each later
round would give at least $p^{0.0074}$ distinct right addresses at
exact error zero simultaneously in the two lanes. This estimate on the
later rounds is **OPEN**. There is an [unconditional result on a subset
of rough targets](chan-pak-quinary-exact.md) in exactly these windows.

**FINITE-EXACT.** At $p=18276431013461565775973$ and $7p$ the
single-copy instance below gives ten distinct primitive port pairs
in each lane. The larger [847-digit example](chan-pak-golden-quintic-twins.md)
uses different end cores.

The inheritance is the [growing octal test](chan-pak-seven-cut-prefix.md)
and its [terminal failure](chan-pak-seven-cut-terminal.md). Its last
step can admit 15 possible errors with only one surviving an eight-way
comparison. Here the centered window has exactly a power of five
possible errors. This fixes the counting measure of a uniform reference
model. It gives no reason actual errors have that distribution at the end.
We retain the actual paired integer and the intermediate labels as in
[the arithmetic tensor concordance](braid-transport-arithmetic-tensor-geometry-archive-concordance.md#the-common-mechanism-recovered-from-the-archive).

## 1. Keep both products when the target is prescribed

Let $X=2^n\le p<2X$, $m=\lfloor n/1024\rfloor$, $U=X^{1/4}$.
Use the [paired fixed appendages](chan-pak-paired-central-sieve.md#1-intact-blocks-that-multiply-the-two-summands-by-seven)
and insert $m$ copies of **each** of the following units.

* The movable strong four $C$ with counts $(5,32)$.
* The ten-vertex pair, resolved independently as $C+D$ or $I+E$,
  having counts $(215,13568)$. Its factors are given in
  [the fifth trace identity](chan-pak-golden-quintic-twins.md#a-two-slot-collision-with-sharp-third-reading).

Each letter can move across the marked cut. The common coefficients are
$$
 A=2629\cdot1075^m,\qquad B=1324672\cdot434176^m,\qquad
 Y=X/(BU),\qquad \Delta=A/B .
$$
They are coprime. Write
$\mu=\log_2(1075)/1024$, $\nu=\log_2(434176)/1024$. Thus
$A\asymp X^\mu$, $B\asymp X^\nu$, $\mu=0.0098341\ldots$,
$\nu=0.0182889\ldots$. The multiplier loss is paid in the **second**
coordinate. The $m$ copies are not counted as independent choices
of the target.

Write $S=\{3,5,7,11,13,17,19,23,37,43,53,61,79,131,239\}$,
$S_0=\{5,7,11,43,239\}$ and $Z=(\log X)^2$. Use distinct left
ports $(h,u)$ of strong rooted tournaments of order at most $Z/2$,
with $U/2\le u\le U$, $0.8\le h/u\le0.9$, $\gcd(h,u)=1$,
$h,u$ units at $S$, $h$ free of primes through $Z$, and ordinary
two-slot count a unit at $S_0$. There are at least $U^{1.258}$
by the [one-sided sieve](chan-pak-fixed-coordinate-edits.md#a-single-varying-port-with-a-power-sized-modulus)
with auxiliary coefficients $1,2$ and modulus one.

For one such port set
$$
 q=Ah,\quad V=\frac p{Bu+3q/4},\qquad
 V\le v\le V\left(1+\frac{q}{100Bu}\right).
$$
Use the canonical [one-apex right port](chan-pak-zero-fiber.md#reproduction)
$(g,v)$ specified by odd $v$, with ordinary second reading $K$.
Put
$$
 g_0=(p-Buv)/q,\qquad T=(g-1)/2,\quad T_0=(g_0-1)/2,\quad e=T-T_0 .
$$
Require $g_0$ integral and $7\nmid v g_0$. Then $g_0$ is odd,
$0.73<g_0/v\le0.75$, and $\gcd(g_0,v)=1$ since $v<p$.
Require $K$ a unit at $S_0$, and $g$ free of odd prime factors
through $Z$ except possibly 5. Put $R=5^t$ the largest power of
five at most $Y/100$. Keep only
$$
                           |e|\le(R-1)/2.                       \tag{1}
$$
Call the number after imposing $5^s\mid e$ additionally $W_s$,
$0\le s\le t$. These counts may be taken for one left port or
summed over a library, always counting distinct triples $(h,u,v)$.

The actual answers from the two joins are
$$
                   p+2qe,\qquad 7(p+2qe).
$$
Neither moving individual factors nor changing a twin resolution
can change the integer $e$ for these cores. At $s=t$ the error is
zero. Here $\gcd(g,v)=1$ and $v$ is a unit at every prime of $A$
by the equation and large primality. The guards at seven and the
prime supports of $A,B$ then give primitive final ports under
**every** transfer. In fact every prime multiplying a first coordinate
lies in $S_0$. The primes multiplying a second coordinate are among
$2,7,53,79,131$. The 7 in the two products is placed on opposite
sides. Both ordinary counts of an extended input cannot share a
prime through its order, since the core first readings are sieved
and the ordinary second readings are guarded at $S_0$. Use the
[content test](chan-pak-independent-questions.md#1-which-numbers-must-a-block-remember)
and note that the canonical right order plus appendages is $O(\log X)$.
The extended left order is at most $Z/2+O(\log X)<Z$.
The [paired strong-host proof](chan-pak-paired-central-sieve.md#1-intact-blocks-that-multiply-the-two-summands-by-seven)
still applies.

At zero, $v$ specifies $g$, and $h$ is recovered modulo $Bv$ by
$h\equiv p(Ag)^{-1}$. This recovers $h$ uniquely since $h<Bv$,
then $u$. The first fixed allocation therefore gives $W_t$ distinct
port pairs. Even at one hit, resolving the $m$ twins independently
and putting everything left gives at least $4^m/O((\log X)^6)$
nonisomorphic strong hosts in each lane for logarithmic-order cores.
Indeed choose the reversed edge, undo it and choose the cut among
ordered strong components. There are at most the cube of the order
many choices. With the core first, the next $2m$ components read
the twin words, each with two resolutions and two distinguishable
orientations of its $D$ or $E$. Fix the order of the other blocks.
The weaker power six allows even the $O((\log X)^2)$ core bound.

## 2. A growing square of actual and requested residues

**PROVED.** There is an absolute $\lambda>0$ such that, for all
$M=5^j\le X^\lambda$ and every $i,k\bmod M$, the number of initial
triples at a fixed eligible left port with $(T,T_0)=(i,k)\bmod M$
is uniformly
$$
 (1+o(1))\,\frac{2(R-1)\log(1+q/(100Bu))}{q M^2}
 \cdot\frac57
 \prod_{\ell\in S_0}(1-1/\ell)
 \prod_{\substack{2<\ell\le Z\\\ell\ {\rm prime},\ \ell\ne5}}(1-1/\ell).
                                                                    \tag{2}
$$
In particular $W_0\gg U^{0.258}R/(B\log\log X)$ after summing over
the library. All the early five-by-five comparison matrices are
asymptotically constant entrywise. Distinguish this joint conclusion
from uniformity of the actual digit within a possibly biased requested
column.

**Geometry.** Write $\theta$ for the complemented low-first binary
fraction of $v-1$. The [slope estimate](chan-pak-prescribed-partner-density.md#2-working-backwards)
gives $g=v\theta+O(\log X)$. In coordinates $(v,\theta)$ the window
has boundaries $\theta=g_0/v\pm(R-1)/v$ and the two endpoints in $v$.
Its area is the numerator in (2) before division by $qM^2$.
The slopes lie strictly inside $(1/2,1)$, guaranteeing odd $v$ and
strong canonical inputs. As in the [binary cylinder count](chan-pak-seven-cut-prefix.md#4-from-cylinders-to-the-full-real-window),
split at word lengths, freeze the high bits to mesh
$O(Y\Delta/(\log X)^4)$ in $v$ and the low bits to mesh
$O((\log X)^{-4})$ in $\theta$. The change in $g_0/v$ in a cell is
$O((\log X)^{-4})$ since its derivative is $O(1/(Y\Delta))$.
The boundary cells including rounding and the slope error have
$o(Y\Delta)$ area. Each rectangle contains as many words as its area,
using aligned half-open grids in $v-1$ and $\theta$. Each free middle
has length at least
$$
      (3/4-2\nu+\mu)\log_2 X-O(\log\log X).
$$

**The progression.** The requested residue says exactly
$Buv\equiv p-q(2k+1)\bmod qM$. Since $Bu$ is a unit modulo $qM$,
there is one class. Modulo seven remove $v=0$ and the unique
class making $g_0=0$. These are distinct, giving five allowed lifts
modulo $Q=7qM$. This step uses the registered factor $5^m$ in $q$.
It does not divide by $q$ modulo five.

**Relative character estimate.** On a free middle impose one
progression modulo $Q$. We detail the needed quantitative form since a
pointwise error larger than the progression mass would be useless.
Take a squarefree divisor $d$ of the odd-prime sieve product, with
at most $(\log\log X)^2+2$ prime factors, excluding 5. Then
$\log d=O((\log\log X)^3)$. Prescribe $g\bmod Md$ and $K$ modulo
the product of $S_0$. For some $\kappa>0$ the probability of a
single cell including the progression is
$$
 \frac1Q\left(\frac1{Md\prod_{\ell\in S_0}\ell}
                         +O(X^{-\kappa})\right).                  \tag{3}
$$
Here and below $\lambda$ can be decreased independently of $d$.

To see this, use the [two endpoint Parseval estimate](chan-pak-prescribed-partner-density.md#3-fourier-estimate-with-an-exact-linear-restriction)
with two runs of length $\lceil\log_2 Q\rceil$ separated from the
central interval by one fixed site on each side. The central length
is at least $(1/4-2\nu-\mu-2\lambda)\log_2 X-O(\log\log X)$,
hence exceeds $0.18\log_2 X$ for sufficiently small $\lambda$.
Cross terms of the slot forms between intervals depend on a bounded
number of linear summaries by the
[slot weights (2)](chan-pak-independent-questions.md#2-independent-choices-at-the-finite-places).
Expanding in their characters costs $(Md)^{O(1)}$ times a fixed
constant. The sum over progression frequencies costs at most two
after this expansion, by the endpoint estimate. The central average
has arbitrary extra linear phases.

For a nontrivial slot character with bounded first conductor use
the fixed-place switches for $g,K$ from the
[paired sieve §3](chan-pak-paired-central-sieve.md#3-uniform-local-tests-before-deleting-vertices).
At 3 only $g$ is tested. Repeating fixed separated switches gives
exponential decay, including at fixed prime powers by reduction to
a nonzero mixed difference at their top active character.
For a growing first conductor $a$ use the fixed-place filter of
[the one-sided proof](chan-pak-fixed-coordinate-edits.md#a-single-varying-port-with-a-power-sized-modulus).
The $K$ frequencies have fixed periods outside distance one.
The filtered jump on the $g$ row has order at least
$a/\gcd(a,3(2^l-1))$ for a fixed common period $l$ and therefore
at least $a^{1/3}$ above a fixed cutoff. This is precisely the
regime of that exponential estimate. The second slot multipliers
are units and its moduli are fixed. Choose $\lambda$ small enough
to pay for all summary costs from the exponential saving. For the
trivial slot frequency count progression members directly, with
absolute error at most the reciprocal of the free cylinder size.
This proves (3). The same proof works for $M=1$ with a central
interval of length $L\gg(\log X)^{1/2}$, replacing $X^{-\kappa}$
by $\exp(-cL)$ provided $\log d=o(L)$.

For each fixed $i$, $g\equiv 2i+1\bmod M$. Use (3) with
$d\mid g$, enforcing the fixed units of $K$. Inclusion-exclusion
through adjacent even and odd truncations of order
$\lfloor(\log\log X)^2\rfloor$ brackets the desired probability.
There are $\exp(O((\log\log X)^3))$ terms. The omitted elementary
symmetric sums are bounded at order $j$ by
$(\sum_{\ell\le Z}1/\ell)^j/j!$, negligible relative to the
product, which has order $1/\log Z$ by Mertens' theorem.
Take $\lambda<\kappa/2$. This proves the same relative estimate
on all cylinders including the boundary ones, hence (2).

**Hostile subfamily.** The fraction of exact hits is at most
$(1+o(1))/M$ by summing (2) along the diagonal for the largest $M$.
Delete every exact hit. Equation (2) still holds for all
$5^j\le X^{\lambda/3}$ since the deletion is $o(M^{-2})$ on this
shorter range. This exposes the quantifier missing from a prefix-only
argument, as in the [binary recoding theorem](chan-pak-seven-cut-flags.md).

## 3. The Petersen incidence matrix of the ten tests

At stage $s<t$, read the next two digits $i,j$ of $T,T_0$ above
the $s$ already equal places. The full comparison is a $5\times5$
matrix of nonnegative integer counts. Forget the direction of each
unequal pair, obtaining the ten-vector $n_e$ indexed by edges of
$K_5$. Let $w=\sum_e n_e=W_s-W_{s+1}$. The five separate diagonal
counts and the antisymmetric parts are lost. The diagonal **total**
can still be recovered given $W_s$.

Here is one concrete arithmetic tensor of questions about those
comparisons. Use the five-position Boolean expression on page 1 of the
supplied *Public-Key Encryption from Three XORs and an AND Gate*
(December 2026) as a local observable only. At a named unordered pair
$f$ take
$$
       L_f(x)=\sum_{a\notin f}x_a+\prod_{a\in f}x_a\pmod2 .
$$
The input here is just the incidence difference
$x=\mathbf e_i+\mathbf e_j\in\mathbb F_2^5$ of two public digit labels.
For equal digits every test is zero. For unequal digits $e=\{i,j\}$
it is one precisely when $e\cap f\ne\varnothing$. Indeed one point
of intersection leaves one outside, while two activate the product.
No property of a cryptosystem is used.

Sum the Boolean outputs **over the integers** to get the vector $c$.
Let $J$ be the all-ones matrix of the appropriate dimensions, and $D$
the ten-by-five unoriented edge-vertex incidence matrix of $K_5$.
The disjointness graph of these ten edges is the Petersen graph.
Thus
$$
 c=Mn,\qquad M=J-A_{\rm Petersen}=DD^\top-I,\qquad
 D^\top D=3I+J.
$$
Consequently
$$
 \sum_f c_f=7w,\qquad M^{-1}=-I+\tfrac12DD^\top-\tfrac27J,
 \qquad \operatorname{Smith}(M)=(1^6,2^3,14).
$$
Indeed its rational eigenvalues are $7,2,-1$ with multiplicities
$1,4,5$. Modulo two, $DD^\top$ is the projection onto
$\operatorname{im}D$ of dimension four, since $D\mathbf1=0$ there.
The determinant has absolute value $2^4\cdot7$, proving the Smith
claim. The missing binary data are precisely the sixteen cuts,
identifying a subset with its complement. Modulo seven the lost
direction is the constant vector. The total is protected integrally
by division by seven, which would be impossible after that reduction.

**The arithmetic cost of recovering one coefficient.** Retain the
equality symbol $\star$ along with the ten unordered pairs. Prepend
the constant test 1. The resulting table is
$$
       H=\begin{pmatrix}1&\mathbf1^\top\\0&M\end{pmatrix}
          \sim_{\mathbb Z}\operatorname{diag}(1,M).
$$
For $r$ consecutive places take products of tests on the **same**
triple before summing. The $11^r$ joint readings are $H^{\otimes r}$
applied to the histogram of comparison words. Separate one-place
marginals would lose this identity. This map has rank $7^r$ modulo
two and $10^r$ modulo seven, and is invertible over the rationals.
Its cokernel has exponent $14^r$ by tensoring the integral diagonal
forms. Yet the least positive denominator for universal linear
recovery of the all-equal count is exactly **$7^r$**. The unique
row of the inverse for that count is
$$
           (1,-1/7,\ldots,-1/7)^{\otimes r}.
$$
One coefficient has absolute value $7^{-r}$, proving minimality
even on nonnegative histograms by testing singletons. When the
input is the $W_s$ triples this recovers $W_{s+r}$ for $s+r\le t$.
The binary ambiguity of the full histogram therefore costs no
factor of two for the desired coefficient. This exact inversion
alone supplies no lower bound on that coefficient.

This also gives an instance of the invariant of the supplied
*Graph Isomorphism in Time* $n^{O(\log n)}$ (December 2026,
§3.3 and Theorem 6.2, pp. 7 and 14). Count descending steps where
the induced group loses a normal quotient $A_5$ on an unchanged
orbit. On the ten pair labels with group $A_5$ the invariant is
zero, since only the full simple group can surject onto itself and
its trivial subgroup splits the orbit. On the binary kernel
$V=\operatorname{im}D$ use the affine action $V\rtimes A_5$.
The action on $V$ is faithful since the five singleton cuts are
distinct and permuted naturally. With $r$ independent copies acting
on $16^r$ labels, the invariant is exactly $r$. Dropping one
alternating factor at a time preserves transitivity by translations.
Each such loss uses a factor of 5 in the group order, giving the
opposite inequality. This is the affine example in that paper with
a concrete kernel from the comparison. It counts lost symmetries of
the label space, with no action asserted on a prime's witnesses.

## 4. Six pentagons recover the remaining five dimensions

Write $d=D^\top n$. Pick one cyclic order on five labels and let
$\mathcal C$ be the orbit of its undirected pentagon under $A_5$.
It has six members since the ten dihedral symmetries are even.
Each complement lies in the other orbit since multiplication by two
on cyclic positions permutes the four nonzero positions in a 4-cycle.
For $C\in\mathcal C$, put $s_C=1$ on its edges and $-1$ on its
diagonals. Then
$$
 \sum_e(n_e-w/10)^2
   =\frac13\sum_i(d_i-2w/5)^2+
               \frac1{12}\sum_{C\in\mathcal C}(s_C^\top n)^2 .     \tag{4}
$$
Indeed $D^\top s_C=0$. Two distinct pentagons in this orbit have
two common edges, as checked by the six-cycle enumeration in the
script below. Their sign Gram matrix is $12I-2J$, giving a tight
frame for the five-dimensional orthogonal complement of the incidence
columns. The other term uses $D^\top D=3I+J$ on the sum-zero
subspace. This is a different representation from the
[six golden axes](cauchy_golden_icosahedral_quintic_packet_two_graph_20261213.md).
The six signs here span dimension five, not three.

For any one cyclic order let $a_C,b_C$ count the unequal comparisons
on edges and diagonals. The two real character readings at frequencies
1 and 2 of the cyclic digit difference are
$$
  F_1=W_{s+1}+\tfrac12((\varphi-1)a_C-\varphi b_C),\quad
  F_2=W_{s+1}+\tfrac12((\varphi-1)b_C-\varphi a_C).
$$
Their difference is $\sqrt5\,s_C^\top n/2$ and
$5W_{s+1}=W_s+2(F_1+F_2)$. The two doubled cosine values
$\varphi-1,-\varphi$ are the double roots of
$D_5(z)-2=(z-2)(z^2+z-1)^2$, the reflected pair from the
[quintic substitution](chan-pak-golden-quintic-twins.md).
All six differences together miss the constant and vertex parts.
Even perfect cancellation of every difference is compatible with
$n_e=1$ on every edge and **no** diagonal mass. It is the common
integer offset that still has to be controlled.

## 5. A sufficient bound for the remaining comparisons

Suppose that at every remaining level after the proved prefix, on
the full library for a given $p$, one has
$$
                  c_f\le(4/7)W_s\qquad\text{for every }f .        \tag{5}
$$
For a uniform matrix the fraction is $14/25<4/7$.
By (2), the first levels already satisfy (5) uniformly.
The exact integer sum gives
$$
          W_{s+1}=W_s-\tfrac17\sum_f c_f\ge(9/49)W_s.
$$
Consequently
$$
 W_t\gg \frac{U^{0.258}}{B\log\log X}\,R^{-\log_5(49/45)}
 \ge p^{0.0074}
$$
eventually, since $0.258/4-\nu-(3/4-\nu)\log_5(49/45)
=0.007495\ldots$. This is a sufficient test. Even the weaker
cumulative condition $\prod_s(5W_{s+1}/W_s)\ge X^{-0.04}$
for positive intermediate masses would suffice for a polynomial
bound with a smaller exponent. The prefix calculation does not
give either later estimate.

For the uniform **error** measure alone, (1) leaves $5^{t-s}$
integers after $s$ rounds, precisely one fifth per transition.
This removes the 15-to-one defect of the octal reference model.
Uniformity of error residues alone is weaker than the five-by-five
matrix assertion used to deduce (5).

**Reproduction.** Run `python3 -B 04-computation/experiments/chan_pak_quinary_tensor.py`
with PARI/GP. The [checker](../04-computation/experiments/chan_pak_quinary_tensor.py)
tests the ten questions, inverse, ranks, six cycles and (4) coefficient
by coefficient. For an exact transfer with $m=1$ taken separately from
the asymptotic scale rule, take canonical ports
$(h,u)=(232811,262841)$ and $(g,v)=(89681,120899)$.
It checks the profile, target, window, primality and all resolutions
and assignments, deduplicating final port pairs. It is a finite test of
the construction, not a test of (5) on a full asymptotic library.
