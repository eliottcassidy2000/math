# From level-11 walks to Hamilton paths and a returning step of two

**PROVED with FINITE-EXACT certificates.** In the Paley tournament on
the eleven torus rotations, enforcing distinct vertices preserves the
quadratic-character **direction**. It changes its scalar by an explicit
convolution with the level-11 newform. At ten edges the walk imbalance
is $-31$ and the Hamilton imbalance is $-473$. One polynomial measures
that imbalance at zero and an actual arc reversal at one.

* With the eleven-vertex core fixed, a flip between two arbitrary added
  vertices gives zero or an absolute change at least 5738. Even treating
  the resulting 13 vertices as a module inside any larger tournament
  preserves this lower bound.
* Reverse one arc of the core. Exactly 28 unordered pairs of contact
  sets now give a step of two. They yield 14 distinct pairs of heights,
  including three pairs of twin primes.
* Only two of those 28 choices can retain an absolute step of two when
  paths can leave the module and return. Both work. The minimum exterior
  size with a return is seven. The example has heights
  $56241683639,56241683641$ and 20 vertices.

This addresses a construction problem in
[Chan–Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).
**OPEN.** None of the finite families proves coverage at a prescribed
arbitrary prime or its sevenfold multiple.

## 1. Removing repeated vertices without signing the permutations

**Inheritance.** Use the [torus walk calculation](torus-eleven-cycle.md#all-powers-of-the-good-prime-3-from-directed-walks)
and the [earlier endpoint order and counts](../05-knowledge/results/session54_reframed_numerology_20261025/paley-endpoint-observer/RESULT.md).
The latter already gives $628,1101$ and the conductor 473. The
claimed divisibility of this conductor by the underlying prime fails
at 19. The extra information used here is the step at which a walk
first repeats a vertex and the full ordered-cover polynomial.
The [controlled forgetting principle](../00-navigation/META-PATTERNS.md#controlled-forgetting-and-unlabeled-quotients-require-a-sidecar)
requires retaining endpoint order even after quotienting by rotations.

On $P_b=(\zeta^{2b},\zeta^b)$, $\zeta=e^{2\pi i/11}$, put the arc
$b\to i$ when $i-b\in\{1,3,4,5,9\}$ modulo 11. This is the sign
of the previous floor primitive
$$
 c=(0,1,0,1,2,3,2,1,0,1,0),\qquad
 S_{ib}=c_{i-b}-c_{i-b-1}=\chi(i-b).
$$
The rotations are the unique orbit of [integer edge weights of mean one](torus-eleven-integer-lifts.md)
realizing $\|c-c_{\cdot-j}\|^2=j(11-j)$, recovered from the paired
floor readings. The sign depends on the chosen positive orientation.
Take $A$ with target row first, so $S=A-A^T$ and $A^2+A+3I=3J$.

Use the exterior algebra on $e_i,f_i$ and put $z_i=e_i\wedge f_i$.
The $z_i$ commute, $z_i^2=0$, and the squarefree products are linearly
independent. One exterior generator per vertex would introduce a sign
on permuting vertices. Degree two kills repetitions while counting
every allowed order with coefficient $+1$. This realizes the repo's
[path algebra over sets](chan-pak-paley-nineteen-gain.md#path-algebra-over-sets).
Let $Z=\operatorname{diag}(z_i)$ and sum monomial coefficients of
$(ZA)^k Z$ entrywise to form $P_k$. Thus $P_0=I$ and $P_k$ counts
simple paths with $k$ arcs. Summation is a linear map made **after**
multiplication. Sending the generators to 1 is not a ring map.

Define $R_k$ to count extensions with the first collision at step $k$,
including returns to the starting vertex. Then
$$
 P_k=AP_{k-1}-R_k .
$$
Translation and square multiplication preserve the test, and act
transitively on each off-diagonal sign class. Write
$d(M)=M_{1,0}-M_{-1,0}$. For the matrices here $M-M^T=d(M)S$.
Let $D_k=d(P_k)$, $u_0=0$, $u_k=a_{3^{k-1}}$ for $k\ge1$ from the
[level-11 newform](https://www.math.columbia.edu/~chaoli/EC4d.pdf#page=20).
The [Hecke recurrence](https://uva.theopenscholar.com/files/ken-ono/files/010.pdf#page=8)
gives $u_1=1$ and $u_{k+2}=-u_{k+1}-3u_k$.

**Exact transfer.** For every $k\ge1$,
$$
 F_j=d(R_j+(I+A)R_{j-1}),\qquad
 \boxed{D_k=u_k-\sum_{j=2}^k F_j u_{k-j+1}} .
$$
Indeed apply $A^2+A+3I=3J$ to $P_{k-2}$. The rows of
$JP_{k-2}$ coincide, giving
$D_k+D_{k-1}+3D_{k-2}=-F_k$ with $D_0=0,D_1=1$.
Solving this forced recurrence proves the formula, including beyond
the last simple path.

| $k$ | $u_k$ | forward | backward | $D_k$ | $F_k$ |
|---:|---:|---:|---:|---:|---:|
|1|1|1|0|1|0|
|2|−1|2|3|−1|0|
|3|−2|10|12|−2|0|
|4|5|32|54|−22|27|
|5|1|112|174|−62|90|
|6|−16|290|504|−214|342|
|7|13|667|1080|−413|813|
|8|35|1070|1809|−739|1794|
|9|−74|1207|1942|−735|2713|
|10|−31|628|1101|−473|3425|

Forward and backward mean $0\to1$ and $0\to-1$ with the listed
number of edges. At the first disagreement $R_3=15I$ contributes 15
through the next step. At step four the off-diagonal repeat must
return to the first neighbor, with $15-3=12$ choices of a triangle
there avoiding the start. This gives $15+12=27$. In particular even
the sign of the scalar need not be preserved at intermediate lengths.
At length ten the seven terms contribute 442 in total. Consequently
$$
            P_{10}-P_{10}^T=-473S,\qquad H=55(628+1101)=95095 .
$$
The same first-collision formula works at any prime $p=3\bmod4$
with $3$ in the recurrence replaced by $(p+1)/4$, by the Paley
character identity. In particular $D_4=-p(p-3)/4$ for $p\ge7$ in
that class. With $r=(p-1)/2$ and $d=(p+1)/4$, the walk scalar is
$r$, the triangle counts are $rd,d(r-1)$, and subtraction gives
the formula. No common modular form across these primes is assumed.

## 2. An actual flip polynomial for every arc-transitive tournament

Let $T$ have $n\ge3$ vertices. Write $U$ for all paths in the
commuting square-zero algebra, including the empty path, and $V_i,W_i$
for paths starting and ending at $i$. Let brackets extract the
coefficient using every vertex. Write
$$
 K(t)=[U^t],\qquad H=K(1),\quad Q=K(2).
$$
For nonnegative integer $t$ this counts covers by ordered paths in
$t$ slots allowing empty slots. Extend polynomially using the finite
binomial series. For clarity, the [odd-cycle expansion of THM-5269](../01-canon/theorems/THM-5269-the-q-slot-cover-count-is-the-odd-cycle-packing-polynomial-at-2q-q-frozen-two-cover-fibres-delayed-choices-in-a-lattice-and-flexible-cores-under-the-one-port-alphabet.md)
also follows directly here. The matrix determinant lemma gives
$$
 U=1+{\bf1}^T(I-ZA)^{-1}Z{\bf1}
 =\frac{\det(I+Z(J-A))}{\det(I-ZA)}
 =\frac{\prod_i(1+z_i)\det(I+ZA^T)}{\det(I-ZA)}.
$$
The last step uses $J-A=I+A^T$ and $(I+Z)Z=Z$.
Taking logarithms pairs opposite signs of the traces. Even powers
cancel and each directed odd cycle of length at least three is counted
twice after division by its number of starting points. Thus
$$
 \log U=\sum_i z_i+2\sum_{C\text{ odd directed cycle}} z_{V(C)}.
$$
Exponentiating gives a weight $2^a t^{n-\sum_C(|C|-1)}$ for each
disjoint family of $a$ odd cycles. In particular $K(-t)=(-1)^nK(t)$.
For odd $n$, $K'(0)=2C_n$ with $C_n$ counting directed Hamilton cycles
up to rotation.

Suppose $i\to j$. For arbitrary $T$ define the polynomial
$$
 B_{ij}(t)=[(W_i V_j-W_j V_i)U^{t-1}].
$$
Cutting the arc in its one distinguished slot gives
$K_T(t)-K_{T^{ij}}(t)=t B_{ij}(t)$, with $T^{ij}$ the reversal.
The pieces avoid the changed arc because their endpoint vertices
are on separate paths. When $n$ is odd this also proves
$$
 B_{ij}(0)=2(E_{ji}-E_{ij}),
$$
where $E_{ij}$ counts Hamilton paths from $i$ to $j$. Indeed the
cycles lost close paths from $j$ to $i$, and those gained close
paths in the opposite direction.

**Summing over the arcs.** On a monomial let $\mathcal N$ multiply
by the number of $z_i$ factors, half its exterior degree. Then
$\sum_{i\to j} W_i V_j=(\mathcal N-1)U+1$ by cutting all internal
positions of a path, and $\sum_{i,j}W_i V_j=(U-1)^2$. Subtracting
the latter from twice the former gives $2\mathcal N U-U^2+1$.
Since $[tU^{t-1}\mathcal N U]=nK(t)$ this proves
$$
 \sum_{i\to j} B_{ij}(t)=2nK(t)/t-K(t+1)+K(t-1).
$$
Hence if the automorphism group acts transitively on arcs, all these
polynomials equal
$$
 B(t)=\frac{2nK(t)/t-K(t+1)+K(t-1)}{\binom n2}.
$$
In particular the ordered endpoint skew of such an odd tournament is
$(H-2nC_n)/\binom n2$. At eleven, $B(0)=946$ recovers $-473$,
and $B(1)=5738$ is the drop from 95095 to 89357 under a single
core reversal. This separates the two evaluations on the same
polynomial.

## 3. A sharp uniform obstruction from the two apex contacts

Add two vertices $x,y$. Let $X,Y$ be their respective **loss**
sets in $T$, so $i\in X$ means $i\to x$. Subscript a path sum by
a set to sum over its sites. Write $K_+,K_-$ for the two extensions
with $x\to y,y\to x$ respectively. The exact formula for every core is
$$
 \frac{K_+(t)-K_-(t)}{t}
 =\big[U^{t-1}\big((1+W_X)(U-V_Y)-(1+W_Y)(U-V_X)\big)\big].
 \tag{1}
$$
Only paths using the central edge change. The distinguished slot
has a possibly empty part before it and another after it. This is
also a direct proof that the quotient in (1) is polynomial.

For a vertex- and arc-transitive core put
$$
 L(t)=\frac{K(t+1)-K(t-1)}n,\quad
 d=|X|-|Y|,\qquad z=\sum_{i\in X,j\in Y}([i\to j]-[j\to i]).
$$
By transitivity $[W_iU^t]=[ (U-1)U^t]/n$ and
$[V_iU^{t-1}]=[(U-1)U^{t-1}]/n$. Thus
$$
                 K_+(t)-K_-(t)=t(dL(t)-zB(t)).                 \tag{2}
$$
The second statistic is the alternating pairing of two contact
vectors. It records the part lost by retaining only their sizes.

**FINITE-EXACT.** For the intact eleven rotations, the coefficients
by increasing power of $t^2$ are

| polynomial | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| $K(t)/t$ |11010|53966|26840|3168|110|1|
| $L(t)$ |17290|91062|47140|5796|210|2|
| $B(t)$ |946|3374|1308|108|2|0|

Here $S^TS=11I-J$ gives
$|z|\le\sqrt{11}\sqrt{|X|(1-|X|/11)|Y|(1-|Y|/11)}<10$
by centering both indicators. The coefficients of $L-9B$ are all
positive. Thus if $d\ne0$ the gain has the sign of $d$ coefficientwise
and magnitude at one at least $161500-9\cdot5738>5738$.
If $d=0$ the gain is $-tzB$, zero exactly at $z=0$. A singleton
at either end of an arc attains the minimum nonzero magnitude 5738.
The Hamilton gains have gcd 38, realized as a gcd by $L(1),B(1)$.
The one-apex [content 209](../05-knowledge/results/entry_resources_20261113/TOURNAMENTS.md#t4a-symmetry-turns-the-full-budget-complex-into-a-simplex-skeleton)
addresses a different family.

**Exterior uniformity.** Use either extension as a module. Every
external vertex sees the whole module in one direction. Contract its
maximal runs to identical nonconsecutive stars. Let $s_r$ count
allowable orders of the exterior with $r$ such stars, and write
$g(t)=K_+(t)-K_-(t)$. The exact gain is
$$
 \sum_{r\ge1}s_r g_r,\qquad
 g_r=\sum_{i=0}^r(-1)^{r-i}\binom ri g(i).
 \tag{3}
$$
Indeed inclusion-exclusion makes the $r$ ordered slots nonempty.
A monomial $t^j$ contributes the number of surjections from a
$j$-set onto $r$ slots, nonnegative. Therefore (2) has no cancellation
in (3), and $s_1\ge1$ by Rédei applied to the contracted tournament.
This proves the 5738 obstruction at **every** exterior size.

At $t=2$ the two coefficients of the central gain are $3125060,85588$
with the minus sign on $z$. Thus for the two [signed constructions](torus-floor-defect-32.md#the-physical-signed-counts)
$6Q-H$ and $6Q+H$ the corresponding pairs are $(18588860,507790)$
and $(18911860,519266)$. Their gcds are 10 and 22. With $X=\{0\}$,
$Y=\{1\}$, $x\to y$ we get $H=751667,Q=23595412$ and the actual
prime $6Q+H=142324139$. The cover evaluations retain different
arithmetic information.

## 4. One core reversal and three twin-prime pairs

**FINITE-EXACT.** Reverse $0\to1$ in the eleven-vertex core. This
represents every single reversal by square-affine transitivity.
Now (1) remains valid but (2) loses its symmetry hypothesis. At
$t=1$ write $l_i=[W_iU+V_i]$, $b_{ij}=[W_iV_j-W_jV_i]$. For each
mask $X$ all answers are subset sums
$$
 H_+-H_-=\sum_{i\in X}l_i-\sum_{j\in Y}
                \left(l_j+\sum_{i\in X}b_{ij}\right).
$$
The 11 linear weights, in coordinate order, are
$$
 182944,135498,156038,148278,153272,153432,155990,150776,150448,148130,156106 .
$$
Use bit $i$ for vertex $i$. The checker evaluates all
$\binom{2048}{2}=2096128$ unordered pairs $X<Y$ as integers. Equal
masks give zero, and interchanging masks negates the gain. The 28
hits of absolute value two all have strong boards on both sides.
Three of the 14 distinct height pairs have both entries prime.

| $X$ | $Y$ | $H_-$ | $H_+$ | $Q_+-Q_-$ |
|---:|---:|---:|---:|---:|
| 59 | 930 | 2969927 | 2969929 | 3796 |
| 238 | 882 | 2834747 | 2834749 | 124 |
| 547 | 1157 | 2985973 | 2985971 | −23236 |

Each row here stands for one choice of masks. The
[complete output](../04-computation/experiments/torus_eleven_wedge.txt)
lists all 28. Direct path counts on the 13 vertices confirm the
two independent evaluations $H,Q$ computed from the contact formula.

## 5. Exactly one pair of heights survives a return with gain two

Write $X'$ for the exterior beating the module and $Y'$ for the
exterior beaten by it. A return means there is some $y'\to x'$
with $y'\in Y',x'\in X'$. In this case $s_2\ge1$ and $s_1\le3s_2$
by the [two-star injection](chan-pak-paley-interior.md#returns-cannot-reduce-the-step).
Briefly, sorted one-star orders $P_{X'}*P_{Y'}$ inject into two-star
orders by cutting before $x'$ and after $y'$ and placing the two
pieces containing them between the stars in the order $y'\to x'$
at their join. The initial and final pieces remain outside. Recover
the cuts by the two vertex types. Every unsorted one-star order has
a second insertion position, counting virtual initial $X'$ and final
$Y'$. Inserting at the first available position has at most two
preimages by deleting a star.

For 26 of the 28 masks the coefficients $g_r$, $r\ge2$, all have
one weak sign and $|g_2|\ge72$. Hence (3) has magnitude at least
$72s_2-2s_1\ge66$. For $(238,882)$ one gets
$$
 g(t)=-42t+50t^3-6t^5,\qquad
 (g_1,g_2,g_3,g_4,g_5)=(2,120,-600,-1440,-720)
$$
and all higher terms vanish. The other exceptional pair $(286,1574)$
negates this polynomial. Thus a return preserves an absolute change
of two exactly when
$$
      s_1+60s_2-300s_3-720s_4-360s_5=\pm1.                    \tag{4}
$$
In particular a two-run exterior cannot do this. The third run
supplies the required negative contribution.

Here are two exact solutions. Number the exterior vertices from zero.
Vertices 0 and 1 beat the module, all other exterior vertices lose to
it. Each integer below encodes the outneighbors of one exterior vertex
among the exterior vertices. Both contracted tournaments are strong.

| exterior outmasks | $(s_1,s_2,s_3)$ | $H_-$ | $H_+$ |
|---|---|---:|---:|
| 22,92,24,113,96,71,5 | 361,294,60 | 56241683639 | 56241683641 |
| 42,248,187,240,225,192,5,65 | 779,637,130 | 121848004519 | 121848004517 |

No fourth run is possible since each interval between two stars uses
a different vertex beating the module. The first identity is
$361+60\cdot294-300\cdot60=1$. The second gives $-1$. The respective
nonempty cover counts of the two modules at one, two, three runs are
$(2834747,61596018,618485178)$ and $(2834749,61596138,618484578)$.
The polynomial and all external gains for the other exceptional mask choice
are negated, as the checker verifies.

**Minimality.** For exterior sizes 2 through 6 the minima of the
absolute left side of (4) with a return are $63,63,9,9,3$. The
checker generates every exterior tournament up to relabeling by
deleting entire explicitly generated permutation orbits. Over each
representative it keeps **all** $2^m$ choices of which vertices lose
to the module. This checks $4,16,64,384,3584$ cases before restricting
to returns. Orders zero and one have no return. On an ordering of
the exterior, a missing arc must be filled by a star. A valid gap
admitting a star is optional. Thus $a$ optional and $b$ mandatory
positions contribute $z^b(1+z)^a$. Invalid gaps without a star option
discard the ordering. This also independently counts both examples.

Consequently seven is minimal for any of these 28 isolated unit
switches to keep an absolute unit switch under a genuine return.
The restriction to switches **already** of gain two before substitution
matters.
### A Hamiltonian endpoint bit determines the first parity split

The concurrently added [opposite-sign graft calculation](../05-knowledge/results/moore57_overlap_20261227/FRUIT.md#the-signed-graft-and-the-missing-ternary-test)
has a consequence for the endpoint problem. Take **any** odd-order
tournament $T$ of order $n\ge3$ and $i\to j$. Start $6Q+H$ under
the shortcut map with odd rule $(3x+1)/2$ and $6Q-H$ under the one
with odd rule $(3x-1)/2$, both halving even inputs. Let $\ell(T)$
count consecutive equal input parities from the start. Then
$$
 \boxed{E_{ji}-E_{ij}\text{ is odd}
 \iff\text{ exactly one of }\ell(T),\ell(T^{ij})\text{ is }4.}
$$
Negating the lower input puts both under the same map and preserves
parity. Their difference starts at $12Q$. While the bits agree, it
is multiplied by $1/2$ or $3/2$, so $\ell(T)=v_2(12Q)$. From the
cycle expansion $Q=K(2)\equiv4C_n\bmod8$ as only the single spanning
odd cycle terms can contribute. Hence $\ell(T)\ge4$, with equality
exactly when $C_n$ is odd. The change in $C_n$ is the signed endpoint
difference up to sign by Section 2. This proves the assertion.

For the level-11 core, $5505$ cycles become $5032$ on reversing one
arc. The two $Q$ values are $1776500$ and $1690912$. Thus this one
edit changes the common prefix from **four to seven** bits. For the
returning example of Section 5 the two lengths are five and four.
These statements concern the shortcut convention. The
[four rays](torus-fruit-collatz.md#2-the-two-omitted-copies-on-the-imaginary-axis)
record the intermediate even value as well.

## 6. Both prescribed lanes on the finite examples

The target reduction [THM-4094, two prime lanes](../01-canon/theorems/THM-4094-hamiltonian-matching-deficit-and-two-prime-lane-completeness.md)
requires prime and sevenfold-prime heights. For **every prime endpoint**
of the 28 switches, the prime $142324139$ of Section 3 and both
floor-selected primes $23,1367$, the checker also gives an actual
strong tournament of height $7p$. These are separate constructions
for the sevenfold partner. No common flip on the two lanes is assumed.

Use the [one-edge join](chan-pak-prime-port-matching.md#a-port-and-a-scale).
For each rooted tournament let $(h,u)$ record its path count and
the number of two-slot covers in which the first may be empty and
the second starts at the root. For a second port $(b,v)$, append a
sink to the first, take the converse of the second, point all cross
arcs forward and reverse the one between roots. The sink prevents
loss of a path at the cut and doubles the choices for the split on
the left. The count is $hb+2uv$, also the wedge of $(h,2u),(-v,b)$.
The first and second inputs are strong with more than one vertex,
so the return between roots makes the join strong.

The [source](../04-computation/experiments/torus_eleven_wedge.py)
supplies left outmasks and roots or a binary address for each left
port. The right one is the converse of an apex on a chain, rooted
at the apex. For odd $v>1$ take the complement of the low-bit-first
representation of $v-1$ as the apex's win word $w$ in forward chain
order. The word starts with 1 and ends with 0, giving strong
connectivity. Before taking the converse, the slot ending at the
apex can be empty of chain vertices, or have last site $j$ with
$w_j=0$ and any subset of earlier sites. This proves
$v=1+\sum_{w_j=0}2^j$. The height is
$$
 b=1+\sum_{i<j,\ w_i=1,\ w_j=0}\big(2^{j-i-1}+[j=i+1]\big).
$$
Indeed an unsorted split around the apex has first following site
$i$ below the last preceding site $j$, and the intermediate sites
are free. Sorted splits count the $0\to1$ transitions plus the
two boundary placements, giving one plus the $1\to0$ transitions.
For instance the prime from the signed construction has
$$
 7\cdot142324139=463\cdot249377+2\cdot1221\cdot360691 .
$$
A separate eight-vertex board realizes $161$. No extrapolation from
these exact zeros to all prescribed primes is made.

## Verification and related questions

Run `python3 -B 04-computation/experiments/torus_eleven_wedge.py`
from the root. The [output](../04-computation/experiments/torus_eleven_wedge.txt)
uses recursive path extension for first collisions and independent
subset tables for full paths and the two-slot counts. Polynomial
interpolation uses the exact degree and parity from Section 2. After
the leading monic terms cancel at order 13 the degree is at most 11,
so six positive samples determine the odd gain. Primality is checked
by trial division. The two operator norm factorizations in the
[floor-defect classification](torus-floor-defect-32.md) are verified
on an integral basis of the sum-zero space.

The [fruit and signed tables](torus-fruit-collatz.md) retain the sign
of an antipodal branch. The [square interval calculation](torus-square-interval-wedge.md)
uses alternating products for a different purpose, detecting distinct
large prime factors. In both cases a rank or orbit count omits a
required coordinate. Here the decisive information was the **actual**
vector of nonempty path-cover differences. The integer equations for
uniform coverage would have to impose a prescribed starting height
as well as (4). The two heights are constrained by the same star
vector, and the present calculation does not control that joint image.
