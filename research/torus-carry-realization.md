# When the polynomial carry has a tournament behind it

**PROVED with FINITE-EXACT inputs.** Write $Z_T(z)=\sum c_i z^i$,
where $c_i$ counts packings of $i$ vertex-disjoint directed odd
cycles, up to cyclic rotation of each cycle. Count distinct cycles
on the same vertex set separately. The
[odd-cycle expansion](torus-eleven-wedge.md#2-an-actual-flip-polynomial-for-every-arc-transitive-tournament)
gives $H(T)=Z_T(2)$ for directed Hamilton paths. Consider
$$
 \mathcal R Z=1+(\lfloor c_1/2\rfloor+c_2)z+c_3z^2+\cdots .
$$
Its evaluation at 2 is the unique odd number among $(H+1)/2,(H-1)/2$.
Indeed coloring each cycle in a packing red or blue gives $H$ objects.
Global color exchange fixes the empty packing alone. Take its quotient
and discard that fixed object precisely when $c_1$ is odd. The carry
pairs up the one-cycle orbits into two-color choices, leaving one
constant term. The higher terms lose one color bit. This interpretation
leaves open whether a new tournament has the resulting polynomial.

## A terminating test for any single candidate

The supplied manuscript by Xuda Ye and Zhihan Zhang, *Factoring
Integer Polynomials by Random Projections* (2612.07225v1, §§1.2
and 2.4, Candidate and Certify), uses projections of logarithmic
derivatives to find possible groups of factors and verifies the
recombined products. Its factorization problem has no tournament
hypothesis. Here is a deterministic adaptation of that distinction.

Given $F(0)=1$ with nonnegative integer coefficients and $H=F(2)$,
discard all singleton components from any proposed realization.
Every remaining vertex lies in a cyclic triangle. Indeed its
out-neighbors must send an edge to its in-neighbors by strong
connectivity. Thus at most $3[z]F$ vertices remain. List strong
tournaments on orders 3 through that bound, retaining only profiles
$Z$ with $Z(2)\mid H$ and $Z$ dividing $F$ in $\mathbb Z[z]$.
The case $F=1$ needs only a singleton. Otherwise $F$ is physical
**if and only if** one can select a multiset of retained profiles
such that
$$
                  F'/F=\sum_Z m_Z Z'/Z .
$$
Indeed the logarithmic derivative of the ratio then vanishes, and
evaluation at zero fixes the constant. Products are realized by
ordinal sums. Conversely every cycle lies in one strong component.
There are at most $\lfloor\log_3 H\rfloor$ factors since each has
at least three paths. One can test the identity by clearing the
common denominator $F$, or verify the product directly. Rational
irreducibility can force a single component. A rational factorization
alone cannot certify that its factors are physical or that the
tournament must split accordingly. The independent
[Moore carry analysis](../05-knowledge/results/moore57_energy_20261227/CARRY.md)
uses the same vertex cutoff and gives a stronger classification
of monic quadratics and the small-excess cases below.
The cutoff proves termination
for each candidate, with no efficiency guarantee or assertion that
a search for a positive target must succeed.

For degree at most six there is a small exact projection test.
Use the [six Monster and Baby Monster labels](../05-knowledge/results/monster_baby_zsigmondy_leech_13_seam_20261209.md)
$S=\{4,2,5,3,7,13\}=\{1+d:d\mid12\}$. For products of the
prescribed degree the six values at $S$, together with the fixed
constant term, certify polynomial equality by interpolation.
At degree seven the positive and negative parts of
$z\prod_{s\in S}(z-s)$, each added to $1+z+\cdots+z^7$,
give different positive coefficient lists with the same readings.
This is a formal counterexample only. The six inputs have a second
interpretation as numbers of available cycle colors. Their order
is irrelevant here. At the shifted indices $1,2,3,4,6,12$ the
binary cyclotomic values are $1,3,7,5,3,13$, respectively. The
repeated 3 and the new 13 explain the difference between the
[period-six exception](torus-shift-tree.md#what-the-binary-tape-and-signed-orbit-retain)
and period twelve. These are tests on integers and polynomials,
without an assumed action of either sporadic group.

## An obstruction at the other end of the coefficient list

**Sharp gap.** Suppose $Z_T$ has degree $k\ge2$ and $c_k=1$.
Either $Z_T=(1+z)^k$ or $c_{k-1}\ge k+4$.

The unique maximum packing consists of triangles. Any longer
cycle would contain a triangle on a proper subset of its vertices,
giving a different packing. Indeed a shortest cycle in any
subtournament is a triangle by inspecting a chord. The unused vertices
are transitive. Every unused vertex has uniform comparison with each
packed triangle, since mixed comparison gives a replacement triangle.

Two packed triangles with mixed cross edges support at least four
additional odd cycles on their six vertices. To check this small local
lemma orient both cyclically and run through the $2^9-2=510$ mixed
cross matrices. The minimum total cycle count is six and 18 of the
matrices give $(c_1,c_2)=(6,1)$. Each additional cycle, together with
the other $k-2$ packed triangles, gives a different $(k-1)$-packing
beyond the $k$ omissions.

Otherwise every pair of blocks has uniform comparison. Contract the
triangles, leaving unused vertices as singletons. A quotient triangle
on three triangle blocks yields three disjoint replacement triangles
by matching the three labels. A quotient triangle on two triangle
blocks and a singleton gives nine additional $(k-1)$-packings. With
one triangle block it gives a replacement using two unused vertices.
With no triangle blocks it contradicts maximality. This leaves only
a transitive quotient, giving exactly $(1+z)^k$. The local example
$(1,6,1)$ joined in order to $k-2$ triangles attains $k+4$.

It follows that **$\mathcal R((1+z)^d)$ is impossible at every
tournament order for every $d\ge3$**. For $d=3$ the coefficients
are $(1,4,1)$. For $d\ge4$ the degree is $k=d-1$ and the penultimate
coefficient is $d=k+1$. Both violate the gap. For $d=2$ the carry
$1+2z$ is physical, as the next construction shows. Thus literal
multiplication of the input height by 3 through ordinal sums of
triangles does not give unrestricted polynomial descent.

## An unbounded positive family

Let $A(x)$ be a transitive chain with an apex beating exactly the ones
in the ordinary binary expansion of $x$ read most significant first.
Every cycle uses the apex. Write
$$
 P(x)=\sum_{i<j}x_i x_j(2^{j-i-1}+[j=i+1]),\qquad
 C(x)=(x-[x\text{ odd}]-P(x))/2 .
$$
Then $Z_{A(x)}=1+C(x)z$. To see this, an odd cycle chooses an
inversion with a win at $j$ and loss at $i<j$ and an even subset of
intermediate positions. Twice this number gives the displayed weight.
Summing first over all $i<j$ gives $2^j$ for $j\ge1$, then subtract
the contributions of the other wins.

Take $X=11\cdot2^n,\ n\ge1$. Point all edges from $A(6)$ to the
converse of $A(X)$ and reverse only the edge joining the apices.
On the two sides the cycle counts are 2 and $X/2-4$, since
$P(6)=2$ and $P(X)=8$. Every crossing cycle uses both apices,
so it contributes only to $c_1$. A path beginning at the apex of
$A(x)$ has $x+1$ choices by its first selected site, including the
trivial path. Its signed sum by edge parity is $1-[x\text{ odd}]$,
because the optional suffix cancels except at the final site.
Consequently the crossing cycles of odd length number
$(7(X+1)-1)/2$. Their two joining edges have even combined length.
This proves
$$
 Z=1+(4X+1)z+(X-8)z^2,\qquad
 \boxed{\mathcal R Z=1+(3X-8)z=Z_{A(6X)}} ,
$$
since $P(6X)=P(66)=16$. These are genuine two-cycle to one-cycle
carries. The counts are $12X-29$ and $6X-15$, respectively.

## The level-11 test

For the [Paley tournament in the level-11 walk calculation](torus-eleven-wedge.md)
the subset replay gives
$$
 Z=1+21169z+10879z^2+1155z^3,\qquad
 \mathcal R Z=1+21463z+1155z^2.
$$
The first evaluation at 2 recovers 95095. The second is 47547,
itself realized by four triangles in ordinal sum with the board of
outmasks $(158,44,216,112,226,69,131,42)$, whose coefficients are
$(1,185,54)$ and height 587. The walk eigenvalues do not retain
the disjoint-cycle information checked here.

**No realization of this carried polynomial becomes transitive on
deletion of at most two vertices.** Indeed its quadratic discriminant
is nonsquare so it cannot split into two nonconstant integral
polynomials. The polynomial multiplies across strong components,
since cycles cannot cross them. We can thus restrict to the unique
nontrivial strong component of a putative realization.

Remove two vertices $a\to b$ leaving a chain of width $n$.
For $n\ge20$ its first site is beaten by an apex and its last site
beats an apex, by strong connectivity. If these apices can be taken
the same, there are at least $2^{n-3}$ odd cycles through them
by choosing the parity of the intervening subset. Otherwise call
the two apices $x,y$ respectively. A shortest path from $y$ to $x$
uses neither end site. The first site is beaten only by $x$, and
the last beats only $y$. Its internal sites increase, so at most two
are needed by shortcutting. Complete the path by going from $x$
through the two ends in order back to $y$, selecting arbitrary
remaining intermediate sites of the required parity. This gives at
least $2^{n-5}>21463$ odd cycles.

For $1\le n\le19$ append the chain one site at a time with four
possible contact masks. Skip a first site beating both apices and
a last site losing to both. Prune only when either coefficient
already exceeds its target, since induced subtournaments retain
all their cycles and packings. No survivor has both required counts.

The [enumerator](../04-computation/experiments/torus_carry_realization.cpp)
tracks increasing subsequences from each apex to itself for the
single-apex cycles. For $c_2$ use disjoint pairs of those subsequences,
both nonempty even. For the mixed part of $c_1$ use two disjoint
subsequences from $a$ to $b$ and from $b$ to $a$, with odd combined
length. Only the former may be empty via the direct edge. Each
subsequence is empty, open or closed, with parity for the latter two.
Each new site can be skipped or assigned to exactly one subsequence.
It can start or close only on an appropriate contact, including both
actions at once. Each state counts at most $3^{19}$ assignments.
The [checker](../04-computation/experiments/torus_carry_realization.py)
compares both coefficients to independent cycle subset counts on all
1024 words at width five. It checks every mixed six-site mask and
the positive family at $n=1,2,3$.

**OPEN.** A realization of the Paley carry with a larger minimum
deletion set remains undecided. Neither scalar halving nor the
quadratic degree settles the required number of feedback vertices.

**Replay.** Run python3 -B 04-computation/experiments/torus_carry_realization.py
from the repository root with a C++17 compiler. The
[output](../04-computation/experiments/torus_carry_realization.txt)
reports the surviving words by width.
