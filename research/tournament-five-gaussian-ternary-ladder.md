# Why the three 52s meet, and what survives up the Chan–Pak ladder

**PROVED with finite-exact inputs.** The affine count, Walsh degree
sum and Gaussian norm can be related by maps in both directions.
One construction uses cycle flows. A second uses measurements made
along twelve paths. The second works on an infinite family of graphs
with lists of sizes \(7\cdot3^j,5\cdot3^j\). The norm equals 52 only
at the first rung. The space of missing Taylor coefficients has
dimension 52 at every rung.

## How five names determine the chart

A tournament gives one sign per unordered pair, with sign reversed
when the names are exchanged. There are no ties. An affine marking
identifies the five names with \(\mathbf F_5\) up to affine changes.
The six markings form the vertices of an exceptional \(K_6\).
Its edges are the fifteen quadrangles of \(K_5\), shared between
markings. These give the following chain.

1. The [phase-square bijection](tournament-five-gaussian-phase-squares.md)
   encodes an affinely marked type by two even five-bit words modulo
   simultaneous shift. Each nonzero word has a unique reflection
   center and three possible shapes. Pairs admitting a common center
   give \(4^2\) self-converse types. Distinct centers give
   \(3^2\cdot4=6^2\) moving types. These squares tile the quotient
   by \(6+4\mathrm i\). A square root of converse acts as transposition
   on one square and quarter-turn on the other.
2. The lengths \(p=6,q=4\) thus obtained force the primitive
   [Gaussian chart](tournament-five-petersen-double-cover.md)
   \(a=p+q+1=11,\ b=p-q=2\), and \(G(125,57)\). Even the area
   and the condition \(p>q>0\) determine the two integer lengths,
   since \(52=p^2+q^2\) has only this solution. The two vectors
   \((6,-4),(4,6)\) of diameter paths have determinant 52.
3. In each marking let \(X,Y\) be the oriented step-one and
   step-two pentagons and let \(A,B\) be their signed readings on
   the given board. The six flows
   \[
                       (6A-4B)X+(4A+6B)Y
   \]
   give a basis of the cycle space for **every** board.
   [The two-basis theorem](tournament-five-gaussian-cycle-basis.md)
   identifies functions on affine types with equivariant assignments
   of cycle flows. It then produces a second basis by taking the
   \(r\) coefficients of the projected gradient of every invariant
   Walsh basis polynomial of degree \(r\), evaluated along the
   outdegree-weighted line. Hence the degree sum equals the affine
   dimension. The projection uses the fifteen quadrangles.
4. The [diameter-path determinant](tournament-five-gaussian-diameter-pairing.md)
   has this degree sum as its order of vanishing. Below we give the
   second isomorphism. It assigns a vector of twelve power series
   to each marked type, and these vectors account for exactly the
   missing coefficients.

There are two counts of the affine dimension here,
\[
        4^2+6^2=52=7\cdot6+5\cdot2 .
\]
On the right, each of seven rigid classes has six marking orbits and
each of five symmetric classes has two. This partition crosses the
first. For example the regular class is symmetric and has two
self-converse lifts. The list sizes also follow from the squares,
since a run of length \(p\) permits \(p+1\) splits, including the
ends. No assignment of rigid classes to the long list is needed.

## A fourth 52 from Hamiltonian paths, with the same 42 and 10

**PROVED.** For each ordinary class take one tournament \(T\).
Let \(o(T)\) count directed Hamiltonian paths whose end does
not beat the start. Let \(c(T)\) count directed Hamiltonian cycles
up to rotation. As in the [rotation quotient](tournament-five-chan-pak-odd-cycles.md),
\(Q=o+c\) counts paths identifying cuts of a closed path. Count all
these objects on the chosen representative, **without** dividing by
its automorphisms. Then
\[
          \sum_T o(T)=42,\qquad\sum_T c(T)=10,\qquad
          \sum_T Q(T)=52 .
\]
The first two numbers separately equal the dimensions above the
rigid and symmetric classes, respectively.

**Proof.** Write \(u_T=|\operatorname{Aut}(T)|\). First weight by
\(1/u_T\). On five labeled names there are \(5!\) linear orders.
To obtain an open path in one order, prescribe four consecutive
arrows and the comparison from the first vertex to the last.
The remaining five arcs are free. For a cycle use \(5!/5\) cyclic
orders and prescribe the five cyclic arcs. Dividing by \(5!\)
therefore gives
\[
             \sum_T o(T)/u_T=32,\qquad
             \sum_T c(T)/u_T=32/5 .
\]
Only the five symmetric types require correction. In the three
linear placements of a cyclic triple each of its three cuts
gives an open path, with no Hamiltonian cycle. In the strong
three-cycle expansion the two singletons must be consecutive on
any Hamiltonian cycle. Cutting the inner triple in any of three
places gives the cycles, and all paths close. To see the last
claim, the strong expansion has four triangles (the inner one
and three through the singletons) and three pentagons, so
\(H=1+2(4+3)=15=5c\) by the [packing identity](tournament-five-chan-pak-packing-defect.md).
These four types have automorphism order three. The regular type
has order five and \((o,c)=(5,2)\). Removing the weights yields
\[
    (32,32/5)+\tfrac23(9,3)+\tfrac45(5,2)=(42,10).
\]
Thus the same exceptional stabilizers which reduce six markings
to two also supply the corrections to the two Hamiltonian counts.
This is an aggregate identity. For example the transitive class has
only one open path and has six affine lifts.

There is a further distinction between this sum and counting
unlabeled *pointed* tournaments. Automorphisms act freely on open
paths. On cycles the order-three groups act freely since rotations
have order five, and the regular group fixes both cycles. Thus
quotienting again would give \(32+8=40\), losing twelve.

### Recovering the two lists from endpoint data

**FINITE-EXACT.** Let \(L\) count ordered pairs of open paths with
the same start and \(E\) those with the same end, allowing equality
of the paths. The triple \((Q,L,E)\) distinguishes all twelve
ordinary types. Converse exchanges \(L,E\). The masks follow the
[open-path census](tournament-five-chan-pak-odd-cycles.md).

| Mask | \(u_T\) | \(o\) | \(c\) | \(Q\) | \(L\) | \(E\) |
|---:|---:|---:|---:|---:|---:|---:|
|0|1|1|0|1|1|1|
|41|1|3|2|5|5|5|
|9|1|5|0|5|7|25|
|10|1|4|1|5|8|8|
|8|1|4|1|5|10|10|
|4|1|5|0|5|25|7|
|12|1|6|1|7|14|14|
|40|3|0|3|3|0|0|
|11|3|3|0|3|3|9|
|2|3|3|0|3|9|3|
|5|3|3|0|3|9|9|
|76|5|5|2|7|5|5|

The five classes with \(Q=5\) are exactly the interior of the
rigid list in this order. The two ends have \(Q=1,7\).
The symmetric list consists of four \(Q=3\) types and the regular
\(Q=7\) type. Equivalently, the symmetric types are exactly
those with \(Q=3\) or \((Q,L)=(7,5)\). Consequently one can assign
the ordinary types to the two lists by lexicographic order of
\((Q,L,E)\) within each part, without an ordering of the vertex
names. This ordering is a convention. It neither intertwines
travel reversal with converse nor satisfies the separate
[local flip rules](tournament-five-petersen-split-edits.md).
For example travel reversal fixes two slots while converse fixes
eight classes. The sum of \(L\) is 96, also the size of the
coefficient matrix below. No map from individual open-path pairs
to matrix entries is asserted.

## The ternary lists and an exact pairing

Let \(m=3^j\), \(j\ge0\). Require **both** split counts to triple on
passing to the next rung. This uniquely forces
\[
 p=7m-1,\quad q=5m-1,\quad a=12m-1,\quad b=2m,\quad
 n=a^2+b^2=148m^2-24m+1,\quad k=-a/b\pmod n .
\]
The parameters are coprime and of opposite parity, and \(a-b\ge3\).
The Gaussian path theorem gives diameter \(12m\). Its directed
diameter orbits are \(W(p,-q,s)\) and \(W(q,p,s)\), with
\(0\le s\le p,q\) respectively. Here \(W(x,y,s)\) takes \(s\) outer
steps, a spoke, \(y\) signed inner steps, a spoke and \(x-s\)
outer steps. The map on split indices is
\[
                        s\longmapsto 3s+d,\qquad d=0,1,2 .
\]
It is a bijection from parent indices with a digit onto child
indices on each list. This is an operation on orbit labels. It does
not require a covering map between successive graphs.

Travel reversal acts by \(s\mapsto x-s\), so it reverses the base
index and complements each digit \(d\mapsto2-d\). Each list has one
fixed point. On the long list the number of two-point orbits and
the number of all orbits are therefore the Chan–Pak addresses
\[
        A_j=(7m-1)/2,\qquad B_j=(7m+1)/2 .
\]
The digits give \(A_{j+1}=3A_j+1,\ B_{j+1}=3B_j-1\).
The short list embeds as the middle \(5m\) entries of the long list
by \(s\mapsto m+s\). This respects both recursion and reversal.

| \(j\) | Long | Short | \((A_j,B_j)\) | Five-name reading |
|---:|---:|---:|:---:|:---|
|0|7|5|(3,4)|base|
|1|21|15|(10,11)|cover|
|2|63|45|(31,32)|cover|
|3|189|135|(94,95)|base|
|4|567|405|(283,284)|base|

Here is an explicit comparison with the
[regular tournament construction](tournament-five-chan-pak-odd-cycles.md).
At a marked vertex of the exceptional \(K_6\), choose one outgoing
edge. Its omitted name gives zero. Center the long base indices as
\(-3,\ldots,3\). Assign \(-2,\ldots,2\) to the five open paths
by their starting names, and assign the two extremes to the two
closed rotation classes in step order. A choice of affine coordinate
orders these representatives. Multiplication by two on the names
gives orbit sizes \(1,4,2\), the last interchanging the pentagons.
Opposition within each orbit is exactly negation of the centered
index. Encode each subsequent digit by a cyclic triangle's starting
name, with digit one the marked name.

Thus the geodesic pairing corresponds to opposition on the base
times reflection on **each** triangle. The short list becomes the
open part. This product convention commutes with deleting the last
digit. Taking the opposite point in each orbit of the simultaneous
quarter-turn on the whole product gives the same totals, but on
four-point orbits its square leaves the triangle digits unchanged.
The two operations differ already at depth one.

These counts use a partial rotation quotient. The ordinary number
of Hamiltonian paths in the ordered sum is \(15m\). For the ordinary
count \(7m\), [THM-1370 on 7 and 21](../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md)
and the [63 witness](littlewood-seven-ternary-ladder-square-sum-and-chanpak.md)
give attainability exactly for \(j\ge2\). Requiring an induced regular
five moves the threshold to \(j=3\), by the regular tournament
proof. At that first allowed rung the [packing theorem](tournament-five-chan-pak-packing-defect.md)
gives just three possible ternary counts, all strictly above \(A_4\).
This two-list construction also differs from the
[one-list alignment](sandwich-chanpak-seam-and-phase.md) fixing
\(b=2\) and setting a run length equal to \(A_j\).

## When the graph itself carries the names

Modulo five the norm is \(3m^2+m+1\). Thus five divides it exactly
for \(m\equiv1,2\pmod5\), or \(j\equiv0,3\pmod4\). The corresponding
inner steps reduce to \(2,-2\). Otherwise take the fivefold cover
\(G(5n,k')\), with \(k'\equiv k\pmod n,\ k'\equiv2\pmod5\).
The Chinese remainder theorem gives this choice and \((k')^2=-1\)
modulo \(5n\). Lift each directed base path from a chosen starting
point. The projection is locally bijective, so the lifted path is
still shortest between its endpoints. Its length need not be the
diameter of the cover. Different starts above a base vertex translate
the five names. The base translations, negation and quarter-turn
lift to maps inducing affine changes of names. Hence the affine
averages below do not depend on those choices.

The two actual sums over five starts now have coefficients
\((p,-q),(q,p)\) in the oriented step basis, by counting traversals.
When the inner step is \(-2\), using the standard \(+2\) pentagon
instead changes the sign of \(q\) in the flow formula. Both slopes
work. Indeed \(2/3\le q/p<5/7\) misses every absolute exceptional
slope of the two-basis theorem. The determinant of the two sums is
\(74m^2-24m+2\), strictly increasing for \(m\ge1\). Its agreement
with 52 is specific to the initial chart.

## A basis for the missing coefficients at every depth

Take the twelve middle descendants of the original splits. For
base split \(i\) use \(s=mi+(m-1)/2\), appending digit one at
each step. These are the unique choices fixed by reversal of
the suffix alone. For a tournament \(T\) read on such a directed
path \(P\), let \(h_e\) be the number of preceding spokes and
\(l_e\) the number of all preceding steps, including spokes.
Sum only over horizontal steps which agree with the arrow:
\[
     B(P,T)=\sum_e h_e,\qquad
     C_D(P,T)=\sum_e(1+(l_e\bmod D)).
\]
Write \(O\) for an ordinary tournament orbit and \(U\) for an affine
orbit. Each labeled board in an orbit is counted once. Define
\[
  M_{P,O}(t)=\sum_{T\in O}(1+t)^{B(P,T)},\qquad
  N_{P,U}(t)=\sum_{T\in U}2^{C_D(P,T)}(1+t)^{B(P,T)}.
\]
Multiplying the first column family by the respective stabilizer
sizes recovers the previous sum over all permutations at \(z=1+t\).
The second uses a periodic weight to remember where the arrows
were seen. Both matrices have the same twelve rows.

**Theorem.** Set \(R=\mathbb Q[[t]]\). For every \(j\ge0\),
\[
 \begin{aligned}
   R^{12}/M R^{12}&\simeq\bigoplus_{r\in\mathcal D}R/(t^r),
       &\mathcal D&=(0,2,3,4,4,4,4,5,6,6,6,8),\\
   \mathbb Q^{52}&\longrightarrow R^{12}/M R^{12},
       &u&\longmapsto [N u]
 \end{aligned}
\]
where the second line is a vector-space isomorphism for \(D=4\).
In particular \(\operatorname{ord}_{t=0}\det M=52\). The period
four is the least period working uniformly for this measurement
on these twelve paths. On the rungs where five divides \(n\)
already, the least uniform period is **two**.

**Proof.** For each of the twelve surviving Walsh supports \(F\)
use the signed orbit sum \(f_F(T)=\sum_{\pi\in S_5}\chi_F(\pi T)\),
where \(\chi_F\) is the product of the comparison signs on \(F\).
The invariant functions \(f_F\) are a basis. Change the ordinary
columns to
\[
       L_{P,F}(t)=\sum_{T}f_F(T)(1+t)^{B(P,T)} .
\]
For \(r=|F|\), all powers below \(r\) vanish. Indeed \(B\) is
affine linear in the ten signs, and the coefficient at power \(u\)
is a polynomial of degree at most \(u\) in the signs, orthogonal
to higher Walsh degrees. With \(w_{P,ij}\) the signed sum of the
\(h_e\) on the pair \(ij\), the leading coefficient is
\[
     K_{P,F}=2^{10-r}
            \sum_{\pi\in S_5}\prod_{ij\in F} w_{P,\pi(i)\pi(j)} .
\]
The \(r\) factors must use distinct edges, canceling the factorial
in the binomial coefficient. The sum over boards contributes \(2^{10}\).

The certificate below proves \(K\) invertible. Dividing each
column of \(L\) by \(t^r\) therefore gives a matrix invertible
over \(R\), proving the first claim. It also gives a concrete
coordinate rule. Multiply by the inverse of this divided matrix
and retain the coefficients below degree \(r\) in coordinate \(F\).
This returns exactly \(r\) scalars for that coordinate. In these
coordinates one may use the same support order and coefficient
indices as in the flow basis. The two maps need not give identical
coordinate values.

Since every \(r\le8\), it suffices to work modulo \(t^8\).
The ordinary image there has dimension
\(\sum_F(8-|F|)=44\) with basis \(t^u L_F\) for \(0\le u<8-|F|\).
Adjoin the 52 columns of \(N\) without shifts. Call the resulting
square coefficient matrix \(J_D\), of size \(12\cdot8=96\).
Its invertibility is equivalent to the second claim.

**FINITE-EXACT certificate for infinitely many rungs.** Reduce
modulo 73. In each horizontal run, the oriented pair and position
phase recur every 20 steps for \(D=4\) or 2. When \(m\) increases by
\[
                  26280=2\cdot20\cdot73\cdot9 ,
\]
the start and length of each run change by multiples of
\(20\cdot73\cdot9\) in path time, since each is affine in \(m\)
with at worst a factor two in its denominator. Its initial name
modulo five and step are unchanged. Thus each multiplicity changes
by a multiple of \(73\cdot9\). The binomials \(\binom B u\) through
degree eight depend only on \(B\bmod73\) after reduction, and
\(2^9=1\bmod73\). Both matrices therefore depend only on
\(m\bmod26280\). As \(3^{14}\equiv3^2\pmod{26280}\), rows 2
through 13 then repeat forever.

| \(j\) | \(m\bmod26280\) | \(\det K\) | \(\det J_4\) | \(\det J_2\) on base |
|---:|---:|---:|---:|---:|
|0|1|12|15|20|
|1|3|11|14| |
|2|9|23|72| |
|3|27|21|27|43|
|4|81|72|15|41|
|5|243|19|45| |
|6|729|20|39| |
|7|2187|31|44|41|
|8|6561|2|15|69|
|9|19683|62|25| |
|10|6489|49|26| |
|11|19467|66|20|52|
|12|5841|12|41|36|
|13|17523|11|48| |

These nonzero residues prove invertibility over the rationals.
The checker orders paths by list then split and coefficients by
path then increasing degree. Supports are least representatives
in degree then lexicographic order. Shifts increase within each
support. Affine orbits are ordered by least sign word with minus
first, on edges \(01,02,\ldots,34\).

**Why every smaller period fails somewhere.** At \(t=0\) the
ordinary columns are constant down the rows. Two equal rows of
\(N(0)\) would prevent surjectivity even after reduction modulo \(t\).
The following collisions preserve the entire multiset of oriented
pairs with position phase, before averaging.

* At period one and \(m=1\), moving the long split from 0 to 5
  transfers one complete outer lap between the ends. The inner
  starting name stays fixed.
* At period two and \(m=3\), the short list has 20 inner steps.
  These see every directed inner edge at each phase equally often.
  They have zero net displacement modulo five and with the spokes
  occupy 22 steps. The outer steps therefore have the same names
  and phases as in an uninterrupted run for every split.
* At period three and \(m=3\), the middle descendants of long slots
  0 and 5 differ by 15. Transferring 15 outer steps between ends
  transfers every directed outer edge at each phase exactly once.
  The inner start and phase are unchanged.

This obstruction applies to any constant-term statistic depending
only on that multiset. It says nothing about an arbitrary function
of the full ordered trace. The period-four result uses the specified
weight and cover. It does not assert uniqueness of that choice.

## Replay

The [checker](../04-computation/experiments/tournament_five_gaussian_ternary_ladder.py)
imports the [original diameter checker](../04-computation/experiments/tournament_five_gaussian_diameter_pairing.py).
It enumerates all 1,024 boards and checks both formulas for the
leading matrix. It compares compressed steps with direct traversal
through \(m=81\), and tests the three obstructions separately.

    python3 -B 04-computation/experiments/tournament_five_gaussian_ternary_ladder.py
    python3 -OB 04-computation/experiments/tournament_five_gaussian_ternary_ladder.py
