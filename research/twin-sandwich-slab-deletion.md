# From 2, 4, 8 to the five slots by singleton deletion

**PROVED.** The three dyadic sandwiches determine five odd endpoints.
The five tournament types have exactly these endpoints as intrinsic
score labels. Keeping their singleton deletions generates all four
intervening centers, including the missing 6. The same incidence is
visible in the body-diagonal layers of the three cubic lattices.

The starting points are the [dyadic face of the arithmetic tetrahedron](../05-knowledge/results/twin_sandwich_2468_tetrahedral_gate_20261209.md),
[slab registry and slot family](fermat-octahedral-slab-layer-duality-and-tournament-towers.md)
and [centered scores](platonic-slab-zonotope-score-discriminant-clock.md).
The hostile example for a naive identification is the actual pair
\((3,5)\). Its center 4 is exceptional, as in
[MISTAKE-268](../01-canon/MISTAKES.md#mistake-268-2026-07-26-hyp-1994-twin-center-necklace-typing----the-exceptional-center-4-was-put-in-a-carrier-asserted-to-lie-in-6z).
The useful extra datum is which endpoints two sandwiches share.

## The overlap forces the scale

Write \(E(m)=\{m-1,m+1\}\). Among **all** increasing triples of
positive even integers in geometric progression, a shared endpoint
forces \((2,4,8)\). Indeed write the triple as
\(d(p^2,pq,q^2)\) with \(p<q\) coprime, by reducing the ratio.
Here \(d\) is even. An overlap requires an adjacent gap two, either
\(dp(q-p)\) or \(dq(q-p)\). The latter is too large. The former
forces \(d=2,p=1,q=2\).

The supports are \(1,3\), \(3,5\), \(7,9\). Thus the unit, the
exceptional prime pair and the first odd square give precisely
\(1,3,5,7,9\) after identifying the double occurrence of 3.
Of all powers of two \(2^k,\ k\ge1\), only 4 gives two primes.
One flank is divisible by 3, and it must equal 3 to be prime.
The other possibility, center 2, has a unit. See the
[projective odometer](../05-knowledge/results/twin_sandwich_27_projective_odometer_20261206/README.md)
for the full depth \(1+\nu_3(k)\).

There are **two involutions**. Reversing the geometric progression
is \(m\mapsto16/m\), which fixes 4. Reflecting the endpoint path
is \(L\mapsto10-L\), which fixes 5. On edges the latter sends
\(2\leftrightarrow8,\ 4\leftrightarrow6\). Thus the unique minimal
reflection closure adds the genuine pair \((5,7)\).
The sign quotient \(\{1,3\}\mapsto2,\ 5\mapsto4,\ \{7,9\}\mapsto8\)
intertwines the involutions but does not preserve endpoint incidence.

## The same linear map makes the three spacings and the deletion path

Let \({\bf1}=(1,1,1)\), \(s(x)=\sum x_i\), \(\pi\) denote projection
perpendicular to \({\bf1}\), and \(T=J-I\) for the all-ones matrix \(J\).
This is the linear part of the slab change of coordinates up to a
permutation. It acts by \(-1\) on the triangular plane and by 2 on
the normal. Since \(T^{-1}=J/2-I\) and \(\det T=2\),
\[
     L_{-1}=\mathbb Z^3+\tfrac12\mathbb Z{\bf1}
       \ \xrightarrow{T}\ L_0=\mathbb Z^3
       \ \xrightarrow{T}\ L_1=\{x\in\mathbb Z^3:s(x)\text{ even}\}.
\]
More generally \(L_j=T^j\mathbb Z^3,\ L_j^*=L_{-j}\).
All have the same plane \(A_2\), projected lattice \(A_2^*\) and
sum-coordinate spacing \(2^j\) (divide by \(\sqrt3\) for distance).
At layer index \(b\), the registry in \(A_2^*/A_2\) is
\((-1)^j b\bmod3\) in units of \([\pi(e_1)]\), since \(T\)
negates the projection. Thus the **fourth** layers of BCC, cubic,
FCC have heights \(2,4,8\). Four is the unique common positive
index giving even centers with overlapping ordinary unit flanks.
These flanks use one common sum-coordinate unit, not each
lattice's own step.

Duality exchanges the two outer lattices while retaining their
registry at a fixed index. Physical inversion negates the index
and hence the registry. These actions differ. In particular the
three raw registries here are \(2,1,2\), so they cannot label
the three distinct tournament slots by themselves.

### Reading a slot without knowing its name

Use \(d\) singletons and one directed triangle, in an ordered sum
with \(j\) singletons before the triangle. Between components every
arc points forward. The triangle is the unique cyclic triple.
Each of its vertices has outdegree \(d-j+1\). Put
\[
  t=-\left(\deg^+_{\triangle}-\frac{d+2}{2}\right)=j-d/2,
       \qquad L=5+2t .
\]
The coordinate is recovered from an unlabelled tournament. Converse
negates \(t\). For \(d=2\), the alternative reading \(4\cdot2^t\)
gives the three original centers. For \(d=4\), \(L\) gives the
five endpoints. For \(d=3\), \(L\) gives their **four edge centers**.

A deletion outside the triangle changes \(L\) by \(-1\) with
multiplicity \(j\), or \(+1\) with multiplicity \(d-j\).
Deleting inside the triangle yields a transitive tournament, which
leaves this family. Hence the undirected support of the \(d=4\)
to \(d=3\) deletion relation is exactly the path from 1 through 9.
It is a different construction from the
[five-class single-arc edit path](euler-five-tournament-dual-pairs-actual-edit-path.md),
whose vertices all have the same order.

On \(-2\le t\le2\) the BCC heights are all nine labels, the cubic
heights exactly the five odd labels, and the FCC heights
\(1,5,9\) in the \(L\)-coordinate. The last subset is produced by
doubling each singleton of the \(d=2\) tournament into an ordered
pair of singletons while fixing the triangle. This doubles \(t\).

For a finite realization apply \(T\), then translate to the center
of \([0,4]^3\). The new height is \(h=6+2t=L+1\).
Take \(v_i=(2,i,i)\), \(0\le i\le4\), and the intermediate
\(w_i=(2,i,i+1)\) or \((2,i+1,i)\), \(0\le i<4\).
This embeds the deletion path by unit lattice edges.
The \(v_i\) step by \(Te_1\), and their inverse images relative to
the center are the cubic points \((i-2)e_1\).
The intermediate points pull back to the half-integral BCC coset.
The entire **layers** reflect correctly. A path of representatives
reflects under central inversion when opposite intermediate
choices have opposite order. With a uniform order, compose inversion
with the swap of the last two axes.

| Endpoint \(L\) | 1 | 3 | 5 | 7 | 9 |
|---|---:|---:|---:|---:|---:|
| Height \(h\) | 2 | 4 | 6 | 8 | 10 |
| Registry \(h\bmod3\) | 2 | 1 | 0 | 2 | 1 |
| Sites in the whole layer | 6 | 15 | 19 | 15 | 6 |
| Part | lower cap | seam | middle | seam | upper cap |

The counts are coefficients of \((1+z+\cdots+z^4)^3\).
The closed slab \(4\le h\le8\) picks out exactly the three primes
in this support. This finite coincidence is sharp. On
\([0,2r]^3,\ v_i=(r,i,i),\ 0\le i\le2r\), label by \(2i+1\).
The slab test becomes \(2|i-r|\le r\). For \(r=1\) it misses 5,
and for every \(r\ge3\) it misses 3. Translating the addresses by
100 also destroys the prime test while preserving all incidence.
The [61-site projection](slab-61-registry-and-two-cap-actions.md)
explains why the first row of counts sums to a centered hexagonal
number and exactly what is lost in projecting it.

## The cubic stencil counts deletions

Give the four singletons distinct names and record just which lie
before the triangle, forgetting their internal orders. For a deletion
producing center \(2+2i\), choose the deleted name, choose its original
side and choose \(i\) of the three remaining names to be predecessors.
The count is \(8\binom3i\). Restoring the sign \((-1)^i\) from
predecessor parity and dividing by eight gives
\[
             (1,-3,3,-1),\qquad
     \prod_{i=0}^3\big((2+2i)^2-1\big)^{(-1)^i\binom3i}
             =49/81 .
\]
This realizes the earlier [signed four-socket filter](../05-knowledge/results/cubic_filter_rooted_tournament_prime_sandwich_20261209.md)
with literal choices. The order-forgetting convention matters.
Uniform full linear orders give equal weight to each possible
triangle position. More generally the marked-subset count with
\(d\) names gives \(2d\binom{d-1}i\). Its sign reverses under
converse exactly for even \(d\).

## What the tower remembers

The ordinary automorphism tower of each tournament starts
\(C_3\to C_2\to1\). On the five slots, fixing the converse
involution alone fixes 5 and gives \(D_8\) of order eight.
There are two distinct ways to obtain a Klein four subgroup.

* Name the two pairs by primality, by the cap/seam distinction or
  by their layer populations. The remaining independent flips
  have two orbits on the four flanks.
* Keep the partition into equal registries, allowing a permutation
  of registry names. On the four flanks it is \(17|39\), crossing
  the converse matching \(19|37\) (the notation concatenates labels).
  With converse this leaves the four double-translation symmetries,
  identity and the three double transpositions. They act transitively
  on the four flanks. The third matching is \(13|79\), the two sides.

The two Klein groups have the same abstract next rung \(S_3\).
Their intersection consists of identity and converse. Preserving
the completed path likewise leaves only that \(C_2\). Marking
which original dyadic edges were supplied then removes converse
too. A [projective reading](twin-sandwich-three-matchings-and-the-full-fermat-quartet.md)
recovers the three matchings at three different primes.

## Sharp cost of retracting the doubled chain

For \(r\ge1\) double the \(2r\) singletons. Retract positions
\(t=-2r,\dots,2r\) to \(f(t)\in[-r,r]\cap\mathbb Z\) by
deleting \(2r\) singletons, requiring \(f(2u)=u\).
A choice is legal exactly when \(|t-f(t)|\le r\), by counting
predecessors and successors retained. Call a position lost if
\(2f(t)\ne t\bmod3\), comparing its original and re-embedded
layer registries. Write \(D\) for losses and \(I\) for the number
of strict inversions in the sequence of outputs. Then
\[
                D\ge2,\qquad D+I\ge2r .
\]
All pairs \((D,I)=(2r-j,j)\) with \(0\le j\le2r-2\) occur,
including the even \(j\) with a converse-equivariant retraction.

Indeed, an odd \(t=2u+1\) preserving registry must avoid both
\(u,u+1\), forcing an inversion with a neighbouring even argument.
These witnesses are distinct. At the extreme odd positions
\(\pm(2r-1)\) the two forbidden choices exhaust the legal options.
On the other odd positions one may repair any chosen subset by
\(f(t)=(t+3\operatorname{sgn}t)/2\), setting
\(f(t)=(t+\operatorname{sgn}t)/2\) on unrepaired odds. These
outputs are legal, nondecreasing on the odd subsequence and each
repair crosses just one even neighbour. Choose a reflection-stable
subset for equivariance. At \(r=1\), the sign quotient loses both
inner flanks' registries, and no legal deletion retraction can
fix this. This is why the three-state registry and the three-slot
quotient cannot be interchanged.

## FINITE-EXACT controls

The [checker](../04-computation/experiments/twin_sandwich_slab_deletion.py)
enumerates positive even progressions through middle 500, the cube,
the slab prime predicate for \(1\le r\le100\), all permutations
on the four flanks and the nine path labels, and all legal retractions
through \(r=3\). It detects the triangle directly in every singleton
deletion and tests triangle deletions at orders 4 through 15.
The geometric progression and retraction arguments above are uniform.

    python3 -B 04-computation/experiments/twin_sandwich_slab_deletion.py
    python3 -OB 04-computation/experiments/twin_sandwich_slab_deletion.py

Matching standard output

    GP up to middle 500 [(2, 4, 8)]
    interior FCC [(2, 6), (4, 15), (6, 19), (8, 15), (10, 6)]
    path 2 with dyadic marks 1
    flank groups {'duality': 8, 'shell': 4, 'registry': 4, 'both': 2}
    deletion N=4..15, four-bit stencil [1, -3, 3, -1] 49/81
    r 1 loss -> min inversions {2: 0}
    r 2 loss -> min inversions {2: 2, 3: 1, 4: 0}
    r 3 loss -> min inversions {4: 2, 5: 1, 3: 3, 2: 4, 6: 0}

SHA-256 of source and output, respectively

    354640e661eb6848608bac808a1de9d53e3e36e0d65fe00396ef10098e38a515
    7b0d9fd949bf65756ec75ec495b68f3d5713fdb864946733bc99d7a23057b9a3
