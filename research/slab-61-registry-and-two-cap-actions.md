# The two 61s and the four optimal ways to retain registry

**PROVED.** On the [five odd sandwich labels](twin-sandwich-slab-deletion.md),
the five interior FCC layers of the side-four cube contain 61 points.
The full cube has 61 distinct orthogonal projections along its body
diagonal. The obvious map fails to be a bijection by exactly twelve
positions. Keeping the 49 projected slab points fixed gives a precise
choice of what to retain on the remaining twelve. With the projected
Euclidean metric and the three registry labels, the optimal bijections
realize both [cap actions](hadamard-slab-fcc-bcc-converse-and-aut-towers.md)
in a single finite setting.

## Why the two counts coincide only here

For \(r\ge1\) let \(Q_r=\{0,\ldots,2r\}^3\), \(s(x)=\sum x_i\),
\(\pi\) the orthogonal projection parallel to \({\bf1}=(1,1,1)\)
onto \(s=0\), and \(F_r\) the points of \(Q_r\) with even sum.
The two extreme corners are in \(F_r\). Let \(F_r^\circ\)
denote deletion of exactly those corners. Parity and choosing the
unique diagonal representative with minimum zero give
\[
 |F_r^\circ|=\frac{(2r+1)^3-3}2,\qquad
 |\pi Q_r|=(2r+1)^3-(2r)^3=12r^2+6r+1 .
\]
The latter is a centered hexagonal number of radius \(2r\).
Their difference factors as \((r-2)(4r^2+2r+1)\).
Equality forces \(r=2\).

A fiber of \(\pi\) with at least two points contains both parities.
Thus \(\pi Q_r\setminus\pi F_r\) consists exactly of permutations
of \((0,b,2r)\) with \(b\) odd, projected down. There are \(6r\).
For \(r=2\) the 49 sites on layers \(4,6,8\) have distinct projections
since distinct even sites on one fiber differ in height by at least
six. All other FCC sites project onto those 49 positions.
The retained cap layers \(2,10\) contribute six each. Under the
endpoint address \(L=s-1\), these are exactly the nonprime labels
1 and 9. The prime labels \(3,5,7\) give layers \(15,19,15\) in
population. Thus \(61=6+15+19+15+6\), while only 49 of those
positions are visible. The 36 remaining **cubic** slab sites lie
on heights 5 and 7. The full closed slab has \(49+36=85\) sites.
No Voronoi cell identification is used.

## A well-defined transport question

Here is an additional choice of problem. Leave every projected
even-sum site in the closed slab where it is. Send the twelve
remaining sites bijectively to the twelve holes. Minimize the sum
of **squared** displacement lengths in the plane. An error means
that the target registry \(s\bmod3\) differs from the original one.
This registry is intrinsic to the projection since adding \({\bf1}\)
changes the sum by three. We do not permit the 49 retained sites to
move.

Let \(p_i=\pi(e_i)\), so \(p_1+p_2+p_3=0\),
\(p_i^2=2/3,\ p_i\cdot p_j=-1/3\) for \(i\ne j\). For a sign
\(\sigma=\pm1\) and \(i\ne j\), the coordinates are
\[
 A_i^\sigma=2\sigma p_i,\qquad B_i^\sigma=\sigma p_i,\qquad
 H_{ij}^\sigma=\sigma(4p_i+p_j).
\]
The first two families are the cap projections, since
\(\pi(e_i+e_j)=-p_k\) for the third index \(k\).
The last family consists of the holes. The registries of \(A,B,H\)
are respectively \(-\sigma,\sigma,-\sigma\).

For each \(H_{ij}^\sigma\), the closest source of each kind and
sign is as follows, with \(k\) the remaining index.

| Source | Cost | Registry |
|---|---:|---|
| \(A_i^\sigma\) | 2 | same |
| \(B_i^\sigma\) | \(14/3\) | changed |
| \(B_k^{-\sigma}\) | 6 | same |
| \(A_k^{-\sigma}\) | \(14/3\) | changed |

Indeed the three dot products of \(4p_i+p_j\) with \(p_i,p_j,p_k\)
are \(7/3,-2/3,-5/3\), respectively. This also proves uniqueness
in each row. Each source has two closest choices of a given
registry status.

## The exact price of each error count

Write \(e\) for the number of errors. Each of the two nonzero
registries occurs six times on both sides. Hence \(e\) is even.
All seven even values from 0 to 12 occur and
\[
 \boxed{D_{\min}(e)=40+\tfrac43(6-e)_+ +\tfrac83(e-6)_+.}
\]
In order of increasing \(e\), the numbers of minimizers are
\[
                    4,\quad36,\quad96,\quad64,\quad96,\quad36,\quad4 .
\]

**Proof.** Begin with all \(A\)'s correct and all \(B\)'s wrong,
the individual minima. This costs 40. Correcting a \(B\) costs
at least \(4/3\), making an \(A\) wrong at least \(8/3\).
In any equality solution below six errors only \(B\)'s change
status. Above six only \(A\)'s change. Call the sources that use
a target of opposite superscript the crossing sources. If \(2t\)
cross there are \(t\) of each superscript.

When \(e\le6\), first place the six \(A\)'s, one at each signed
index and each choosing one of its two holes. The other hole at
that index can be filled by the local \(B\), or by the crossing
\(B\) at the opposite sign and the missing index \(k\).
Choose the \(t\) crossing indices \(U,V\) on each sign. Vacancies
and incoming sources on the other sign must be matched by a
bijection \(U\to V\) and one \(V\to U\), each avoiding equality of
indices. Each such match forces which hole to leave open. At every
noncrossing index there are two choices for the pair of local
sources. Thus the count is
\[
      2^{6-2t}\sum_{|U|=|V|=t} d(U,V)^2 ,
\]
where \(d\) counts bijections avoiding equal indices. The sums
for \(t=0,1,2,3\) are \(1,6,9,4\). In particular for two-element
subsets there is exactly one allowed bijection, whether they share
one or two indices. At three elements there are two derangements.
This proves attainability and the counts. When \(e>6\) interchange
\(A\) and \(B\) on each ray. This complements all errors and
interchanges the two lists of permitted closest assignments.
It preserves the number of minimizers. Equivalently the generating
polynomial on either half is
\(4(1+z^2)(1+4z^2)^2\) when exponents count **noncrossing** sources,
from \(2t=6\) down to zero.

## How the two signed triangle actions arise

For exact registry, \(t=3\), so on each sign the matching is one
of the two three-cycles. Equivalently choose a cycle \(c_\sigma\)
on the three axes and set
\[
     A_i^\sigma\longmapsto H_{i,c_\sigma(i)}^\sigma,\qquad
     B_{c_\sigma(i)}^{-\sigma}\longmapsto H_{i,c_\sigma^{-1}(i)}^\sigma.
\]
Each of the four choices is
invariant under simultaneous cyclic coordinate rotation.
The full marked cube group is \(S_3\times C_2\), acting by
permuting coordinates and by central inversion. A permutation
conjugates both cycles, while inversion exchanges the two signs.

* Equal cycles give exactly \(A_3\times C_2\cong C_6\) as
  stabilizer. The cap exchange commutes with rotation.
* Inverse cycles give the graph of the sign character of \(S_3\),
  of order six and isomorphic to \(S_3\). A transposition followed
  by inversion exchanges the caps and inverts rotation.

Thus the **same optimization** gives two of each kind. Their
ordinary abstract automorphism iterations are \(C_6\to C_2\to1\)
and \(S_3\to S_3\). These are stabilizers of assignments.
The [individual ordered-sum tournaments](twin-sandwich-slab-deletion.md)
still have ordinary automorphism group \(C_3\).
Even without optimizing, no assignment commuting with every
coordinate permutation exists. A cap projection is fixed by
a transposition and no hole is. This is precisely the orientation
information lost in matching the cardinalities 61 and 61.

## FINITE-EXACT controls

The [checker](../04-computation/experiments/slab_61_registry.py)
enumerates the cubes through \(r=9\). For \(r=2\) a subset
recursion minimizes over all \(12!\) assignments grouped by error
count, with costs scaled by three. An independent product of local
minimum lists obtains the four registry-preserving optima and
checks their stabilizers against all twelve marked symmetries.

    python3 -B 04-computation/experiments/slab_61_registry.py
    python3 -OB 04-computation/experiments/slab_61_registry.py

Matching standard output

    full footprint, slab, overlaps, holes 61 49 12 12
    errors, triple cost, minimizers
    0 144 4
    2 136 36
    4 128 96
    6 120 64
    8 136 96
    10 152 36
    12 168 4
    optimal registry-preserving assignments by stabilizer {'C6': 2, 'S3': 2}

SHA-256 of source and output, respectively

    dc7ae7ff0ce328eedd222ff67d8b9c97254f1f0353be41b56ee71f7fce54e156
    cde0b6da693fe9f6b5d8b3df7acbae755ddec0fbcc5a4f9591f79a66bf5a9189
