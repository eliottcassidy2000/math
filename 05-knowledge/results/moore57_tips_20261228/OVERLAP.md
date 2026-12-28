# Inverse returns across every four-branch chart

**PROVED conditional on completion.** A single set of four erased branches already has a [gap in its hexagon count](GAP.md). There are two further constraints. One couples every choice of four branches at a fixed root. The other connects the exceptional [seven-label board](SHIFTS.md) to the observable walk counts.

## A conservation law on every pair of branches

Fix the root and two of the 57 branches $i,j$. For each of the 55 other branches $k$, let $P_k$ be the triangle return $i\to j\to k\to i$, acting on the 56 slots at $i$. Define
$$
         c_{k\ell}=\#\{x:P_k x=P_\ell^{-1}x\}\qquad (k,\ell\ne i,j).
$$
This is a symmetric nonnegative integer matrix with every row sum 56. Indeed $x$ contributes in the reverse comparison at $P_kx$. For fixed $x$, both lists of images, forward and inverse, exhaust the other 55 slots by the matching girth condition. The diagonal entry is twice the number $t_{ijk}$ of transpositions of $P_k$, since there are no fixed points.

For distinct $k,\ell$, $c_{k\ell}$ is exactly the number of hexagons on these four branches with repeated classes $i,j$, by the oriented face argument in [the gap proof](GAP.md). Write $h_Q$ for the internal hexagon count of a quartet $Q$ and $t$ for the sum of triangle transposition counts over all $\binom{57}{3}$ triangles. Then
$$
              \sum_{|Q|=4} h_Q=2\,457\,840+51t.
$$
Each three-class hexagon occurs 54 times. At each pair $i,j$ the off-diagonal contribution above the diagonal is $55\cdot56/2-\sum_k t_{ijk}$. Summing subtracts each transposition three times.

In particular the off-diagonal entries above 28 in any one such matrix form a matching on 55 labels. For a quartet with $h_Q=336$, the six appropriate entries must all be 56 by the equality classification. Hence no two such quartets can share three branches. The matching bound gives at most $\binom{57}{2}\cdot27/6=7182$ such quartets at a root. The same argument applies to any quartets for which all six individual counts exceed 28.

## An obstruction visible on the original exterior

Assume that one pair on the retained side has 52 constant shifts for a surjection onto $\mathbb Z/7$. Use the normalized four labels $0,1,2,4$ on the 224 free vertices as in [the Fano case](SHIFTS.md#the-exceptional-fano-pattern). Each occurs 56 times and each vertex sees either $000$ or $124$.

For any vertex $x$ with nonzero label $a$, **all six** length-two nonreturning endpoints have labels in $\{1,2,4\}\setminus\{a\}$. Indeed each midpoint already sees $x$. Orient the four faces consistently, and read the three face returns based at the class of $x$. They cannot agree at $x$. Otherwise the three paths would end at one vertex $w$, with three distinct penultimate classes. To see the distinction, at any base class each of its three incident edges is the incoming edge on exactly one of the three oriented faces. So the three length-two endpoints would exhaust the neighbors of $w$. Their labels cannot form $000$ or $124$.

Of the three pairwise comparisons at each such $x$, at least two must therefore disagree. There are 168 nonzero vertices. Each face pair is measured at both ends of its common edge, with the same Hamming distance by simultaneous conjugation. In the [notation of the gap proof](GAP.md),
$$
         2\sum_{i<j} d_{ij}\ge336,\qquad
         336-h_Q=\sum_{i<j}d_{ij}-\sum_i t_i\ge\tfrac23\sum_{i<j}d_{ij}.
$$
Here $i,j$ in the last display index the four faces. Consequently
$$
                h_Q\le224,\qquad
                \boxed{\ \sum_x q_x\ge672\ }.
$$
The last sum is computed from the exterior alone by [the walk formula](WALKS.md). Thus even when the retained $-4$ and $-1$ eigenspaces permit the Fano pattern, an exterior sum below 672 rules it out. Under the edge bound this forces at least [105 distinct restricted-star centers](CENTERS.md). There is no assumption that a general matching board has a seven-label quotient.

## The opposite endpoint

If the walk sum is zero, the cubic graph has fourteen components with labels in $\mathbb Z/4$ as in [the equality case](GAP.md). At each exterior point, mark its one neighbor in each of the four classes. No component can contain three marks. To see this, choose any class as 0, gauge the incident matchings to the identity and orient the opposite triangle so its three steps all add one. In a component, from a class-0 slot with label $a$, the other three classes have only label $a+2$ left after excluding routes of length one or two. Any two of these three slots themselves have a two-step route via class 0.

Two marks in the same component are joined by exactly two paths of length three, one in each order of the remaining two classes. Both give label $a+2$. Thus every $e_x$ in [the walk profile](WALKS.md) belongs to $\{0,2,4\}$ at this endpoint. Each component accounts for exactly $6\cdot4=24$ exterior points with two marks there, since every admissible pair has a unique common exterior point by the column Gram identity. This strengthens the pointwise test on all 2,968 rows without asserting that the endpoint is attainable by a full graph.
