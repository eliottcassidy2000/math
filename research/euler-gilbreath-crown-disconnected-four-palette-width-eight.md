# Four forbidden colors with both shores disconnected: 30 at width eight

Extends the [two- and three-palette formulas](https://github.com/eliottcassidy2000/math/blob/880ce8bf6538f49ca9205ffbd4a76cc692d5a826/research/gilbreath-crown-both-disconnected-two-three-palette-exact.md). At K=8 with four available and four used colors, the maximum hidden read product among closed zero rectangles with both shores disconnected is **30**. There are eight maximizing ordered closures: four choices of guard color and a choice of orientation. The winning dimensions are 10×3. The unrestricted four-palette optimum is 70.

## A family with one active simplex and several live singletons

For m≥max(q,4), q≥3, K≥2(q−1), choose q colors numbered 0,...,q−1. The left shore consists of the pure point Ke_0 and the simplex A specified by a_i≥2 for every i=1,...,q−1. The right shore consists of the q−1 points e_0+(K−1)e_i. Every pair from A violates the color named by its opposite point; the pure left point violates color 0 throughout. Both shores are closed: a left inventory with a_0<K must violate every right point in its respective nonzero color i; on the right a candidate has b_0≥1 by the pure point, and against the entire simplex A it must violate a fixed i, forcing b_i≥K−1. The fixed color follows from unit-transfer connectivity, since a forbidden color cannot change along an adjacent pair. Both shores disconnect; the right points are nonadjacent and the left components have different forbidden signatures.

Let T(w)=binom(w+m−1,m−1). The left read rank is T(K−2(q−1)): the pure point adds zero, and all coordinates of A are independent because an additive function supported on A vanishes on two full coordinate faces, forcing one common slope in every color. On the right the rank is q−1. An additive function supported there vanishes on the entire face b_0=0, so the same unit-transfer slope argument forces the function to depend only on b_0. At b_0=1 there are inventories outside the marked set (split the remaining mass between two colors), forcing it to vanish there too. In both cases the ranks hold over every field, hence the banks lift integrally. This gives an all-width lower bound (q−1)T(K−2(q−1)), not a claim of all-width optimality.

## Exact width-eight upper bound

Enumerate the intersection closure of the 165 zero-neighborhood masks. For each nonempty proper mask A in that closure, compute B as the rows whose zero-neighborhood contains A. The graph of transfers a↔a+e_i−e_j supplies spatial components; test each component pair at one representative to record its forbidden color. Keep only closures with at least two components on each shore and four colors.

Compute each read rank exactly by the [connected-complement slope law](https://github.com/eliottcassidy2000/math/blob/bae43dc4041fc70e4ca1879c8af94ad746597fb3/research/gilbreath-crown-connected-complement-rank-many-color-zero-frontier.md), namely |A|−g+1, where g counts slope-graph components using edges wholly outside A. Common zero-neighborhoods have connected complements. Computing the two ranks and their product gives:

```
all zero-neighborhood masks in the intersection closure: 7918
maximum product in the required class: 30
winning ordered rank pairs: (10,3) four times, (3,10) four times
winning component matrices up to permutations/transposition:
    [ 1 2 3 ]
    [ 0 0 0 ]
```

To reproduce with the linked JavaScript zeroMany routine: store each transfer's endpoints u,v alongside its slope edge and add them to a spatial adjacency list. In its final loop, before scoring, take connected components L,R of the sets of bits in c,d using that list. Skip unless both component counts are ≥2 and the set of color indices
`new Set(L.flatMap(l=>R.map(r=>A[l[0]].findIndex((x,i)=>x+A[r[0]][i]>K))))`
has size 4. Run at K=8,m=4; no interpretation of a rank over a single field is needed.

There is one invisible coordinate on the active shore, but every singleton on the opposite shore is live. This is a distinction between geometrically disconnecting and losing all rank on the extra components. It is not a consecutive-prime realization.
