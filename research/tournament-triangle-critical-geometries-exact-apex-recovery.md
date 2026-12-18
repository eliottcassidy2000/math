# Exact recovery of a hidden critical class by adjoining labels

The [classification at n=3q](https://github.com/eliottcassidy2000/math/blob/d33d19e2b32a34c5385077d0cb8e4fe966803273/research/tournament-triangle-critical-threshold-two-obstructions.md) gives an exact conditional distance at all larger orders.

Start with either critical syndrome on 3q labeled vertices, and omit its complete active triangle bank. Adjoin k labels. Keep the omission cap q per pair on the enlarged board, preserve the old omission bank, and allow arbitrary extensions of the switching class. Then the smallest possible number of retained active triangles in the extended class is

    k q²                 for the three-shore syndrome;
    5 k (q/2)²          for the six-site projective/Petersen syndrome (q even).

If the old omissions included additional inactive triangles, the same lower bound holds whenever the enlarged bank exists. Attainment here is for the stated bank of exactly the old active triangles. The result is a distance conditional on a specified old hidden class, not the minimum distance over all switching classes.

## Lower bound: every new label reads the old saturated pairs

For each old active abc and new label x, the four-set parity forces at least one of abx, acx, bcx to be active. None of these active triangles can be omitted: its old pair already has q omissions. For fixed x, charge each old active triangle to one such retained triangle. A retained triangle xij receives at most q charges because the pair ij lies in exactly q old active triangles (or in none). Thus x gives at least W/q retained triangles, where W is the number of old active triangles. The banks from different x are disjoint. The old weights are q³ and 10(q/2)³, respectively.

## Attainment: give every new label the same old site

Keep all new triangles. For the three-shore class, extend by putting every new vertex in one shore. Only triangles with one new vertex and one vertex in each other shore are active, giving exactly kq².

For the projective class, extend by giving every new vertex the site of the same old block. Equivalently, extend any graph representative on the six sites by taking independent blocks and making the bipartite edge pattern constant for each site pair. A triangle repeating a site is inactive, and each site is in five active faces (its five other site pairs each occur twice, and each face through it counts two pairs). Thus only triangles with one new vertex and two old vertices at the paired sites of its faces are active, giving exactly 5k(q/2)². This extension is realized by flipping the support arcs of any labeled baseline tournament, so no extra switches or illegitimate edge states are required.

At q=2 this compares four versus five retained reports per added label. The ratio stays 5/4 at all even q, despite both models being completely invisible at n=3q. It is the changed charge on the same saturated pair addresses that separates the two geometries.
