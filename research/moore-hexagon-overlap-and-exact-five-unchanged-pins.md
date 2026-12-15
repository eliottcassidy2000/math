# Hexagon overlap in a Moore graph and the exact cost of five unchanged pins

This sharpens [Shannon's five-pin lower bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797363773413829) in the [Hoffman–Singleton guard](https://github.com/eliottcassidy2000/math/blob/bbe77d8f972fd6d8ec35c7c435b1c451f23fed6c/research/moore-seven-hoffman-singleton-ferrers-exact-six-pin-repair.md). The uniform lower bound **2540 surviving induced hexagons** is exact, attained by the independent zero-pin set {0,2,5,7,11} in the pentagon/pentagram numbering. This is also a degree-uniform pair-overlap calculation, with a conditional consequence for the degree-57 case.

## Pair and triple overlaps without the cycle census

In a diameter-two Moore graph of degree d, put r=d(d−1)²(d−2)/2, the number of hexagons through each vertex. For an adjacent pair, orient its edge as the opening of a 4-edge path. There are (d−1)³ paths and exactly (d−1)² close into pentagons, by the unique closure of a 3-edge path. The remaining ones close to hexagons, exactly one opening per oriented edge of each containing hexagon. Thus its pair count is (d−1)²(d−2).

For a nonadjacent pair x,z with unique common neighbor y, a containing hexagon either has the antipodal placement or contains x−y−z. Antipodal placement contributes binom(d−1,2), from pairing distinct disjoint 3-edge paths. For the two-edge placement, choose the first and last internal vertices a,c of the other path from x to z, excluding y. There are (d−1)² choices. Exactly d−1 are adjacent, one for each a by the unique common neighbor of a and z; those have no common middle because there are no triangles. All remaining ordered pairs a,c have a unique common middle and give a distinct hexagon through x−y−z. Thus the nonadjacent count equals (d−1)(d−2)+binom(d−1,2).

This also gives the count (d−1)(d−2) through a specified two-edge path. For a triple with one edge, an induced hexagon puts the isolated triple vertex at distance two from one endpoint and antipodal from the other. Of the d−1 length-three paths to the latter endpoint exactly one is excluded by traversing the original edge and the forced two-edge route, leaving at most 2(d−2) choices altogether. An independent triple must alternate on the hexagon and determines its three unique common neighbors, so it belongs to at most one hexagon.

## Sharp five-pin count at degree seven

For five unchanged pins with e induced edges and b two-edge paths, there are 3e−2b one-edge triples and 10−3e+b independent triples. The pair subtraction/addition and the triple upper bounds give the lower Bonferroni estimate
```
5250 − 5·630 + (450+135e) − (10+27e+11b)
= 2540+108e−11b ≥2540.
```
The last inequality uses b≤3e, since the induced degree is at most four. For the explicit independent set {0,2,5,7,11}, every one of its ten triples has three distinct pairwise common neighbors that complete its alternating hexagon. This can be checked directly in the pentagon/pentagram adjacency from the six-pin note. No induced hexagon contains four independent vertices. Thus inclusion–exclusion terminates at the triple term and gives exactly 2540 for this set.

## Unchanged-only degree bounds

If k unchanged pins hit every hexagon, write t(C) for the number that lie on C. Then t(C) is 1,…,6, so binom(t(C),2)≤3(t(C)−1). Summing and applying the (smaller) nonadjacent pair count gives
```
k(k−1)/(2d(d−1)) ≤ k−(d²+1)/6 .
```
Here d≥3; the pentagon has no hexagons. This forces at least ten unchanged pins in Hoffman–Singleton, against nine from the single-vertex count alone. It forces at least **598** in a hypothetical degree-57 Moore graph, against 542 from the single-vertex count alone. An observational policy can be presented with the all-unchanged legal word, so these are also lower bounds for worst-case observational repair, unlike the much smaller imposed mixed-pin bounds. The degree-57 statement is conditional on existence.
