# The first aggregate collision has only double fibers

The [aggregate cycle-slack formula](https://github.com/eliottcassidy2000/math/blob/49a7e0ca5a0a2f1835d955028d15902ee85f8b12/research/euler-gilbreath-aggregate-crown-cycle-inventory-series.md) and the [all-degree Hilbert series](https://github.com/eliottcassidy2000/math/blob/c5e7f7e4f1f357d9f909fcee3b6aa06535f706f8/research/shannon-gilbreath-all-cycle-aggregate-crown-hilbert-series.md) distinguish rank from ordinary collisions. The first collision degree also has an exact multiplicity law that does not require enumerating an initial ideal.

For cycle lengths l_1,...,l_c with c≥2, define H to be the smallest positive weight that can be represented on two disjoint sets of named cycles. Equivalently form
```
F(x,y)=product_i ((1−x^l_i)^(-1)+(1−y^l_i)^(-1)−1).
```
Then H is the smallest positive h with [x^h y^h]F nonzero. The first ordinary collision occurs at K=2H. At that width:
* Every nontrivial fiber of the fold from unordered multisets of edge choices to inventories has exactly two members.
* There are exactly [x^H y^H]F/2 double fibers. Accordingly this is the amount to subtract from binom(2n+2H−1,2H) to count distinct inventories at first contact.

A finite replay computes the diagonal only up to min_(i<j) lcm(l_i,l_j), since each individual pair yields a relation there. Truncated multiplication uses nonnegative integers throughout; the subtraction of 1 just prevents counting the double-zero choice twice.

## Proof

With X,Y counts fixed, canonical residuals and slacks s_i are fixed cycle by cycle. A fiber consists of choices u_i with 0≤u_i≤s_i and fixed weighted sum l·u, where u_i counts the slack assigned to the p side. For a distinct pair u,v in one fiber let δ=u−v. Its positive and negative parts have disjoint supports and the same weight h≥H. Also s_i≥|δ_i| for all i. Each slack unit on cycle i consumes l_i edge choices, so
```
K >= sum_i l_i s_i >= sum_i l_i |δ_i| = 2h >= 2H.
```
At equality all canonical residuals vanish and every s_i=|δ_i|. In particular v=s−u, coordinate by coordinate. An element of a fiber then has a unique possible partner, so even when many relations share one slack vector, no fiber has size three.

Conversely every pair of nonnegative, disjointly supported vectors of weight H gives the canonical zero-residual slack vector s=u+v and exactly the two assignments u,v. The ordered vectors are counted by F; interchanging them is fixed-point-free, and different unordered pairs give different double fibers by uniqueness. This proves the multiplicity.

Examples: (2,2,2) gives H=2 and three double fibers; (2,3,5) gives H=5 and one; (2,3,4,6) gives H=4 and one, even though the first fold in the (2,3) pair alone waits until K=12. The result concerns finite inventory aggregation, not repeated consecutive-prime realizations.
