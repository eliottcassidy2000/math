# The third distinct two-address palette value

This follows [the sharp runner-up classification](https://github.com/eliottcassidy2000/math/commit/0a45df69db1a8987f4b04c108e3de5e4d7846292). For strong tournaments of order n≥7 the third-largest DISTINCT value is exactly
```
3·2^(n−4),
```
two below the runner-up. In particular the integer immediately below the runner-up cannot occur. At n=5,6 the third values are 7,13 respectively. No classification of all third-value boards is claimed.

## 1. The strengthened opposite-pair test

Let S be strong and nonextremal, of order N, fix x→y, and write Q=3·2^(N−4). As before there are at most Q valid palettes separating x,y. We claim if this bound is attained, the number of palettes with x,y the same color cannot be exactly one.

Orient x→y and call a vertex a regular when y→a→x; precisely these vertices form cyclic triangles with x and y. There is a cyclic triangle U not containing both x,y. Fix x=0,y=1 in the color bank. Its exclusion removes one quarter of that bank. Any other triangle not containing both x,y removes a *different* quarter: if it uses exactly one anchor the excluded event is that two named bits both equal that anchor's bit; if neither anchor, the excluded event is that three named bits are all equal. These events cannot be identical for distinct such triangles (their essential free variables or specified bits differ). So attaining Q means there is exactly one exceptional triangle U not containing both x,y.

Every vertex outside x,y,U is regular, since a vertex in a strong tournament participates in a cyclic triangle. To count palettes with x=y=0, all regular vertices are forced to color1 while nonregular vertices of U are free subject only to U's constraint.

* If U contains one of x,y, exactly one palette would require both other vertices of U regular. But U then cannot be cyclic, since all regular vertices have the same relationship to either anchor. If at least one of those two vertices is nonregular the constraint admits at least two choices.
* If U contains neither anchor, having exactly one palette requires precisely two regular vertices of U (if all three regular, none; if only one or zero regular, at least three). Let u be the unique nonregular vertex, all others outside x,y regular. This cannot occur: if x,y→u then any u→a with a regular makes x→u→a→x; if u→x,y then any a→u makes u→y→a→u; if x→u→y then either orientation between u and any regular a makes a triangle with an anchor. Each would be a second exceptional triangle. In the first two cases the remaining uniform orientation makes a cyclic triangle on u and two regular vertices impossible as well. Contradiction.

Thus F(S)=Q+1 implies every pair has at least TWO monochromatic valid palettes, because a pair with exactly one would attain the separating bound Q.

## 2. Exclusion of one below the runner-up

Use strong vertex deletion as in the preceding theorem, N=n−1, and set R_N=3·2^(N−4)+2. For n≥7:

* If S is below R_N−1, doubling gives at most 2(R_N−2)=R_n−2.
* If F(S)=R_N−1, the strengthened test in §1 gives at least two missing extensions, so F(T)≤2(R_N−1)−2=R_n−2.
* If S is a runner-up, its only pair costing two missing extensions is the anchor pair, and the next smallest cost is at least 2^(N−4)≥4. As in the classification proof, if all triangles through the new vertex use only the anchor pair then T is again runner-up. Otherwise at least four extensions are missing, giving F(T)≤R_n−2.
* If S is extremal, write m=n−3≥4, with large transitive chain A and anchors b,c. Any non-anchor pair in a new cyclic triangle costs at least 2^(m−1) extensions. A second anchor-chain pair forbids at least 2^(m−2) additional extensions (same-anchor different A variable), or a disjoint group if other anchor (opposite new color). A new A-A pair forbids at least 2^(m−2) in the opposite new-color group from an anchor-chain pair. If an A-A triangle occurs without an anchor-chain triangle, the new vertex must have the same relationship to anchors as A does (the other three orientation patterns force anchor-chain triangles unless new vertex is source/sink); thus there is also the anchor-pair triangle. Its single forbidden assignment is disjoint from the A-A forbidden assignments. The A-A pair costs 2^(m−1)+1 by itself, so total loss at least 2^(m−1)+2. A sole anchor-chain triangle can occur without any others (runner-up construction); it cannot coexist with just the anchor-pair triangle, because the latter requires the new vertex to have the same relationship to anchors as A. This excludes the loss of precisely 2^(m−1)+1. Only the maximum and runner-up remain above R_n−2.

## 3. Attainment and finite checks

For n≥5, replace the large shore of Gauss's C3-chain extremizer by an ordinal sum of a transitive chain of n−5 vertices and one directed triangle (arbitrary position of the triangle among distinct transitive singleton blocks). A→b→c→A as before. If b=c, all of A must be monochromatic, impossible. If b≠c, any binary coloring of A avoiding a monochromatic copy of its unique directed triangle is valid. Hence F=(3/4)·2^(n−2)=3·2^(n−4). For n≥7 this is the exact third distinct value by exclusion.

Independent labeled enumeration of orders 4–7 produced maxima by distinct value:
```
n=4: 5 (24)
n=5: 9 (120), 8 (120), 7 (120), 6 (160)
n=6: 17 (720), 14 (1440), 13 (720), 12 (1920)
n=7: 33 (5040), 26 (10080), 24 (10080), 23 (10080)
```
Parentheses are counts of labeled strong tournaments. Thus runner-up−1 at n=6 does not propagate. The proof, not the finite scan, gives the n≥7 result. Note that third-value rigidity is unsettled: the displayed chain-with-triangle family is only one source of such boards.
