# Every-branch mixing in a degree-57 Moore marking costs at least 35

Strengthen the [no-clean-branch trace bound](https://github.com/eliottcassidy2000/math/blob/f315e11a62891b63449f4f241d2b00bb066c8c45/research/moore57-balanced-half-fibers-at-least-thirty-one-mixed.md): **if each branch meets a mixed matching, at least 35 matchings must be mixed.** The improvement is to charge each exceptional component for its contribution to the dimension of the very same leakage eigenspace whose trace it must balance. This is still a bound on marked half-fiber models, not existence.

Use the compressions A and G=56I−A−A² from the source. Let F be the simple mixed-edge graph with all 57 degrees positive. Its excess over degree one is h=2|E(F)|−57. To exclude at most 34 edges, assume h≤11. Separate isolated-pair vertices I from the exceptional components C. Every exceptional component of size v_C≥3 spends at least v_C−2 excess degrees, so v_C≤13 and |I|≥57−3h≥24. Isolated pairs have one common positive leakage value g, by commutation G A=A G across their clean links. At such a vertex g=1−(s/14)² for 0≤s≤13. Hence on the rational g-eigenspace, A satisfies an irreducible quadratic: the discriminant numerator over 49 is 10829+s², strictly between 104² and 105².

Write r_C for the rank of the g-eigenspace projection in the component C. Its full dimension is |I|+Σr_C. All coordinate vectors on I contribute zero trace because A has diagonal zero. The remaining trace must be minus half the full dimension. On a component of size v with rank r projection P, the absolute projected trace is bounded by
```
|tr(A_C P)| = |tr(A_C(P−(r/v)I))| ≤ sqrt(r(v−r)(v−1)).
```
Here A_C is traceless with squared Frobenius norm at most v(v−1). Therefore, replacing |I| by 57−Σv_C gives the necessary inequality
```
57/2 ≤ Σ_C [ v_C/2 + sqrt(r_C(v_C−r_C)(v_C−1)) − r_C/2 ].
```
Compared to bounding the trace alone, the last term charges the extra dimension of the irreducible block.

For v≥4, maximize the bracket over real 0≤r≤v to bound it by v(1+sqrt(4v−3))/4. In the range 4≤v≤13 this is at most (5/2)(v−2): equivalently v²(4v−3)≤(9v−20)², checked at those ten integers. A three-vertex exceptional component is either a triangle or a path. The triangle spends three excess degrees and the generic bound is <4, well below (5/2)×3. A path spends just one excess degree, so use the [path Gram calculation](https://github.com/eliottcassidy2000/math/blob/f315e11a62891b63449f4f241d2b00bb066c8c45/research/moore57-balanced-half-fibers-at-least-thirty-one-mixed.md#no-clean-branches-also-gives-a-contradiction-at-30): its g-space has rank two, consisting of its center and one unit endpoint sign line, and its trace magnitude is at most one. The bracket for this refined bound is then 3/2+1−1=3/2, less than 5/2. Summing these component charges gives at most (5/2)h≤55/2, below the required 57/2. This proves the claim.

The [universal 32-link result](https://github.com/eliottcassidy2000/math/blob/dd350566feafd66217c2ca3b84d6fcde2c813272/research/moore57-balanced-markings-at-least-thirty-two-mixed-links.md) allows clean branches. The present bound says that any still-possible balanced marking with 32, 33, or 34 mixed links has at least one clean branch. No statement about general partitions or actual existence follows.

## Refinement: splitting tree components raises the floor to 36

In fact the necessary trace inequality fails for h≤13, excluding 35 links as well. There are still at least 18 isolated-pair vertices, enough for the common-g and trace arguments. Let e be the excess assigned to one exceptional component. A component with a cycle has v≤e, so its bracket is at most U(e), where U(t)=t(1+sqrt(4t−3))/4 is the real-rank maximum above. A tree has v=e+2 and its Gram block splits across the two bipartition sides: opposite sides cannot share a mixed neighbor. The rank charge and compressed-trace bound thus apply *separately* on both sides. If the side sizes are a,b≥2, its bracket is at most U(a)+U(b).

For a star the sharper path observation generalizes. The center is a singleton Gram coordinate and has value g (use a nonzero clean comparison to an external isolated pair). The leaf Gram block is positive semidefinite with trace g and has an eigenvector of eigenvalue g with all entries ±1 (use that same comparison row). It therefore has exactly one g-direction. The two-dimensional g-space contributes trace magnitude at most v−2, the maximal absolute row sum of the leaf principal block. Thus the whole bracket is at most 3v/2−3 for a star.

For e=1,...,13, the maxima of these three bounds, rounded upward to hundredths, are
```
1.50, 3.24, 4.62, 6.23, 8.03, 10.00, 12.12,
14.39, 16.80, 19.33, 21.98, 24.75, 27.62.
```
Each is ≤13e/6. One rational replay for the table replaces each sqrt(d) by the ceiling of sqrt(10^12 d) divided by 10^6 (integer square root, rounded up), then rounds the maximum up to a hundredth. The relevant t extend only to 13. It follows that 57/2 ≤Σ bracket ≤(13/6)h≤169/6<57/2, impossible. **All 57 branches affected therefore requires at least 36 mixed matchings.** It is a conditional bound using both the exceptional component structure and the marked rational eigenspace; existence remains open.
