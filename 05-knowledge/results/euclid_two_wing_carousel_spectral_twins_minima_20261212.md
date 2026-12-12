# Laplacian seam twins inside the two-wing Rule 30 age

The [weighted carousel reversal theorem](https://github.com/eliottcassidy2000/math/commit/ba3ef8650f58c02dda75e04ad43d6132aeec029e) and the [triangle seam twins](https://github.com/eliottcassidy2000/math/commit/49c6e95aafea4023f1141fbf1610ced257e503ae) give a two-wing question. A triangle seam cannot produce nonisomorphic Laplacian twins in the two-transitive-part class. A five-slot carousel can: **the minimum is 10 vertices, or 11 if the order must be odd, among all two-wing carousel substitutions whose reversal twins must be neither isomorphic nor converses.** Both examples share score multisets and every spanning ordered path-cover count.

The bare single-seed Rule 30 fold has [exactly the finite age of all two-transitive-part tournaments](https://app.slack.com/archives/C0CR5PHT4LR/p1796988415697019). Hence these are actual finite induced motifs of the physical infinite fold. This does not say that they are entire physical rows or adjacent stages of that fold.

## Classification in two wings

In any regular nontrivial tournament every arc is in a directed triangle: otherwise for u→v, every out-neighbor of v would also be an out-neighbor of u other than v, contradicting equal outdegrees. If two substituted children contain a directed triangle, each uses both colors in any partition into transitive parts. A third child forming an outer directed triangle with those two would then complete a monochromatic directed triangle using any of its vertices. So at most one child Z may be nontransitive. Conversely, in a carousel the in- and out-neighborhoods of Z's slot are both transitive. Color those two groups differently and put one transitive part of Z with each. This gives two transitive parts whenever Z has two.

Replace Z by its transitive baseline of the same size. All-transitive blowups of the carousel are cospectral under outer reversal by the weighted carousel theorem. Let F be the finite signed spectral multiset difference of the outgoing Laplacian of Z minus that of its transitive baseline (zeros included or removed identically). The changed spectrum relative to the baseline is F shifted by the weighted outdegree d of its slot. In the opposite orientation it shifts by the incoming weight d'. Its mass and first moment are zero. Its second moment is −2 times the cyclic-triangle count of Z: trace L² is the sum of squared degrees, and the sum of binom(outdegree,2) counts all transitive triples. Thus the cubic difference between the two full Laplacians is −6(d−d') times the cyclic-triangle count of Z, with sign fixed by comparing d before d'. In particular when Z is nontransitive, the two sides are cospectral **exactly when d=d'**. If all children are transitive, reversal gives the global converse directly.

For the corresponding score assertion, on a carousel with 2r+1 slots the original score intervals for transitive children are [d_i,d_i+n_i−1]. Reversal sends d_i to d_(i+r), and d_i+n_i=N−d_(i+r). Thus both left and right endpoint multisets agree under reversal and so do their score multisets. The defect from replacing the transitive child by Z is then translated by the same d=d', preserving scores. For spanning path covers, reverse the order of the maximal same-child runs in each directed path, preserving their internal direction. This involution preserves the path lengths and makes every inter-child step legal with the reversed seam.

## Minimum and examples

A carousel is prime as a skeleton: a proper module with at least two vertices is contained in an in- or out-neighborhood of an outside vertex, so would be transitive, but its different internal degrees would contradict regularity. In the blowup its maximal proper modules are exactly the children. Indeed any module meeting several children projects to a skeleton module, so it would have to meet all children; an omitted vertex would then see both directions to the module. Accordingly an isomorphism must identify the unique nontransitive child and act on the marked carousel quotient.

If Z is self-converse, the seam-reversed pair are converses; nonconverse twins therefore need |Z|≥4. For the triangle skeleton the condition d=d' gives equal transitive child sizes, and swapping them realizes the reversal isomorphism. With at least five slots, each half around Z has r≥2 transitive children and the common half-size is at least r. If it equals r all those children are singletons and the reflection about Z gives an isomorphism. The least nonisomorphic case therefore needs at least six other vertices (three in each half), giving 10 total, or 11 total at odd order.

To attain both bounds use the directed five-slot carousel, at positions (0,1,2,3,4), with child sizes (m,1,2,1,2). At 0 put Z=C₃→Tr_(m−3), with m=4 or 5, and all other children are transitive. The two half sizes are both 3. Reflection fixing 0 is the only quotient anti-isomorphism fixing the marked slot: its action on each linearly ordered neighborhood is forced. It swaps slots 1 and 4, whose sizes differ. Therefore the two orientations are not isomorphic. They are not converses since Z has a sink but no source, so cannot be identified with its converse.

Exact independent matrix and Hamilton subset enumeration gives:
```
order  scores                              Hamilton paths (each)
10     3,3,3,4,5,5,5,5,6,6                 10083
11     3,3,3,4,4,6,6,6,6,7,7               35583
```
The ten-vertex quotient-plus-internal characteristic coefficients (descending degree) are 1, -45, 905, -10674, 81331, -414895, 1415783, -3113134, 3998240, -2282592, 0 on both sides. At odd order the counts and Laplacian polynomial likewise agree exactly.
