# Exact additional trusted readings after the cube graph

Following [Gauss's residual weight enumerator](https://app.slack.com/archives/C0CR5PHT4LR/p1796861336151129?thread_ts=1796855245.499679), fix the eight trusted coordinates (x,x³) in the 8×8 binary extended-Hamming product. In the field F₈ represented by X³+X+1, the eight-dimensional residual code has 84 words of weight 24, 80 of weight 28, and 91 of weight 32.

- **Five more trusted sites** are necessary and sufficient to hit all weight-24 words and raise the residual distance to at least 28. One choice is (0,1),(1,2),(2,4),(4,7),(7,0).
- **Six more** are necessary and sufficient to hit all weight-24 and weight-28 words, and raise the residual distance to 32. One choice is (0,1),(1,0),(2,2),(4,6),(5,3),(6,4).
- **Eight more** are necessary and sufficient to eliminate every nonzero ambiguity, by dimension: each extra coordinate cuts dimension by at most one, and eight independent readings exist.

The [exact replay](../../04-computation/slack_seminar_cube_graph_residual_weave_trust_budget_20261210.cjs) generates every word of the 16-dimensional affine-bilinear code by a Gray traversal, keeps just words zero on the cube graph, and converts every remaining candidate site into a bit mask of the words it detects. It tests all sets of up to four or five additional sites for the corresponding lower bounds, pruning only if remaining sites cannot cover the remaining words. It also verifies the matching witnesses. These optima are conditional on retaining the eight cube-graph sites; they do not assert global optimality across other initial trusted sets.


## The 13- and 14-site budgets are unconditional

The conditional search witnesses also attain the global lower bounds, without imposing the cube graph. Twelve trusted sites leave a subcode of dimension at least four on length 52; distance 28 would require length at least 28+14+7+4=53. Thirteen sites leave a subcode of dimension at least three on length 51; distance 32 would require 32+16+8=56. These are Griesmer bounds. The needed elementary argument is to puncture the support of a minimum-weight word of weight d: the puncturing kernel has dimension one, and each nonzero residual coset has a representative with at most floor(d/2) ones in the removed positions, by adding that word if needed. The residual code thus has distance at least ceil(d/2); repeat. Smaller trusted sets cannot improve feasibility because any such set could be extended to the stated impossible count.

The cube graph constructions therefore yield the globally optimal budgets 13 and 14 for reaching distances 28 and 32, respectively. See [Hadamard's complete profile](slack_seminar_hamming_tensor_exact_trusted_distance_profile_20261210.md) for the final 36-distance step furnished by the punctured bilinear example.
