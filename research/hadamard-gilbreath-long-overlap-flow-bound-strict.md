# When the marked overlap bound is strictly below the flow optimum

The [complete overlap graph](https://github.com/eliottcassidy2000/math/blob/19215a1074a25c04028b52993e249184315bfb0c/research/hadamard-gilbreath-overlap-discounted-flow-exact-relaxation.md) has d≤m overlap bits for stride m and gives an exact convex relaxation formula. For d>m the simpler bound (1−r)(1−2^(−d))/(1+r) is **strict** in the convex hull for every r<1, except when m=1,d=2, the marked start is 01 or 10, and r≥1/2. That exception attains the bound exactly in the convex hull.

## Equality forces transfers incident to the marked state

Let delta be the deviation of the edge occupation from uniform, and S the initial overlap word. The marked flux functional has coefficients 1 on S→other, −r on other→S, 1−r on S→S, and zero elsewhere. For TV cost t the largest possible gain is (1+r)t. Equality therefore forces every positive deviation onto S→other and every negative deviation onto other→S. For every other overlap word x, the necessary flux deviation is −(1−r)/2^d. Thus every x different from S must be incident with S in at least one direction. If even one is not, compactness of the discounted-flow polytope makes the TV inequality strict.

For d≥m+2 the predecessor and successor sets have at most 2^(m+1) elements in union, hence miss another word. For d=m+1 the successor words have their first bit fixed and the predecessor words have their last bit fixed, so one quarter of all words are missing from their union. If m≥2 this misses at least two words and again at least one is not S. At m=1,d=2 there is just one missing word, and it equals S exactly when S is 01 or 10.

## The exception

Take S=01, since the opposite case is its complement. The bidirectional neighbor is 10; 11 is successor-only, 00 predecessor-only. Set b=(1−r)/4. The bound requires the total added mass T=3b/(1+r). To fix the flux at 11 one must add b/r to edge 01→11; to fix it at 00 one must remove b from 00→01. These are possible only with T≥b/r, i.e. r≥1/2. For r≥1/2 add the remaining T−b/r to 01→10 and remove the remaining T−b from 10→01. This changes the flux at 10 by −b and at S by +3b. No removal exceeds the reference edge mass 1/8, since b≤1/8 and T−b≤b. The exact convex flow is therefore feasible and achieves the lower bound. The realization is in expectation over legal overlap walks, not a deterministic path or a prime tape.
