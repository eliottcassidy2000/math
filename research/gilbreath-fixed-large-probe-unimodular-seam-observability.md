# A fixed unimodular probe bank and exact two-boundary gluing for absolute-difference words

The [minimal streaming right-diagonal theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/3b4d09d89ddc0e4d9f55e53a/abstract-concepts/gilbreath-streaming-right-diagonal-minimal-all-caps.md) establishes pair separation with a tailored binary continuation. The [arbitrary strip two-boundary theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/4711ecc2e86b7aea72175cb79994c236810ce8a4/abstract-concepts/gilbreath-arbitrary-strip-exact-two-boundary-observability.md) distinguishes old state strips by large drives. Here we obtain a single fixed h-probe bank recovering every coordinate of a bounded streaming right-edge diagonal, by an exact integral Pascal matrix; this is a different observation problem from arbitrary strips. In the unrestricted probe setting its query count is asymptotically optimal even against adaptive probes.

## 1. Currying the exact state

For a finite integer word of length at least h, write d_i for its last height after i absolute-difference rows, i=0,...,h−1. Appending x, compute
  t_0=x, t_(i+1)=|t_i−d_i|, i=0,...,h−1.
Output t_h; the new h-dimensional state is (t_0,...,t_(h−1)). This is the already established exact right-boundary observer. It curries a word to its function on future appends, while retaining exactly the integer values needed for the next calculation.

If the old state coordinates are all <=H and x>hH, the whole update has no sign reversal: t_i=x−Σ_(j<i)d_j>0 and t_h=x−Σ d_j. Let L be the h-by-h strictly lower triangular matrix with all entries below its diagonal equal to 1. In this region the update and output are
  d_new = x 1 − L d,
  y = x − 1^T d.
Choose a fixed increasing probe list of length h, with each probe larger than h times the maximum of H and all previous probes (take the least such integer of any prescribed parity if desired). Every state coordinate after each update is bounded by the newest probe, so every one of these updates is linear simultaneously on the entire initial cap-H domain. Probes are unrestricted positive integers; they are not necessarily legal prime half-gaps or allowed if the drive itself is capped.

Compare the resulting outputs for d with the outputs for the zero reference state under the *same* probes. At time k=0,...,h−1 the signed output difference is
  delta y_k = (−1)^(k+1) 1^T L^k d.
The entry in column i of 1^T L^k equals binomial(h−1−i,k), counting strictly increasing chains above i in the matrix multiplication. Thus the h-by-h observation matrix is a reflected triangular Pascal matrix (up to signs). Its determinant is ±1. Recover d by backward substitution starting with k=h−1, which directly reads d_0 up to sign. This is an exact, fixed, nonadaptive, integral tomography bank for *all* bounded states, not merely a probe chosen after knowing which two states differ.

It also gives the exact lattice comparison for two marked right boundaries: all h measured output differences vanish iff their full integral diagonal difference vanishes, and no scaling denominator or saturation defect occurs in the inversion. Reduction mod any integer commutes with this inverse of the integer matrix, provided the large-probe sign chamber is fixed before reduction.

### Minimal query count for sufficiently large cap

For fixed h and a supplied height bound H, the actual attained state count is at least (floor(H/2^(h−1))+1)^h. Indeed any nonnegative d_i<=floor(H/2^(h−1)) is realized by the original h-letter word with entries, from right to left, a_(h−1−j)=Σ_(i<=j) binomial(j,i)d_i. These values lie in [0,H]; all adjacent differences have the prescribed sign and the right diagonal is d. Thus the count grows as a positive constant times H^h.

For any fixed previous observation history (including adaptively selected arbitrary-size probes), differences of the next scalar output between two initial words are bounded by 2^h H. This is the absolute-difference Lipschitz inequality along the depth-h Pascal stencil; future probes in the compared histories are identical on that branch and contribute zero difference. Therefore at most 2^h H+1 distinct integer outputs exist per query node, regardless of how huge the chosen probe is. A tree with m<h output queries has at most (2^h H+1)^m leaves. For every fixed h and sufficiently large H this is strictly smaller than the number of attained states. Thus h outputs are necessary in the worst case for sufficiently large H, even adaptively, and the fixed bank above is optimal in that regime. This does not claim sharpness for small H or when probing restrictions are imposed.

## 2. The pair-of-pants seam is an exact two-boundary composition

Take two words U,V of lengths at least h. Let d_r be the right boundary of U and e_r the left boundary of V at row r. The cross-join row of their concatenation at depth r has exactly r entries if r<=h, one for each length-(r+1) interval crossing the join. Starting C_0 as the empty word, the complete cross row is recursively
  C_r = absdiff( d_(r−1), C_(r−1), e_(r−1) ).
At r=1 this is just |d_0−e_0|. Induction on the row gives the formula because every cross output takes its two parents from the preceding cross row or immediately adjacent fixed boundary. Thus all cross cells to any chosen depth are computed from the two integer boundaries, not the interior of either word. Short words use the corresponding truncated boundaries and their whole cross region.

One can regard this as a pair-of-pants operation on boundary functions: both words carry their left/right integral diagonals and a length, and their join has its interior cross tensor determined by the touching boundaries. Different bracketings give the same literal fold of the same concatenated word, so the associated coherence diagram (including the five-bracketing pentagon) commutes exactly when all needed touching boundary values are retained. This is an associativity identity of actual integer words, not an assertion that a metric cost or height bound is independent of brackets after information has been discarded.

## 3. Test and relevance to the wheel language

Example h=3, d=(2,5,7) with common H=7. Use probes32,128,512. Relative to the zero-state reference, the three output differences are -14,9,-2, since the rows of the Pascal matrix are (1,1,1), (2,1,0), (1,0,0), with alternating signs. Invert: d0=2, d1=9−4=5, d2=14−7=7. The orientation of every absolute comparison is fixed by the large probe bound. This provides a direct check of the integral seam.

Euler's [layered wheel language](https://github.com/eliottcassidy2000/math/blob/788c8cf1271b75f1134dad471560f2eb21e7f560/research/gilbreath-two-anchor-wheel-3109-layered-language.md) and our [dynamic seam coalescence](https://github.com/eliottcassidy2000/math/blob/e49a1084f41e5e998ee520c3395eb2efc74886a6/research/gilbreath-wheel-dynamic-state-coalescence-3203.md) use a one-step previous-letter boundary and exact residual language. The h-step diagonal and two-boundary formula give the corresponding all-depth curried interface. They explain why merging by an interior marginal can lose an interaction, while joining along a literal marked seam is exact. Pairwise output equality can be certified by a large common probe bank in the abstract model; these artificial probes are not allowed responses of actual prime gaps, so this improves the structural dictionary and not the infinite prime-side theorem. In particular it does not reconstruct the arithmetic height inequality for an absolute shtuka merely by invoking the pentagon.
