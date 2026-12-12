# Dyadic extinction codes have nested optimal supports at every rank

Let \(C(n,t)\) consist of mark patterns in a ternary zero run of length \(n\) that disappear by row \(t\), without timed interventions. Write \(d_r(n,t)\) for the least support size of an \(r\)-dimensional subspace of that code, with \(d_0=0\). The [generalized-weight formula](https://github.com/eliottcassidy2000/math/blob/cb5937cf74ffe8548d1dab1e9a118c78eeb7ccfb/05-knowledge/results/hardy_gilbreath_extinction_generalized_weights_and_support_dimension_20261212.md) expresses these quantities by unions of Pascal columns. At dyadic \(n\), the entire list and a single **nested chain of optimizing supports** can instead be computed in \(O(n)\) arithmetic operations.

Thus one ordering of the \(n\) sites works for every number of independent disappearing patterns: the first \(d_r\) sites in that ordering support an optimal \(r\)-dimensional space. This is an extremal support calculation, distinct from [Ramanujan's probability and weighted-word enumerators](https://github.com/eliottcassidy2000/math/commit/90c070f2685022c1c8875ec5b77fbfc815535a2d).

## Exact optimization on two halves

Write \(n=2P\). If \(t\le P\), the code repeats its two halves, so \(d_r(n,t)=2d_r(P,t)\); duplicate the smaller optimizing supports.

If \(t>P\), put \(q=t-P\) and write \(d_j=d_j(P,q)\). A word is \((u,u+v)\) with \(u\) arbitrary on \(P\) sites, \(v\in C(P,q)\). Group the two coordinates with the same low index into a pair. Selecting one coordinate in a pair allows that component of \(v\) but leaves no independent \(u\) dimension; selecting both adds one independent dimension. Consequently
\[
 d_r(n,t)=\min_{\max(0,r-P)\le j\le\min(r,q)}
           \bigl(r-j+\max\{r-j,d_j\}\bigr).
\]
For the lower bound, project an \(r\)-dimensional space to the \(v\)-space. If the image dimension is \(j\), at least \(d_j\) pairs are used; at least \(r-j\) pairs require both sites because the kernel has dimension \(r-j\). Count one site per used pair and one per doubled pair. For attainment, take a minimizing \(v\)-support of size \(d_j\) and enlarge it to \(\max(d_j,r-j)\) pairs. On that set choose one allowed site per pair, and double any \(r-j\) pairs. The support-dimension count gives dimension at least \(r\), which suffices for the minimum.

## One sweep, one ordering

Let \(w_j=d_j+j\). For a linear code the generalized weights grow by at least one at each step: the kernel of a nonzero coordinate on an \(r\)-space drops the dimension by one and loses at least that coordinate of support. Hence \(w_j\) increases by at least two.

Write \(F_r(j)=r-j+\max(r-j,d_j)\). The adjacent difference \(F_r(j+1)-F_r(j)\) is nonnegative when \(r\le w_j\), is \(w_{j+1}-r-2\) when \(w_j<r<w_{j+1}\), and is \(-2\) for \(r\ge w_{j+1}\). Thus the smallest minimizing index is the largest \(j\) with \(w_j\le r+1\), clamped to the displayed admissible interval. A single pointer gives all these indices. Moreover \(j(r)\) rises by either zero or one as \(r\) increases by one: the thresholds differ by at least two and both feasible endpoints have steps at most one. So the two required pair counts \(r-j(r)\) and \(\max(d_{j(r)},r-j(r))\) are both nondecreasing.

By induction choose the child ordering in which an optimal \(j\)-support is the prefix of length \(d_j\). In that same order, use the first \(\max(d_j,r-j)\) pairs and double the first \(r-j\) pairs. The resulting sets are nested since the two lengths are nondecreasing. Equivalently record an output site when it is first purchased. The full code uses all sites (it contains the constant nonzero word), so this is a full ordering for \(t>0\). Each recursive call halves \(n\), and the work at a level is linear in its length. No enumeration of subspaces or subsets of columns is required.

All 217 generalized weights for dyadic lengths through 16 were compared with exhaustive minimization over 1,050,698 site-support cases, and the constructed nested supports were verified at each rank. This result is for the unforced ternary zero-run model; it is neither a marked-fold result nor a binary-entry theorem for the prime triangle.
