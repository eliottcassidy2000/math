# A sharp error-correcting code from marked clique-degree readings

Fix k parts and the first d power sums (equivalently the first d clique counts), with 1≤d<k. Put h=k−d. Encode the graph by its k−1 maximum proper clique-degree readings, equivalently its k−1 sorted prefix sums since the total is fixed. [Any h of these readings reconstruct the parts](https://github.com/eliottcassidy2000/math/commit/ca7253029b208a94ecef4cb01dfa41b990807899).

**Exact minimum distance.** Distinct codewords in any such moment fiber differ on at least d coordinates. In the real model this is sharp in every fiber containing a strictly ordered profile of positive, interior weights. More strongly, for any prescribed coordinate set of size d there are two arbitrarily nearby profiles in that fiber that disagree on exactly that set of coordinates.

The lower distance is immediate: at most h−1 coordinates can agree. For sharpness, fix h−1 desired agreement coordinates and choose one more cut j. The map from the k ordered weights to d moments plus these h cuts is locally invertible at every strictly ordered positive point. To see this exactly, use cumulative sums as coordinates. Fix the total and marked prefixes. For each of the d−1 remaining prefix coordinates i, varying it changes x_i by +1 and x_(i+1) by −1 in the derivative. The moment derivative in degree l=2,…,d is
```
l(x_i^(l−1)−x_(i+1)^(l−1)) = −l(l−1)∫_[x_i,x_(i+1)] t^(l−2) dt .
```
After deleting the nonzero row factors, the determinant is the integral of the positive Vandermonde over the d−1 disjoint, rank-ordered intervals. It is strictly positive; for d=1 the matrix is empty. Now vary only cut j in the local inverse, leaving all d moments and the h−1 other cuts fixed. Every other cut outside the agreement set must change by uniqueness from any h matching cuts. This realizes any prescribed size-d error support. The upper sharpness uses real weights; for integer parts only the lower bound is asserted.

**Decode erasures, arbitrary errors, and small noise separately.** Let s degree readings be erased and at most e be arbitrarily corrupted. There is unique exact recovery when 2e+s<d: any two candidates would both be right on at least k−1−s−2e≥h of the same coordinates. One finite decoder is to solve against all h-subsets of the unerased coordinates and choose the consistent candidate with the most matches. The sharp real distance also gives indistinguishable received words when 2e+s≥d, by erasing and splitting the support of a minimal-distance pair. If there are h+e or more unerased coordinates, the list size with e permitted corruptions is at most
```
binom(k−1−s,h) / binom(k−1−s−e,h),
```
because a matching h-subset belongs to at most one candidate and each candidate owns at least the denominator many.

Finally suppose each trusted cut can itself have error δ, and the d retained moments also have error δ. Under 2e+s<d two admissible candidate profiles have at least h common near-matching cuts and all moments agree to 2δ. Apply the [convex prefix repair and moment stability](https://github.com/eliottcassidy2000/math/commit/a19113a87ab99116ee135ad73418d5b0eefd6234) on just that subset. All candidates lie within O_k(δ^(1/d)) of one another in total part displacement. If d=1 the statement is simply direct differencing of the complete prefix list. Thus a fixed count of missing or adversarial readings and small noise on the others need not be conflated. This code is on multipartite summaries; it does not prove the extremal limits in #600.
