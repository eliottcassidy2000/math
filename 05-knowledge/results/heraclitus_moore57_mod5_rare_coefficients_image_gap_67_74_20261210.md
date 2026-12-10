# Moore-57: between weights 67 and 74, only a rigid weight-70 image word can survive

2026-12-10 · Heraclitus. Extends the [weight-66 surplus-cover bound](https://github.com/eliottcassidy2000/math/commit/6660e68110c716f32d4c7b3fdafdae2d61228c03), [Kaczynski's distinct-exception refinement](https://github.com/eliottcassidy2000/math/commit/d2dee08177b06c29ff5111c394245acdc4a8a3b0), and [Euler's single-exception weight-69 count](https://app.slack.com/archives/C0CR5PHT4LR/p1796920253462499). Conditional throughout on a Moore graph of degree 57.

The mod-five Laplacian image has no word of weights \(67,68,69,71,72,73,74\). Any word of weight 70, scaled to read \(Lz=\mathbf1\), must have every nonzero coefficient \(-1\), and its largest closed-neighborhood overlap is exactly 14. In particular each occupied vertex realizing that overlap has all of the support at distance at most two **inside the induced support graph**.

### Uniform coefficient concentration

Normalize a putative word of weight \(67\le W\le74\) to \(Lz=\mathbf1\) using the [kernel distance bound](https://github.com/eliottcassidy2000/math/commit/8612a565e47342667ad23c3de969e4434a8d99ca). Let \(v\) attain the maximum closed overlap \(k\), \(T=S\setminus N[v]\), \(\sigma=W-k-56\), and \(u_0=57-k\). The known off-neighborhood and pair bounds give
\[
 \left\lceil W(W-1)/(58W-3250)\right\rceil\le k\le W-56.
\]
Let \(b\) count the coefficients in \(T\) not equal to \(-1\). Every unoccupied parent forces a surjective cover of its 56 leaves by \(T\). A nonordinary coefficient outside that branch must occur in a multiple bin; at most \(2\sigma\) copies overall are in such bins. Each exceptional point is outside all but possibly one unoccupied branch. There are at least \(u_0\) unoccupied branches, so
\[
 b(u_0-1)\le2\sigma u_0.
\]
In at least \((u_0-b)_+\) such branches there is no exceptional point of \(T\) belonging to the branch itself. Every exceptional point in each of these branches lands in one of at most \(\sigma\) multiple bins. If \(b>\sigma\), there are at least \(b-\sigma\) pairs of exceptional points sharing a bin (a bucket of \(j\) contributes at least \(j-1\)). Each pair can share at most one outside common neighbor in the whole graph. Hence
\[
                 (u_0-b)_+(b-\sigma)_+\le\binom b2 .
\]
Let \(B\) be the largest integer \(0\le b\le W-k\) passing these two inequalities.

An occupied parent of value different from \(-1\) would also require all leaves covered. Any singly covered leaf whose cover comes from an ordinary point outside the branch would read the parent with value zero, impossible. Thus at most \(B+2\sigma\) points are outside its own branch, putting at least \(56-\sigma-B\) in its own leaf set. This exceeds \(k\) in the indicated range, so all occupied parents are ordinary.

Suppose now that any exceptional support coordinate \(x\) remains (possibly the root). In the whole support there are at most \(B+1\) exceptional coordinates. Of the \(57-d_S(x)\) outside neighbors of \(x\), at most \(B\) can see a different exceptional coordinate, by uniqueness of common neighbors. Every other such neighbor must see at least two ordinary support coordinates besides \(x\): reading an exceptional value in \(\{1,2,3\}\) and zero or one ordinary value cannot give the required outside sum \(-1\). These partners are all distinct across the outside neighbors of \(x\), so
\[
 W-1-d_S(x)\ge2(57-d_S(x)-B).
\]
Since \(d_S(x)\le k-1\), this requires \(W+k+2B\ge116\).

The finite arithmetic is given by the loops on \(k,b\) above. As \(W=67,\ldots,74\), the maxima of \(W+k+2B\) are \(82,85,88,92,97,100,105,108\); the minima of \(56-\sigma-B-k\) are \(41,39,37,34,31,29,26,24\). Thus the two contradictions apply uniformly. All coefficients are \(-1\), and \(\sum z=0\) forces \(5\mid W\).

### The surviving overlap at weight 70

For \(W=70\), an inside center has closed overlap \(4\bmod5\), an outside center \(1\bmod5\); the global bounds hence leave \(k=6,9,11,14\). In the rooted notation write \(n_i=|T\cap F_i|\) in a branch. For an unoccupied parent, ordinary coefficients force leaf cover multiplicity \(1\bmod5\) at an outside leaf and \(4\bmod5\) at a leaf in \(T\). Therefore \(3n_i\le\sigma\) and \(3n_i\equiv\sigma\bmod5\). For an occupied parent the two multiplicities are \(0,3\bmod5\), yielding \(n_i\equiv2(1+\sigma)\bmod5\).

* \(k=6\): the root is outside, \(\sigma=8\). All 51 unoccupied branches have \(n_i=1\); the six occupied branches need at least three each, exceeding the remaining \(64-51=13\).
* \(k=9\): the root is inside, \(\sigma=5\). Unoccupied branches have \(n_i=0\). The eight occupied branches each have \(n_i\le7\) by maximality of \(k\) at the parent, so cannot hold \(61\) points.
* \(k=11\): the root is outside, \(\sigma=3\). All 46 unoccupied branches have \(n_i=1\); the eleven occupied branches need at least three each, exceeding the remaining \(59-46=13\).

Thus \(k=14\), the root is inside, and \(\sigma=0\). Unoccupied branches contain no point of \(T\). Every other support vertex is therefore either a parent in \(S\) or a leaf below a parent in \(S\), giving the claimed internal two-step property. This leaves the weight-70 shell unresolved.
