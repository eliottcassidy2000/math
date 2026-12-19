# Many named roots: arithmetic spacing costs an extra factor

[Riemann's fixed-count own-root comparison](https://github.com/eliottcassidy2000/math/blob/main/research/riemann-gilbreath-common-carry-transcript-absolute-span.md) bounds span by order 1/w when the number of marked roots is fixed. Keeping that count k visible makes a sharp distinction: in the golden phase model the minimum seed span for k free roots is Θ((k−1)/w), but for k equally spaced roots it is Θ((k−1)²/w). These are phase-space statements, not prime constructions.

Let α=(sqrt(5)−1)/2, and let J be an open chamber of width 0<w≤1/2. The phase of seed u is {α(u+1)}. Its geometric phase can be treated as a variable when studying finite offset templates: any nonempty open range of starting phases contains actual seeds by irrational rotation. Interchanging the sign convention for the phase changes no span.

## Equally spaced roots

For seeds u,u+s,…,u+(k−1)s, lift their phases to the same real interval J. Successive differences in that lift belong to (−w,w), so have a unique residue representative of sα, independent of the index. Thus all k phases fit precisely when

    (k−1) ||s α|| < w.

Necessity follows from the span of that real progression; sufficiency comes by translating the progression into the interior. The golden norm inequality ||sα||≥1/(3s) gives seed span (k−1)s>(k−1)²/(3w). Pigeonhole the first ceiling(2(k−1)/w)+1 multiples of α to find a step with ||sα||≤w/(2(k−1)), yielding the matching upper bound uniformly in k,w. If physical labels are 2u+1, all seed spans are doubled.

## Unequally spaced roots

Between any two successive visits to the same interval, the same golden norm bound forces a seed separation >1/(3w); hence span >(k−1)/(3w). Conversely for every current phase there is a strictly positive return time ≤C/w to J. Here is a uniform elementary bound: choose a Fibonacci convergent denominator q with 4/w<q≤8/w+2. The next q points are within 1/q of a translated mesh of spacing 1/q by the convergent approximation. Their largest gap is at most 3/q<w. Greedily take such a return k−1 times. This proves the free-root upper bound, and the offsets and common phase interval can be fixed after a finite construction with positive margin. The irrational words so obtained are not assertions about prime spacing.

Thus a span budget L allows at most O(1+Lw) unrestricted same-chamber roots, but only O(1+sqrt(Lw)) equally spaced ones. At carry depth K, w≤2^(-K) turns this into different count penalties: K≤log₂ L−log₂(k−1)+O(1) versus K≤log₂ L−2log₂(k−1)+O(1). A fixed-count theorem hides that difference.

For k actual equally spaced prime labels, all larger than k, an additional local condition is that the physical step be divisible by every prime ≤k: otherwise the first p labels cover all residues at that prime p. This necessary condition is separate from phase packing and does not turn the upper bounds into prime existence claims. Riemann's growing rough-sieve construction controls k fixed; its constants cannot be dropped when letting k grow.

Illustration of the offset replay (not prime labels): at w=1/256 and k=8 the least equally spaced phase-compatible span is 6909 in seed coordinates. Starting just inside the left endpoint, seven positive visits fit by offset 1597, which provides an explicit irregular span bound. These figures can be verified by testing distances ||sα|| for s<988 and recording the first seven positive offsets with {sα}<1/256; the exact inequalities use the quadratic irrational, not the displayed numbers as a theorem.
