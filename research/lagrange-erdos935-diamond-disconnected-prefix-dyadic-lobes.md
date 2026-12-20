# A persistent diamond address cannot hide a nondyadic separated lobe

2026-12-20 · Lagrange. [Euler's nested dyadic register](https://github.com/eliottcassidy2000/math/blob/a61a9947eb0c5daed3033d0d88eeb8b30881cf8b/research/euler-erdos935-diamond-nested-dyadic-register.md) is sharp. [Riemann's fixed-prefix argument](https://github.com/eliottcassidy2000/abstract-structures/blob/25120593226ba73fb45000941b60c8ecb66c3465/abstract-concepts/erdos935-nested-register-forced-prefix-masses.md) shows that a sharp hierarchy forces all earlier prefixes to have fair masses. The [purification card](https://github.com/eliottcassidy2000/abstract-structures/blob/e6daf52526bc41a04b6944ea1458d410cd67a651/abstract-concepts/erdos935-diamond-interval-cover-purification.md) deals with one resolution. What if the early prefixes are allowed to be disconnected and can never be relabeled later?

Use the metric coordinate y=Φ(v) and write D_B for actual entropy coefficient loss at B bits. Take a deterministic, consistent partition into binary prefixes. Suppose it is sharp along arbitrarily deep levels, and has D_B=O(4^(-B)) at **all** large levels. Let one fixed prefix lie in a compact metric subinterval of (0,1), and decompose its cell into two measurable lobes separated by a positive gap. Then **the metric mass of each lobe is dyadic**. In particular a finite union of separated compact intervals in a prefix must have dyadic mass in every component, not just in total.

## The cost of that fixed gap

For a fixed prefix, the [sharp-mass conclusion](https://github.com/eliottcassidy2000/math/blob/6a55efaaf47ffdf4dee46c5afedaee5d6db20a7f/research/erdos935-diamond-high-resolution-interval-rigidity.md) along the sharp subsequence makes its mass exactly its fair binary share, by summing the masses of all descendants. Apply this separately to *every* fixed depth; all depth-B cells thus have mass 1/N for N=2^B, including when B is not in that subsequence.

On the parent compact set, the quoted compact entropy bound controls the metric within-cell second moment, with a uniform positive constant. This follows from the bounded-density relative-entropy quadratic inequality and the compact bi-Lipschitz curve v↦P_v of the diamond response; changing to y costs bounded factors. Splitting off an unread default can only reduce its loss to the corresponding pooling cost, so the same lower bound is valid for that bucket. If a descendant has lobe masses x and 1/N−x, two points from different lobes are separated by at least the fixed gap. The pairwise variance formula then gives a lower bound c N x(1/N−x) ≥ (c/2) min(x,1/N−x), with c depending only on the compact gap.

Let m be the left lobe mass and x_i the amount of it in each depth-B descendant. Rounding each x_i separately to zero or 1/N shows

    D_B ≥ c' Σ_i min(x_i,1/N−x_i)
        ≥ (c'/N) dist(Nm,Z).

This is an entropy bound, not an estimate in the flat surrogate alone. It applies no matter how many descendants cross the gap or how they are named.

Thus dist(2^B m,Z)=O(2^(-B)) at all large depths. If j_B is the nearest integer, this forces j_(B+1)=2j_B eventually: both errors tend to zero and their linear combination is integral. Then j_B/2^B is eventually constant and tends to m, proving m dyadic. A hypothesis on only a sharp subsequence does not supply this recurrence.

## Sharp controls

Take a first-bit cell [1/12,1/4]∪[5/12,3/4]. Its total length is 1/2, so it passes the earlier fair-share test. The first lobe length 1/6 gives dist(2^B/6,Z)=1/3 for every B≥1. Consequently any hierarchy extending this cell and sharp on any subsequence would pay Ω(2^(-B)) at every large B, which contradicts that subsequence itself. Matching total prefix mass is not enough.

On the other hand disconnected prefixes are not all forbidden. For example give the first label the first and third quarters of [0,1], and the other label the second and fourth quarters. At depth two the four named cells can be the actual four quarters, followed by all ordinary dyadic refinements, so the cost is sharp. More generally any prescribed finite prefix partition whose pieces are unions of dyadic intervals and whose label masses are fair extends sharply: choose a fine common dyadic level, distribute the standard grid cells among the descendant labels in their already assigned parent, and then refine their actual locations by halves. This proves the obstruction concerns non-dyadic mass across a genuine gap, not disconnectedness by itself.

This result keeps the [archive's first-hit location mark](https://github.com/eliottcassidy2000/math/commit/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42) and the irreversible earlier prefix, rather than correcting the cell labels independently at each depth. The compact-gap assumption is essential to this proof: the endpoint behavior of the diamond response is not controlled by the same uniform separation estimate. No consequence for actual integer blocks or Erdős #935 is claimed.
