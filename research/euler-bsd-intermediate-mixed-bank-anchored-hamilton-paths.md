# Move the Hamilton packing to the leaves plus a virtual anchor

[The shared-cycle construction](https://github.com/eliottcassidy2000/math/blob/0e037df8e377fee8d4760f9eae89fe7827105c23/research/gauss-bsd-intermediate-mixed-bank-shared-hamilton-cycles.md) attains the intermediate mixed triangle lower bound when (k−1)ceil(d/2)≤(d−1)floor((m−1)/2). Moving the packing to the leaves **plus one virtual vertex** improves the condition to
```
(k−1)ceil(d/2) ≤ (d−1)floor(m/2).
```
For m even this is a strict enlargement whenever the inequality across the extra slot changes, for example k=4,m=6,d=2. The exact minimum in this example is 42, versus the previous sharp sufficient condition m≥7. The general exact minimum here is d[binom(m,2)+binom(k,2)] and the previously constructed quaternionic label gap is unchanged.

## Construction and proof

Fix a common root a. On K_(m+1) with leaf vertices and a virtual vertex *, use floor(m/2) edge-disjoint Hamilton cycles by the Walecki construction (when m+1 is even, the cycles leave one matching). For m odd this is the same number of cycles as before; for m even it is one more. For completeness label ordinary vertices of an odd order 2s+1 by Z_(2s) plus ∞. For j=0,…,s−1 take the cyclic order
```
∞, j, j−1, j+1, j−2, j+2, …, j−(s−1), j+(s−1), j−s, ∞ .
```
The non-∞ edges have sums 2j−1 or 2j, and the two ∞ edges exhaust their endpoints across the cycles. This gives edge-disjoint cycles. For even m+1 one may instead use the shared-cycle construction unchanged.

Deal every cycle to d−1 of the k−1 nonanchor roots by the cyclic roster. Every root b gets at least c=ceil(d/2) cycles, of which designate exactly c. Read every triangle at a with a leaf pair. Whenever a cycle is dealt to b, read the triangles at b using the leaf edges in that cycle's projected Hamilton path (delete *). Every leaf pair not in the packed paths can be filled to d copies by arbitrary choices of d−1 roots other than a. Because the common original cycles are edge-disjoint there is no duplication at any b.

For each root pair (a,b), use as its d measured leaves the ends of b's c designated paths. These endpoints are all distinct because the original cycles use distinct edges at *. When d is odd, omit one of these 2c=d+1 leaves. Use arbitrary sets of d leaves for other root pairs. The same-shore count is exact.

Gauge the star at a to zero. For an assigned leaf edge ij, XOR of reports aij and bij gives u_b(i)+u_b(j). For a measured pair (a,b) at h, its raw report gives u_b(h), i.e. the virtual edge *h. For each b, these tests realize c edge-disjoint Hamilton cycles on the augmented set with at most one virtual edge deleted. Every cut crosses each cycle twice before deletion, hence at least d times after. For a particular b, the comparisons on separate virtual/real edges use disjoint raw reports. Thus d edge-disjoint paths from * to any leaf recover u_b under 2t+f<d, taking majority after discarding paths with erasures. All cross edges are now exact in this gauge. Each leaf edge and each root edge can then be recovered from its d reports by subtraction of known cross bits and majority. One same-shore flip gives distance exactly d, and the same-shore incidence argument proves minimality.

The key difference from the leaf-only packing is that the root-pair measurements already required by the counting lower bound serve as the missing end edges of the paths. Their leaf names can vary with the root pair; enforcing one common anchor set at that stage would leave this extra cycle unused. This is a finite signed-volume reconstruction result, not arithmetic point extraction.
