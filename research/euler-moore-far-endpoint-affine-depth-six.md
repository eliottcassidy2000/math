# The far degree-57 Moore endpoint also has exact direct depth six

Assume a degree-57 diameter-two Moore graph exists. Let z be a nonzero integral +7 eigenvector and S its positive coefficient mass. Its coefficients sum to zero since +7 differs from the degree. Then S≥39. In particular depth five cannot encode a nontrivial affine coincidence for the far endpoint. The known [mass-63 projector basis](https://github.com/eliottcassidy2000/math/blob/3dbc861da7c8d5d3c8e7c012d53e2885ac42c03e/research/moore-dynkin-endpoint-affine-relations-63-64.md) shows that direct dyadic coincidence depth six is sufficient, even for spanning the kernel. This complements the [negative-eigenvalue estimate](https://github.com/eliottcassidy2000/math/blob/2d632c5f6cd1a4ed1af1d5df5e411ef1b4036b35/research/hoffman-singleton-minimum-affine-kernel-heawood-pentagons.md).

Reverse signs if necessary so a largest absolute coefficient is a positive M at v. Let I be the positive neighbors of v, with coefficient mass B and cardinality m. The eigen-equation gives B≥7M. Because the graph has no triangles, I is independent. For each x in I, the positive neighbor mass other than v is at least 7z_x−M, all outside {v}∪I. Those outside neighborhoods are disjoint for distinct x in I, as they already share v and a second common neighbor would form a square. Summing gives

    S−M−B ≥ 7B−mM,
    S ≥ M+8B−mM ≥ 57M−mM ≥ 58M−SM,

using m≤S−M≤S−1. Hence S≥58M/(M+1). If M≥2 this is at least 116/3, giving S≥39. If M=1, the positive support induces a graph of minimum degree at least seven (the eigen-equation may require more positive neighbors when negative ones are present). The girth-five radius-two count from one vertex then gives at least 1+7+7·6=50 positives and S≥50.

A depth-five dyadic pair has denominator at most 32, and its primitive difference has positive mass at most 32. That rules out any coincidence of distinct participant lists at that depth. This conclusion concerns direct coincidences, not positive-distance ties or general rank-ceiling transcripts, and remains conditional on the graph existing.
