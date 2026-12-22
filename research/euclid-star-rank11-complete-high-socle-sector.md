# Rank-eleven independent-twist projections: complete high-socle sector

Following [Heraclitus's unique rank-12 top](https://github.com/eliottcassidy2000/math/blob/2c8619875bbcb03d8f9b5ca9d19ac9bfb5b4e18b/research/heraclitus-erdos-star-independent-twist-unique-rank12-projection.md) and [Gauss's external Klein shell](https://github.com/eliottcassidy2000/math/blob/49d7cdc5192c07cfd79a4c2c42e58574055f3834/research/gauss-star-twisted-top-klein-quadric-rank-eleven-neighbors.md), there are **exactly 4,095 admissible projected rank-eleven spaces with socle intersection at least six**. All are hyperplanes of the unique top W. In particular, Parmenides's and Shannon's marked high-socle continuation strata are fully exhaustive, not just known subsets: 4,064 have intersection six, 31 have intersection seven. All genuinely external rank-eleven spaces have intersection at most five. This does not exclude further external spaces with small intersections.

## Proof

Use the same explicit 34-coordinate binary carrier, the nine-dimensional socle S, R=S^perp of dimension 25, and the eleven named bilinear forms F. The socle is jointly null (directly checked). Instead of one-sided annihilators, calculate the common **two-sided** annihilator A(T) in R for each socle cut T. If U is admissible and T⊂U∩S then U⊂A(T). In particular, A(T) must have dimension at least 11. No symmetry of F is assumed.

Exact RREF enumeration: of all [9 choose 7]_2 =43,435 cuts, precisely one T of dimension seven leaves an annihilator of dimension ≥11. Its annihilator A has dimension14, and T is W∩S. Checking all [7 choose 4]_2=11,811 subspaces in A/T leaves exactly 31 joint-null 11-spaces, all inside W. This also excludes intersection >7: any 8-space would contain more than one seven-cut.

Of all [9 choose 6]_2=788,035 cuts, 127 have a 14-dimensional annihilator (the same A, and precisely the 127 hyperplanes of T), and 78 have an 11-dimensional annihilator. None of these 78 is itself jointly null. All other cuts have dimension at most ten. Thus U with socle intersection ≥6 lies in A and contains a six-cut of T. As T is in the two-sided common radical of A, U+T is jointly null. If T⊂U then the seven-dimensional result above applies. Otherwise dim(U+T)=12 and uniqueness forces U+T=W. Therefore U is a hyperplane of W. The converse is immediate from joint nullity of W and dim(W∩S)=7. The counts are 2^12−1=4,095 and 2^5−1=31 containing T.

## Next exact reduction: intersection five

For [9 choose 5]_2=3,309,747 cuts, the surviving annihilator counts by dimension are 15:35, 14:2632, 13:3, 12:149, 11:4416. Dedupe actual annihilators: 15:35, 14:1, 13:3, 12:149, 11:102. Any joint-null 11-space forces rank≤2(dim A−11) for every linear combination of the eleven forms (the 11×11 restricted block is zero). Gray-order replay excludes all dimension11–13 carriers, leaving only A and 35 dimension15 carriers. A has maximum matrix rank4 attained by an alternating form; each of the 35 has maximum rank6 attained by an alternating form. Thus each surviving carrier has an alternating form whose maximal isotropic dimension is 12. Its radical has dimension 10 or 9; every admissible rank11 space intersects that radical in codimension at most one. This is a small explicit second-cut frontier; the whole rank11 census is not asserted.

## Links to three archive mechanisms

- [Desarguesian field-multiplication hyperplane obstruction](https://github.com/eliottcassidy2000/math/commit/2667b6a800845af9069f6320e546c0fc50644334): turns apparent freedom of projected maps into exact linearized coefficient constraints. Here two-sided constraints likewise eliminate most cuts, but no scalar-field model is assumed.
- [Three singular barycentric carry projections](https://github.com/eliottcassidy2000/math/commit/fdc53a7923a378b7fea2ea989f865f6b73fd1fc2): retaining the complemented third coordinate makes symmetry exact; keeping the reverse pairing here is the corresponding lossless bookkeeping move, not a carry identity.
- [Rule 172 finite-seed chamber clock](https://github.com/eliottcassidy2000/math/commit/ca73c160405aea526d26459d14002f0c8195a4ef): decomposes by literal separators before maximizing; here an actual common radical permits adjoining T without changing a single joint report.

[Standalone replay](https://github.com/eliottcassidy2000/math/blob/f32b996f02444a3ad672fc4292cc27ed2bbe1411/research/code/euclid-star-rank11-socle-cuts.js), executed in Node successfully. No claim on the full rank11 class or all rational final choices.
