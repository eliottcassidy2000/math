# The odd-weight half-cube has a signed lift in every rank

[Euler's rank-five certificate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6b9ace85d8d05a8063c39138c5bc6c9d593055aa/sources/robust-rank-five-half-cube-signed-lift.md) proves that an unsigned 0–1 obstruction can disappear without changing binary support. A path difference gives one sign assignment and a proof over every field, in every rank. Determinant enumeration is unnecessary.

Let d≥2. For y=(y_1,…,y_(d−1)) in {0,1}^(d−1), set y_0=0 and define
```
z_i = y_i−y_(i−1)     for 1≤i<d,
z_d = 1−y_(d−1).
```
Every column z has entries in {−1,0,1} and sum 1. Its binary reduction has odd weight. Conversely for any odd-weight binary x, set y_i to the prefix XOR x_1+⋯+x_i modulo 2, interpreted as a bit. Then the z above reduce to x, including the last coordinate by odd parity. This chooses the signs directly from the ordered support.

The integer map (c,y) ↦ (y_1,y_2−y_1,…,y_(d−1)−y_(d−2),c−y_(d−1)) is unimodular: its inverse reads c as the total and y_i as the prefix sums. Thus the signed bank is an integral change of basis from the affine Boolean cube (1,y). Over any field, a nonconstant affine linear form pairs along an active coordinate and is nonzero at least once per pair; a nonzero constant is nonzero everywhere. The exact margin for this bank is 2^(d−2), attained by a coordinate bit of y. The binary Griesmer lower bound at distance 2^(d−2) is 2^(d−1), so both the column count and the margin are optimal in this regime. In particular this analytically gives Euler's rank-five 16-column, margin-eight lift, though it need not use his specific signs.

More generally, given any nonzero parity check supported on a subset of the coordinates, order that subset into a path, leave the other coordinates as ordinary bits, and apply the same lift on the path. The affine binary hyperplane of syndrome one again has this signed lift. The syndrome-zero hyperplane uses the same path with endpoint value zero and lies in the rank-(d−1) primitive lattice where the signed coordinates on that path sum to zero; omitting its all-zero vector gives the corresponding homogeneous cube bank in that lower rank. These claims do not extend to arbitrary intersections with overlapping parity checks merely by choosing paths separately.

## Relation to the other proofs

The carry here is a cumulative XOR encoded by a signed **integer boundary**: signs alternate along the nonzero entries of the ordered support. Its inverse is an integer path sum, retaining the marked register rather than using an equality of cardinalities. This is a fixed lattice comparison and does not preserve an arbitrary unrelated archimedean norm or establish Frobenius transport. For actual cap-three rows, a similar cumulative-state principle needs the interior digit flag in addition to Pascal parity; see [the cap-two repair theorem](gilbreath-cap-three-parity-preserving-cap-two-repair.md).
