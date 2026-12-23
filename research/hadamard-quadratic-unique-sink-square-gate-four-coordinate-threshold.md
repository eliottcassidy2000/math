# Quadratic cube orientations: exact 2-face gate and first nonuniform dimension

23 December 2026, pure mathematical pass 168. [Source README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000168-unique-sink-query-lower-bound/README.md) supplies the general unique-sink orientation question. We study a separate deterministic finite family, not the source's query lower-bound construction.

Let f(x)=sum a_i x_i + sum_{i<j} b_ij x_i x_j on the Boolean cube, real coefficients and no equal adjacent values. Orient each edge toward lower f. A coordinate is called uniform if all its parallel edges point toward the same bit value. A cube orientation is USO if every nonempty face has exactly one sink.

## 1. Local gates exactly characterize the full orientation

In any finite acyclic cube orientation, uniqueness of sinks on every square is equivalent to USO. Indeed any two outgoing edges at a vertex belong to a square. Both successors have a directed path to its unique sink because the square restriction is acyclic. This is local confluence; termination gives full confluence (induct on the maximum remaining directed-path length). Every vertex therefore has a unique reachable sink. The endpoints of each edge share that sink, and the underlying graph is connected. Repeat this argument on every subcube.

For quadratic f, fix all coordinates except i,j. Set A=a_i+sum_{k notin {i,j}}b_ik x_k, B=a_j+sum b_jk x_k, c=b_ij. The square value table after subtracting a constant is 0,A,B,A+B+c. There are exactly two sinks iff both A and B lie strictly between 0 and -c. For c<0 the sinks are 00,11; for c>0 they are 01,10. The criterion is equivalent to A(A+c)<0 and B(B+c)<0. Consequently the full quadratic USO condition is precisely the absence of simultaneous endpoint sensitivity in each named square context. Any such orientation has a directed path of length exactly Hamming distance to the sink: work inside the face fixing every already-correct coordinate, where the same sink is the unique sink, so a nonsink can move toward it without changing already-correct coordinates. Repeat. This is an existence/known-target path statement, not a bound on discovering the target by queries.

## 2. Complete uniform-interaction count

Suppose all b_ij equal c!=0. Write t_i=-a_i/c. Non-tie thresholds lie in the two exterior bins or the n-1 interior unit intervals (s,s+1), 0<=s<=n-2. At a square with s other bits set, the two effective coefficients change sign together precisely when both thresholds lie in that same bin. Thus USO iff the occupied interior bins are distinct. In particular at least one coordinate is uniform. For fixed sign of c, the exact count of distinct labeled USOs obtainable in this family is

    sum_{k=0}^{n-1} binom(n,k) (n-1)_k 2^(n-k).

Choose k variable coordinates, inject them into the n-1 intervals, and assign exterior signs to the rest. Every choice produces a distinct orientation since every neighbor assignment of given count is available. The positive and negative interaction families overlap only at the 2^n fully coordinatewise uniform orientations: a nonuniform coordinate's gradient is increasing in the other bits for c>0 and decreasing for c<0. Hence the number allowing either sign is twice the displayed count minus 2^n.

## 3. Sharp first dimension of a quadratic USO with NO uniform coordinate

At n<=3 every quadratic USO has a uniform coordinate. At n=4 there is an explicit counterexample.

Proof for n<=3. Complement coordinates (gauge switches) and if needed negate f to make all nonzero b_ij nonnegative: the interaction graph on <=3 vertices is a forest or triangle; in the latter case a global sign chooses positive sign product, then vertex switching clears all edge signs. These operations preserve USO. In particular negating f reverses every edge; an acyclic square has as many sources as sinks (alternating sign changes around its boundary), so a square with one sink reverses to another with one sink; apply part 1.

Assume all three coordinates nonuniform. Each positive-gradient indicator is a nonconstant monotone function of its two other bits, hence either AND, OR, or one of the two projections. Two AND coordinates violate the square gate when the third bit is one; two OR coordinates violate it when the third bit is zero. A projection cannot depend on an AND or OR coordinate, because those functions depend on that projection coordinate at some assignment of the third bit, while the projection is always sensitive to its chosen coordinate. Therefore projections must depend only on projections. One projection has nobody to depend on; two must depend mutually and violate the gate. With three projections, their dependency graph would have to form a directed three-cycle (a two-cycle is forbidden). But a coordinate projecting onto j rather than k requires b_ij>b_ik: compare neighbor states (1,0) and (0,1), since the gradient is strict. Symmetric b would then have three strictly increasing magnitudes in a circle, impossible. Thus at least one uniform coordinate. The n=2 case follows directly from the square gate, n=1 trivially.

Explicit n=4 witness:

    a=(1,-5,-9,5)
    b_12=-4, b_13=-6, b_14=-4,
    b_23=6, b_24=-2, b_34=6.

All edge differences are odd (no ties), every coordinate changes direction across contexts, and all 24 squares pass the gate. In mask order x=(x_1+2x_2+4x_3+8x_4) energies are

    0,1,-5,-8,-9,-14,-8,-17,5,2,-2,-9,2,-7,1,-12.

Exhaustive face check gives one sink for each of 32 edges, 24 squares, 8 cubes, 1 full four-cube. For coordinates 1,2,3 the unique exceptional positive gradients occur at context indices 0,2,6 (among their eight ordered contexts); for coordinate 4 the unique exceptional negative gradient occurs at context index 3. No coordinate is uniform, and global sink is mask 7. Thus the first possible fully mixed symmetric quadratic gradient orientation is dimension four, rather than three. This is a literal transition in a finite potential geometry, not a claim about every cube USO (nonquadratic n3 examples exist).

## Historical roots

- [Named degree parity cut / triangle mod-four clock](https://github.com/eliottcassidy2000/math/commit/6aa166899c14476d22a44a4ddddaeb10e8721c1b): quadratic interaction with physical triangle marks.
- [Terminal two-hole integral height](https://github.com/eliottcassidy2000/math/commit/17027193ad42e6b2f2b3c7293439294aaf84396e): local repair need not be global compression.
- [Poset fixed-rank affine frontier](https://github.com/eliottcassidy2000/math/commit/5473aae66f87d8bf0c8f5d0d7e103b97b5ae8e37): local monotonicity plus exact height proved through named coordinates.
- [Euclid Rule90/150 two-torus spectrum](https://github.com/eliottcassidy2000/math/blob/main/research/euclid-crypto039-rule90-150-two-torus-orbit-spectrum.md): first mixed local orbit can be later than expected from the two-component projections.

Pure quadratic-potential graph theory. Neither the source's general query theorem nor any Collatz or Chan–Pak conjecture has been settled by this model.