# Four Fermat rungs, three matchings, one actual four-vertex tournament

The [8 / 15–16–17 atlas](../eight_fifteen_sixteen_seventeen_historical_atlas_20261204/README.md) identifies the same four pairs by three different tests: adjacent odd constructible sizes, constructible odd-leg/hypotenuse triangles, and equal multiplier-orbit counts on the free circulant family. Put the rungs in increasing order:
    1=(3,5), 2=(15,17), 3=(255,257), 4=(65535,65537).
A literal tournament can be built on them. There is also an exact reason the three tests can be displayed on its six edges but cannot by themselves specify those orientations.

## 1. The six edges split into three opposite matchings

The three perfect matchings of K4 are
    M1=12|34, M2=13|24, M3=14|23.
Each of the six edges occurs once; every triangle contains one edge of each matching. Equivalently give the four vertices binary addresses 00,01,10,11. Their XOR differences 01,10,11 give exactly the three matchings. A three-colour overlay may therefore use one test on each matching, twice. This is an overlay, not a deduction of six arrows from the three tests: all four rungs pass all three tests, so the table of test outcomes is constant. A chronological ordering or arithmetic relation can supply arrows, but not the success bits.

This four-point model is not just an arbitrary set of names. Take the positive endpoints P_j=F_j and set r_j=P_j−1 modulo 11. In rung order,
    (r_1,r_2,r_3,r_4)=(4,5,3,9).
These are precisely the four nonidentity elements of the subgroup of order 5, the roots of X^4+X^3+X²+X+1 in F11. Squaring implements j↦j+1 cyclically on them, since (F_j−1)^2=F_(j+1)−1. Its square is inversion. Thus M2 is intrinsically the reciprocal-pair partition, while squaring exchanges M1 and M3. If a test colour is to label the reciprocal matching, the geometric test with its two reciprocal half-angle directions is a natural choice; this is still an interpretation, not a consequence of the pass/fail table. Marking rung 1 and its successor distinguishes the other two matchings. Without a marked phase there is no rotation-invariant labelling by three individually fixed test names.

At the next formal rung F_5−1 is again 4 mod 11, but F_5 is composite. Thus the arithmetic clock keeps turning even after the simultaneous test domain stops. In particular a fifth rung cannot be added as a new vertex by this residue alone.

## 2. The three matchings are also a golden cubic resolvent

For four roots z_1,...,z_4 a perfect matching yields the resolvent value z_i z_j+z_k z_l: see [Conrad's cubic resolvent notes](https://kconrad.math.uconn.edu/blurbs/galoistheory/cubicquarticallchar.pdf#page=2). Over Q take roots zeta^2,zeta^4,zeta^3,zeta in the above order, where zeta is a primitive fifth root. The reciprocal matching gives 2, while the other two give zeta+zeta^(-1), zeta²+zeta^(-2). Consequently this resolvent is
    (Y−2)(Y²+Y−1).
Reducing at zeta↦9 in F11 gives matching values 3,2,7 in order M1,M2,M3; the two nonfixed roots correspond to sqrt(5)=±4 modulo 11. This links the golden pair and the one-fixed/two-exchanged motif to actual coordinates shared by the four Fermat rungs. It does not say that the three arithmetic tests are the three resolvent roots.

## 3. Paley arithmetic puts arrows on the rungs

Orient r_i→r_j iff r_j−r_i is a nonzero square mod 11. As −1 is a nonsquare, exactly one direction is chosen for each pair. The arrows, grouped by matching, are:
    M1: 1→2, 4→3;
    M2: 3→1, 2→4;
    M3: 1→4, 2→3.
This is the strong four-vertex tournament (outdegrees 2,2,1,1), with cyclic triangles 123 and 134, one Hamiltonian cycle 1→2→4→3→1, and five Hamiltonian paths. The chronological tournament, in contrast, has one Hamiltonian path. So the arithmetic construction chooses something not forced by the list order.

Inversion is a converse involution, not an automorphism: for two of these roots
    r_j^(-1)−r_i^(-1) = −(r_j−r_i)/(r_i r_j),
and the denominator is a square, so the quadratic symbol changes sign. On rung labels this is (13)(24). The quarter-turn squaring is neither an automorphism nor a converse: its square is already nontrivially converse. In fact its pullback changes arcs 13,14,23, a distribution 0,1,2 across M1,M2,M3; two quarter-turns change all six.

This identifies an actual node of the size-four metagraph. The Hamiltonian paths as words are 1243,2314,2431,3124,4312. Reverse the word and apply inversion; 1243,2314,4312 are fixed, the other two exchange. This gives three symmetric tilings and two asymmetric ones. With free chords 02,03,13 (zero-based) and a backward chord bit 1, their tiling masks are respectively 2,5,6,3,7. Complement 2↔5 makes a blue loop at the strong node, while 7↔0 is the blue line to the transitive node. The remaining two complements 3↔4 and 6↔1 go to the two three-path classes. This is a direct entry to the existing tiling model from the finite-field interpretation, not a new classification of all tournaments by Fermat numbers.

## 4. The three matching flips form a cube with a rigid path spectrum

Allow a move reversing both arcs in a chosen matching. The three moves commute and are independent, giving eight states for any initial labelled orientation. Flipping two matchings together is a cut switch across a 2+2 partition. Flipping all three is converse. Every vertex participates in one edge of every matching.

**Exact result.** Of the 64 labelled orientations on a fixed four-set, there are eight such cubes. In two cubes all eight states have three Hamiltonian paths. In each of the other six, four states have one path and four have five. In particular no cube connects a three-path state to a one-path or five-path state.

Proof. Quotient the three-bit flip controls by all-three converse, leaving a four-element binary space. Each triangle, having one arc per matching, votes for exactly one setting in this quotient at which it is cyclic. The sum of the four vote labels in that binary space is zero. For the transitive reference this can be seen by orienting each ascending triple as a cycle via reversal of its longest arc: the four longest arcs have matching labels M2,M3,M3,M2. Reversing any input edge alters two votes by the same matching coordinate, leaving the sum zero for arbitrary input.

Four labels summing to zero are either all distinct or repeat in pairs (possibly all equal). The last possibility would give four cyclic triangles at a single setting, impossible: four vertices have at most two cyclic triangles. For example, the number of transitive triangles is sum_v binom(outdeg(v),2), which is at least two since the outdegrees add to six. Thus the numbers of cyclic triangles over the four controls are (1,1,1,1) or a permutation of (2,2,0,0). On four vertices H=1+2 times the number of cyclic triangles. This follows directly from the four isomorphism types: the transitive orientation has one path; one cyclic triangle forces an outside source or sink and yields three paths; two cyclic triangles give the strong type and five paths as above. Of the 64 labelled orientations, the three-path cases number 4·2·2=16 by choosing the outside vertex, its source/sink type, and the directed triangle. Therefore exactly two cubes are constant-three. The others split half one and half five.

This gives an exact local analogue of “three tests lead to two outcomes per test but overlap must be respected”: each triangle sees all three controls, and its allowable cyclic settings are coupled by the zero-sum law. It is not a claim about extending the four passing rungs or proving Chan–Pak. The structural result is a four-vertex model with distinct orientation, colour, and test layers, plus an actual golden resolvent underneath the three-colour layer.
