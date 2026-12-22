# Klein quadric at the unique independent-twist top: 140 nonextendible rank-eleven neighbors

Work in the actual x-monic star arithmetic panel of the earlier [rank-14/12 proof](gauss-star-arithmetic-max-projected-rational-shear-rank-fourteen-twelve.md). R is the 25-dimensional projected space, S=4K of dimension 9, with 11 alternating forms (ordinary pairing, six arithmetic bits, four independent twist bits). Heraclitus's separate exhaustive [classification](heraclitus-erdos-star-independent-twist-unique-rank12-projection.md) gives exactly one common isotropic 12-space W; use its explicit basis in our earlier certificate. This note proves the complete one-outside-shell census around W, not a classification of all lower ranks.

For x in R/W define f_x: W -> F2^11, y -> (F_i(x,y))_i. This is well-defined by joint isotropy and linear in x. A (d)-space V with dim(V cap W)=d-1 is specified by a nonzero coset x, a (d-1)-space K0 in ker f_x, and one of 2^(13-d) lifts x+w modulo K0. The extension is automatically joint isotropic because each form is alternating. Every such V is obtained exactly once. Thus the rank metric of this 13-dimensional binary matrix code reads the complete shell in every dimension.

The exact nonzero-coset rank histogram is:

|rank|2|4|5|6|7|8|9|10|11|
|--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
|count|35|40|186|702|1524|1984|1464|1680|576|

There are no rank 1 or 3 cosets. In particular there are precisely 35*4=140 rank-11 spaces not contained in W but meeting it in dimension 10, distinct from the 4095 hyperplanes of W. Under Heraclitus's classification all 140 are inclusion maximal. Each of the 35 kernels is distinct. Every one has dim(V cap S)=5, whereas the hyperplanes inside W have socle intersection 6 or 7. The rank-10 one-outside shell has 35*1023*8=286440 members. They extend to some rank-11 one-outside space by growing the kernel.

## The hidden six-dimensional alternating code

The 35 rank-two words span a six-dimensional subcode. In the ordered W basis in the replay, its common kernel is the coordinate span of indices 0,1,2,3,4,8,10,11. Its image has basis (261,133,70,3), writing eleven-bit reports as integers. A complementary W basis is (32,64,128,512) in packed coordinates. With columns packed in the indicated image basis, the six generating matrices have columns
```
0 0 1 2
1 1 0 4
1 0 0 12
8 13 0 8
3 0 12 12
0 3 8 8
```
The same invertible output chart with rows (4,12,2,1) makes all six matrices alternating. Their independence makes them exactly the six-dimensional space Alt_4(F2). The 35 rank-two words are the Klein quadric Gr(2,4)(F2); the other 28 nonzero words have rank four. Of the 40 rank-four words in the full code, 12 lie outside this six-space. This is an actual simultaneous matrix identification, not numerical resemblance.

## Chain count and flag

At rank 11 the second-lift multiplicity per H is 2^66; the first H count is Lag(6)=4,922,775. The 140 maximal rank-11 spaces alone therefore supply 50,853,135,512,175,101,255,614,464,000 marked first-two chains, disjoint from those based on W's hyperplanes. With Cauchy's flag formula q=6,r=4, each has first-H counts at socle dimension 5,6,7,8,9 respectively 3,932,160;921,600;67,200;1,800;15. Rational completion uses the already established canonical continuation theorem; this does not assert rational full torsion at all later steps or enumerate complete chains.

[Standalone Node replay](https://github.com/eliottcassidy2000/math/blob/7ec9e36fbc020bfea135a815081c9d91bbaf4305/research/code/gauss-star-twisted-top-klein-neighbor.js).

Historic structural bridges: [Menger/Sierpinski formal-group iteration](https://github.com/eliottcassidy2000/math/commit/3e430e34e8d0bc9ad6a98d582a94a4085e8a39e3) suggests studying shells in a retained subcode rather than flattening ranks; [Farey mediant tournament interface](https://github.com/eliottcassidy2000/math/commit/ef0827051f330b7bf082adab4c10aa9cf47644a9) supplies the marked crossing perspective; [Legendre frieze strips and chirotopes](https://github.com/eliottcassidy2000/math/commit/2ba93dab07b14a9a816914ff86a5a73d298ff29f) motivates tracking actual alternating minors. The explicit Alt4 chart makes the Klein mechanism exact here. None of these analogies is needed for the proof.
