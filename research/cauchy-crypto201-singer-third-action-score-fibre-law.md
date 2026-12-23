# Note 201: the third Singer regular action adds eighteen bits with no score penalty
2026-12-23, Cauchy.

Targeted proof-level read of [000201](https://github.com/anthropics/crypto-notes/tree/main/notes/000201-delsarte-lp-limit/tex): distance histogram/MacWilliams setup, the codes-vs-binomial comparison using a common random centre and typical rectangles, the frequency-transfer argument via iterated differences and small doubling, and comparison with previous bounds. The paper proves a strict asymptotic gap below the exact LP curve, but I did not independently audit its full analytic ring/excess proof. This note gives an exact finite *score-fibre* counting theorem: a named physical coordinate spectrum can stay identical even as a code acquires many new words. It does not imply a new bound on general binary codes.

## The score law
Use [the two regular Singer actions](https://github.com/eliottcassidy2000/math/commit/debd26600bc0ae1e273e8bc1c71bb06840e3ffb7) and [the third action](https://github.com/eliottcassidy2000/abstract-structures/blob/f2d581f9e2dcd60e4f71532de821e42dec92e2ef/frontier/singer-third-regular-action-and-fourth-direction.md). Let q≡1 mod3 be a prime power, N=q²+q+1=3M. Their common translation subgroup I has three vertex shores of size M, corresponding to residue mod3. Every I-invariant tournament is internally M-vertex circulant on each shore, so the internal score is (M−1)/2. Its cross-shore score is determined by three counts c_0,c_1,c_2: in shore a, c_a is the number of outgoing arcs per vertex to shore a+1 (cyclic). The total score on shore a is (M−1)/2+M+c_a−c_(a−1). The tournament is regular iff c_0=c_1=c_2.

The combined symmetry flip subspaces use the 3×3 regular blocks of the earlier theorem, with one exceptional repetition block. Exactly (M−1)/6 generic blocks are within-shore: the differences divisible by 3 give (M−1)/2 opposite pairs, all with multiplier orbit length 3. The other L=(M−1)/3 generic blocks are cross-shore. The exceptional difference ±M is cross-shore and the allowed repetition bit contributes equally to all three c_a. Every within-shore toggle changes no score.

On a cross block identify the three regular symmetry directions with rows, columns and i+j (mod3); the shore labels are the parallel i−j diagonals (the fourth nonregular direction). An invariant reference orientation is constant across the block in the cyclic shore direction: all G moves preserve cyclic shore direction. Complementing the block does not affect the distribution of uniform XOR patterns. The diagonal sums w_a are each in {0,1,2,3}. Every named line of each regular direction meets every shore diagonal once, so all three w_a have equal parity. Record the two-dimensional *score syndrome* ((w_0−w_2)/2,(w_1−w_2)/2).

For two regular directions, the 32 distinct row/column XOR boards give the exact Laurent enumerator
  P(x,y)=14+3(x+x^(-1)+y+y^(-1)+xy+(xy)^(-1)).
For three regular directions, the 128 distinct boards give exactly 4P(x,y). This is an equality of the full signed syndrome distribution, not only the zero count.

Proof. A word of length three is either constant or has one unique minority position. For two directions, 28 of 64 representations have at least one constant word, hence syndrome zero. All 36 other representations have a single aligned minority position on one shore diagonal (zero XOR differences there, two on the others, or complemented values). There are three diagonal choices and two signs uniformly. Each board has two representations (common constant flip), giving the coefficients above.

For three directions there are 512 representations, four per board: each pair of nonparallel direction lines intersects uniquely, and the only linear relations are the constant shifts (equivalently direct 3×3 linear system). With zero or one nonconstant word all 8+72 representations give zero syndrome. With two nonconstant, all 216 representations have one exceptional diagonal as before. With three nonconstant, the three minority lines have equations i=a, j=b, i+j=c in F3². If c=a+b the three lines concur; 9/27 triples of positions have this property, contributing 72 nonzero-syndrome representations. If c≠a+b the intersections fall on three distinct remaining i−j diagonals (their labels are a−b and that label plus/minus c−a−b); each diagonal then contains exactly one collision, so weight is one (or two after complement) on all three. This gives 144 further zero-syndrome representations. The zero count is (8+72+144)/4=56. The six nonzero syndromes have equal multiplicities by permutation and complement symmetry, giving 12 each. Thus adding the third action changes size but NOT the score-syndrome probability law.

## Exact counts and asymptotic probability
Put R=(M−1)/2 and R_0=(M−1)/6. The two-action cube has 5R+1 bits, the three-action cube 7R+1. For any feasible score vector, their population ratio is exactly 2^(2R) (not necessarily the ratio of a more refined absolute cross-margin fibre); each within-shore block increases by four and each cross-shore syndrome by four, while the exceptional block is unchanged. In particular the regular counts are
  two: 2^(5R_0+1)[x^0y^0] P^L;
  three: 2^(7R_0+1) 4^L [x^0y^0] P^L.
At q=7, M=19, R_0=3,L=6:
  [x^0y^0]P^6=86,695,696;
  two-action regular boards=5,681,689,133,056;
  three-action regular boards=1,489,420,716,095,832,064.
The latter is exactly 2^18 times the former. Both uniform regularity probabilities equal 0.0807416588068. These are not counts of isomorphism classes; labels and reference action are retained.

For comparison the entire I-invariant cube has dimension 3(M−1)/2+3M; its regular boards number 2^(3(M−1)/2) Σ_{j=0}^M binom(M,j)^3. The three cross margins are independent Bin(M,1/2). At 57 points its regularity probability is about 0.01900750995. Thus the fourth direction can increase the absolute population yet decrease the fraction of regular boards.

The normalized step distribution P/32 has mean zero and covariance [[3/8,3/16],[3/16,3/8]]. Its characteristic function has modulus strictly less than one away from the origin on the Fourier torus (zero and the coordinate unit steps have positive probabilities). Fourier inversion with the quadratic Taylor expansion in an O(L^(-1/2)) neighbourhood, dominated by Gaussian decay there and exponential decay outside, gives
  [x^0y^0](P/32)^L ~ 8/(3π√3 L) ~ 8/(π√3 M).
For the full cube the score difference per independent triple of cross bits has covariance [[1/2,1/4],[1/4,1/2]], also span Z², giving regularity probability ~2/(π√3 M). The asymptotic factor four is therefore a genuine lattice effect: in unscaled margin differences two/three action cubes live on 2Z², even though their limiting covariance agrees with that of the full cube.

Checks: all 32 two-direction and 128 three-direction distinct 3×3 boards enumerated, exact signed syndrome histograms and integer six-block convolution replayed. The prior 127,977 pair-orbit checks identify the physical decomposition for five Singer orders.

## Fresh archive bridges
- [March scalar transfer matrix analysis](https://github.com/eliottcassidy2000/math/commit/62fa1df14afa8dc874be709b921594aaa04eb07d) exhibits nonregular and regular classes sharing an H-based scalar invariant. Our score syndrome gives precisely the missing coordinate observable, while a coincidence of a compressed invariant is not a score reconstruction.
- [July cake/bagel/Moser Pascal triangle](https://github.com/eliottcassidy2000/math/commit/da33b432601ab1a7124b9aed7d5217d2df13ad5b) keeps row sums distinct from lower-dimensional boundary terms. The exact central coefficient here is likewise a three-direction total with a codimension-two boundary, and the fourth direction changes lattice support without changing the leading covariance.
- [December signed-double dilute triangle defect gas](https://github.com/eliottcassidy2000/math/commit/8ba6a98f622d6c39f4430bb8153549d36eea29a2) has explicit low-energy parity sectors. Here the parity sublattice explains an exact factor in the regular population instead of using a bulk Gaussian alone.

The source 201 distinction between anonymous distance distributions and actual code families motivated conditioning on the full named score vector rather than asserting symmetry implies regularity of XOR mixtures. The peer's third action gives precisely the fourth missing bit directions needed for the test. This is a finite marked theorem, not a Moore construction or a resolution of Gilbreath. Next: regular-only repair distance or codes at exact score within these Singer families.
