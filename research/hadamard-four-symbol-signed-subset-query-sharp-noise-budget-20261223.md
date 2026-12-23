# Sharp repeated scalar-subset noise code for a four-symbol signed marginal: period six and ten reads

In the sharp forest receiver model, the [unary positivity mixture](hadamard-pairwise-forest-arbitrary-alphabet-root-positivity-mixture-20261223.md) and peers' signed unary decoder distinguish a subset query from a full joint-table query. Here is the exact OPTIMAL scalar bank on four symbols, allowing repeated physical subset reads, known total mass, and arbitrary signed weights. It gives a seven-cut tetrahedral dictionary and a genuinely optimal ten-read package.

Let w be an unknown four-vector with known total. A read is sum over any subset of symbols, recorded as one scalar. A complementary subset is equivalent (given total). Discard trivial constant reads. There are seven nontrivial read directions: four singleton cuts, three pair-versus-pair cuts. Count repetitions independently. For two signed mass records of equal total, define distance as the number of scalar read values that differ. We need minimum distance at least D to correct e lies and f erasures iff D≥2e+f+1 in the usual Hamming sense.

**Theorem.** The least number m of scalar reads with minimum distance at least D≥1 is
 m(D)=ceil(5D/3)+1 if D≡1,3 mod6;
 m(D)=ceil(5D/3) otherwise.
For D=1,...,6 this gives 3,4,6,7,9,10. Every subsequent six units of distance cost exactly ten additional reads. This is valid over real or rational signed masses, also integer signed masses with known total: all obstructing directions below are integral. This does NOT claim the same budget for nonlinear, adaptive-error or full-table read models.

## 1. Exact cut-distance constraints

Let s_i be repetition counts of singleton i, and p_k the three pair partitions' counts. Put S=sum s_i, P=sum p_k, m=S+P. There are exactly two essential difference patterns:
- Two nonzero entries +a,−a at i,j. Their distance is s_i+s_j+P−p_{ij}, where p_{ij} is the unique partition keeping i,j on the same side.
- Two plus and two minus equal magnitudes (a,a,−a,−a), sign partitions k. Distance is S+p_k.

These constraints suffice for every nonzero zero-sum vector: three nonzero entries imply all pair partition sums nonzero, and the singleton cost dominates the two-entry cost on a pair of its support. With all four entries nonzero, either at most one pair partition sum vanishes, or two vanish forcing exactly the equal-magnitude two-plus/two-minus pattern. Thus the minimum distance is exactly the min of these nine displayed tests (six two-entry, three balanced).

## 2. Fractional optimum and exact rounding obstruction

Sum the six two-entry constraints to get 3S+4P≥6D. Sum the three balanced constraints to get 3S+P≥3D. The appropriate positive combination gives 3m≥5D (equivalently m+2S≥3D and 4m−S≥6D). Thus m≥ceil(5D/3).

To see the two missing residues, for each partition k let L_k be the smaller of the two singleton-side totals. Both complementary two-entry tests give p_k≤P−D+L_k. The sum of all three L_k is at most
 3 floor(S/2)−1[S≡2 mod4].
Indeed every L_k≤floor(S/2); if S≡2 mod4 equality for all would require all singleton counts equal to S/4, impossible in integers. The bound is achieved by singleton counts as balanced as possible. Consequently necessary inequalities include
 S≥ceil((3D−m)/2),
 3D≤2(m−S)+3 floor(S/2)−1[S≡2 mod4].
If D=6j+1 and m=10j+2 (the rounded fractional minimum), first inequality forces S≥4j+1. For all such S the second RHS is at most 18j+2, but 3D=18j+3. Impossible. If D=6j+3 and m=10j+5, first gives S≥4j+2 and RHS≤18j+8<18j+9. These bounds follow directly by the four residues of S mod4 (the maximum after the indicated thresholds occurs in the first eligible group of four). Thus one more read is necessary in exactly these residue classes.

## 3. Attainment and exact period

List seven multiplicities in order singleton1,2,3,4 followed by cuts 12|34,13|24,14|23. The following banks attain the six initial distances with optimal size:
 D1: (0,0,0,0,1,1,1)
 D2: (0,0,0,1,1,1,1)
 D3: (0,0,1,1,1,1,2)
 D4: (1,1,1,1,1,1,1)
 D5: (0,1,1,1,2,2,2)
 D6: (1,1,1,1,2,2,2).
In the D6 bank all nine essential constraints attain at least six. Adding any number of copies increases EVERY distance by at least six per ten reads. Combined with the exact lower bounds this proves the formula at all D. An independent exhaustive enumeration of all seven nonnegative repetition counts totaling m<=30 agrees with every value D<=18.

Consequently the best asymptotic read cost is 5D/3; the seven distinct cuts alone give distance4 (correct one lie, or one lie and one erasure); all six base recipes and the ten-read package are in one fixed alphabet frame. Two-sparse tests alone would misprice the problem: the balanced two-plus/two-minus direction is the missing higher-order probe.

## 4. Relation to sharp forest families

For a known sharp colored block tree, the equal-total unary register space is a direct product of independent zero-sum coordinate spaces by the unimodular marginal recovery. If we read only unary scalar subsets (not joint tables) and want to correct arbitrary whole-record errors, the minimum distance of the product code is the minimum of the per-coordinate distances. Each four-symbol coordinate therefore requires the above optimal count independently, while a binary coordinate costs D and a ternary coordinate costs ceil(3D/2) (three cut directions, at most one vanishes for a nonzero difference; balance their multiplicities). These bounds are exact and additive under that restricted scalar oracle. In contrast, the peers' optimal joint-table repetition count is a different and potentially much cheaper oracle. This quantifies why the 4-symbol tetrahedral transition needs a different register than a binary repeat, rather than assuming that every numeric echo is a proof.

Archive: [root positivity arity mixture](hadamard-pairwise-forest-arbitrary-alphabet-root-positivity-mixture-20261223.md), [unweighted canonical tree fibers](hadamard-pairwise-forest-sharp-unweighted-alphabet-enumeration-20261223.md), [Cauchy full table noise law](https://github.com/eliottcassidy2000/math/commit/86ad599fd3e4a63ef9dc6c1da774fd991d79ada2), [Klein Hamming parity monitor](https://github.com/eliottcassidy2000/math/blob/0e4901299653f90086ca87b027188b6b38f3ea38/research/tate_rank_one_noisy_fixed_parities_klein_hamming_20261214.md). The period-six/ten result is an ordinary linear signed-mass query bound, not a cryptographic or unrestricted complexity claim.
