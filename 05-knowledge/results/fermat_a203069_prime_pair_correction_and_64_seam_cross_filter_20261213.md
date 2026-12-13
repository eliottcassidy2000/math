# A203069 reads prime pairs at second order; a cross-cut filter at 64 rows

> **Update:** Littlewood's [anchored-group proof](https://github.com/eliottcassidy2000/math/blob/3898b6f47885986a2c1e98fbb0c2fdb3612c9b90/research/littlewood_additive_seam_exact_64_by_anchored_groups_20261213.md) excludes 50, 52, and 54 at 32 rows and proves the unrestricted 64-row minimum is exactly 224. The 216 discussion below records cross-cut tests from before that stronger theorem; no 216-error map exists. The A203069 results are unchanged.

## The sharp window and its analytic audit

[A203069](https://oeis.org/A203069) starts at 1 and greedily appends the least unused positive integer whose sum with its predecessor is odd and composite. The [public sharp-window proof](https://github.com/eliottcassidy2000/math/blob/d8dd131d0782519de8222ce4be5daaf051701f2d/05-knowledge/results/a203069-sharp-window-and-isolated-prime-displacements.md) verifies displacement 8 and consecutive jump 11 by keeping a moving occupancy window and the primality outcomes of sums that can recur. An independent traversal of its logical state model found 4,826 reachable states and 6,326 legal transitions, starting from the exact first twelve terms. The wheel uses 3,5,7; remembering previous outcomes of the *same sum* is essential to this certificate. The first sharp witnesses are a(5)=13 and a(5)−a(4)=13−2=11. The proof bounds all positions, not a tested prefix.

For a separate analytic coverage proof, suppose m is never used. Eventually no visited opposite-parity integer can belong to the residue −m modulo 3: its sum with m would be a proper multiple of 3, and every such visit would force the next term to be at most m, impossible infinitely often. Hence all sufficiently large numbers of that parity in the progression are unused. Choose five unused such numbers, one in each residue modulo 5 (CRT). Every sufficiently large visited value of the parity of m has a composite sum with one of the five. This would bound all subsequent opposite-parity choices, a contradiction. The same proof works with any two coprime odd divisor moduli.

## Isolated pairs give three different responses

Let P be the first prime in a one- or two-prime cluster, isolated from all other primes on each side by more than 128. Put n₀=(P+1)/2. Starting on the synchronized prefix at n₀−1, the displacements from n₀ through n₀+5 are as follows, with a final identity tail whenever the displayed pulse ends:

| Local prime input | Displacements from n₀ through n₀+5 | displaced indices in completed cluster | jumps not +1 |
|---|---|---:|---:|
| P only | 2,0,−2,0,0,0 | 2 | 4 |
| P and P+2 | 4,0,0,0,−4,0 | 2 | 4 |
| P and P+4 | 2,2,2,−2,−4,0 | 5 | 4 |
| P and P+6 | 2,0,−2,0,0,0 | 2 | 4 |
| P and P+g, even g≥8 | two single-prime pulses, separated by g/2 positions | 4 | 8 |

For the last row use a gap up to the cluster cutoff and read the full cluster, not only six indices. To check the table, take as used all numbers ≤n₀−1 and at each step scan unused integers of the required parity, rejecting exactly when the sum is one of the designated primes. All queried sums lie in the guarded window from the sharp displacement result. For gap six the second prime is already passed while restoring the synchronized prefix at n₀+3; for gap at least eight it is encountered only after that reset. The explicit replay checked every even gap through 128.

Why synchronized prefixes are legitimate: at a step j, the smallest unused label of appropriate parity is between j−8 and j (lower bound by inverse displacement, upper by parity counting). The preceding value lies between j−9 and j+7. So a rejection requires a prime between 2j−17 and 2j+7. After any index T, the prefix through T+8 contains precisely four unused values of each parity, since no visited value exceeds T+8. Eight consecutive steps without a rejection fill that prefix, and one more step sets the current term equal to its index. The cutoff 128 is more than enough for this reset on both sides.

For even h, write π_h(Y)=#{p≤Y:p,p+h prime}; write D(N)=#{n≤N:a(n)≠n} and J(N)=#{2≤n≤N:a(n)−a(n−1)≠1}. The fixed-shift sieve upper bound for prime triples gives:
    D(N) = 2π(2N) − 2π₂(2N) + π₄(2N) − 2π₆(2N) + O(N/log³N),
    J(N) = 4π(2N) − 4[π₂(2N)+π₄(2N)+π₆(2N)] + O(N/log³N).
In particular,
    #{n≤N:a(n)−n=+4} = π₂(2N)+O(N/log³N),
    2D(N)−J(N) = 6π₄(2N)+O(N/log³N).
To prove the error claim, group consecutive primes across gaps ≤128. Every member of a cluster of at least three lies within 256 of two other primes in the cluster; there are only finitely many shift patterns. The usual upper-bound sieve for three distinct shifts is O(Y/log³Y); nonadmissible patterns have at most finitely many exceptions. Displacement or a nonstandard consecutive jump lies in a fixed-size window of a prime by the reset argument, so disposing of all large clusters costs O(N/log³N). The same error allows replacing isolated pair counts by π_h. Fixed-width endpoint windows contribute O(1). This is a second-order translation to prime pairs, not a lower bound for their number or evidence that a single +4 event must be a twin in a large cluster.

## 64-row cross-cut filter (unrestricted maps)

Use the established [216–224 bracket](https://github.com/eliottcassidy2000/math/blob/cb03167a720000afbd8204cd76759b7b28aa6fe2/research/additive_seam_rigid_hyperplane_cross_cost.md#combining-the-code-with-the-52-error-gap-gives-216). A row y in F₂⁶ carries a covector l_y. The edge xy is bad when (l_x+l_y)(x+y)=0. For a putative B<224 all 32-row halves have at least 52 bad edges, by the [32-row gap](https://github.com/eliottcassidy2000/abstract-structures/blob/ef31dba419a1190f9643fef9446498664038c4a8/matrix-tournament/additive-repair-gap-at-thirty-two-rows.md) and the rigid cross test (one 48 half forces B≥224).

For a half H and nonzero direction d tangent to H set f_d(y)=l_y(d) on y∈H. Let D_H(d) be its Hamming distance from the affine Boolean functions on H. If c(x) counts errors from x in the opposite half to H, the XOR of the cross-error vectors from x and x+d, as functions of y∈H, differs from f_d by an affine word. Pairing the 32 opposite vertices yields
    B_cross(H) ≥ 16 D_H(d) for every nonzero tangent d.
Thus for B≤222 all these distances are ≤7, so the nearest affine word is unique (affine minimum distance 16). The bound applies to actual cross masks; there is no restriction on the Boolean degree of the row maps.

At B=216, no direction in the full board can contain more than eight bad edges. For d fixed, sum B(H_0)+B(H_1) over the 32 normals ℓ with ℓ(d)=1. Each summand is at least 104. An edge in direction d contributes zero, and every different direction contributes 16; hence 16(B−e_d)≥32·104. Consequently the nearest affine predictor on **every** 32-row half must have derivative 1 in its own direction: derivative zero would make all 16 direction pairs bad in the predictor, and changing at most seven entries can fix at most seven of those pairs, leaving at least nine. This gives a phase-and-distance rejection test, not just a count of hyperplanes.

Moreover every half has some tangent d with D_H(d)≥6. Otherwise the nearest affine words for d,e,d+e would add consistently, since any discrepancy is an affine word of weight at most 15. Their slopes would define a linear map d↦u_d. Its quadratic diagonal u_d·d cannot be 1 at every nonzero d: on a three-dimensional subspace its sum is zero modulo two, whereas seven ones sum to one. Thus every 216-error candidate has at least 96 cross-errors at every cut, and each complementary pair has between 104 and 120 internal errors. No 216 construction or exclusion follows yet.

A separate quick local test: a 52-error half cannot have *every* bad degree even. Its good graph is K9-free. For size-nine good clique, the binary hyperbolic-plane argument in the [32-row proof](https://github.com/eliottcassidy2000/math/blob/e86efc075bf0baf25fd99fe6b3d8b3d8bef7c111/05-knowledge/results/additive-seam-unrestricted-sharp-error-thirty-two-rows.md) would require ≥13 single-bad-neighbor vertices; at most nine of each of the two types, so at least 32 bad opposed-type pairs, plus at least 28 bad crossings. The size-ten case already needs ≥58. If every bad degree t is even, 1/(t+1) ≥ (7−t)/15, with equality only for t=2,4. Thus the Caro–Wei independent-set bound is at least (224−104)/15=8, and its equality forces a disjoint union of cliques. For the equality point, if there is an induced path a,b,c then some random order starts with a,b,c, leaving c undominated by the independent set of local minima; the average bound is then strict. Degrees 2 and 4 at total 104 force four K3 and four K5. A transversal of these eight cliques is a good clique. Within any of its parts the differences from the representative lie in a totally singular plane of dimension at most two (orthogonal to the nonsingular plus six-space spanned by six differences of representatives). A part cannot then have five vertices, contradiction.

The analogy is the retained local state: dropping a tested odd sum loses the sharp sequence certificate, and keeping only total half errors loses the cross phases on the finite board. These are distinct mechanisms; no equality of their counts is claimed.
