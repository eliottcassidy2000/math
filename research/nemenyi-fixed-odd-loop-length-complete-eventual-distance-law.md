# Every fixed odd loop length has the sharp eventual all-distance budget

Fix an odd h≥3. Keep all binary pair reports on n holes and add distinct reports on exactly h holes. For all sufficiently large n depending only on h, put R=C(n−1,h−1). For every 1≤d≤n−1+R the exact minimum number of added reports is
```
max(d, ceil(n max(0,d−n+1)/h)).
```
This joins the [fixed-odd dense band](https://github.com/eliottcassidy2000/abstract-structures/blob/7539400d327d7f54d3e93c34bbeffeffe50af827/abstract-concepts/nemenyi-dense-odd-hyperedge-repair.md) and generalizes the [complete eventual triple law](https://github.com/eliottcassidy2000/math/blob/c8018d31b1f3cdcc6380e75bdda6887f628e7e45/research/nemenyi-eventually-complete-triple-budget-by-random-cyclic-orbits.md). The improvement in the proof is to reserve the small degree remainder before sampling, not repair it afterward.

## A balanced remainder and orbit sampling

The all-one support reads every added report. A singleton requires degree ≥r=d−n+1, giving both lower bounds. For d≤2n−4 the [balanced first-band proof](https://github.com/eliottcassidy2000/math/blob/da3303ee98965e3088ab5b84805004a581c01cb4/research/nemenyi-tournament-pair-bank-optimal-odd-loop-augmentation.md) applies with h≤n/2. For r near R, specifically R−r≤floor(R/(h·4^h)), use the linked dense theorem. Thus assume r≥n−2 and outside the dense band. In this range M=ceil(nr/h)≥d for large n.

Write r=qh+t, 0≤t<h. Fix a balanced family F of ceil(nt/h) distinct h-sets, so every degree is t or t+1. Such families exist by the single-vertex replacement minimizing the degree-square sum: from a vertex of degree ≥ other degree+2, some selected set can swap to the low vertex without duplicating a selected set. On cyclically labeled holes, exclude every full translation orbit touching F and set aside every short orbit. At most n orbits touch F, costing at most n² sets. A short-orbit set is periodic under a stabilizer of order j>1 dividing h and n. Because h is odd, j≥3, and for each j the set is a union of h/j cosets of the unique subgroup of order j. Thus there are O_h(n^(h/3)) short-orbit sets. The excluded sets form a translation-invariant family of o_h(n^h) sets and in fact have degree O_h(n+n^(h/3−1))=o_h(R). The number N of remaining full orbits is asymptotic to C(n,h)/n. As hN=R−o_h(R), the fixed gap outside the dense band ensures q≤N. Select q of these orbits uniformly without replacement and add F. The resulting degree sequence is r or r+1 and the total count is exactly M. No subsequent adjustment is needed.

## Two simultaneous estimates

For k=|S|≤n/2, 1≤k, count odd reports from the random orbits in S and S^c, denoted W and W'. Meeting S exactly once contributes ≥k C(floor(n/2),h−1) before exclusions. An excluded incidence through S costs at most k times the excluded degree, which is o_h(kR). Sets wholly inside S^c contribute ≥C(floor(n/2),h), and the number of excluded sets is o_h(n^h). Odd h is needed here. In one orbit, W≤hk and W'≤n. Hence for a constant c_h>0 independent of r,n,k,
```
E W ≥ 2c_h rk,       E W' ≥ 2c_h rn.
```
Indeed divide each all-orbits count by N, multiply by q, and use q≥r/(2h). Half-mean failures for either inequality have probability at most exp(−b_h r) for some b_h>0. Apply the without-replacement exponential-moment bound from the triple proof to the orbit contributions divided by hk or n.

Also a specified pair occurs at most h(h−1) times in any orbit: each occurrence corresponds to an ordered pair in a representative h-set with the right difference. The expected random codegree is O_h(q/n), using C(n−2,h−2) total possible sets and N asymptotic to C(n,h)/n. The same exponential-moment comparison with parameter 1 after dividing by h(h−1) bounds the probability of exceeding C_h(r/n+log n) by n^(-4), for a sufficiently large C_h. Adding F costs at most t+1 per pair, absorbed by C_h. A union bound therefore gives a simultaneous codegree bound C=O_h(r/n+log n) with probability 1−o(1). For every fixed integer K, C/r=o_h(1) uniformly in r≥n−2. Consequently on every support 1≤k≤K the final report weight satisfies
```
w≥kr−k(k−1)C≥r,      M−w≥M−k(r+1)≥r
```
for sufficiently large n. The lower bound counts incidences and subtracts twice the number of contained pairs, using 1_{j odd}≥j−2 C(j,2). At k=1 it uses the degree directly. The complementary bound follows from M≥nr/h.

## Close both regimes

Choose fixed A_h with b_h A_h>log 2+1. If r≥A_h n, the two half-mean estimates hold simultaneously for all supports of size up to n/2 with probability 1−o(1). Intersect with the codegree event. For k≥ceil(1/c_h), both lifts receive ≥r extra reports from the random orbits. Smaller k use the codegree estimate. If n−2≤r<A_h n, any support with k≥ceil(2A_h+3) and k≤n/2 already receives ≥d pair reports, because k(n−k)≥kn/2. Smaller k use the codegree estimate. Every nonconstant support is one of those two lifts, and its cut has at least n−1 pair reports. The constant all-one support has M≥d. This proves the full eventual law. For even h, the all-one support is invisible for every bank, so there is no positive full-register distance.

## Distinct archive links

- [Tournament hypergraph refinement](https://github.com/eliottcassidy2000/math/blob/b719f4e0154d58dddd3000934df4715798d9c264/research/tournament-refinement-equivariant-splits-and-hypergraph-recursion.md) also checks the actual stabilizer on a fiber rather than trusting an integer parity label. Here stabilizers control the count of excluded short set orbits, not lifting of chains.
- The [Golay centroid stabilizer](https://github.com/eliottcassidy2000/math/blob/b719f4e0154d58dddd3000934df4715798d9c264/05-knowledge/results/hadamard_golay_centroid_full_linear_stabilizer_20261212.md) is an exact cyclic-coordinate compression with a retained sparse support. Our translation group instead balances degrees, and the only loss being bounded is the short-orbit and reserved-remainder exclusions.
- The [adaptive Pascal endpoint](https://github.com/eliottcassidy2000/math/blob/b719f4e0154d58dddd3000934df4715798d9c264/research/gilbreath-fair-pascal-one-edit-gaussian-gumbel.md) separates two fluctuation scales under an explicit fair model. Here the relevant scales are bounded-size cuts and linear-sized cuts; the probability space is a deliberately chosen bank, not an assumption about arithmetic data.
