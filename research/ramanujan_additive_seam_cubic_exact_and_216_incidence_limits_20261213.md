# The 64-row cubic seam is exactly 224; an affine residual test for 216

**Proved:** On all 64 rows, the exact unrestricted-in-form minimum for maps of Boolean degree at most three is 224. More generally the same lower bound holds whenever every directional bad count is a multiple of four. For completely unrestricted maps the bracket remains 216–224, but at 216 all 63 directions must carry bad edges and there is a narrow degree window. These are additive-address seam statements, not ordinary tournament edit distances.

Write E=F2^6, and write L_x for the arbitrary covector at row x. The pair {x,x+d} is bad when (L_x+L_(x+d))(d)=0. Put M for the total and m_d for the number in its direction. For M<224 the known [216 floor](https://github.com/eliottcassidy2000/math/blob/0d939497f46854d3e5cfec27ae8c794be338bfb5/research/additive_seam_64_divisible_lengths_216_floor.md) and optimal-half exclusion give at least 52 bad edges in each affine hyperplane. Let a_h≥0 be half the excess above 104 across the two h-halves. The established Walsh identities are
```
A=sum a_h=(31M−6552)/2;
A_d=sum_(h(d)=1) a_h = 8(M−208−m_d), for d≠0.
```
We use the weights of actual projected columns, not just integer congruences of an unconstrained Fourier profile.

## Exact for cubic row maps

If the coordinates of L have Boolean degree at most three, (L_x+L_(x+d))(d) has degree at most two on the five-dimensional quotient by d: choose coordinates with d along the last axis, take the derivative and set that axis to zero. It is constant on each d-pair, so m_d is the number of zeros of a Boolean quadratic on five bits. That number is a multiple of four. To see this, the alternating polar form has rank 0, 2 or 4. A nonconstant linear term on its radical gives balance; otherwise the nondegenerate blocks, after multiplying by the size of the radical, give Walsh sum ±2^(5−rank/2), so zero counts are 16 plus or minus 2^(4−rank/2). Rank zero includes the two constant cases.

If all m_d are multiples of four then M is a multiple of four. The only candidates below 224 and at least 216 are 216 and 220. The columns with a_h repetitions are now 32-divisible, of effective lengths 72 and 134 respectively. Both are impossible without a classification:
- At length 72 the average evaluation weight is 36. Some word has weight 64, leaving length 8 in a 16-divisible residual.
- At length 134 a word of weight 128 would leave length 6 at divisor 16. A word of weight 96 would leave length 38 at divisor 16; its average weight is 19, so a word of weight 32 there leaves length 6 at divisor 8. This rules out both large weights, but then the original average 67 exceeds the maximum 64.

Here the residual on zero coordinates of a weight-w word in a 2Δ-divisible multiset is Δ-divisible, by the weight identity for the sum of two words. The residue lengths agree with [Kiermaier–Kurz's effective-length theorem](https://arxiv.org/abs/1707.00650), but the two short contradictions above suffice. Finally, the existing [three-bit quadratic pullback](https://github.com/eliottcassidy2000/math/commit/8b922878594db35884ad2bbafdf24450462610c5) realizes 224 by placing the 64 points in eight 8-point bad cliques. Thus cubic maps cannot improve the known upper bound. Any actual improvement needs a quartic or higher row map and at least one direction whose count is not divisible by four.

## Simultaneously retain both affine halves at the unrestricted endpoint

Let e_x be the bad degree at x, let ell=sum_x L_x and c=1+sum_x L_x(x) in F2. Summing the incident bad edge bits gives e_x mod 2 = c+ell(x), because the sum of all directions at x vanishes. Define s_(h,b)=(bad count in h(x)=b −52)/2. These numbers are nonnegative, and s_(h,0)+s_(h,1)=a_h. Make affine columns (h,b) with these multiplicities in a 7-dimensional space. For an evaluation (x,1), before any correction let w(x) be the weight. The difference between the two h-half bad counts is half the h-Walsh coefficient of the degree function. Consequently
```
e_x = M/32 + (A−2 w(x))/16,
w(x) = 8(M−e_x)−1638.
```
For a direction evaluation (d,0) the weight is A_d. Add six copies of p=(0,1), and eight copies of (ell,c) if it is nonzero. Both kinds of evaluation now have weight divisible by 16: the direction calculation uses m_d mod 2=ell(d); the affine calculation uses e_x mod 2=c+ell(x). This is a single binary code whose marked repeated point p distinguishes the vertex and direction tests.

At M=216 this corrected code has length N=78 with multiplicity k=6 at p if (ell,c)=0, length 86 with k=14 if ell=0,c=1, and length 86 with k=6 if ell≠0. No direction evaluation can have weight 64. Leaving its zeros gives an 8-divisible residual of length N−64 that still contains all k copies of p. If length 14 with k=6, words reading p as 1 have mean weight (14+6)/2=10 but maximum 8. If length 22 with k=14, the same mean is 18 but the maximum is 16. If length 22 with k=6, words reading p as 0 have mean weight 8, and since they include the zero word some must have weight 16. Its residual has exactly the six p-columns, which is not 4-divisible. Direction weights cannot exceed 64 in the first place, because A_d≤64 and the correction contributes at most eight before imposing divisibility by 16. We have proved
```
2+ell(d) <= m_d <= 8 for every nonzero d at M=216.
```
In particular, if ell=0, at least 18 directions must have m_d=2: all other directions cost at least four and 63·4−216=36.

For vertex evaluations the corrected weight is 96−16 floor(e_x/2). Weight 80 would leave an impossible positive residual of length 6 at divisor 8 (or exceed N). Weight 16 is impossible as the support of that word, after projection forgetting the last coordinate, gives an 8-divisible multiset of length 16−k (10 or 2). In detail, test only direction words on this support; the usual two-word weight identity gives divisibility, and the only columns becoming zero under projection are the k copies of p. If k=14, weight 32 would likewise give length 18, impossible by the effective-length theorem (or by the divisor-8 average and successive residuals). Thus 4<=e_x<=9 throughout. When ell=0 and c=0, the degrees belong to {4,6,8}. When ell=0 and c=1, they belong to {5,7}, so exactly eight vertices have degree five, by total degree 432.

These are hard constraints for a 216-case search. They do not assert that the surviving incidence data lift to any covector assignment. Keeping both h-halves is analogous to preserving the two separate residue tests in a Chinese-remainder lifting argument: a collapsed answer can have the right total while dropping the obstruction. The methods and the integer constants are distinct.
