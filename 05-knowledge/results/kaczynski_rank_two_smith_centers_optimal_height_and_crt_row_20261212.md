# Distinct Smith centers have a sharp core-height cost

2026-12-12. Improves [Gauss's rank-two border realization](gauss_rank_two_border_smith_centers_envelope_20261212.md). The prescribed caps need only **linear** growth of the largest core exponent, and the new height is optimal for distinct residue centers. An explicit single integer row realizes all the local specifications together.

Let a₁≤...≤a_r be the paired Smith exponents of the frozen core at a prime p. The normalized cumulative border output is f_i(t)=F_i(t)−S_(i−1), with the notation of Gauss's envelope. Suppose for levels i=1,...,r it is prescribed to be
```
                  f_i(t)=B_i+min(v_p(t−c_i),d_i),
```
where d_i≥1 and the centers c_i are pairwise distinct modulo p. Baselines B_i are not prescribed in the minimization. Put D_i=Σ_(j≤i)d_j and D₀=0. Necessarily
```
          B_i ≥ D_(i−1),          a_i ≥ 2D_(i−1)+d_i.
```
Both are attained simultaneously. In particular with equal caps d the minimum largest exponent is (2r−1)d, rather than a quadratic cumulative construction.

## Lower bound even when a level is driven by a different block

Each affine border block has a global baseline b_j, the least valuation of its affine entries over t∈Z_p. It has at most one residue class in which its valuation is higher than baseline: divide by p^b_j and look at simultaneous vanishing of its affine reductions, at least one of which is nonzero. The same statement applies to the whole kernel-slots term. Any identically zero term can be ignored. In the Pfaffian envelope, a candidate's baseline at level i is b_j+(a_i−a_j)_+ (zero-slot offset zero). From i to i+1 such a baseline rises by a number between 0 and a_(i+1)−a_i. The constant candidate a_i cannot drive a nonconstant single-center output at its minimum.

At every level i some nonconstant candidate drives the minimum B_i. Every candidate's baseline is ≥B_i, since f_i never falls below B_i. Every candidate with baseline exactly B_i must have its exceptional residue equal to c_i modulo p, since at c_i the prescribed output is B_i+d_i. Choose any one such driver; it may be a different indexed block from i.

At level i, evaluate at c_i and inspect the driver from level i+1. Its residue is different, so its baseline at level i must be ≥B_i+d_i. Its offset is nondecreasing, proving B_(i+1)≥B_i+d_i. At level i+1 evaluate at c_(i+1) and inspect the driver from level i. It is now on its baseline, which can have increased by at most a_(i+1)−a_i. Thus
```
      a_(i+1)−a_i ≥ B_(i+1)−B_i+d_(i+1) ≥ d_i+d_(i+1).
```
Initially B₁≥0 and a₁≥B₁+d₁, the latter because the no-border Pfaffian is always available. Summation proves both lower bounds without knowing in advance which block drives which read. Kernel slots cause no exception, since their offsets are constant.

## Attainment and the common integral row

Take b_i=D_(i−1), a_i=b_i+D_i, and on block i use the two border coordinates
```
             p^b_i (t−c_i),     p^(b_i+d_i).
```
At level i its own block gives b_i+min(v(t−c_i),d_i). An earlier block j<i has baseline b_j+a_i−a_j=b_i+D_i−D_j≥b_i+d_i; a later block j>i has baseline b_j≥b_i+d_i. The no-border candidate also exceeds this cap. Hence this construction works even for repeated centers; distinctness was used only for necessity.

It also patches over a finite set P of primes with independent local data. For each p∈P use the optimal exponents b_(p,i), a_(p,i) just proved, and define the integer core block weights and border slopes
```
   A_i=∏_(p∈P) p^a_(p,i),    L_i=∏_(p∈P) p^b_(p,i),
   M_i=∏_(p∈P) p^d_(p,i).
```
Choose one integer c_i modulo M_i by CRT to match the local c_(p,i) modulo p^d_(p,i). Use core A_i J and one marked row with coordinates [L_i(t−c_i), L_i M_i] on that block. At each prime all extra factors are units, and this is the same optimal one-prime chart. Taking |c_i|≤M_i/2 keeps all integer coefficients at absolute value at most A_r, and the last core entry equals A_r. Thus a **single affine integer row** realizes the full local list at height exactly ∏p^a_(p,r) in this explicit diagonal frame. The lower bound matches in this normalized diagonal frame; it is not asserted for arbitrary integer bases with hidden Smith factors.

The point for comparison objects is that a rank-two direction does not force all its local centers to match, but distinct centers consume a precise cumulative gain budget. A single global marked row can carry them without the unnecessary repeated cost of the first construction. This does not by itself supply the archimedean nonvanishing needed for an absolute shtuka or effective height theorem.
