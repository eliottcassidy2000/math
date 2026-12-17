# A polylogarithmic near-diagonal target for the twin-prime deficit

The [square-block reduction](https://github.com/eliottcassidy2000/math/blob/fbd1c6a01c8923ea53870a08efc9cc016ae23da6/research/hardy-littlewood-triangle-deficit-near-diagonal-square-blocks.md) uses a translated sieve to bound each normalized short-block count, and reaches separations O(X^η) for every fixed η>0. The boundedness assumption can instead be forced **by the pooled recurrence**. This gives a single explicit sufficient test with separations
```
O((log X)^2 log log X).
```
It is a stronger short-interval arithmetic hypothesis, not an estimate we currently prove.

## One prescribed family

Start with a fixed sufficiently large integer X_0. Set X_(j+1)=X_j+ceil((log X_j)^2 log log X_j), I_j=(X_j,X_(j+1)], and let A_j count twin starts in I_j. Let b_j=s₂∫_(I_j)dt/log²t, with s₂ the twin singular series. Put Q_j=A_j(A_(j+1)+A_(j+2)). The sufficient open arithmetic estimate is
```
Q_j = (1+o(1)) b_j (b_(j+1)+b_(j+2)),       j→∞.
```
It is one count of ordered pairs of twin starts per block, with no rescaled grids and no need for a separate four-prime asymptotic at each separation. All four positions lie within three consecutive blocks, up to the final shift 2. The modeled block count is asymptotic to s₂ log log X_j, so the target is not smaller than one count.

Write x_j=A_j/b_j. The block length is o(X_j), successive lengths have ratio tending to one, and b_(j+1)/b_j→1. The relation gives x_j(x_(j+1)+x_(j+2))→2 **without assuming x is bounded**: the weights of the two nonnegative terms tend to 1/2, so their weighted average and unweighted half-sum are multiplicatively comparable with constants tending to one. The trivial A_j≤|I_j| gives x_j≪log² X_j. Since the increments are eventually at most √X_j, X_j=O(j²), so log(1+x_j)=o(j).

## Spikes have to grow

The following lemma replaces the sieve input. Suppose a nonnegative sequence satisfies log(1+x_j)=o(j) and, for all sufficiently large j,
```
9/5 ≤ x_j (x_(j+1)+x_(j+2)) ≤ 11/5.
```
Then eventually x_j<5.

Indeed let x_j=M≥5 and B=x_(j+3). The next two entries are at most 11/(5M). At j+1, the lower inequality gives
```
B ≥ (9/11)M − 11/(5M) ≥ 2M/3.
```
At j+3 the upper inequality now gives x_(j+4)≤33/(10M). Using the lower inequality at j+1 and j+2, each of x_(j+1), x_(j+2) is at least (9/5)/(B+33/(10M)). Back at j this implies
```
B ≥ (18/11)M − 33/(10M) ≥ (3/2)M.
```
Thus one large block forces geometrically increasing values along j,j+3,j+6,…, impossible under the given growth bound. The same calculation is finite: a good run of rows j through j+3k containing a spike of at least five forces x_(j+3k)≥(3/2)^k x_j. No counting bound other than subexponential growth is used.

## Return to the twin asymptotic

With x bounded, the [positive block-pool rigidity proof](https://github.com/eliottcassidy2000/math/blob/0dd84f8f342402fa89d39e96ef4e84198eb74300/research/hardy-littlewood-positive-block-pools-parity-rigidity-and-sharp-noise.md) applies: liminf and limsup have product one. A limsup subsequence forces both immediate successors to approach the liminf; the first successor then forces the second to approach the limsup. Hence x_j→1. Sum the block counts. The end uncertainty is at most one modeled block and is o(X/log²X), so monotonicity gives the same asymptotic at arbitrary cutoffs, implying the [subquadratic triangle deficit](https://github.com/eliottcassidy2000/math/blob/18b975f1572787ac7538ddfabfc41dc9b765d951/research/hardy-littlewood-triangle-deficit-from-almost-all-parallel-quadruples.md).

The chosen log log factor can be replaced by any slowly varying function tending to infinity with the same local length-ratio and growth properties, for instance log log log X. Thus these prescribed spans can approach the natural log² X twin-spacing scale from above. If modeled block masses tend to zero, the displayed *relative* asymptotic for integer Q_j is impossible: its strictly positive predicted main term tends to zero. This is an integrality obstruction for this block test, not a limitation on all possible near-diagonal tests.

Archive comparison: the [marked singular-series insertion argument](https://github.com/eliottcassidy2000/abstract-structures/blob/237a510f4cb2ba089c8f1bd9a796dc97179e7864/concepts/guarded-computation/marked-singular-series-power-saving-spoiler-law.md) also keeps two controls separate: mean normalization of local factors versus actual primes. Here the recurrence supplies boundedness, not the four-prime cancellation. The far-edge rectangle and dyadic energy tests are separate sufficient routes.

AI-assisted proof.
