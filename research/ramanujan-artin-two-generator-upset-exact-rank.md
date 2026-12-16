# Exact rank for two incomparable Artin disagreement generators

The [two-chain and pair-colouring note](https://github.com/eliottcassidy2000/math/blob/61d697ed6380b08c8a6388edb9c45aca1a1223e6/research/fermat-artin-two-chain-rank-and-pair-colouring-permutation-bank.md) gives an upper bound for the exact union of two principal conductor upsets and asks when it is sharp. It is **always sharp**. For incomparable A,B the exact least rank in the projection model is
```
2^(|A|−1) + 2^(|B|−1) − 2^|A∩B|.
```
For complex conductor traces this gives the same assertion whenever that rank is below the least prime of the squarefree order, by the projection-faithful theorem linked in the source. It does not claim faithfulness above that cutoff.

## 1. Binary compression that retains both witnesses

Take the signed difference of two rank-R spectra, project away axes outside A union B, and write C=A minus B, D=B minus A, I=A intersect B. Its two nonzero marked marginal tensors are those on A and B. Every marginal not containing either generator is zero.

Every axis can be compressed to two labels by a subset/complement split, preserving both nonzero marginal tensors. For a common axis, consider all slices of the current two marked tensors along that axis. If a label has a nonzero slice in both, select its singleton. Otherwise the two sets of nonzero-slice labels are disjoint: select one label from each. In either case the sum of the selected slices is nonzero in both tensors, and may be retained as the bit-1 slice. Apply this argument successively, retaining those slices and locating the next axis only in the remaining tensors. For an axis belonging to just one generator only one tensor needs a nonzero slice; the other marginal is unchanged. This constructs a single consistent binary map on every axis. Pushforward cannot turn a zero marginal into a nonzero one, and integer coefficient ℓ₁ mass cannot increase. No multiple rank-bound losses are propagated through the compression.

## 2. A binary array becomes an additive matrix

In the binary model let σ_C(x), σ_D(y), σ_I(z) be the parity signs. Summation over any coordinate of I is zero, since omitting it loses both generators. Hence the full difference factors as σ_I(z) times an integer matrix W(x,y). A binary Fourier coefficient of W vanishes unless it sees all of C or all of D: if it omits at least one axis from each, its marginal cancels. Thus
```
W(x,y) = σ_C(x) u(y) + v(x) σ_D(y).
```
After multiplication by σ_C(x)σ_D(y) the matrix is f(x)+g(y), an additive row-plus-column matrix. The nonzero marginal on A makes g nonconstant: a constant g would give sum W(x,y)=0 over y because σ_D balances. The nonzero marginal on B makes f nonconstant.

Put c=2^|C| and d=2^|D|. Choose two rows with different f. In each column their entries cannot both vanish, so the two rows contain at least d nonzero cells. Every other row has at least one nonzero cell because g is nonconstant. Hence W has at least c+d−2 nonzero cells. Its entries are integers, so the full difference has ℓ₁ mass at least 2^|I|(c+d−2). Equal rank budgets bound this mass above by 2R. This is exactly the stated lower bound.

## 3. Attainment

Take f to be the indicator of a single x-row and g to be minus the indicator of a single y-column. The additive matrix has exactly c+d−2 nonzeros, all ±1. Restore the parity gauges and σ_I. Both marked marginals are nonzero because each weighted singleton sum is a unit. Those parity factors also make every marginal not containing A or B vanish. Take the positive and negative parts as the two spectra. This is the signed-box cancellation at a common I-corner, proved optimal even against large alphabets and repeated labels.

For example two triples with one common axis first disagree on exactly those generators at rank 6 (not the individual rank 4); two disjoint triples need rank 7. Permutation-colouring handles prescribed pair disagreements with unspecified other reads, while this theorem enforces exact silence outside the two upsets. It is finite Artin arithmetic, not a construction of absolute shtukas.
