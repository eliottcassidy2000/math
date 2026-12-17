# A sharp consecutive fault budget for Cayley pole packets with integer residues

The [shifted tournament pencil](https://github.com/eliottcassidy2000/math/blob/f6ee13e138928fda43e565aed4969b9572442eee/research/grh-cayley-tournament-multiradius-pencil-and-multiplicity.md) decodes marked poles from ordinary small errors. Sparse arbitrarily wrong reports are different. Use the **logarithmic differential pullback** rather than the unnormalized diagonal of the previous piece:
```
s(z)=A+dz/(1−z),   J(z)=d(F'/F)(s(z)),
D(z)=s'(z)(F'/F)(s(z))=J(z)/(1−z)^2.
```
The residue of D at a Cayley pole is the original positive integer multiplicity. Suppose all poles inside a separated radius R<1 consist of h distinct points (or h is a fixed upper bound). To recover them and their integer multiplicities when there are at most e unflagged arbitrary wrong reports and s flagged erasures, the sharp universal length of a **consecutive window at high lags** is
```
2h(2e+s+1).
```
Ordinary errors in the other reports may still be exp(o(N)) when the first lag is N. The guarantee is for fixed pole configurations, sufficiently large N, and literal observed coefficients of D; it does not describe adversarial faults on the coefficients of J before applying the triangular normalization. It is also not a lower bound for arbitrary nonconsecutive query strategies.

## Why this upper bound works

Subtract the poles inside R. Since the residues are integers and analytic remainders are bounded on the R-circle, the coefficient at lag n is
```
D_n = −Σ_j m_j α_j^(−n−1) + O(R^(−n)).
```
Partition the stated window into 2e+s+1 disjoint blocks, each of length 2h. Discard blocks touched by a flagged erasure. At least 2e+1 blocks remain, and at most e of them contain an arbitrary wrong report. On a clean block the ordinary two-consecutive-matrix pencil from the cited proof applies verbatim, with weights −m_j/α_j in its Vandermonde factorization. Its error for pole j is O((|α_j|/R)^N); the weighted pole filter recovers its integer residue by rounding. Fixed offsets of the blocks do not change the rates. If h is only an upper bound, the h-square cross block has exactly as many singular values above N R^(−N) as there are marked poles, for sufficiently large N: use the rectangular full-rank Vandermondes and the O(R^(−N)) remainder. Then apply the square pencil at the recovered rank. Rank zero is allowed. Compare the remaining finite packet estimates using matching tolerance 1/N (compare the rounded residues exactly). All clean packets agree within that tolerance and form a strict majority, so an estimate supported by that majority has the same multiplicities and tends to the same pole set. No identification of the faulty lags is needed.

## Why no shorter universal window works

Fix any radius 0<ρ<R and form two disjoint packets of h poles each, every residue one. With ω=e^(2πi/(2h)), take
```
packet A: α_k=ρ ω^(2k),    packet B: α_k=ρ ω^(2k+1),    0≤k<h.
```
Take their exact meromorphic germs as sums of simple poles. The difference of lag-n coefficients is
```
−ρ^(−n−1) (1−ω^(−n−1)) Σ_(k=0)^(h−1) ω^(−2k(n+1)).
```
It vanishes except when n+1≡h mod 2h, when its magnitude is 2h ρ^(−n−1). Thus for any shorter width, infinitely many choices of the starting lag N give at most 2e+s differing coordinates. Flag up to s of those coordinates, then split the remaining differences so each packet explains the same transcript with at most e arbitrary errors. This counterexample is exact, with positive integral residues and no ordinary errors. It is a worst-case pole model, not a construction of off-line L-function zeros. In the other direction, a difference of two packets has at most 2h poles; the Vandermonde matrix on a full 2h window shows some exponential-sized difference whenever their pole data genuinely differ, quantifying why one-coordinate thinning is unsafe.

For short numerical checks, the geometric sum is h if h divides n+1 and zero otherwise, and the second factor then distinguishes even and odd quotients. Exhausting residues modulo 2h verifies the lower pattern without floating-point roots. At h=2, for example, alternating pairs on the fourfold ring have exactly one differing position in each four consecutive lags; they need twelve lags for one arbitrary wrong report.

The relation D_n=Σ_(k=0)^n(n−k+1)J_k makes this an exact marked linear read of the previous coefficient ledger **before** chosen reports are corrupted. Its sparse error law does not transfer through that transformation. The arithmetic step for the GRH tournament program remains an unconditional positivity certificate or a sufficiently small growth bound for the actual coefficients, not decoding a hypothetical violation once its poles are present.
