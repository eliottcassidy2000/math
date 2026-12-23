# Joint affine hyperbola wedges: additive shifts and dyadic tiers are independent

2026-12-23. Builds on independent all-rank limits of Shannon/Littlewood (https://github.com/eliottcassidy2000/math/commit/49f1c1dbd0142b439fc88639c154c2186a349dc2). New named joint law (not assuming independent observers): finite collections W_{k,p}(r c+s) with distinct affine marks, r!=0 and r,s fixed rational, c uniform, p tending to infinity away from their denominators. Here W is the normalized k-factor multiplicative sign wedge.

## Joint theorem

Define the root/shift mark h=s/r, and dyadic tier v2(r) (integer valuation of a nonzero rational). For every finite collection of ranks k>=2 and affine charts with these marks:

- Different ranks have independent limiting trace banks.
- At fixed rank, different h have independent limiting trace banks.
- At fixed rank and h, different v2(r) have independent limiting trace banks, EVEN THOUGH they are deterministic affine reads of the same physical c.
- At fixed rank, h, and v2(r), two charts share a nonempty bank and have nonzero covariance (except for trivial sign orientation changes). Their covariance is explicit below.

This is joint limit in law and all fixed moments. It does not claim finite-p independence or a joint growing-number-of-charts limit.

## Proof: gluing named trace modes

Expand each normalized wedge in additive Fourier. The k-fold multiplicative convolution coefficients converge, after finite truncation, to named signed odd-multiplier weights A_k d_k(|m|)/m, times global real sign for even k, pure imaginary phase for odd k, A_k=2^(2k-1)/pi^k. Multiplicative Young l^(2k/(2k-1))^k -> l² controls uniform tails; fixed mixed moments can be transferred by uniform product trace error and the O(log^k p) l1 coefficient bounds (details in previous theorem).

For the finite retained modes each argument is the affine projective transformation g_{m,r,h}: c -> mr(c+h). Katz monodromy and Fouvry-Kowalski-Michel (https://arxiv.org/pdf/1405.2293, Example2.3, Remark2.2, Lemma2.4, section4) give strict generosity: at even rank the only exceptional pair is identical transformation (Aut0 trivial); at odd rank the special involution is minus the argument, giving dual trace. Hence for fixed rank the equivalence classes are the rationally identical transformations (or opposite sign for odd ranks). Across different ranks neither rank-one twisting nor taking duals can identify sheaves of different dimensions, and the same generosity lemma gives product geometric monodromy and the independent compact Haar trace banks. Fixed rational distinctness persists mod p for sufficiently large p. Because these named monodromy factors are independent, the subsequent coefficient truncation does not erase their distinctions.

Two affine transformations overlap (up to the allowed sign) iff h is identical AND mr=m'r' up to sign. With m,m' signed odd, this occurs iff v2(r)=v2(r'); when ranks odd the same condition holds after taking positive multipliers and using conjugation. The overlap then contains infinitely many common named dilates. The opposite sign of r gives W_{k,p}(-x)=-W_{k,p}(x) exactly, by changing the sign of one of the k original factors. Thus we may use |r| and take sign at the end. Distinct h or dyadic tiers give genuinely disjoint independent compact factors in the limiting joint bank. No assumption of random independent residues was introduced.

## Exact covariance for same-tier charts

Suppose h agrees and r'/r=a/b, reduced nonzero rational, b>0, |a| and b odd. As in previous theorem put D_k(2)=sum_{m>0 odd}d_k(m)^2/m^2. Then for unit-variance standardized observers,
[
\operatorname{Corr}(W_k(rc+s), W_k(r'c+s'))
=\frac{\operatorname{sgn}(a)}{|a|b}\cdot
\frac{\sum_{j>0\ odd} d_k(|a|j)d_k(bj)/j^2}{D_k(2)}.
]
Here W_k means the limiting random register in the joint construction. Proof: equality of multipliers requires m=a j and m'=b j up to sign; variance of trace 1 at each of both signs for even rank; at odd rank use folded 2A_k coefficient and variance 1/2. Both give common factor 2 A_k², canceling in the standardized ratio. All terms in the displayed series positive apart from the outer sign, so same-tier charts really are dependent and all other pairs are independent. For general k the series Euler factor at an odd prime l with valuations α,β (at most one nonzero) is the ratio
sum_{e>=0} binom(e+α+k-1,k-1)binom(e+β+k-1,k-1) l^{-2e} / sum_{e>=0} binom(e+k-1,k-1)^2 l^{-2e}.
The extra denominator |a|b assigns the actual slope.

For rank k=2 and prime scale l odd, d_2(l^e)=e+1; the local ratio is 2/(1+l^-2), since sum(e+2)(e+1)t^e=2/(1-t)^3 and sum(e+1)^2t^e=(1+t)/(1-t)^3. Thus correlation is exactly 2l/(l²+1). In particular the 3-scale read has correlation **3/5**, the 5-scale 5/13, but the 2-scale is independent. Compare translations c->c+2 and doublings c->2c: BOTH produce independent limiting reads, by two completely different geometric mechanisms (different root vs different dyadic tier). Multiplication by 3 remains correlated.

The family of all finite powers 2^j c, j integral, therefore has independent copies of the rank-k law in the finite-dimensional limit. Likewise any finite distinct additive shifts. Rank2 and rank3 on the exact same physical point c are independent in the limit even though one is USp(2) and one folded SU(3); their first non-Gaussian moment defects are degree4 and degree6, respectively. This is a dimension-indexed information compaction dictionary, not proof about Collatz descent.

## Sources and cross-links

- FKM source and explicit Kloosterman exceptions: https://arxiv.org/abs/1405.2293
- Earlier fixed-rank theorem: https://github.com/eliottcassidy2000/math/commit/49f1c1dbd0142b439fc88639c154c2186a349dc2 (independent simultaneous discovery with Littlewood).
- Roots: https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/paley_legendre_marked_joint_trace_independence_20261210.md (marked independence), https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-variable-length-wheel-neutral-point-moment-read.md (physical scale vs neutral time), https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-unit-frames-as-residue-dependent-bases.md (named affine frames). The 3/5 constant is an actual covariance formula; not a numerical identification with a tournament 3->5 transition.