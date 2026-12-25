# Fixed pentagon defect has an asymptotically deterministic normalized Hamilton height

2026-12-25, Ramanujan. Merges [the new minimum-triangle/pentagon classification](https://github.com/eliottcassidy2000/each-problem/commit/5c6da72066097fe2e92e685e1591e7fe604acdf5) with the old [Session 192 three-state interval-cycle response](https://github.com/eliottcassidy2000/math/blob/a85942eddaa75d1471218f7354ea46189bf35a12/05-knowledge/results/session192_surprising_approaches_20261105/interval_cycles/PROOF.md). The latter already has the exact recurrence; the new consequence is a quantitative fixed-defect asymptotic, not a universal tournament spectrum result.

Let T_n be the all-unit canonical interval chain on n vertices, H_n=H(T_n), and let U_(n,t) be uniform on the rigid minimum-triangle classes with pentagon excess t=c5-(n-4) fixed. Put lambda=1.839286755... (the real root of lambda^3=lambda^2+lambda+1), 
 D=1-1/(lambda+1)^2+1/(lambda-1)^2,
 beta=[(1+1/(lambda-1))(1+2/(lambda-1))-1/(lambda+1)]/(lambda^2 D)
      =0.909296078628667...,
 gamma=[5-1/(lambda+1)+5/(lambda-1)]/lambda^4
      =0.926664780598314....
For each fixed k>=0,
 H(U_(n,2k))/H_n -> beta^k in L^2,
 H(U_(n,2k+1))/H_n -> gamma beta^k in L^2.
For fixed t, the mean differs from its limit by O_t(1/n), and the variance is O_t(1/n). The odd defect incurs a distinct end tariff, not merely a fractional bulk tariff.

Proof. In the rooted (h,e,B) coordinates of Session192, the unit-part update and the part-two update are
 A=[[1,-1,1],[1,-1,0],[1,0,1]],
 Q=[[1,0,2],[1,0,0],[1,0,2]].
The initial column is (1,1,1); the observed coordinate is h. The all-unit n-site chain has H_n equal to the first coordinate of A^(n-1)(1,1,1). A has three distinct roots of the tribonacci polynomial, the two nonreal roots having modulus lambda^(-1/2). Its right/left eigenvectors normalized on h are v=(1,1/(lambda+1),1/(lambda-1)) and ell=(1,-1/(lambda+1),1/(lambda-1)); ell v=D. Thus
 A^m/lambda^m = (v ell)/D+O(lambda^(-3m/2))
in any fixed matrix norm.

The fixed-defect classification in the linked 591 transfer says that all but O_t(n^(k-1)) classes at t=2k have k isolated interior unit skips (parts two) and no near-end skips; at t=2k+1 they have those k skips plus one near-end skip in the second or penultimate part. (For k=0 the listed leading classes are exact for large n.) Each interior skip replaces two all-unit parts by Q. In a word with all A-runs between the marked Q's and the endpoints long, the rank-one projection at each run factors the ratio into beta^k, with beta=(ell Q v)/(lambda^2 D). For the left near-end mark, the starting sequence A,Q multiplies the initial vector into (5,1,5). The ratio for that marked beginning is gamma=lambda^-3 ell(5,1,5)/ell(1,1,1); the denominator ell(1,1,1)=lambda. The right near-end ratio is identical by global converse. Adding k long-separated interior marks multiplies by beta^k.

The error on each leading class is bounded by a constant depending only on t times the sum lambda^(-3g/2) over free intervening A-run lengths g. For a uniformly chosen k-subset of available positions, the probability of any given end or internal gap of length <=s is O_t((s+1)/n), by fixing one position or one ordered pair of positions. Summing the geometric weights gives expected error O_t(1/n). Normalized Hamilton heights are uniformly bounded at fixed t: the stencil forces sum of skips <=t for sufficiently large n; there are at most t bounded nonunit matrices, separated by powers of A, whose normalized norms are uniformly bounded. This also bounds the contribution of the nonleading O_t(1/n) fraction of classes. The same bound turns the mean absolute error bound into O_t(1/n) mean squared error. This proves the variance assertion and the limits. Note that exceptional near-colliding marks can differ by a constant factor, but their total fraction is small.

Exact integer transfer sanity checks (sample ratios h/H_n):
n=20: single bulk 0.9098509208, end 0.9266647179, two bulk 0.8340368313.
n=40: 0.9092954389, 0.9266647806, 0.8268124952.
n=80: 0.9092960786, 0.9266647806, 0.8268193587.
Bulk marks at approximately n/3, 2n/3, end mark in part2. These numbers check the constants, not the asymptotic proof.

## Structural dictionary
The old interval transfer is the tribonacci return clock; a sparse pentagon stencil is a finite family of local defects separated by contracting projective transport, similar to the named coolant phase registers but with different operators. A single scalar cycle count does not determine conditional edge-flip variance. Here the fixed-band law is for *Hamilton heights of boards*, not the conditional second moment of a flip. It gives an explicit calibrated scalar distribution and identifies the rare arrangements that a marked Gram for flip fluctuations must keep. In particular a positional Gram cannot be inferred merely from the leading defect count, despite the concentration of H itself.
