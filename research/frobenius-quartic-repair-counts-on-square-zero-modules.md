# Counting quartic Frobenius repairs on square-zero modules

The [quartic rational-module normal form](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d6688269208cb659d6a3323f793ffe0aa578ebfb/notes/quartic-frobenius-cross-ratio-descends-to-one-rational-module.md) identifies descended medians with invariant subspaces of a single k-linear S₀. Its excluded factor is an irreducible quadratic, so every S₀=λI+J with J²=0 occurs, for every λ∈k. This gives an elementary count exhibiting the integral role of the nilpotent mark even when all eigenvalues and every chart-rank observation agree.

Take k=F_q, let J have rank a in dimension 2a+b, and let F_j be the number of medians of ambient rank 2j. Then

    F_j = Σ_t [a choose t]_q [a+b−t choose j−2t]_q q^{t(a+b−j+t)}.

Sum over terms with valid Gaussian binomials. To prove it write I=im J⊂K₀=ker J. For a J-stable j-plane U set P=J(U), t=dim P, and D=U∩K₀, dim D=j−t. Choose P⊂I and choose D⊂K₀ containing P. The projection of U to V/K₀ is forced, because J identifies V/K₀ with I. Choosing a linear section identifies all lifts of that projection modulo D with maps P→K₀/D, accounting for the last factor. Conversely every such lift is invariant precisely because P⊂D. This is an exact parameterization, not just a count modulo a finite phase.

For a=1,b=0 the middle count is 1; for a=0,b=2 it is q+1. Both operators have the same eigenvalues with multiplicities, and their quartic chart families have the same ranks for **all** subset meets and joins. Thus even the eigenvalue multiset cannot replace the named operator. At q=2 and r=2 the third type, two distinct eigenvalues, gives 2, so the full menu is 1,2,3, with no zero-middle case. This is same-prime finite-field descent only.
