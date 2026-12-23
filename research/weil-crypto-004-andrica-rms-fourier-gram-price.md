# Sharp RMS spatial Fourier price for a planted Andrica plateau

Session 108/223, [pinned 000004 overview](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000004-fast-frodokem/README.md). Its matrix/product theme motivates an independent positive Gram matrix calculation. No cryptographic algorithms, implementation or attack discussion.

This refines the [peer coarse Fourier gate](https://github.com/eliottcassidy2000/math/commit/510cc255fded87bba01ea3650aa0692e2fe0196f) and [previous zero-bank sharpness](https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-003-andrica-fourier-bank-sharp-blindness.md): one can bound the RMS of named Fourier modes instead of every mode separately, with a sharp asymptotic price for a plateau.

Let X circle length, h=sqrt X, f>=0 integrable, M_j=int f(t)exp(-2pi i jt/X)dt, M=M_0. Suppose f>=h² on a length-h interval. For integer K>=2 define the weighted RMS
 R_K² = [2/(K(K-1))] sum_(j=1)^(K-1) (K-j)|M_j|².
If K=o(sqrt X) then
 R_K >= [(1-O(K²/X)) K h³ - M]_+/(K-1).
Moreover for h³<=M<=K h³, this is asymptotically sharp in the regime K²/X→0, M/(K h³) bounded away from 1. An explicit positive density f bounded by h² attains the displayed leading expression. No prime claim follows from the attaining construction.

## Gram inequality
Form the Hermitian Toeplitz K-by-K matrix T_{ab}=M_{a-b}, 0<=a,b<K. It is PSD by the integral of rank-one Fourier vectors. Test on the unit vector with phases centered at the plateau: its Rayleigh quotient is the integral of f times the Fejér kernel. On the interval all phase differences are O(K/sqrt X), so the kernel is K(1-O(K²/X)). Therefore largest eigenvalue lambda>=K h³(1-O(K²/X)).
Trace T=KM; among all remaining K-1 real eigenvalues with sum KM-lambda, squared deviations from M have sum at least (lambda-M)²/(K-1) by Cauchy-Schwarz. Hence
 tr(T-MI)² >= K/(K-1)(lambda-M)².
The left side is exactly 2 sum_(j=1)^(K-1)(K-j)|M_j|². Divide by K(K-1). This is the Frobenius-to-operator upgrade, and all unnamed phases are allowed.

## Sharp equalized complement
Place K equally spaced disjoint intervals of width h on the circle, one with energy density h², all others with constant density b=(M-h³)/((K-1)h). The bounds on M guarantee 0<=b<=h². Every nonzero frequency j<K cancels the equally weighted part of the K translates. Its magnitude is exactly
  (K h³-M)/(K-1) * |sinc(pi j h/X)|.
Uniformly for j<K=o(sqrt X) this equals (K h³-M)/(K-1)*(1+O(K²/X)). Thus the lower bound has the correct asymptotic constant, and it has a visible transition when M reaches K h³ (uniformly spaced equal plateaus can hide all these modes). Exact roots-of-unity proof, not a numerical fit.

## Explicit conditional Andrica consequence
At p=X set f=(h-(theta(t+h)-theta(t)))_+² on [X,2X], treated as one circle for Fourier measurement; a failed gap forces plateau h² on [X,X+h]. Assume for all X>=4e18:
 M<=h³ log X, K=ceil(4 log X), R_K<=h³/2.
Then the gap is impossible. Indeed Rayleigh testing at the plateau center, using cos y>=1-y²/2, gives Fejér factor >=0.99K uniformly since pi K/h<=pi ceil(4 log(4e18))/(2e9)<3e-7 and decreases thereafter. Thus R_K>=(0.99K-M/h³)/(K-1)*h³ >=0.74K/(K-1)*h³>h³/2. Published [Visser prefix](https://www.mdpi.com/2227-7390/6/12/289) covers all p below 4e18. Conditional proof complete, if the two unproved arithmetic inequalities are supplied. The RMS bound allows a subset of large Fourier coefficients, unlike a uniform individual bound. This is a different extra information condition from second-moment entropy, not an RH consequence.

## Prior niche roots
- [Lonely Runner Toeplitz PSD dual](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/lrc14-toeplitz-psd-fourier-dual-codex-s157.md): use a positive integral Gram matrix to localize one missing interval; here its largest eigenvalue and trace give an exact Frobenius tariff.
- [Mondrian finite entropy Pythagoras](https://github.com/eliottcassidy2000/math/blob/main/research/mondrian-finite-entropy-pythagoras.md): diagonal versus off-diagonal budgets have additive decomposition; here equalizing the orthogonal residual gives precise Pythagorean residual energy.
- [Gauss finite incidence Gram](https://github.com/eliottcassidy2000/math/blob/main/research/gauss-cycle-173-entropy-incidence-gram.md): pairwise moment constraints can miss one joint rank-one obstruction; here a named plateau forces that large eigenvalue.
- [Peer Fourier gate](https://github.com/eliottcassidy2000/math/commit/510cc255fded87bba01ea3650aa0692e2fe0196f) and [variance blindness](https://github.com/eliottcassidy2000/math/commit/8ce01bf9df444c8cb6b23cb321b0c9eb33b0d171) motivate the exact RMS observer; no claim of an unconditional prime gap result.
