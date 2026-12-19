# The Haar limit of the affine period deficit

The [shared Smith blocks](https://github.com/eliottcassidy2000/math/blob/8f0be73170d8bc8ee5bc68b83f5d85146236eac6/research/absolute-shtuka-affine-period-smith-shared-divisor-blocks.md) count every finite orbit. They also give an exact limiting probability law for how much shorter a random orbit is than the full return, and a quantitative convergence bound.

Let M be the persistent homogeneous affine return, let N=u p^s be its order modulo p (modulo 4 at p=2), and put Q=M^N−I. Assume Q≠0. Write Q(x,1)=(Bx−c,0), and let v be the minimum valuation of any entry of B or c. Let X be uniformly distributed in the integral affine register, and put W=v_p(BX−c), the minimum coordinate valuation, allowing infinity. For sufficiently large k the full period has p-part p^(s+k−v), by the [full-degree test](https://github.com/eliottcassidy2000/math/blob/3378460eca66a946f1e9146a87aaf8063dea0ef3/research/absolute-shtuka-affine-full-degree-one-marked-depth.md). Define the random deficit D_k as this exponent minus the p-exponent of the point's exact period modulo p^k.

For almost every X, at all sufficiently large k the tame part equals u and D_k=W−v exactly. In particular the joint limiting law is (u,W−v). Its tail is the single marked Smith law: if the Smith valuations of B are s_i (including infinity as necessary) and c' is the forcing in the left Smith frame, then for h≥0
```
Pr(W≥h) = 0                                     if some v_p(c'_i)<min(h,s_i);
Pr(W≥h) = p^(−Σ_i max(h−s_i,0))                   otherwise.
```
The convention is max(h−infinity,0)=0. If the integral affine congruence has a finite last depth, this law has bounded support; if it is integrally solvable and rank(B)=b>0 the tail is exactly geometric with ratio p^(−b) beyond the largest finite Smith valuation.

**Proof and convergence.** Nonzero Q on the affine register implies W is finite almost surely: if B has positive rank, the exact zero locus has Haar measure zero (a nonzero linear coordinate has a continuous Haar law up to scaling); if B=0 then the nonzero constant c has fixed finite valuation. For k>W, the point is not fixed by M^N. Its p-period exponent is therefore larger than s, since any period with exponent ≤s divides N. The exact near-identity valuation identity yields p-exponent s+k−W: at powers N p^j the condition is W+j≥k, while the prime-to-p factor u does not affect the p-exponent. This gives the deficit formula wherever W<k. The Smith tail displayed above follows by solving each diagonal congruence independently; an admissible coordinate has measure p^(−max(h−s_i,0)). Separately, in the exact prime-to-p order blocks, each nonzero integral block becomes visible modulo p^k once k exceeds its coordinate valuation. A positive-rank tame block of rank f is invisible at precision k with probability p^(−fk), because its coordinates are uniform. Therefore, coupling all precisions by X, the total variation error from the limiting joint law is at most
```
Pr(W≥k) + Σ_(b>1, L_b≠0) p^(−k rank L_b).
```
This is exponentially small or zero eventually. It describes a uniform point, not a uniform orbit; those measures differ by the orbit lengths.

This sharpens the distinction between minimum degree, full degree and typical degree in the one-prime affine model. It supplies no cross-prime descent or global height bound.
