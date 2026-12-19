# Recover the constant term at critical affine orbit weighting

In the [critical-window law](https://github.com/eliottcassidy2000/math/blob/ea062a42a085a49d879cb52b3cba52bebd8c7c46/research/absolute-shtuka-affine-orbit-critical-window.md), the critical normalizer is linear in precision with a bounded remainder. That remainder converges; its two boundary contributions can be computed separately. Assume the near-identity defect is nonzero, admits an integral affine zero, and has linear rank b≥1. Use N=u p^s, Q=M^N−I, W=v_p(Q(X,1)), and Pr(W≥w)=C p^(−bw) for all w≥w_0 as in the earlier work.

Let P_k be the full period of the reduction of a Haar point. Then
```
p^(b(s+k)) E[P_k^(−b)] = A k + B + O(k p^(−k)),
A = u^(−b) C(1−p^(−b)).
```
The constant B is determined by finitely many Smith reads. In rank one b=1 this gives the second term in the uniform-orbit count after multiplying by p^(dk−s−k).

**Baseline and the two corrections.** Pretend the tame period is always u and use only W<k. The scaled sum then equals
```
A k + u^(−b) Σ_(w<w_0) p^(bw) Pr(W=w) − A w_0
```
for k≥w_0. The deep shell W≥k is exactly the set whose period divides N. Its scaled contribution is, for sufficiently large k, given by
```
p^(bs) Σ_(n|N) n^(−b) L(n).
```
Here L(n) is the fixed-period coefficient from the [marked supercritical formula](https://github.com/eliottcassidy2000/math/blob/422901fc17556cef58369892d477f416895e2fb0/research/absolute-shtuka-supercritical-affine-orbit-limit.md), up to exponentially small terms when a divisor has fixed-space defect rank strictly larger than b. Indeed the exact Smith counts for each fixed power stabilize to consistent powers of p, or zero, so the error after scaling is O(p^(−k)). This is the small-period boundary.

For the missing tame factors on W<k, use the [exact-order blocks](https://github.com/eliottcassidy2000/math/blob/8f0be73170d8bc8ee5bc68b83f5d85146236eac6/research/absolute-shtuka-affine-period-smith-shared-divisor-blocks.md). For a nonempty subset I of the nontrivial tame blocks, let d_I be their total dimension and r_I their total rank under Q. Expand the function tame^(−b) on the Boolean indicators that blocks vanish modulo p^k as a multilinear polynomial; call its coefficient on I β_I (the empty coefficient is u^(−b)). If all blocks in I vanish mod p^k, the probability is p^(−d_I k), and their Q outputs vanish through precision k. Thus their contribution on W=w<k is exactly p^(−d_I k) Pr(W_remaining=w), where W_remaining is the defect valuation on the other blocks. Because Q has an integral zero, the remaining rank B_I=b−r_I has exact eventual tail C_I p^(−B_I w) if B_I>0, and W_remaining=∞ if B_I=0. Smith gives C_I and the threshold. If r_I=0 the scaled sum is O(k p^(−d_I k)). If 0<r_I<d_I, it is O(p^(−(d_I−r_I)k)). If r_I=d_I and B_I>0, its limit is
```
β_I C_I (1−p^(−B_I)) / (p^r_I−1),
```
by summing p^(r_I w−r_I k) for w<k. The error is O(p^(−k)) because all low shells contribute only exponentially small terms. If B_I=0 there are no such shells to sum. This is the tame boundary correction; only full-rank missing blocks contribute to the constant.

Adding the baseline constant and the two corrections gives B. As a check, for T(x)=(1+p)x at odd p one has N=1, b=1, A=p−1 and B=1, recovering exactly (p−1)k+1 orbits. This is a finite local orbit statistic, not global descent.
