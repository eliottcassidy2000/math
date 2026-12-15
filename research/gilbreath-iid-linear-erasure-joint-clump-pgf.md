# Joint clump-size generating function at linear IID erasure budgets

Combine the [joint declumping law](https://github.com/eliottcassidy2000/math/blob/c1b3f1ca47852f50e0a1cff7de050c4596dae829/research/ramanujan_gilbreath_iid_linear_erasure_declumping.md) with the [closed anchor-only generating function](https://github.com/eliottcassidy2000/each-problem/commit/08bff3b62440882ec38e6dee6801163fad4e665e). On one limiting clump let A count anchors and W count all deficient windows. Their joint generating function is
```
E[z^A w^W] = (1−r) z T /(1−r z T),
u z w T² − [1−w(a+bz)] T + v w = 0,
```
where T is the smaller nonnegative root (by continuity at zero), u=α(1−p), v=(1−α)p, a=(1−α)(1−p), b=αp, r=u/v. This is valid for 0≤z,w≤1. The cluster rate is unchanged. Thus the joint compound-Poisson transform, not just its two marginals, uses the same scalar kernel.

**Derivation.** The first deficient window in a declumped limit has zero slack and is itself an anchor, as in the cited joint law. Subsequent steps of the slack walk contribute w if the new slack is nonnegative, and additionally z if the departing bit is 1. Let F(x) record the future factors from slack x, excluding the initial site. For x≥1,
```
F(x)=u z w F(x+1)+w(a+bz)F(x)+v w F(x−1).
```
The bounded solution has F(x)=F(0)T^x. For 0<z,w≤1 other than z=w=1, the quadratic is strictly negative at T=1 and its larger root is >1; use continuity at (1,1). At x=0, a step down contributes neither factor, hence the boundary equation gives F(0)=(T/w)F(−1). From −1 the chance of returning to zero is r; the returning step counts both marks, giving F(−1)=1−r+rzwF(0). Solve and multiply F(0) by zw for the guaranteed root. The specializations w=1 and z=1 recover the two one-variable laws.

A tangible distinction: (A,W)=(1,1) has probability v(1−r), the chance of immediate nonreturning departure. But (A,W)=(1,2) has positive probability at least a v(1−r), from an unmarked safe hold at slack zero followed by that departure. A cluster of size one in the anchor reading is therefore not necessarily one deficient window. The theorem is for the stationary IID fixed-depth scan, not an arithmetic model for primes.
